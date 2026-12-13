# Step 04c — Haseman-Elston estimates (MINQUE(0), R/he.R) of h2_mesor and h2_rhy
#   for every gene x tissue, plus HE_SHUFFLES genotype-label shuffles per fit.
#   Same genes, chunks, local GRMs, donors, covariates (intercept, step 03
#   quantitative covariates including cos and sin of the phase, sex) and phases
#   as step 04 with MODEL "local_rhythmic". HE is closed form, so every gene x
#   tissue gets an estimate and tissue means are not filtered by REML convergence.
#   Shuffles permute the rows and columns of the tissue's local GRM (genotype
#   labels); expression, covariates and phase stay together, as in step 04b.
#   Shuffle 0 is the observed fit. The shuffles give each tissue mean its own
#   null (true h2 = 0 with every non-genetic feature of the data kept).
#   Writes results/<label>/he/chunk_<i>.tsv: one row per gene x tissue x shuffle.
#
# Usage: Rscript 04c_he.R --chunk=<i> [--perm-seed=<n>]
#   (--chunk defaults to $SLURM_ARRAY_TASK_ID). HE_SHUFFLES in the config (default 5).

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "R", "functions.R"))
load_config()
if (MODEL != "local_rhythmic") stop("04c_he.R needs MODEL = \"local_rhythmic\"")
HE_SHUFFLES <- get0("HE_SHUFFLES", ifnotfound = 5)
args <- parse_args()
chunk <- as.integer(args$chunk %||% Sys.getenv("SLURM_ARRAY_TASK_ID", NA))
if (is.na(chunk) || chunk < 1 || chunk > N_CHUNKS) stop("Give --chunk=<1..", N_CHUNKS, ">")
perm_seed <- if (is.null(args$`perm-seed`)) NA else as.integer(args$`perm-seed`)
label <- run_label(perm_seed)
p <- out_paths(OUT_DIR, label)
source(file.path(code_dir(), "R", "grm_io.R"))
source(file.path(code_dir(), "R", "mph.R"))          # tissue_design()
source(file.path(code_dir(), "R", "he.R"))

out_dir <- file.path(p$results, "he")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_file <- file.path(out_dir, sprintf("chunk_%04d.tsv", chunk))
if (file.exists(out_file)) {
  message("Chunk ", chunk, " already done: ", out_file)
  quit(save = "no")
}

# ---- genes of this chunk (as step 04; all genes, also with --perm-seed) -------
genes <- read_tsv(file.path(p$genes, "genes.tsv"), col_types = cols(chr = "c"), progress = FALSE)
tissues <- read_tsv(file.path(p$pheno, "tissues.tsv"), progress = FALSE, show_col_types = FALSE) |>
  filter(status == "ok")
if (nrow(tissues) == 0) stop("No tissue has status 'ok' in ", file.path(p$pheno, "tissues.tsv"))
tissue_genes <- map(tissues$tissue, \(t)
  read_tsv(file.path(p$pheno, paste0(t, ".genes.tsv")), col_types = "ci", progress = FALSE) |>
    mutate(tissue = t)) |>
  list_rbind()
genes <- filter(genes, gene_id %in% tissue_genes$gene_id)
chunk_id <- cut(seq_len(nrow(genes)), breaks = min(N_CHUNKS, nrow(genes)), labels = FALSE)
my_genes <- genes[chunk_id == chunk, ]
message("Chunk ", chunk, "/", N_CHUNKS, " (", label, "): ", nrow(my_genes), " genes, ",
        HE_SHUFFLES, " shuffles per fit")
chunk_mpheno <- tissue_genes |> filter(gene_id %in% my_genes$gene_id) |> with(split(mpheno, tissue))

tmp <- file.path(TMP_ROOT, paste0("rhyh2_he_", gsub("/", "_", label), "_chunk", chunk, "_", Sys.getpid()))
dir.create(tmp, recursive = TRUE, showWarnings = FALSE)
on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

# ---- one chunk-wide genotype extract per chromosome (as step 04) -------------
region_prefix <- function(chr) file.path(tmp, paste0("region_chr", chr))
walk(unique(my_genes$chr), \(chr) {
  g <- filter(my_genes, chr == !!chr)
  run_cmd(PLINK2, c("--bfile", file.path(p$geno, paste0("chr", chr)),
                    "--chr", chr, "--from-bp", min(g$win_start), "--to-bp", max(g$win_end),
                    "--threads", THREADS, "--make-bed", "--out", region_prefix(chr)))
})
region_bim <- map(set_names(unique(my_genes$chr)), \(chr) read_bim(region_prefix(chr)))

# ---- per tissue, once: donors (.phen order), covariates, phase, covariate basis
tissue_inputs <- local({
  cache <- list()
  function(t) {
    if (!is.null(cache[[t]])) return(cache[[t]])
    stem <- file.path(p$pheno, t)
    d <- tissue_design(stem, keep = chunk_mpheno[[t]])
    ph <- read_tsv(paste0(stem, ".phase"), col_names = c("fid", "iid", "phase"),
                   col_types = "ccd", progress = FALSE)
    phase <- ph$phase[match(d$iid, ph$iid)]
    if (anyNA(phase)) stop(t, ": donors missing from the phase file")
    cache[[t]] <<- list(iid = d$iid, Y = d$Y, X = d$X, phase = phase, Q = covariate_basis(d$X))
    cache[[t]]
  }
})

set.seed(SEED + chunk)
fit_gene <- function(g) {
  snps <- region_bim[[g$chr]] |> filter(pos >= g$win_start, pos <= g$win_end) |> pull(id)
  snplist <- file.path(tmp, "local.snplist")
  write_lines(snps, snplist)
  local_grm <- file.path(tmp, "local")
  run_cmd(GCTA, c("--bfile", region_prefix(g$chr), "--extract", snplist, "--make-grm",
                  "--thread-num", THREADS, "--out", local_grm))
  K_all <- read_grm_bin(local_grm)
  todo <- filter(tissue_genes, gene_id == g$gene_id)
  map2(todo$tissue, todo$mpheno, \(t, k) {
    ti <- tissue_inputs(t)
    y <- ti$Y[, paste0("g", k)]
    ok <- !is.na(y)
    idx <- match(ti$iid[ok], K_all$ids$iid)
    if (anyNA(idx)) stop(t, ": donors missing from the local GRM")
    K <- K_all$K[idx, idx]
    Q <- if (all(ok)) ti$Q else covariate_basis(ti$X[ok, , drop = FALSE])
    phase <- ti$phase[ok]
    n <- sum(ok)
    fits <- map(0:HE_SHUFFLES, \(s) {
      Ks <- if (s == 0) K else { o <- sample(n); K[o, o] }
      he_minque0(y[ok], Q, Ks, rhythmic_kernel(Ks, phase, PHASE_PERIOD))
    }) |> list_rbind()
    tibble(tissue = t, gene_id = g$gene_id, gene_name = g$gene_name, chr = g$chr,
           n_snps_local = length(snps), n = n, shuffle = 0:HE_SHUFFLES) |>
      bind_cols(fits)
  }) |> list_rbind()
}

t0 <- Sys.time()
res <- map(seq_len(nrow(my_genes)), \(i) {
  t_g <- Sys.time()
  out <- fit_gene(my_genes[i, ])
  message(format(Sys.time(), "%H:%M:%S"), " gene ", i, "/", nrow(my_genes), " ", my_genes$gene_id[i], ": ",
          out$n_snps_local[1], " SNPs, ", n_distinct(out$tissue), " tissues, ",
          round(as.numeric(difftime(Sys.time(), t_g, units = "secs")), 1), " s")
  out
}) |>
  list_rbind()
message("Chunk ", chunk, ": ", sum(res$shuffle == 0), " gene x tissue fits, ",
        sum(is.na(res$h2_rhy)), " NA, ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")

write_tsv(res, paste0(out_file, ".partial"))
file.rename(paste0(out_file, ".partial"), out_file)
