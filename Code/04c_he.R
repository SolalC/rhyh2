# Step 04c — Haseman-Elston estimates (MINQUE(0), R/he.R) of h2_mesor and h2_rhy
#   for every gene x tissue, with two nulls. Same genes, chunks, local GRMs,
#   donors, covariates (intercept, step 03 quantitative covariates including cos
#   and sin of the phase, sex) and phases as step 04 with MODEL "local_rhythmic".
#   HE is closed form, so every gene x tissue gets an estimate and tissue means
#   are not filtered by REML convergence.
#   Nulls, each permutation shared by all genes of a tissue (so the null tissue
#   means keep the error that genes share through the common donors and phases):
#     phase    (HE_PHASE_SHUFFLES, default 100): the phases inside K o T are
#              permuted; K, expression, covariates and the fixed cos/sin keep the
#              observed phases (as config_rhy_phase.R in step 04b). Null for
#              h2_rhy with the mesor component intact.
#     genotype (HE_GENO_SHUFFLES, default 20): rows and columns of K are permuted
#              (genotype labels); expression, covariates and phase stay together.
#              Null for both components.
#   Permutations are drawn per tissue from SEED, so every chunk uses the same ones.
#   Writes to results/<label>/he/:
#     chunk_<i>.tsv       one row per gene x tissue: observed estimates, and the
#                         mean and SD of the gene's estimates over each null
#     null_chunk_<i>.tsv  one row per tissue x null x shuffle: number of genes and
#                         sums of h2 over this chunk's genes (he_summary.R adds the
#                         chunks into one null tissue mean per shuffle)
#
# Usage: Rscript 04c_he.R --chunk=<i> [--perm-seed=<n>]
#   (--chunk defaults to $SLURM_ARRAY_TASK_ID)

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "R", "functions.R"))
load_config()
if (MODEL != "local_rhythmic") stop("04c_he.R needs MODEL = \"local_rhythmic\"")
HE_PHASE_SHUFFLES <- get0("HE_PHASE_SHUFFLES", ifnotfound = 100)
HE_GENO_SHUFFLES  <- get0("HE_GENO_SHUFFLES", ifnotfound = 20)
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
out_file  <- file.path(out_dir, sprintf("chunk_%04d.tsv", chunk))
null_file <- file.path(out_dir, sprintf("null_chunk_%04d.tsv", chunk))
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
        HE_PHASE_SHUFFLES, " phase and ", HE_GENO_SHUFFLES, " genotype shuffles per tissue")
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

# ---- per tissue, once: donors (.phen order), covariates, phase, covariate basis,
# and the shared permutations (columns), drawn from SEED and the tissue's row in
# tissues.tsv so that every chunk draws the same ones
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
    n <- length(d$iid)
    set.seed(SEED + 1000 * match(t, tissues$tissue))
    perm_phase <- matrix(replicate(HE_PHASE_SHUFFLES, sample(n)), n)
    perm_geno  <- matrix(replicate(HE_GENO_SHUFFLES, sample(n)), n)
    cache[[t]] <<- list(iid = d$iid, Y = d$Y, X = d$X, phase = phase, Q = covariate_basis(d$X),
                        perm_phase = perm_phase, perm_geno = perm_geno)
    cache[[t]]
  }
})

fit_gene <- function(g) {
  snps <- region_bim[[g$chr]] |> filter(pos >= g$win_start, pos <= g$win_end) |> pull(id)
  snplist <- file.path(tmp, "local.snplist")
  write_lines(snps, snplist)
  local_grm <- file.path(tmp, "local")
  run_cmd(GCTA, c("--bfile", region_prefix(g$chr), "--extract", snplist, "--make-grm",
                  "--thread-num", THREADS, "--out", local_grm))
  K_all <- read_grm_bin(local_grm)
  todo <- filter(tissue_genes, gene_id == g$gene_id)
  fits <- map2(todo$tissue, todo$mpheno, \(t, k) {
    ti <- tissue_inputs(t)
    y <- ti$Y[, paste0("g", k)]
    ok <- !is.na(y)
    idx <- match(ti$iid, K_all$ids$iid)
    if (anyNA(idx)) stop(t, ": donors missing from the local GRM")
    K_t <- K_all$K[idx, idx]                    # all the tissue's donors, before dropping missing y
    K <- K_t[ok, ok]
    Q <- if (all(ok)) ti$Q else covariate_basis(ti$X[ok, , drop = FALSE])
    phase <- ti$phase[ok]
    y <- y[ok]
    k1 <- he_kernel(K, Q)
    obs <- he_minque0(y, Q, K, rhythmic_kernel(K, phase, PHASE_PERIOD), k1 = k1)
    ph_null <- map(seq_len(ncol(ti$perm_phase)), \(s)
      he_minque0(y, Q, K, rhythmic_kernel(K, ti$phase[ti$perm_phase[, s]][ok], PHASE_PERIOD), k1 = k1)) |>
      list_rbind(ptype = obs[0, ]) |> mutate(null = "phase", shuffle = row_number())
    ge_null <- map(seq_len(ncol(ti$perm_geno)), \(s) {
      o <- ti$perm_geno[, s]
      Ks <- K_t[o, o][ok, ok]
      he_minque0(y, Q, Ks, rhythmic_kernel(Ks, phase, PHASE_PERIOD))
    }) |>
      list_rbind(ptype = obs[0, ]) |> mutate(null = "genotype", shuffle = row_number())
    nulls <- bind_rows(ph_null, ge_null)
    nsum <- \(nl, v) { x <- nulls[[v]][nulls$null == nl]; if (length(x)) c(mean(x), sd(x)) else c(NA_real_, NA_real_) }
    list(
      gene = tibble(tissue = t, gene_id = g$gene_id, gene_name = g$gene_name, chr = g$chr,
                    n_snps_local = length(snps), n = sum(ok)) |>
        bind_cols(obs) |>
        mutate(phase_null_mean_rhy = nsum("phase", "h2_rhy")[1], phase_null_sd_rhy = nsum("phase", "h2_rhy")[2],
               geno_null_mean_rhy = nsum("genotype", "h2_rhy")[1], geno_null_sd_rhy = nsum("genotype", "h2_rhy")[2],
               geno_null_mean_mes = nsum("genotype", "h2_mes")[1], geno_null_sd_mes = nsum("genotype", "h2_mes")[2]),
      null = nulls |> transmute(tissue = t, null, shuffle, h2_mes, h2_rhy))
  })
  list(gene = list_rbind(map(fits, "gene")), null = list_rbind(map(fits, "null")))
}

t0 <- Sys.time()
res <- map(seq_len(nrow(my_genes)), \(i) {
  t_g <- Sys.time()
  out <- fit_gene(my_genes[i, ])
  message(format(Sys.time(), "%H:%M:%S"), " gene ", i, "/", nrow(my_genes), " ", my_genes$gene_id[i], ": ",
          out$gene$n_snps_local[1], " SNPs, ", nrow(out$gene), " tissues, ",
          round(as.numeric(difftime(Sys.time(), t_g, units = "secs")), 1), " s")
  out
})
genes_out <- list_rbind(map(res, "gene"))
# null sums per tissue x null x shuffle over this chunk's genes (NA estimates left out)
null_out <- list_rbind(map(res, "null")) |>
  group_by(tissue, null, shuffle) |>
  summarise(n_genes_rhy = sum(!is.na(h2_rhy)), sum_h2_rhy = sum(h2_rhy, na.rm = TRUE),
            n_genes_mes = sum(!is.na(h2_mes)), sum_h2_mes = sum(h2_mes, na.rm = TRUE), .groups = "drop")
message("Chunk ", chunk, ": ", nrow(genes_out), " gene x tissue fits, ", sum(is.na(genes_out$h2_rhy)), " NA, ",
        round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")

write_tsv(null_out, null_file)
write_tsv(genes_out, paste0(out_file, ".partial"))           # written last: its presence marks the chunk done
file.rename(paste0(out_file, ".partial"), out_file)
