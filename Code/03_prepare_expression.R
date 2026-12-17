# Step 03 — expression phenotypes and covariates per tissue (GCTA format).
#   Expression: GTEx (GTEX_RELEASE) normalised matrices (TMM + inverse-normal transform),
#   restricted to genes in genes.tsv and to donors with genotypes.
#   Covariates: N_FACTORS PEER factors (or expression PCs), optional genotype
#   PCs, and the discrete covariates sex and TECH_COVS (e.g. WGS platform and
#   library protocol), each dropped when constant in the tissue (sex in
#   sex-specific tissues) or collinear with the covariates before it.
#
# Usage: Rscript 03_prepare_expression.R [--perm-seed=<n>]
#   With --perm-seed, donor labels are shuffled within tissue (expression and
#   covariates move together), breaking only the genotype-expression link.

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "R", "functions.R"))
load_config()
args <- parse_args()
perm_seed <- if (is.null(args$`perm-seed`)) NA else as.integer(args$`perm-seed`)
label <- run_label(perm_seed)
p <- out_paths(OUT_DIR, label)

if (MODEL == "local_rhythmic") {
  phase <- load_phase()
  message("Phase: ", length(phase), " donors from ", PHASE_FILE)
}
genes <- read_tsv(file.path(p$genes, "genes.tsv"), col_types = cols(chr = "c"), progress = FALSE)
# Genotype IDs are WGS sample IDs (GTEX-XXXXX-0003); expression and covariates
# use donor IDs (GTEX-XXXXX). Match on the donor ID, write the genotype ID.
geno_ids <- tibble(iid = read_fam(file.path(p$geno, paste0("chr", AUTOSOMES[1])))$iid) |>
  mutate(donor = donor_id(iid))
if (anyDuplicated(geno_ids$donor)) {
  warning(sum(duplicated(geno_ids$donor)), " donors have more than one genotyped sample; the first is used")
  geno_ids <- distinct(geno_ids, donor, .keep_all = TRUE)
}
genotyped <- geno_ids$donor

expr_suffix <- paste0("\\.", GTEX_RELEASE, "\\.normalized_expression\\.bed\\.gz$")
expr_files <- list.files(GTEX_EXPR_DIR, pattern = expr_suffix, full.names = TRUE)
tissue_names <- str_remove(basename(expr_files), expr_suffix)
if (!is.null(TISSUES)) {
  keep <- tissue_names %in% TISSUES
  expr_files <- expr_files[keep]; tissue_names <- tissue_names[keep]
}
if (length(expr_files) == 0) stop("No expression files found in ", GTEX_EXPR_DIR)

prepare_tissue <- function(tissue, expr_file, tissue_index) {
  expr_all <- read_tsv(expr_file, col_types = cols(.default = "d", `#chr` = "c", gene_id = "c"),
                       progress = FALSE) |>
    mutate(gene_key = strip_version(gene_id))
  expr <- semi_join(expr_all, genes |> mutate(gene_key = strip_version(gene_id)), by = "gene_key")
  n_dropped <- nrow(expr_all) - nrow(expr)               # not in genes.tsv (other gene types,
  rm(expr_all)                                           # chrX, absent from GENE_GTF, 0 SNPs)

  cov_dir <- if (COV_SOURCE == "peer_rhythm") PEER_COV_DIR else GTEX_COV_DIR
  cov_file <- file.path(cov_dir, paste0(tissue, ".", GTEX_RELEASE, ".covariates.txt"))
  if (!file.exists(cov_file)) {                      # e.g. PEER skipped the tissue (small n)
    message(tissue, ": no covariate file ", cov_file, ", skipped")
    return(tibble(tissue = tissue, n = NA_integer_, n_genes = 0L, status = "skipped_no_covariates"))
  }
  cov_raw <- read_tsv(cov_file, col_types = cols(.default = "d", ID = "c"), progress = FALSE)

  donors <- intersect(intersect(names(expr), genotyped), names(cov_raw))
  if (MODEL == "local_rhythmic") donors <- intersect(donors, names(phase))
  if (length(donors) < MIN_SAMPLES) {
    message(tissue, ": n = ", length(donors), " < ", MIN_SAMPLES, ", skipped")
    return(tibble(tissue = tissue, n = length(donors), n_genes = 0L, status = "skipped_small_n"))
  }

  y <- as.matrix(expr[, donors])                      # genes x donors
  rownames(y) <- genes$gene_id[match(expr$gene_key, strip_version(genes$gene_id))]

  # ---- covariates ----
  cov_t <- cov_raw |> select(ID, all_of(donors))
  get_rows <- function(ids) {
    m <- cov_t |> filter(ID %in% ids)
    if (nrow(m) < length(ids)) stop(tissue, ": covariate rows missing: ",
                                    paste(setdiff(ids, m$ID), collapse = ", "))
    m <- m[match(ids, m$ID), ]
    t(as.matrix(m[, donors])) |> `colnames<-`(ids)
  }
  factors <- switch(COV_SOURCE,
    gtex_peer = ,
    peer_rhythm = get_rows(paste0("InferredCov", seq_len(N_FACTORS))),
    expression_pcs = {
      pcs <- prcomp(t(y), center = TRUE, scale. = TRUE, rank. = N_FACTORS)$x
      colnames(pcs) <- paste0("exprPC", seq_len(N_FACTORS)); pcs
    },
    stop("Unknown COV_SOURCE: ", COV_SOURCE)
  )
  qcov <- if (N_GENO_PCS > 0) cbind(factors, get_rows(paste0("PC", seq_len(N_GENO_PCS)))) else factors
  if (MODEL == "local_rhythmic") {
    # Population rhythm as fixed effects, so the rhythmic random effect is the
    # genetic deviation from the mean rhythm.
    w <- 2 * pi / PHASE_PERIOD
    qcov <- cbind(qcov, phase_cos = cos(w * phase[donors]), phase_sin = sin(w * phase[donors]))
  }
  # Discrete covariates: sex, absent from GTEx's file for single-sex tissues
  # (ovary, testis, ...), and the technical rows in TECH_COVS, which must exist.
  # A covariate constant in this tissue, or collinear with those before it, is
  # dropped (see select_discrete_covariates()).
  tech_covs <- get0("TECH_COVS", ifnotfound = character(0))
  disc_ids <- c(if (USE_SEX && "sex" %in% cov_t$ID) "sex", tech_covs)
  dcov <- select_discrete_covariates(
    if (length(disc_ids)) get_rows(disc_ids) else matrix(0, length(donors), 0), qcov)
  use_sex <- "sex" %in% colnames(dcov)
  dropped <- paste(attr(dcov, "dropped"), collapse = "; ")

  # ---- donor labels (permuted for the negative control) ----
  geno_id <- donors
  if (!is.na(perm_seed)) {
    set.seed(perm_seed * 1000 + tissue_index)
    geno_id <- sample(donors)
  }
  geno_iid <- geno_ids$iid[match(geno_id, geno_ids$donor)]   # IDs as in the .fam / GRM
  id_cols <- tibble(FID = geno_iid, IID = geno_iid)

  stem <- file.path(p$pheno, tissue)
  bind_cols(id_cols, as_tibble(t(y))) |>                 # columns named by gene_id
    write_tsv(paste0(stem, ".phen"), col_names = FALSE, na = "NA")
  write_tsv(tibble(gene_id = rownames(y), mpheno = seq_len(nrow(y))), paste0(stem, ".genes.tsv"))
  bind_cols(id_cols, as_tibble(qcov)) |> write_tsv(paste0(stem, ".qcovar"), col_names = FALSE)
  if (ncol(dcov) > 0) {
    bind_cols(id_cols, as_tibble(dcov)) |> write_tsv(paste0(stem, ".covar"), col_names = FALSE)
  } else {
    unlink(paste0(stem, ".covar"))
  }
  write_tsv(id_cols, paste0(stem, ".keep"), col_names = FALSE)
  if (MODEL == "local_rhythmic") {
    # Phase belongs to the expression sample, so it moves with expression (and
    # covariates) when genotype labels are permuted.
    bind_cols(id_cols, tibble(phase = phase[donors])) |>
      write_tsv(paste0(stem, ".phase"), col_names = FALSE)
  }

  message(tissue, ": n = ", length(donors), ", genes = ", nrow(y), " (", n_dropped, " not in genes.tsv)",
          ", quantitative covariates = ", ncol(qcov),
          ", discrete covariates = ", if (ncol(dcov)) paste(colnames(dcov), collapse = ", ") else "none",
          if (nzchar(dropped)) paste0(" (dropped: ", dropped, ")"))
  tibble(tissue = tissue, n = length(donors), n_genes = nrow(y), n_genes_not_in_annotation = n_dropped, status = "ok",
         n_qcovar = ncol(qcov), sex_covariate = use_sex,
         discrete_covariates = paste(colnames(dcov), collapse = ","), dropped_covariates = dropped,
         cov_source = COV_SOURCE)
}

tissues <- pmap(list(tissue_names, expr_files, seq_along(tissue_names)), prepare_tissue) |>
  list_rbind()
write_tsv(tissues, file.path(p$pheno, "tissues.tsv"))
print(tissues, n = Inf)
