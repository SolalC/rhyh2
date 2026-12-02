# fit_one_gene(): the step 04 rhythmic model (MPH, K + K o T) for one gene x
# tissue, plus GLS fixed effects at the REML estimates.
#   Use on a Bunya compute node, R from the same module as the pipeline, with
#   the rhythmic-mph worktree and your config:
#     setwd("/scratch/user/uqschauq/rhyh2-mph/Code")
#     source("fit_one_gene.R")            # this file, saved in Code/
#     res <- fit_one_gene("ARNTL", "Adipose_Subcutaneous")
#     res$fit      # same columns as the step 04 chunk row
#     res$fixed    # one row per covariate: estimate, se, z, p
#     rt <- rhythm_test("ENSG00000133794", "Muscle_Skeletal")
#     rt$flat; rt$rhythmic; rt$lrt   # OLS without / with cos t, sin t; LRT
# Returns per-gene summaries only; no donor-level data leave the function.

source(file.path("R", "functions.R"))
Sys.setenv(RHYH2_CONFIG = Sys.getenv("RHYH2_CONFIG", unset = normalizePath("config.R")))
load_config()
source(file.path("R", "grm_io.R"))
source(file.path("R", "mph.R"))
stopifnot(MODEL == "local_rhythmic", REML_ENGINE == "mph")
p <- out_paths(OUT_DIR, run_label(NA))

# as in 04_run_reml.R (run_reml_mph() looks it up globally)
is_degenerate <- function(hsq) {
  is.na(hsq$h2_local) || is.na(hsq$se_local) || hsq$se_local <= 0 || abs(hsq$h2_local) > 1 ||
    is.na(hsq$h2_rhy) || is.na(hsq$se_rhy) || hsq$se_rhy <= 0 || abs(hsq$h2_rhy) > 1
}

fit_one_gene <- function(gene, tissue, keep_tmp = FALSE) {
  genes <- read_tsv(file.path(p$genes, "genes.tsv"), col_types = cols(chr = "c"), progress = FALSE)
  g <- filter(genes, strip_version(gene_id) == strip_version(gene) | gene_name == gene)
  if (nrow(g) != 1) stop(gene, ": ", nrow(g), " matches in genes.tsv (not in genes.tsv from step 02, or symbol changed: try the Ensembl ID)")
  stem <- file.path(p$pheno, tissue)
  mpheno <- read_tsv(paste0(stem, ".genes.tsv"), col_types = "ci", progress = FALSE) |>
    filter(gene_id == g$gene_id) |> pull(mpheno)
  if (length(mpheno) != 1) stop(g$gene_id, " is not expressed in ", tissue)

  tmp <- file.path(TMP_ROOT, paste0("rhyh2_one_", g$gene_id, "_", Sys.getpid()))
  dir.create(tmp, recursive = TRUE, showWarnings = FALSE)
  if (!keep_tmp) on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  # local GRM: SNPs in the gene window, all donors (as step 04)
  region <- file.path(tmp, "region")
  run_cmd(PLINK2, c("--bfile", file.path(p$geno, paste0("chr", g$chr)), "--chr", g$chr,
                    "--from-bp", g$win_start, "--to-bp", g$win_end,
                    "--threads", THREADS, "--make-bed", "--out", region))
  run_cmd(GCTA, c("--bfile", region, "--make-grm", "--thread-num", THREADS,
                  "--out", file.path(tmp, "local")))
  K_all <- read_grm_bin(file.path(tmp, "local"))

  # step 04 helpers cache per tissue (one chunk, one temp folder); reset them
  environment(tissue_design)$cache <- list()
  environment(mph_inputs)$cache <- list()

  # tissue donors in .phen order; phase matched by IID
  d <- tissue_design(stem, keep = mpheno)
  ph <- read_tsv(paste0(stem, ".phase"), col_names = c("fid", "iid", "phase"),
                 col_types = "ccd", progress = FALSE)
  phase <- ph$phase[match(d$iid, ph$iid)]
  idx <- match(d$iid, K_all$ids$iid)
  if (anyNA(idx) || anyNA(phase)) stop(tissue, ": donors missing from the GRM or the phase file")
  K <- K_all$K[idx, idx]
  KT <- rhythmic_kernel(K, phase, PHASE_PERIOD)
  write_grm_mph(file.path(tmp, "mph_K_loc"), K, d$iid)
  write_grm_mph(file.path(tmp, "mph_K_rhy"), KT, d$iid)

  # variance components: the same call as step 04
  fit <- run_reml_mph(tissue, mpheno, "unconstrained", tmp) |>
    mutate(tissue = tissue, gene_id = g$gene_id, gene_name = g$gene_name, chr = g$chr,
           n_snps_local = K_all$n_snps, model = MODEL, mode = "unconstrained",
           .before = 1)
  fit <- fit |> mutate(p_rhy = if ("lrt" %in% names(fit)) rhythmic_p(h2_rhy, lrt) else NA_real_)

  # fixed effects: GLS at the REML estimates, b = (X'V^-1 X)^-1 X'V^-1 y
  y <- d$Y[, paste0("g", mpheno)]
  ok <- !is.na(y)
  X <- d$X[ok, , drop = FALSE]
  q_names <- c(paste0("PEER", seq_len(N_FACTORS)),
               if (N_GENO_PCS > 0) paste0("genoPC", seq_len(N_GENO_PCS)), "phase_cos", "phase_sin")
  n_q <- ncol(read_tsv(paste0(stem, ".qcovar"), col_names = FALSE, n_max = 1,
                       show_col_types = FALSE, progress = FALSE)) - 2
  if (length(q_names) != n_q) q_names <- paste0("q", seq_len(n_q))
  colnames(X) <- c("intercept", q_names, if (ncol(X) > 1 + n_q) paste0("sex_", seq_len(ncol(X) - 1 - n_q)))
  fixed <- tibble(covariate = colnames(X), estimate = NA_real_, se = NA_real_)
  if (fit$status == "ok") {
    V <- fit$var_g1 * K[ok, ok] + fit$var_g2 * KT[ok, ok] + diag(fit$var_e, sum(ok))
    L <- tryCatch(chol(V), error = \(e) NULL)
    if (is.null(L)) {
      message("V not positive definite at the REML estimates: no GLS fixed effects")
    } else {
      Li_X <- backsolve(L, X, transpose = TRUE)
      Li_y <- backsolve(L, y[ok], transpose = TRUE)
      XtViX_inv <- solve(crossprod(Li_X))
      fixed$estimate <- drop(XtViX_inv %*% crossprod(Li_X, Li_y))
      fixed$se <- sqrt(diag(XtViX_inv))
    }
  }
  fixed <- fixed |> mutate(z = estimate / se, p = 2 * pnorm(-abs(z)))
  list(fit = fit, fixed = fixed)
}

# rhythm_test(): is the gene's expression rhythmic at the population level?
#   Same y and covariates as step 04 (intercept, PEER factors, sex, cos t, sin t),
#   OLS, no genetic effects. Flat model: all covariates except cos t, sin t.
#   Rhythmic model: all covariates. LRT = 2 (logL_rhy - logL_flat) on ML
#   log-likelihoods, chi-squared with 2 df; the F-test is given alongside.
#   Amplitude = sqrt(b_cos^2 + b_sin^2); acrophase = atan2(b_sin, b_cos) mapped to
#   [0, PHASE_PERIOD), the phase of peak expression.
rhythm_test <- function(gene, tissue) {
  genes <- read_tsv(file.path(p$genes, "genes.tsv"), col_types = cols(chr = "c"), progress = FALSE)
  g <- filter(genes, strip_version(gene_id) == strip_version(gene) | gene_name == gene)
  if (nrow(g) != 1) stop(gene, ": ", nrow(g), " matches in genes.tsv (try the Ensembl ID)")
  stem <- file.path(p$pheno, tissue)
  mpheno <- read_tsv(paste0(stem, ".genes.tsv"), col_types = "ci", progress = FALSE) |>
    filter(gene_id == g$gene_id) |> pull(mpheno)
  if (length(mpheno) != 1) stop(g$gene_id, " is not expressed in ", tissue)

  environment(tissue_design)$cache <- list()
  d <- tissue_design(stem, keep = mpheno)
  y <- d$Y[, paste0("g", mpheno)]
  ok <- !is.na(y)
  X <- d$X[ok, , drop = FALSE]
  y <- y[ok]
  q_names <- c(paste0("PEER", seq_len(N_FACTORS)),
               if (N_GENO_PCS > 0) paste0("genoPC", seq_len(N_GENO_PCS)), "phase_cos", "phase_sin")
  n_q <- ncol(read_tsv(paste0(stem, ".qcovar"), col_names = FALSE, n_max = 1,
                       show_col_types = FALSE, progress = FALSE)) - 2
  if (length(q_names) != n_q) stop(tissue, ": cannot name the ", n_q, " quantitative covariates")
  colnames(X) <- c("intercept", q_names, if (ncol(X) > 1 + n_q) paste0("sex_", seq_len(ncol(X) - 1 - n_q)))

  rhy_cols <- c("phase_cos", "phase_sin")
  m_rhy  <- lm(y ~ 0 + X)
  m_flat <- lm(y ~ 0 + X[, setdiff(colnames(X), rhy_cols)])
  coefs <- \(m, cols) {
    s <- summary(m)$coefficients
    tibble(tissue = tissue, gene_id = g$gene_id, gene_name = g$gene_name, covariate = cols,
           estimate = s[, 1], se = s[, 2], t = s[, 3], p = s[, 4])
  }
  flat <- coefs(m_flat, setdiff(colnames(X), rhy_cols))
  rhythmic <- coefs(m_rhy, colnames(X))

  ll_flat <- as.numeric(logLik(m_flat)); ll_rhy <- as.numeric(logLik(m_rhy))
  lrt_stat <- 2 * (ll_rhy - ll_flat)
  f_test <- anova(m_flat, m_rhy)
  b <- setNames(rhythmic$estimate, rhythmic$covariate)
  lrt <- tibble(tissue = tissue, gene_id = g$gene_id, gene_name = g$gene_name, n = length(y),
                logL_flat = ll_flat, logL_rhythmic = ll_rhy, lrt = lrt_stat, df = 2,
                p_lrt = pchisq(lrt_stat, 2, lower.tail = FALSE),
                F = f_test$F[2], p_F = f_test$`Pr(>F)`[2],
                amplitude = sqrt(b[["phase_cos"]]^2 + b[["phase_sin"]]^2),
                acrophase = (atan2(b[["phase_sin"]], b[["phase_cos"]]) / (2 * pi) * PHASE_PERIOD) %% PHASE_PERIOD)
  list(flat = flat, rhythmic = rhythmic, lrt = lrt)
}

# rhythm_test_tissue(): rhythm_test() for many genes of one tissue at once.
#   Reads the tissue's expression once and fits all genes with one QR
#   decomposition per model (same OLS, LRT and F-test as rhythm_test()); genes
#   with missing expression are fitted on their own complete donors.
#   genes: Ensembl IDs (with or without version) or symbols; NULL = all genes
#   expressed in the tissue. Adds Bonferroni and BH within the tissue.
rhythm_test_tissue <- function(tissue, genes = NULL, alpha = 0.05) {
  stem <- file.path(p$pheno, tissue)
  annot <- read_tsv(file.path(p$genes, "genes.tsv"), col_types = cols(chr = "c"), progress = FALSE) |>
    select(gene_id, gene_name)
  gt <- read_tsv(paste0(stem, ".genes.tsv"), col_types = "ci", progress = FALSE) |>
    left_join(annot, by = "gene_id")
  if (!is.null(genes)) {
    gt <- filter(gt, strip_version(gene_id) %in% strip_version(genes) | gene_name %in% genes)
    if (nrow(gt) < length(unique(genes))) message(length(unique(genes)) - nrow(gt), " of the genes are not expressed in ", tissue)
  }
  if (nrow(gt) == 0) stop("no genes to test in ", tissue)

  environment(tissue_design)$cache <- list()
  d <- tissue_design(stem, keep = gt$mpheno)
  Y <- d$Y[, paste0("g", gt$mpheno), drop = FALSE]
  X <- d$X
  n_q <- ncol(read_tsv(paste0(stem, ".qcovar"), col_names = FALSE, n_max = 1,
                       show_col_types = FALSE, progress = FALSE)) - 2
  q_names <- c(paste0("PEER", seq_len(N_FACTORS)),
               if (N_GENO_PCS > 0) paste0("genoPC", seq_len(N_GENO_PCS)), "phase_cos", "phase_sin")
  if (length(q_names) != n_q) stop(tissue, ": cannot name the ", n_q, " quantitative covariates")
  colnames(X) <- c("intercept", q_names, if (ncol(X) > 1 + n_q) paste0("sex_", seq_len(ncol(X) - 1 - n_q)))
  flat_cols <- setdiff(colnames(X), c("phase_cos", "phase_sin"))

  # OLS for a block of genes sharing the same donors
  fit_block <- function(Yb, Xb) {
    q1 <- qr(Xb); q0 <- qr(Xb[, flat_cols, drop = FALSE])
    rss1 <- colSums(qr.resid(q1, Yb)^2); rss0 <- colSums(qr.resid(q0, Yb)^2)
    b <- qr.coef(q1, Yb)
    n <- nrow(Xb); df1 <- n - q1$rank
    s2 <- rss1 / df1
    XtXi <- chol2inv(qr.R(q1)[seq_len(q1$rank), seq_len(q1$rank), drop = FALSE])
    piv <- colnames(Xb)[q1$pivot[seq_len(q1$rank)]]
    se_c <- sqrt(s2 * XtXi[piv == "phase_cos", piv == "phase_cos"])
    se_s <- sqrt(s2 * XtXi[piv == "phase_sin", piv == "phase_sin"])
    Fs <- ((rss0 - rss1) / (q1$rank - q0$rank)) / s2
    tibble(n = n, b_cos = b["phase_cos", ], se_cos = se_c, b_sin = b["phase_sin", ], se_sin = se_s,
           lrt = n * log(rss0 / rss1), df = q1$rank - q0$rank,
           F = Fs, p_F = pf(Fs, q1$rank - q0$rank, df1, lower.tail = FALSE))
  }

  complete <- colSums(is.na(Y)) == 0
  res <- vector("list", ncol(Y))
  if (any(complete)) {
    blk <- fit_block(Y[, complete, drop = FALSE], X)
    res[which(complete)] <- split(blk, seq_len(nrow(blk)))
  }
  for (j in which(!complete)) {
    ok <- !is.na(Y[, j])
    res[[j]] <- fit_block(Y[ok, j, drop = FALSE], X[ok, , drop = FALSE])
  }
  bind_cols(select(gt, gene_id, gene_name), list_rbind(res)) |>
    mutate(tissue = tissue, .before = 1,
           p_lrt = pchisq(lrt, df, lower.tail = FALSE),
           amplitude = sqrt(b_cos^2 + b_sin^2),
           acrophase = (atan2(b_sin, b_cos) / (2 * pi) * PHASE_PERIOD) %% PHASE_PERIOD,
           p_bonf = p.adjust(p_lrt, "bonferroni"),
           fdr = p.adjust(p_lrt, "BH"),
           rhythmic = p_bonf < alpha)
}
