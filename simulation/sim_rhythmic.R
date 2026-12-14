# SNP-based simulation of local h2 with a rhythmic component, fitted with the
# same GCTA REML as step 04 (G and G o T, unconstrained, --reml-lrt 2).
# Design follows PhenoCpp Simulator (Hivert et al. 2021,
# github.com/vhivert/NonAddVar-AJHG-2021/PhenoCpp_Simulator):
#   real genotypes, causal SNPs drawn uniformly from the window, standardised
#   genotypes, N(0, 1) effects, each component (and the residual) rescaled to
#   its exact realised variance.
#
# One replicate = one gene drawn at random from genes.tsv (step 02):
#   W_c    standardised genotypes of n_c causal SNPs in its cis window
#   theta  ~ U(0, 2 pi) per donor;  phi ~ U(0, 2 pi) per gene
#   b, gamma_c, gamma_s ~ N(0, I)                     (SNP effects)
#   g = W_c b                                          rescaled: var = h2_mes
#   r = cos(theta) o (W_c gamma_c) + sin(theta) o (W_c gamma_s)   var = h2_rhy
#   e ~ N(0, I)                                        var = 1 - h2_mes - h2_rhy
#   y = A cos(theta - phi) + g + r + e
# The GRM G is built by `gcta --make-grm` on all window SNPs, as step 04.
# The expression rhythm test (flat vs + cos + sin, F test) is recorded too.
#
# Usage (from simulation/):
#   Rscript sim_rhythmic.R --task=<i>        one scenario (SLURM array task)
#   Rscript sim_rhythmic.R --combine=1       merge and summarise
#   Rscript sim_rhythmic.R --list=1          print the scenario table
#   Rscript sim_rhythmic.R --task=<i> --rep=<r>  rerun one replicate (same seed), print GCTA output
# Options: --reps=<n> (default 500), --out=<folder> (default <OUT_DIR>/sim_rhythmic),
#   --n=<donors> (random subset of donors per replicate, e.g. a tissue's size; default all),
#   --maxit=<n> (GCTA --reml-maxit; default REML_MAXIT from config),
#   --ncov=<k> (k extra N(0, 1) covariates per replicate, fitted by GCTA and HE alongside
#   cos and sin, e.g. 16 for GTEx's 15 PEER factors + sex; default 0),
#   --priors=he (GCTA starts from the replicate's HE estimates; default: GCTA's own start),
#   env RHYH2_CONFIG (default ../Code/config.R). Uses the pipeline's helpers (Code/R/) and
#   OUT_DIR, PLINK2, GCTA, REML_ALGS, REML_MAXIT from its config.

pipeline_dir <- normalizePath(file.path("..", "Code"))
source(file.path(pipeline_dir, "R", "functions.R"))
source(file.path(pipeline_dir, "R", "grm_io.R"))
source(file.path(pipeline_dir, "R", "he.R"))
if (!nzchar(Sys.getenv("RHYH2_CONFIG"))) Sys.setenv(RHYH2_CONFIG = file.path(pipeline_dir, "config.R"))
load_config()
args <- parse_args()

REPS    <- as.integer(args$reps %||% 500)
DEBUG   <- !is.null(args[["rep"]])  # --task=<i> --rep=<r>: rerun one replicate, print GCTA output, write nothing
N_DONORS <- if (is.null(args[["n"]])) NA_integer_ else as.integer(args[["n"]])   # --n: donors drawn per replicate
NCOV    <- as.integer(args[["ncov"]] %||% 0)   # --ncov: extra N(0, 1) covariates, fitted by GCTA and HE
PRIORS  <- args[["priors"]] %||% "default"      # --priors=he: GCTA starts from the HE estimates (--reml-priors-var)
if (!PRIORS %in% c("default", "he")) stop("--priors must be default or he")
out_dir <- args$out %||% file.path(OUT_DIR, "sim_rhythmic")
dir.create(file.path(out_dir, "tasks"), recursive = TRUE, showWarnings = FALSE)
p <- out_paths(OUT_DIR)

# ---- scenarios: 5 x 6 x 6 x 3 = 540 ------------------------------------------
scen <- expand_grid(h2_mes   = seq(0, 0.20, by = 0.05),
                    h2_rhy   = seq(0, 0.10, by = 0.02),
                    A        = seq(0, 0.5, by = 0.1),
                    n_causal = c(1, 10, 20)) |>
  mutate(scenario = row_number(), .before = 1)

if (!is.null(args$list)) { print(scen, n = Inf); quit(save = "no") }

# ---- helpers ------------------------------------------------------------------
# PhenoCpp: centre, then rescale so the realised variance (divisor N) is v
rescale <- function(x, v) {
  x <- as.numeric(x) - mean(x)
  if (v == 0) return(rep(0, length(x)))
  x * sqrt(v / mean(x^2))
}

# PhenoCpp standardisation: sample allele frequency, missing genotype -> 0
standardise <- function(X) {
  p_hat <- colMeans(X, na.rm = TRUE) / 2
  Z <- sweep(sweep(X, 2, 2 * p_hat), 2, sqrt(2 * p_hat * (1 - p_hat)), "/")
  Z[is.na(Z)] <- 0
  Z
}

# Window genotypes of one gene: G (gcta --make-grm on all window SNPs, as step 04)
# and the allele counts of n_c causal SNPs drawn uniformly from the window.
load_window <- function(g, n_causal, tmp) {
  win <- file.path(tmp, "win")
  run_cmd(PLINK2, c("--bfile", file.path(p$geno, paste0("chr", g$chr)), "--chr", g$chr,
                    "--from-bp", g$win_start, "--to-bp", g$win_end,
                    "--threads", "1", "--make-bed", "--out", win))
  run_cmd(GCTA, c("--bfile", win, "--make-grm", "--thread-num", "1", "--out", win))
  K <- read_grm_bin(win)
  bim <- read_bim(win)
  causal <- sample(bim$id, n_causal)
  write_lines(causal, file.path(tmp, "causal.snplist"))
  run_cmd(PLINK2, c("--bfile", win, "--extract", file.path(tmp, "causal.snplist"),
                    "--threads", "1", "--export", "A", "--out", file.path(tmp, "causal")))
  raw <- read_table(file.path(tmp, "causal.raw"), na = "NA", progress = FALSE,
                    col_types = cols(.default = "d", FID = "c", IID = "c"))
  stopifnot(identical(raw$IID, K$ids$iid))
  X <- as.matrix(select(raw, -(FID:PHENOTYPE)))
  list(K = K$K, ids = K$ids, X = X, n_snps = nrow(bim), causal = causal)
}

# --n: a random subset of donors per replicate, as a tissue's donors are a subset of
# the genotyped donors (the GRM is still built from all donors, as in step 04)
subsample_window <- function(win, n) {
  if (is.na(n) || n >= nrow(win$X)) return(win)
  idx <- sort(sample(nrow(win$X), n))
  win$K <- win$K[idx, idx]; win$ids <- win$ids[idx, ]; win$X <- win$X[idx, , drop = FALSE]
  win
}

simulate_one <- function(s, win) {
  N  <- nrow(win$X)
  Wc <- standardise(win$X)
  Wc <- Wc[, apply(Wc, 2, \(z) any(z != 0)), drop = FALSE]   # PhenoCpp drops monomorphic causal SNPs
  n_c <- ncol(Wc)
  theta <- runif(N, 0, 2 * pi)
  phi   <- runif(1, 0, 2 * pi)
  g <- rescale(Wc %*% rnorm(n_c), s$h2_mes)
  r <- rescale(cos(theta) * (Wc %*% rnorm(n_c)) + sin(theta) * (Wc %*% rnorm(n_c)), s$h2_rhy)
  e <- rescale(rnorm(N), 1 - s$h2_mes - s$h2_rhy)
  y <- s$A * cos(theta - phi) + g + r + e
  # drawn after y, so --ncov=0 reproduces earlier runs; no effect on y (REML and HE
  # are invariant to fixed effects), they only use up degrees of freedom as PEER factors do
  Xc <- if (NCOV > 0) matrix(rnorm(N * NCOV), N, NCOV, dimnames = list(NULL, paste0("cov", seq_len(NCOV)))) else NULL
  list(y = y, theta = theta, n_c_used = n_c, Xc = Xc)
}

# GCTA REML as in step 04: algorithms in REML_ALGS in turn, first converged,
# non-degenerate fit kept (SE present and > 0, |h2| <= 1, for both components)
# priors: NULL (GCTA's default start: Vp/3 each, one EM step) or the HE variance
# components c(var_g, var_r, var_e), passed as --reml-priors-var (GCTA then skips
# the EM step and starts the chosen algorithm there; negative values are accepted).
fit_gcta <- function(d, win, tmp, priors = NULL) {
  write_grm_bin(file.path(tmp, "G"),  win$K, win$ids, win$n_snps)
  write_grm_bin(file.path(tmp, "GT"), rhythmic_kernel(win$K, d$theta, period = 2 * pi),
                win$ids, win$n_snps)
  write_lines(file.path(tmp, c("G", "GT")), file.path(tmp, "mgrm.txt"))
  write_tsv(mutate(win$ids, y = d$y), file.path(tmp, "y.phen"), col_names = FALSE)
  write_tsv(bind_cols(mutate(win$ids, c = cos(d$theta), s = sin(d$theta)), if (!is.null(d$Xc)) as_tibble(d$Xc)),
            file.path(tmp, "x.qcovar"), col_names = FALSE)
  out <- file.path(tmp, "reml")
  msg <- character(0)
  for (alg in REML_ALGS) {
    unlink(paste0(out, ".hsq"))
    res <- run_cmd(GCTA, c("--reml", "--mgrm", file.path(tmp, "mgrm.txt"),
                           "--pheno", file.path(tmp, "y.phen"),
                           "--qcovar", file.path(tmp, "x.qcovar"),
                           "--reml-no-constrain", "--reml-alg", alg, "--reml-lrt", "2",
                           if (!is.null(priors)) c("--reml-priors-var", sprintf("%.10g", priors)),
                           "--reml-maxit", args$maxit %||% REML_MAXIT, "--thread-num", "1", "--out", out),
                   allow_fail = TRUE)
    if (res$status == 0 && file.exists(paste0(out, ".hsq"))) {
      # estimates get a _hat suffix: h2_mes / h2_rhy are the true values
      h <- read_hsq(paste0(out, ".hsq")) |>
        select(h2_mes_hat = h2_local, se_mes = se_local, h2_rhy_hat = h2_distal, se_rhy = se_distal,
               var_g1, var_g2, var_e, vp, logL, lrt, n)
      bad <- with(h, is.na(h2_mes_hat) || is.na(se_mes) || se_mes <= 0 || abs(h2_mes_hat) > 1 ||
                    is.na(h2_rhy_hat) || is.na(se_rhy) || se_rhy <= 0 || abs(h2_rhy_hat) > 1)
      if (!bad) return(mutate(h, status = "ok", reml_alg = alg,
                              message = if (length(msg)) paste(msg, collapse = " | ") else NA_character_))
      msg <- c(msg, sprintf("alg%d degenerate", alg)); next
    }
    if (DEBUG) message("---- GCTA alg ", alg, " output (last 30 lines):\n", paste(tail(res$output, 30), collapse = "\n"))
    err <- trimws(grep("^Error", res$output, value = TRUE))          # GCTA's own reason, e.g. not converged
    if (!length(err)) err <- trimws(grep("error", res$output, ignore.case = TRUE, value = TRUE))
    msg <- c(msg, sprintf("alg%d failed%s", alg, if (length(err)) paste0(": ", tail(err, 1)) else ""))
  }
  # same columns as a successful fit: rows are appended to one CSV per scenario
  tibble(h2_mes_hat = NA_real_, se_mes = NA_real_, h2_rhy_hat = NA_real_, se_rhy = NA_real_,
         var_g1 = NA_real_, var_g2 = NA_real_, var_e = NA_real_, vp = NA_real_, logL = NA_real_,
         lrt = NA_real_, n = NA_real_,
         status = "failed", reml_alg = NA_real_, message = paste(msg, collapse = " | "))
}

# Haseman-Elston regression as MINQUE(0) (Code/R/he.R, the same function as step
# 04c): closed form, so every replicate gets an estimate (no convergence, no
# selection). Same fixed effects as the GCTA fit (intercept, cos, sin, --ncov
# covariates), projected out of y and of both kernels.
he_fit <- function(d, win) {
  X <- cbind(1, cos(d$theta), sin(d$theta), d$Xc)
  h <- he_minque0(d$y, covariate_basis(X), win$K, rhythmic_kernel(win$K, d$theta, period = 2 * pi))
  tibble(h2_mes_he = h$h2_mes, h2_rhy_he = h$h2_rhy, var_g_he = h$var_g, var_r_he = h$var_r, var_e_he = h$var_e)
}

rhythm_p <- function(y, theta) {
  anova(lm(y ~ 1), lm(y ~ cos(theta) + sin(theta)))$`Pr(>F)`[2]
}

# ---- one scenario -------------------------------------------------------------
if (!is.null(args$task)) {
  i <- as.integer(args$task)
  if (i > nrow(scen)) { message("Task ", i, " > ", nrow(scen), " scenarios: nothing to do"); quit(save = "no") }
  s <- scen[i, ]
  out_file <- file.path(out_dir, "tasks", sprintf("scenario_%03d.csv", i))
  if (file.exists(out_file) && !DEBUG) { message(out_file, " exists: skipping"); quit(save = "no") }
  message("Scenario ", i, ": ", paste(names(s), unlist(s), sep = "=", collapse = " "))
  genes <- read_tsv(file.path(p$genes, "genes.tsv"), col_types = cols(chr = "c"), progress = FALSE) |>
    filter(n_snps_local >= max(scen$n_causal))
  tmp <- file.path(Sys.getenv("TMPDIR", tempdir()), sprintf("rhyh2_sim_%03d_%d", i, Sys.getpid()))
  dir.create(tmp, recursive = TRUE, showWarnings = FALSE)
  # one row appended per finished replicate, so a resubmitted task resumes where it stopped
  partial <- paste0(out_file, ".partial")
  done <- if (DEBUG) integer(0) else if (file.exists(partial)) read_csv(partial, show_col_types = FALSE, progress = FALSE,
                                             col_types = cols(message = "c", chr = "c", causal = "c"))$rep
          else integer(0)
  if (length(done)) message("Resuming: ", length(done), " replicate(s) already in ", partial)
  for (r in if (DEBUG) as.integer(args[["rep"]]) else setdiff(seq_len(REPS), done)) {
    t0 <- Sys.time()
    set.seed(1e5 * i + r)
    g   <- genes[sample(nrow(genes), 1), ]
    win <- subsample_window(load_window(g, s$n_causal, tmp), N_DONORS)
    d   <- simulate_one(s, win)
    he  <- he_fit(d, win)
    row <- bind_cols(s, rep = r, gene_id = g$gene_id, chr = g$chr, n_snps = win$n_snps,
                     n_causal_used = d$n_c_used, causal = paste(win$causal, collapse = ";"),
                     n_donors = nrow(win$X), n_cov = NCOV, priors = PRIORS, p_rhythm_expr = rhythm_p(d$y, d$theta), he,
                     fit_gcta(d, win, tmp, if (PRIORS == "he") c(he$var_g_he, he$var_r_he, he$var_e_he)))
    if (DEBUG) { print(as.data.frame(row)); message("Files kept in ", tmp); quit(save = "no") }
    write_csv(row, partial, append = file.exists(partial))
    message(format(Sys.time(), "%H:%M:%S"), " rep ", r, "/", REPS, " ", g$gene_id, " (", win$n_snps,
            " SNPs): ", row$status, ", alg ", row$reml_alg,
            if (!is.na(row$message)) paste0(" [", row$message, "]"), ", ",
            round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), " s")
  }
  unlink(tmp, recursive = TRUE)
  res <- read_csv(partial, show_col_types = FALSE, progress = FALSE,
                  col_types = cols(message = "c", chr = "c", causal = "c"))
  file.rename(partial, out_file)
  message("Wrote ", out_file, ": ", sum(res$status == "ok"), "/", nrow(res), " fits ok")
  quit(save = "no")
}

if (is.null(args$combine)) stop("Give --task=<i>, --combine=1 or --list=1")

# ---- combine ------------------------------------------------------------------
suppressPackageStartupMessages(library(ggplot2))
files <- list.files(file.path(out_dir, "tasks"), "^scenario_\\d+\\.csv$", full.names = TRUE)
message(length(files), " of ", nrow(scen), " scenarios present")
all_fits <- map(files, \(f) read_csv(f, show_col_types = FALSE, progress = FALSE,
                                     col_types = cols(message = "c", chr = "c", causal = "c"))) |>
  list_rbind()
write_csv(all_fits, file.path(out_dir, "all_fits.csv"))

ok <- all_fits |>
  filter(status == "ok") |>
  group_by(scenario) |>
  mutate(p_rhy = pnorm(sign(h2_rhy_hat) * sqrt(pmax(lrt, 0)), lower.tail = FALSE),
         rhythmic_expr = p_rhythm_expr < 0.05 / n()) |>   # Bonferroni over a scenario's replicates
  ungroup()

summ <- ok |>
  group_by(scenario, h2_mes, h2_rhy, A, n_causal) |>
  summarise(n_ok = n(),
            mean_h2_mes = mean(h2_mes_hat), sd_h2_mes = sd(h2_mes_hat), mean_se_mes = mean(se_mes),
            mean_h2_rhy = mean(h2_rhy_hat), sd_h2_rhy = sd(h2_rhy_hat), mean_se_rhy = mean(se_rhy),
            reject_rhy  = mean(p_rhy < 0.05),           # type I error if h2_rhy = 0, else power
            n_rhythmic_expr = sum(rhythmic_expr),
            h2_mes_rhythmic = mean(h2_mes_hat[rhythmic_expr]), h2_mes_other = mean(h2_mes_hat[!rhythmic_expr]),
            h2_rhy_rhythmic = mean(h2_rhy_hat[rhythmic_expr]), h2_rhy_other = mean(h2_rhy_hat[!rhythmic_expr]),
            .groups = "drop") |>
  left_join(count(all_fits, scenario, name = "n_reps"), by = "scenario") |>
  mutate(bias_mes = mean_h2_mes - h2_mes, bias_rhy = mean_h2_rhy - h2_rhy, .after = n_ok) |>
  mutate(pct_failed = 100 * (1 - n_ok / n_reps), .after = n_ok)
# HE on every replicate, and on the replicates where REML converged: if REML's
# failures are a selection, HE's mean differs between the two
if ("h2_mes_he" %in% names(all_fits)) {
  if (!"n_cov" %in% names(all_fits)) all_fits$n_cov <- 0      # runs before --ncov existed
  summ <- summ |>
    left_join(all_fits |> group_by(scenario) |>
                summarise(n_donors = median(n_donors), n_cov = median(n_cov),
                          mean_h2_mes_he = mean(h2_mes_he), sd_h2_mes_he = sd(h2_mes_he),
                          mean_h2_rhy_he = mean(h2_rhy_he), sd_h2_rhy_he = sd(h2_rhy_he),
                          mean_h2_mes_he_reml_ok = mean(h2_mes_he[status == "ok"]),
                          mean_h2_rhy_he_reml_ok = mean(h2_rhy_he[status == "ok"]), .groups = "drop"),
              by = "scenario") |>
    mutate(bias_mes_he = mean_h2_mes_he - h2_mes, bias_rhy_he = mean_h2_rhy_he - h2_rhy, .after = bias_rhy)
}
write_csv(summ, file.path(out_dir, "summary_by_scenario.csv"))

# one page per scenario: boxplots of the per-replicate estimates of h2_mesor and
# h2_rhy side by side, dotted line at each component's true value
# REML: converged fits only; HE (if present): every replicate
long <- bind_rows(
  ok |> transmute(scenario, h2_mes, h2_rhy, A, n_causal, method = "REML (converged)", h2_mesor = h2_mes_hat, h2_rhy_est = h2_rhy_hat),
  if ("h2_mes_he" %in% names(all_fits))
    all_fits |> transmute(scenario, h2_mes, h2_rhy, A, n_causal, method = "HE (all)", h2_mesor = h2_mes_he, h2_rhy_est = h2_rhy_he)) |>
  pivot_longer(c(h2_mesor, h2_rhy_est), names_to = "component", values_to = "estimate") |>
  mutate(truth = if_else(component == "h2_mesor", h2_mes, h2_rhy),
         component = factor(recode(component, h2_rhy_est = "h2_rhy"), levels = c("h2_mesor", "h2_rhy")),
         method = factor(method, c("REML (converged)", "HE (all)")),
         x = as.integer(component))
pdf(file.path(out_dir, "boxplots_by_scenario.pdf"), width = 5, height = 5)
for (sc in sort(unique(long$scenario))) {
  d <- filter(long, scenario == sc)
  s <- distinct(d, h2_mes, h2_rhy, A, n_causal)
  n_reml <- sum(d$method == "REML (converged)") / 2
  print(ggplot(d, aes(component, estimate, fill = method)) +
          geom_boxplot(outlier.size = 0.6, width = 0.6, position = position_dodge(width = 0.7)) +
          scale_fill_manual(NULL, values = c("REML (converged)" = "white", "HE (all)" = "grey75"), drop = TRUE) +
          geom_segment(data = distinct(d, component, x, truth), inherit.aes = FALSE,
                       aes(x = x - 0.4, xend = x + 0.4, y = truth, yend = truth),
                       lty = "dotted", colour = "red", linewidth = 0.7) +
          theme_minimal() + theme(legend.position = "top") +
          labs(title = sprintf("Scenario %d", sc),
               subtitle = sprintf("h2_mes = %.2f, h2_rhy = %.2f, A = %.1f, n_causal = %d (%d REML fits converged)",
                                  s$h2_mes, s$h2_rhy, s$A, s$n_causal, n_reml),
               x = NULL, y = "estimated h2 (one point per replicate)"))
}
invisible(dev.off())
message("Wrote all_fits.csv, summary_by_scenario.csv and boxplots_by_scenario.pdf to ", out_dir)
