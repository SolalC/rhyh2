# Shared helpers for the Wheeler et al. (2016) pipeline. Sourced by every step.

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(readr)
  library(stringr)
  library(tibble)
  library(tidyr)
})

# ---- set-up -----------------------------------------------------------------

code_dir <- function() {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg) == 0) return(normalizePath("."))
  normalizePath(dirname(sub("^--file=", "", file_arg[1])))
}

load_config <- function() {
  cfg_file <- Sys.getenv("RHYH2_CONFIG", unset = file.path(code_dir(), "config.R"))
  if (!file.exists(cfg_file)) stop("Config not found: ", cfg_file)
  source(cfg_file, local = globalenv())
  message("Config: ", normalizePath(cfg_file))
  invisible(cfg_file)
}

# Parse "--key=value" arguments into a named list
parse_args <- function(args = commandArgs(trailingOnly = TRUE)) {
  kv <- str_match(args, "^--([^=]+)=(.*)$")
  ok <- !is.na(kv[, 1])
  setNames(as.list(kv[ok, 3]), kv[ok, 2])
}

# Run label = output sub-folder for pheno/, results/ and summary/. Models other
# than local_only get their own folder (e.g. local_rhythmic/observed), so runs of
# different models never overwrite or skip each other's chunks.
# COV_LABEL (optional) names the covariate folder instead of COV_SOURCE, so two
# covariate sets built from the same source (e.g. 15 vs 10 PEER factors) do not
# share, and skip, each other's chunks.
run_label <- function(perm_seed = NA, model = get0("MODEL", ifnotfound = "local_only"),
                      cov_source = get0("COV_SOURCE", ifnotfound = "gtex_peer"),
                      engine = get0("REML_ENGINE", ifnotfound = "gcta"),
                      cov_label = get0("COV_LABEL", ifnotfound = cov_source)) {
  base <- if (is.na(perm_seed)) "observed" else paste0("perm", perm_seed)
  do.call(file.path, as.list(c(if (model != "local_only") model,
                               if (cov_label != "gtex_peer") cov_label,
                               if (engine != "gcta") engine, base)))
}

# Discrete covariates of one tissue (step 03). D: donors x requested covariates
# (e.g. sex, platform, pcr), qcov: the quantitative covariates. A covariate is
# dropped when it is constant in the tissue (sex in ovary, one sequencing
# platform only) or when its dummies are collinear with the intercept, qcov and
# the discrete covariates kept before it: GCTA stops on a singular X'X. Returns
# the kept columns, with the dropped ones and why as attribute "dropped".
select_discrete_covariates <- function(D, qcov) {
  X <- cbind(1, qcov)
  if (qr(X)$rank < ncol(X)) stop("quantitative covariates are collinear with each other or the intercept")
  keep <- character(0); dropped <- character(0)
  for (v in colnames(D)) {
    x <- D[, v]
    if (anyNA(x)) stop("discrete covariate ", v, " has missing values")
    lev <- sort(unique(x))
    if (length(lev) < 2) { dropped <- c(dropped, paste0(v, " (constant)")); next }
    X1 <- cbind(X, sapply(lev[-1], \(l) as.numeric(x == l)))
    if (qr(X1)$rank < ncol(X1)) { dropped <- c(dropped, paste0(v, " (collinear)")); next }
    X <- X1; keep <- c(keep, v)
  }
  out <- D[, match(keep, colnames(D)), drop = FALSE]   # also when D has no columns
  attr(out, "dropped") <- dropped
  out
}

# Step 04b-05b shuffle runs: folder and file suffix by SHUFFLE_TARGET
# ("genotype", default: shuffle/; "phase": shuffle_phase/), and the tag in the
# 04b log line (the label, plus ";phase" for the phase run).
shuffle_target <- function() {
  t <- get0("SHUFFLE_TARGET", ifnotfound = "genotype")
  if (!t %in% c("genotype", "phase")) stop("SHUFFLE_TARGET must be \"genotype\" or \"phase\"")
  if (t == "phase" && get0("MODEL", ifnotfound = "") != "local_rhythmic") stop("SHUFFLE_TARGET = \"phase\" needs MODEL = \"local_rhythmic\"")
  t
}
shuffle_suffix <- function() if (shuffle_target() == "phase") "_phase" else ""
shuffle_tag <- function() paste0(run_label(NA), if (shuffle_target() == "phase") ";phase")

out_paths <- function(out_dir, label = "observed") {
  p <- list(
    geno    = file.path(out_dir, "genotypes"),
    grm     = file.path(out_dir, "grm"),
    genes   = file.path(out_dir, "genes"),
    pheno   = file.path(out_dir, "pheno", label),
    results = file.path(out_dir, "results", label),
    summary = file.path(out_dir, "summary", label),
    logs    = file.path(out_dir, "logs")
  )
  walk(p, dir.create, recursive = TRUE, showWarnings = FALSE)
  p
}

# ---- external programs ------------------------------------------------------

# Run a command; stop with its log tail if it fails (unless allow_fail = TRUE)
run_cmd <- function(exe, args, log_file = NULL, allow_fail = FALSE) {
  if (!nzchar(Sys.which(exe))) {
    stop("Cannot find executable '", exe, "' from R (PATH = ", Sys.getenv("PATH"), "). ",
         "Set PLINK2 / GCTA in config.R to the full path of the program.")
  }
  args <- as.character(args)
  out <- suppressWarnings(system2(exe, shQuote(args), stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status") %||% 0L
  if (!is.null(log_file)) write_lines(c(paste(exe, paste(args, collapse = " ")), out), log_file)
  if (status != 0 && !allow_fail) {
    stop(exe, " failed (status ", status, "):\n", paste(tail(out, 20), collapse = "\n"))
  }
  invisible(list(status = status, output = out))
}

# ---- file readers -------------------------------------------------------------

read_bim <- function(prefix) {
  read_tsv(paste0(prefix, ".bim"), col_names = c("chr", "id", "cm", "pos", "a1", "a2"),
           col_types = "cccicc", progress = FALSE)
}

read_fam <- function(prefix) {
  read_table(paste0(prefix, ".fam"), col_names = c("fid", "iid", "pat", "mat", "sex", "phen"),
             col_types = "cccccc", progress = FALSE)
}

# Genes from a GTF: one row per "gene" feature
read_gtf_genes <- function(gtf) {
  read_tsv(gtf, comment = "#", col_names = FALSE, col_types = "ccciicccc", progress = FALSE) |>
    filter(X3 == "gene") |>
    transmute(
      chr       = str_remove(X1, "^chr"),
      start     = X4,
      end       = X5,
      strand    = X7,
      gene_id   = str_match(X9, 'gene_id "([^"]+)"')[, 2],
      gene_name = str_match(X9, 'gene_name "([^"]+)"')[, 2],
      gene_type = str_match(X9, 'gene_type "([^"]+)"')[, 2]
    )
}

# GCTA .hsq -> one-row tibble. Handles 1 or 2 genetic components.
read_hsq <- function(file) {
  lines <- read_lines(file)
  fields <- str_split(lines, "\t")
  get <- function(key, i = 2) {
    hit <- keep(fields, ~ .x[1] == key)
    if (length(hit) == 0) NA_real_ else suppressWarnings(as.numeric(hit[[1]][i]))
  }
  tibble(
    h2_local     = get("V(G1)/Vp"), se_local  = get("V(G1)/Vp", 3),
    h2_distal    = get("V(G2)/Vp"), se_distal = get("V(G2)/Vp", 3),
    h2_single    = get("V(G)/Vp"),  se_single = get("V(G)/Vp", 3),
    # variance components on the expression scale (G1 local, G2 distal or rhythmic)
    var_g1       = coalesce(get("V(G1)"), get("V(G)")),
    se_var_g1    = coalesce(get("V(G1)", 3), get("V(G)", 3)),
    var_g2       = get("V(G2)"),    se_var_g2 = get("V(G2)", 3),
    var_e        = get("V(e)"),     se_var_e  = get("V(e)", 3),
    vp           = get("Vp"),
    logL         = get("logL"),
    lrt          = get("LRT"),
    p_lrt        = get("Pval"),
    n            = get("n")
  ) |>
    # with a single GRM, GCTA labels the component V(G) instead of V(G1)
    mutate(h2_local = coalesce(h2_local, h2_single),
           se_local = coalesce(se_local, se_single)) |>
    select(-h2_single, -se_single)
}

# ---- misc -------------------------------------------------------------------

# Harmonise tissue labels across GTEx releases, Wheeler Table 1 and GenArchDB
normalise_tissue <- function(x) {
  x |>
    str_remove("_(TW|TS)$") |>
    str_to_lower() |>
    str_replace_all("[^a-z0-9]", "")
}

strip_version <- function(ensg) str_remove(ensg, "\\.\\d+$")

# Inferred phase per donor (named numeric vector, names = full GTEx donor IDs)
load_phase <- function() {
  e <- new.env()
  load(PHASE_FILE, envir = e)
  phi <- e[[PHASE_OBJECT]]
  if (!is.numeric(phi) || is.null(names(phi))) stop(PHASE_OBJECT, " in ", PHASE_FILE, " must be a named numeric vector")
  names(phi) <- paste0(PHASE_ID_PREFIX, str_remove(names(phi), paste0("^", PHASE_ID_PREFIX)))
  phi <- phi[!is.na(phi)]
  if (any(phi < 0 | phi > PHASE_PERIOD)) {
    warning(sum(phi < 0 | phi > PHASE_PERIOD), " phases outside [0, PHASE_PERIOD]; check PHASE_PERIOD units")
  }
  phi
}

# GTEx donor ID from a sample ID: "GTEX-1117F-0003" (WGS VCF) -> "GTEX-1117F".
# Expression and covariate files use donor IDs; the WGS VCF uses sample IDs.
donor_id <- function(id) str_replace(id, "^(GTEX-[^-]+).*$", "\\1")

# One-sided P-value for the rhythmic component of an unconstrained fit.
# GCTA reports p = 0.5 * P(chi2_1 > LRT), the boundary-mixture P-value, which
# assumes estimates constrained to >= 0. Unconstrained estimates are negative
# half the time under the null, and GCTA gives those the same small P-values,
# which doubles the false-positive rate (seen on GTEx v10: 11% of P < 0.05 in
# every tissue). Signed-root version: p = P(Z > sign(h2) * sqrt(LRT)), uniform
# under the null; identical to GCTA's P for positive estimates.
# Fits with LRT > RHY_LRT_MAX are returned as NA: on GTEx v10 the LRT has a gap
# between ~70 and ~4000, and the fits above it have small, imprecise h2_rhy, so
# the reduced model most likely failed to converge rather than the effect being huge.
rhythmic_p <- function(h2_rhy, lrt, lrt_max = get0("RHY_LRT_MAX", ifnotfound = 1000)) {
  p <- pnorm(sign(h2_rhy) * sqrt(pmax(lrt, 0)), lower.tail = FALSE)
  if_else(lrt > lrt_max, NA_real_, p)
}

# Which fits enter any analysis (means, hits, plots). A fit is kept when it
# converged (status "ok", h2 estimated, MPH did not hit its iteration limit)
# and, for unconstrained rhythmic fits, h2_rhy and a usable LRT exist (p_rhy
# not NA; see rhythmic_p()). Everything else is a failed fit and is dropped.
usable_fit <- function(fits) {
  msg <- coalesce(fits$message, "")
  ok <- fits$status == "ok" & !is.na(fits$h2_local) & !str_detect(msg, "reached --num_iterations")
  if (get0("MODEL", ifnotfound = "local_only") == "local_rhythmic" && "h2_rhy" %in% names(fits)) {
    lrt <- if ("lrt_own" %in% names(fits)) coalesce(fits$lrt_own, fits$lrt) else fits$lrt
    rhy <- fits$mode == "unconstrained"
    ok <- ok & (!rhy | (!is.na(fits$h2_rhy) & !is.na(rhythmic_p(fits$h2_rhy, lrt))))
  }
  ok
}
