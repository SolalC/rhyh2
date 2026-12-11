# Expression rhythm by genotype for one gene x tissue (a "rhythmic eQTL" view).
#
# Each donor gives one sample at one phase, so a curve per donor cannot be
# observed. What can be observed is the curve per genotype group: donors with
# the same genotype at a SNP, sampled at different phases, trace one cosinor.
# For every common SNP in the cis window this fits, by OLS on expression
# residualised for the step 03 covariates (except cos/sin of phase):
#   null:        y ~ cos t + sin t + x
#   interaction: y ~ cos t + sin t + x + x cos t + x sin t
# and tests the 2 df interaction (F test). The lead SNP (or --snp) is plotted:
# mean residual expression per phase bin x genotype (+- SE), with the fitted
# additive cosinor per genotype. Cells with fewer than MIN_CELL donors are not
# drawn or written. Outputs hold summaries only, no donor IDs.
#
# Caveat: the lead SNP is chosen on the same data it is plotted with, so its
# interaction is inflated (winner's curse); judge it by p_bonf over the window.
#
# Usage (Bunya compute node, from Code/):
#   Rscript genotype_rhythm_plot.R --tissue=<Tissue> --gene=<symbol or Ensembl ID> [--snp=<id>] [--bins=6]
#   Without --tissue/--gene: the fit with the smallest p_rhy in rhythmic_hits_per_fit.tsv (step 06).

source(file.path("R", "functions.R"))
Sys.setenv(RHYH2_CONFIG = Sys.getenv("RHYH2_CONFIG", unset = normalizePath("config.R")))
load_config()
source(file.path("R", "grm_io.R"))
source(file.path("R", "mph.R"))
suppressPackageStartupMessages(library(ggplot2))
p <- out_paths(OUT_DIR, run_label(NA))
args <- parse_args()
MIN_CELL <- 5
n_bins <- as.integer(args[["bins"]] %||% 6)
out_dir <- file.path(p$summary, "genotype_rhythm")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- gene and tissue ----------------------------------------------------------
if (is.null(args[["tissue"]]) || is.null(args[["gene"]])) {
  top <- read_tsv(file.path(p$summary, "rhythmic_hits_per_fit.tsv"), show_col_types = FALSE) |>
    arrange(p_rhy) |> slice(1)
  args$tissue <- top$tissue; args$gene <- top$gene_id
  message("Top rhythmic fit: ", top$gene_name, " in ", top$tissue, " (h2_rhy = ", signif(top$h2_rhy, 2),
          ", p_rhy = ", signif(top$p_rhy, 2), ")")
}
tissue <- args[["tissue"]]
genes <- read_tsv(file.path(p$genes, "genes.tsv"), col_types = cols(chr = "c"), progress = FALSE)
g <- filter(genes, strip_version(gene_id) == strip_version(args[["gene"]]) | gene_name == args[["gene"]])
if (nrow(g) != 1) stop(args[["gene"]], ": ", nrow(g), " matches in genes.tsv (try the Ensembl ID)")
stem <- file.path(p$pheno, tissue)
mpheno <- read_tsv(paste0(stem, ".genes.tsv"), col_types = "ci", progress = FALSE) |>
  filter(gene_id == g$gene_id) |> pull(mpheno)
if (length(mpheno) != 1) stop(g$gene_id, " is not expressed in ", tissue)

# ---- expression, covariates, phase --------------------------------------------
d <- tissue_design(stem, keep = mpheno)
y <- d$Y[, paste0("g", mpheno)]
ph <- read_tsv(paste0(stem, ".phase"), col_names = c("fid", "iid", "phase"), col_types = "ccd", progress = FALSE)
phase <- ph$phase[match(d$iid, ph$iid)]
cs <- cbind(cos = cos(2 * pi * phase / PHASE_PERIOD), sin = sin(2 * pi * phase / PHASE_PERIOD))
# the qcovar holds cos/sin of phase (step 03); remove them from the nuisance set
is_phase_col <- apply(d$X, 2, \(v) sd(v) > 0 && any(abs(cor(v, cs)) > 0.9999))
if (sum(is_phase_col) != 2) stop("Expected cos/sin of phase among the covariates; found ", sum(is_phase_col))
ok <- !is.na(y) & !is.na(phase)
Z <- d$X[ok, !is_phase_col, drop = FALSE]
res <- drop(lm.fit(Z, y[ok])$residuals)          # expression adjusted for PEER, sex, intercept
cs <- cs[ok, ]; hours <- (phase[ok] / PHASE_PERIOD * 24) %% 24; iid <- d$iid[ok]

# ---- genotypes of the cis window ---------------------------------------------
tmp <- file.path(TMP_ROOT, paste0("rhyh2_gr_", g$gene_id, "_", Sys.getpid()))
dir.create(tmp, recursive = TRUE, showWarnings = FALSE)
on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
write_tsv(tibble(fid = iid, iid = iid), file.path(tmp, "keep"), col_names = FALSE)
run_cmd(PLINK2, c("--bfile", file.path(p$geno, paste0("chr", g$chr)), "--chr", g$chr,
                  "--from-bp", g$win_start, "--to-bp", g$win_end, "--keep", file.path(tmp, "keep"),
                  "--maf", MAF_MIN, "--threads", THREADS, "--export", "A", "--out", file.path(tmp, "win")))
raw <- read_table(file.path(tmp, "win.raw"), na = "NA", progress = FALSE,
                  col_types = cols(.default = "d", FID = "c", IID = "c"))
G <- as.matrix(select(raw, -(FID:PHENOTYPE)))[match(iid, raw$IID), , drop = FALSE]
snp_ids <- sub("_[^_]+$", "", colnames(G))      # plink2 appends _<counted allele>
counted <- sub("^.*_", "", colnames(G))

# ---- interaction test per SNP -------------------------------------------------
test_snp <- function(x) {
  k <- !is.na(x)
  X0 <- cbind(1, cs[k, ], x[k]); X1 <- cbind(X0, x[k] * cs[k, ])
  rss0 <- sum(lm.fit(X0, res[k])$residuals^2); f1 <- lm.fit(X1, res[k]); rss1 <- sum(f1$residuals^2)
  df2 <- sum(k) - ncol(X1)
  Fst <- ((rss0 - rss1) / 2) / (rss1 / df2)
  c(n = sum(k), F = Fst, p = pf(Fst, 2, df2, lower.tail = FALSE))
}
tests <- as_tibble(t(apply(G, 2, test_snp))) |>
  mutate(snp = snp_ids, counted = counted, maf = pmin(colMeans(G, na.rm = TRUE) / 2, 1 - colMeans(G, na.rm = TRUE) / 2),
         p_bonf = pmin(p * n(), 1), .before = 1) |>
  arrange(p)
write_tsv(tests, file.path(out_dir, sprintf("%s_%s_interaction_tests.tsv", tissue, g$gene_name)))
lead <- if (!is.null(args[["snp"]])) filter(tests, snp == args[["snp"]]) else slice(tests, 1)
if (nrow(lead) != 1) stop("SNP ", args[["snp"]], " not found among the window's common SNPs")
message(nrow(tests), " SNPs tested; plotted: ", lead$snp, " (p = ", signif(lead$p, 2),
        ", Bonferroni over the window = ", signif(lead$p_bonf, 2), ")")

# ---- aggregate by phase bin x genotype ---------------------------------------
x <- round(G[, match(lead$snp, snp_ids)])
dd <- tibble(res, hours, x, c = cs[, 1], s = cs[, 2]) |> filter(!is.na(x))
fit <- lm(res ~ (c + s) * x, data = dd)
alleles <- strsplit(lead$snp, ":")[[1]]
geno_lab <- if (length(alleles) >= 4) {
  other <- setdiff(alleles[3:4], lead$counted)[1]
  setNames(paste0(c(paste0(other, other), paste0(other, lead$counted), paste0(lead$counted, lead$counted))), 0:2)
} else setNames(paste(0:2, "copies of", lead$counted), 0:2)
width <- 24 / n_bins
cells <- dd |>
  mutate(bin = pmin(floor(hours / width), n_bins - 1), mid = (bin + 0.5) * width) |>
  group_by(x, mid) |>
  summarise(n = n(), mean = mean(res), se = sd(res) / sqrt(n()), .groups = "drop") |>
  filter(n >= MIN_CELL) |>
  mutate(genotype = factor(geno_lab[as.character(x)], levels = geno_lab))
write_tsv(select(cells, genotype, phase_mid_h = mid, n, mean, se),
          file.path(out_dir, sprintf("%s_%s_%s_cells.tsv", tissue, g$gene_name, gsub(":", "_", lead$snp))))
grid <- crossing(x = 0:2, hours = seq(0, 24, length.out = 200)) |>
  mutate(c = cos(2 * pi * hours / 24), s = sin(2 * pi * hours / 24)) |>
  filter(x %in% dd$x) |>
  mutate(fitted = predict(fit, newdata = pick(everything())),
         genotype = factor(geno_lab[as.character(x)], levels = geno_lab))
n_geno <- table(factor(dd$x, 0:2))
pal <- c("#257de0", "#f47230", "#00b894")
pl <- ggplot(cells, aes(mid, mean, colour = genotype)) +
  geom_line(data = grid, aes(hours, fitted), linewidth = 0.9) +
  geom_pointrange(aes(ymin = mean - se, ymax = mean + se), size = 0.35,
                  position = position_dodge(width = width * 0.3)) +
  scale_colour_manual(NULL, values = setNames(pal, geno_lab),
                      labels = sprintf("%s (n = %d)", geno_lab, as.integer(n_geno))) +
  scale_x_continuous("inferred circadian phase (h)", breaks = seq(0, 24, 6), limits = c(0, 24)) +
  labs(y = "expression, adjusted for covariates",
       title = sprintf("%s in %s, by genotype at %s", g$gene_name, gsub("_", " ", tissue), lead$snp),
       subtitle = sprintf("genotype x phase interaction p = %.2g (Bonferroni over %d window SNPs: %.2g)\nmean +- SE per %g h bin; lines = additive cosinor fit (also drawn for genotypes with no bin shown)",
                          lead$p, nrow(tests), lead$p_bonf, width),
       caption = sprintf("Bins with fewer than %d donors not shown.", MIN_CELL)) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top", panel.grid.minor = element_blank(),
        plot.subtitle = element_text(size = 9), plot.background = element_rect(fill = "white", colour = NA))
png_file <- file.path(out_dir, sprintf("%s_%s_%s.png", tissue, g$gene_name, gsub(":", "_", lead$snp)))
ggsave(png_file, pl, width = 8, height = 5.5, dpi = 200)
message("Wrote ", png_file)
