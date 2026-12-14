# Tissue means of the step 04c Haseman-Elston estimates against their nulls, and
# against GCTA REML (step 04) on the same genes.
#
#   Rscript he_summary.R [--perm-seed=<n>]
# Reads results/<label>/he/chunk_*.tsv and null_chunk_*.tsv (label from
# RHYH2_CONFIG; use the config of the GCTA run, e.g. config_perm_rhythm.R) and the
# GCTA fits (env GCTA_SUMMARY, default summary/<label>/per_gene_h2.tsv.gz;
# unconstrained, status ok).
# Each null permutation is shared by all genes of a tissue, so the SD of the null
# tissue means over shuffles is the SE of the tissue mean under the null,
# including the error that genes share through the common donors and phases.
#   h2_rhy is tested against the phase null (mesor component intact) and, as a
#   second check, the genotype null; h2_mesor against the genotype null.
# Per gene, z = (h2_rhy - mean of its phase-null estimates) / their SD; the share
# of genes in the upper and lower 1% and 0.1% normal tails is compared. A real,
# sparse h2_rhy raises the upper tail only; a mis-scaled null SD raises both.
# Writes to summary/<label>/he/:
#   he_tissue_means.csv  per tissue: observed mean; null mean, SD, z and empirical
#                        P (one-sided, observed above null; _geno: h2_rhy against
#                        the genotype null); per-gene tail shares; GCTA mean on its
#                        converged fits, HE mean on the same genes, % of fits GCTA
#                        did not converge
#   he_pooled.csv        the same averaged over tissues (each tissue weight 1)
#   he_tissue_means.pdf  page 1 h2_rhy vs the phase null, page 2 h2_mesor vs the
#                        genotype null (tissues ordered by n), page 3 HE vs GCTA

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "R", "functions.R"))
suppressPackageStartupMessages(library(ggplot2))
load_config()
args <- parse_args()
perm_seed <- if (is.null(args$`perm-seed`)) NA else as.integer(args$`perm-seed`)
label <- run_label(perm_seed)
p <- out_paths(OUT_DIR, label)
he_dir <- file.path(p$results, "he")
out_dir <- file.path(p$summary, "he")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

files <- list.files(he_dir, "^chunk_\\d+\\.tsv$", full.names = TRUE)
null_files <- file.path(he_dir, paste0("null_", basename(files)))
if (length(files) == 0) stop("No step 04c chunks in ", he_dir)
if (!all(file.exists(null_files))) stop("Missing null files: ", paste(basename(null_files[!file.exists(null_files)]), collapse = ", "))
if (length(files) < N_CHUNKS) message("Only ", length(files), " of ", N_CHUNKS, " chunks are done: partial summary")
obs <- map(files, \(f) read_tsv(f, progress = FALSE, show_col_types = FALSE)) |> list_rbind()
nul <- map(null_files, \(f) read_tsv(f, progress = FALSE, show_col_types = FALSE)) |> list_rbind()
message(length(files), " chunks, ", nrow(obs), " gene x tissue fits, ", sum(is.na(obs$h2_rhy)), " NA estimates; ",
        n_distinct(nul$shuffle[nul$null == "phase"]), " phase and ",
        n_distinct(nul$shuffle[nul$null == "genotype"]), " genotype shuffles")

# ---- GCTA on the same genes --------------------------------------------------
gcta_file <- Sys.getenv("GCTA_SUMMARY", unset = file.path(p$summary, "per_gene_h2.tsv.gz"))
if (file.exists(gcta_file)) {
  gcta <- read_tsv(gcta_file, progress = FALSE, show_col_types = FALSE,
                   col_select = any_of(c("tissue", "mode", "gene_id", "status", "h2_local", "h2_rhy"))) |>
    filter(mode == "unconstrained") |>
    transmute(tissue, gene_id, gcta_ok = status == "ok" & !is.na(h2_rhy),
              gcta_rhy = if_else(gcta_ok, h2_rhy, NA_real_), gcta_mes = if_else(gcta_ok, h2_local, NA_real_))
  obs <- left_join(obs, gcta, by = c("tissue", "gene_id"))
  message("GCTA fits: ", gcta_file, " (", sum(obs$gcta_ok, na.rm = TRUE), " converged on the HE genes)")
} else {
  message("No GCTA fits at ", gcta_file, ": HE only")
  obs <- mutate(obs, gcta_ok = NA, gcta_rhy = NA_real_, gcta_mes = NA_real_)
}

# ---- tissue means ------------------------------------------------------------
null_means <- nul |>
  group_by(tissue, null, shuffle) |>
  summarise(mean_rhy = sum(sum_h2_rhy) / sum(n_genes_rhy), mean_mes = sum(sum_h2_mes) / sum(n_genes_mes),
            .groups = "drop")
obs_means <- obs |>
  group_by(tissue) |>
  summarise(n = n[1], n_genes = sum(!is.na(h2_rhy)),
            he_rhy = mean(h2_rhy, na.rm = TRUE), he_mes = mean(h2_mes, na.rm = TRUE),
            pct_gcta_failed = 100 * mean(!gcta_ok, na.rm = TRUE),
            gcta_rhy = mean(gcta_rhy, na.rm = TRUE), he_rhy_gcta_ok = mean(h2_rhy[gcta_ok %in% TRUE], na.rm = TRUE),
            gcta_mes = mean(gcta_mes, na.rm = TRUE), he_mes_gcta_ok = mean(h2_mes[gcta_ok %in% TRUE], na.rm = TRUE),
            .groups = "drop")
test_against <- function(obs_means, null_means, nl, comp, suffix = comp) {
  v <- paste0("mean_", comp); o <- paste0("he_", comp)
  null_means |> filter(null == nl) |>
    inner_join(select(obs_means, tissue, all_of(o)), by = "tissue") |>
    group_by(tissue) |>
    summarise(null_mean = mean(.data[[v]]), null_sd = sd(.data[[v]]), n_shuffles = n(),
              p_emp = (1 + sum(.data[[v]] >= .data[[o]][1])) / (n() + 1), .groups = "drop") |>
    rename_with(\(x) paste0(x, "_", suffix), -tissue)
}
# per-gene tails against each gene's phase null
tails <- obs |>
  mutate(zg = (h2_rhy - phase_null_mean_rhy) / phase_null_sd_rhy) |>
  filter(is.finite(zg)) |>
  group_by(tissue) |>
  summarise(n_up_1 = sum(zg > qnorm(0.99)), n_low_1 = sum(zg < qnorm(0.01)),
            n_up_01 = sum(zg > qnorm(0.999)), n_low_01 = sum(zg < qnorm(0.001)), n_z = n(), .groups = "drop") |>
  mutate(pct_up_1 = 100 * n_up_1 / n_z, pct_low_1 = 100 * n_low_1 / n_z,
         pct_up_01 = 100 * n_up_01 / n_z, pct_low_01 = 100 * n_low_01 / n_z,
         z_tail_1 = (n_up_1 - n_low_1) / sqrt(n_up_1 + n_low_1))     # upper vs lower tail, binomial
tissue_means <- obs_means |>
  left_join(test_against(obs_means, null_means, "phase", "rhy"), by = "tissue") |>
  left_join(test_against(obs_means, null_means, "genotype", "rhy", "rhy_geno"), by = "tissue") |>
  left_join(test_against(obs_means, null_means, "genotype", "mes"), by = "tissue") |>
  left_join(tails, by = "tissue") |>
  mutate(excess_rhy = he_rhy - null_mean_rhy, z_rhy = excess_rhy / null_sd_rhy,
         excess_rhy_geno = he_rhy - null_mean_rhy_geno, z_rhy_geno = excess_rhy_geno / null_sd_rhy_geno,
         excess_mes = he_mes - null_mean_mes, z_mes = excess_mes / null_sd_mes) |>
  arrange(n)
write_csv(tissue_means, file.path(out_dir, "he_tissue_means.csv"))

# pooled over tissues: shuffle s of every tissue averaged (shuffles are independent across tissues)
pool_null <- \(nl, v) null_means |> filter(null == nl, tissue %in% tissue_means$tissue) |>
  group_by(shuffle) |> summarise(m = mean(.data[[v]]), .groups = "drop") |> pull(m)
pr <- pool_null("phase", "mean_rhy"); pm <- pool_null("genotype", "mean_mes"); pg <- pool_null("genotype", "mean_rhy")
pooled <- tissue_means |>
  summarise(n_tissues = n(), he_rhy = mean(he_rhy), he_mes = mean(he_mes),
            gcta_rhy = mean(gcta_rhy, na.rm = TRUE), he_rhy_gcta_ok = mean(he_rhy_gcta_ok, na.rm = TRUE),
            gcta_mes = mean(gcta_mes, na.rm = TRUE), he_mes_gcta_ok = mean(he_mes_gcta_ok, na.rm = TRUE),
            pct_gcta_failed = mean(pct_gcta_failed, na.rm = TRUE)) |>
  mutate(null_mean_rhy = mean(pr), null_sd_rhy = sd(pr), z_rhy = (he_rhy - null_mean_rhy) / null_sd_rhy,
         p_emp_rhy = (1 + sum(pr >= he_rhy)) / (length(pr) + 1),
         null_mean_rhy_geno = mean(pg), null_sd_rhy_geno = sd(pg), z_rhy_geno = (he_rhy - null_mean_rhy_geno) / null_sd_rhy_geno,
         null_mean_mes = mean(pm), null_sd_mes = sd(pm), z_mes = (he_mes - null_mean_mes) / null_sd_mes,
         p_emp_mes = (1 + sum(pm >= he_mes)) / (length(pm) + 1),
         pct_up_1 = 100 * sum(tails$n_up_1) / sum(tails$n_z), pct_low_1 = 100 * sum(tails$n_low_1) / sum(tails$n_z),
         pct_up_01 = 100 * sum(tails$n_up_01) / sum(tails$n_z), pct_low_01 = 100 * sum(tails$n_low_01) / sum(tails$n_z),
         rho_z_rhy_n = cor(tissue_means$z_rhy, tissue_means$n, method = "spearman"),
         rho_z_rhy_geno_n = cor(tissue_means$z_rhy_geno, tissue_means$n, method = "spearman"))
write_csv(pooled, file.path(out_dir, "he_pooled.csv"))

cat("\nAveraged over tissues (each tissue weight 1):\n")
print(as.data.frame(pooled), digits = 3, row.names = FALSE)
cat("\nh2_rhy per tissue: HE observed vs phase null (z, one-sided empirical P); GCTA converged vs HE on the same genes:\n")
print(as.data.frame(tissue_means |> select(tissue, n, n_genes, he_rhy, null_mean_rhy, null_sd_rhy, z_rhy, p_emp_rhy,
                                           pct_gcta_failed, gcta_rhy, he_rhy_gcta_ok)),
      digits = 2, row.names = FALSE)
cat("\nh2_rhy per tissue, checks: z against the phase and the genotype null; % of genes in the upper and lower",
    "normal tails of their own phase null (1% and 0.1% expected each) and the upper-vs-lower z:\n")
print(as.data.frame(tissue_means |> select(tissue, n, excess_rhy, z_rhy, excess_rhy_geno, z_rhy_geno,
                                           pct_up_1, pct_low_1, pct_up_01, pct_low_01, z_tail_1)),
      digits = 2, row.names = FALSE)
cat("\nh2_mesor per tissue: HE observed vs genotype null:\n")
print(as.data.frame(tissue_means |> select(tissue, n, he_mes, null_mean_mes, null_sd_mes, z_mes, gcta_mes, he_mes_gcta_ok)),
      digits = 2, row.names = FALSE)

# ---- figure -----------------------------------------------------------------
lev <- tissue_means |> mutate(lab = sprintf("%s (%d)", tissue, n)) |> arrange(n)
tl <- setNames(lev$lab, lev$tissue)
null_plot <- function(nl, comp, title) {
  v <- paste0("mean_", comp)
  nm <- null_means |> filter(null == nl, tissue %in% names(tl)) |> mutate(lab = factor(tl[tissue], lev$lab), value = .data[[v]])
  om <- tissue_means |> mutate(lab = factor(tl[tissue], lev$lab), value = .data[[paste0("he_", comp)]])
  ggplot(nm, aes(value, lab)) +
    geom_vline(xintercept = 0, colour = "grey70") +
    geom_boxplot(colour = "#9aa5b1", outlier.size = 0.4, width = 0.6) +
    geom_point(data = om, colour = "#2a6fb0", size = 2) +
    labs(x = paste("tissue mean", comp), y = NULL, title = title,
         subtitle = sprintf("Blue: HE observed (all genes). Grey: %s-shuffled tissue means. Tissues by n (in brackets)", nl)) +
    theme_bw() + theme(axis.text.y = element_text(size = 6))
}
pdf(file.path(out_dir, "he_tissue_means.pdf"), width = 8, height = 10)
print(null_plot("phase", "rhy", "h2_rhy: observed vs phase null"))
print(null_plot("genotype", "mes", "h2_mesor: observed vs genotype null"))
if (any(!is.na(tissue_means$gcta_rhy))) {
  cmp <- tissue_means |>
    select(tissue, n, `HE, all genes` = he_rhy, `HE, genes where GCTA converged` = he_rhy_gcta_ok,
           `GCTA, converged fits` = gcta_rhy) |>
    pivot_longer(-c(tissue, n), names_to = "estimate")
  print(ggplot(cmp, aes(n, value, colour = estimate)) +
          geom_hline(yintercept = 0, colour = "grey70") + geom_point(size = 1.8) + scale_x_log10() +
          scale_colour_manual(values = c("#2a6fb0", "#7fb3e0", "#d1603d"), name = NULL) +
          labs(x = "donors in tissue (log scale)", y = "tissue mean h2_rhy", title = "h2_rhy: HE vs GCTA REML",
               subtitle = "One point per tissue and estimate") +
          theme_bw() + theme(legend.position = "bottom"))
}
invisible(dev.off())
message("Wrote he_tissue_means.csv, he_pooled.csv and he_tissue_means.pdf to ", out_dir)
