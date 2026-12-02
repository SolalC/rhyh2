# Rhythmic expression vs cis-h2 (GCTA rhythmic run), per tissue.
#   Expression rhythmicity: rhythm_test_tissue() in fit_one_gene.R (OLS with the
#   step 04 covariates, flat vs + cos t, sin t; LRT 2 df), on the genes with a
#   usable GCTA fit in that tissue; Bonferroni and BH within tissue over those genes.
#   GCTA fits kept: unconstrained, status ok, h2_rhy and lrt present; p_rhy is the
#   one-sided signed-root p of the genetic h2_rhy, Bonferroni within tissue.
#
# Usage (from Code/):
#   Rscript rhythm_vs_h2.R --tissue-index=<i>   one tissue (SLURM array task)
#   Rscript rhythm_vs_h2.R --combine            merge, summarise, plot
# GCTA per-gene file: env GCTA_SUMMARY, default
#   <OUT_DIR>/summary/local_rhythmic/peer_rhythm/observed/per_gene_h2.tsv.gz
# Writes to <OUT_DIR>/summary/rhythm_vs_h2/:
#   tissues/<tissue>.csv       expression rhythm test, one row per gene
#   per_gene_rhythm_h2.csv     GCTA fits joined with the rhythm test
#   per_tissue_summary.csv     per tissue: genes, rhythmic genes, mean h2 by group,
#                              Spearman rho of h2 with the rhythm R2
#   by_threshold.csv           mean h2 by group for rhythm p thresholds
#   plots: threshold_curves.pdf (one page per tissue), rho_vs_n.pdf,
#          diff_vs_n.pdf, mean_h2_by_group.pdf

source("fit_one_gene.R")      # config, paths (p), tissue_design(), rhythm_test_tissue()
suppressPackageStartupMessages(library(ggplot2))
args <- parse_args()

out_dir <- file.path(OUT_DIR, "summary", "rhythm_vs_h2")
dir.create(file.path(out_dir, "tissues"), recursive = TRUE, showWarnings = FALSE)
gcta_file <- Sys.getenv("GCTA_SUMMARY", unset = file.path(
  OUT_DIR, "summary", "local_rhythmic", "peer_rhythm", "observed", "per_gene_h2.tsv.gz"))

read_gcta <- function() {
  read_tsv(gcta_file, col_types = cols(chr = "c", message = "c"), progress = FALSE) |>
    filter(mode == "unconstrained", status == "ok", !is.na(h2_rhy), !is.na(lrt)) |>
    mutate(lrt = coalesce(lrt_own, lrt),
           p_rhy = pnorm(sign(h2_rhy) * sqrt(pmax(lrt, 0)), lower.tail = FALSE)) |>
    group_by(tissue) |>
    mutate(p_rhy_bonf = p.adjust(p_rhy, method = "bonferroni"), signif = p_rhy_bonf < 0.05) |>
    ungroup()
}

# ---- one tissue -------------------------------------------------------------
if (!is.null(args$`tissue-index`)) {
  i <- as.integer(args$`tissue-index`)
  gcta <- read_gcta()
  tissues <- sort(unique(gcta$tissue))
  if (i > length(tissues)) {
    message("Tissue index ", i, " > ", length(tissues), " tissues: nothing to do")
    quit(save = "no")
  }
  t <- tissues[i]
  out_file <- file.path(out_dir, "tissues", paste0(t, ".csv"))
  message("Tissue ", i, "/", length(tissues), ": ", t, " (", sum(gcta$tissue == t), " GCTA genes)")
  rt <- rhythm_test_tissue(t, genes = gcta$gene_id[gcta$tissue == t])
  write_csv(rt, paste0(out_file, ".partial"))
  file.rename(paste0(out_file, ".partial"), out_file)
  message("Wrote ", out_file, ": ", sum(rt$rhythmic), " of ", nrow(rt), " genes rhythmic (Bonferroni)")
  quit(save = "no")
}

if (is.null(args$combine)) stop("Give --tissue-index=<i> or --combine")

# ---- combine ----------------------------------------------------------------
gcta <- read_gcta()
tissues <- sort(unique(gcta$tissue))
files <- file.path(out_dir, "tissues", paste0(tissues, ".csv"))
missing <- tissues[!file.exists(files)]
if (length(missing)) message("No rhythm test for ", length(missing), " tissue(s): ", paste(missing, collapse = ", "))
rt_all <- map(files[file.exists(files)], \(f) read_csv(f, show_col_types = FALSE, progress = FALSE)) |>
  list_rbind()

per_gene <- gcta |>
  inner_join(rt_all |> select(tissue, gene_id, n_expr = n, b_cos, se_cos, b_sin, se_sin,
                              lrt_expr = lrt, p_lrt_expr = p_lrt, F_expr = F, p_F_expr = p_F,
                              amplitude, acrophase, p_bonf_expr = p_bonf, fdr_expr = fdr,
                              rhythmic),
             by = c("tissue", "gene_id")) |>
  mutate(r2_rhy_expr = 1 - exp(-lrt_expr / n_expr))     # 1 - RSS_rhythmic / RSS_flat
write_csv(per_gene, file.path(out_dir, "per_gene_rhythm_h2.csv"))

spearman <- \(x, y) suppressWarnings(cor(x, y, method = "spearman", use = "complete.obs"))
per_tissue <- per_gene |>
  group_by(tissue) |>
  summarise(n = first(n), n_genes = n(), n_rhythmic = sum(rhythmic),
            h2_mes_rhythmic = mean(h2_local[rhythmic]), h2_mes_other = mean(h2_local[!rhythmic]),
            h2_rhy_rhythmic = mean(h2_rhy[rhythmic]),   h2_rhy_other = mean(h2_rhy[!rhythmic]),
            se_mes_rhythmic = sd(h2_local[rhythmic]) / sqrt(sum(rhythmic)),
            se_rhy_rhythmic = sd(h2_rhy[rhythmic]) / sqrt(sum(rhythmic)),
            rho_mes = spearman(h2_local, r2_rhy_expr), rho_rhy = spearman(h2_rhy, r2_rhy_expr),
            .groups = "drop") |>
  mutate(diff_mes = h2_mes_rhythmic - h2_mes_other, diff_rhy = h2_rhy_rhythmic - h2_rhy_other) |>
  arrange(n)
write_csv(per_tissue, file.path(out_dir, "per_tissue_summary.csv"))

# mean h2 by group over rhythm p thresholds; the first is Bonferroni per tissue
by_thr <- per_gene |>
  group_by(tissue) |>
  group_modify(\(d, key) {
    thr <- sort(unique(c(0.05 / nrow(d), 1e-5, 1e-4, 1e-3, 0.01, 0.05, 0.1, 0.2)))
    map(thr, \(a) d |>
          mutate(rhythmic = p_lrt_expr < a) |>
          group_by(rhythmic) |>
          summarise(n_genes = n(),
                    mean_h2_mesor = mean(h2_local), se_mesor = sd(h2_local) / sqrt(n_genes),
                    mean_h2_rhy = mean(h2_rhy), se_rhy = sd(h2_rhy) / sqrt(n_genes),
                    .groups = "drop") |>
          mutate(threshold = a, bonferroni = a == 0.05 / nrow(d), .before = 1)) |>
      list_rbind()
  }) |>
  ungroup()
write_csv(by_thr, file.path(out_dir, "by_threshold.csv"))

# ---- plots ------------------------------------------------------------------
# SEs treat genes as independent (all genes share donors and phases), so they
# are optimistic.
long_thr <- by_thr |>
  pivot_longer(c(mean_h2_mesor, mean_h2_rhy), names_to = "component", values_to = "mean") |>
  mutate(se = if_else(component == "mean_h2_mesor", se_mesor, se_rhy))
pdf(file.path(out_dir, "threshold_curves.pdf"), width = 11, height = 5)
for (t in unique(long_thr$tissue)) {
  print(ggplot(filter(long_thr, tissue == t), aes(threshold, mean, col = rhythmic)) +
          geom_pointrange(aes(ymin = mean - se, ymax = mean + se)) +
          geom_line() + scale_x_log10() +
          facet_wrap(~component, scales = "free_y") + theme_minimal() +
          labs(title = t, x = "rhythmicity p threshold (first point: Bonferroni)", y = "mean h2"))
}
invisible(dev.off())

rho_long <- per_tissue |>
  pivot_longer(c(rho_mes, rho_rhy), names_to = "component", values_to = "rho")
ggsave(file.path(out_dir, "rho_vs_n.pdf"), width = 10, height = 5,
       ggplot(rho_long, aes(n, rho)) + geom_point(aes(size = n_rhythmic)) +
         geom_hline(yintercept = 0, lty = 2) + facet_wrap(~component) + theme_minimal() +
         labs(x = "donors", y = "Spearman rho(h2, rhythm R2)", size = "rhythmic genes"))

diff_long <- per_tissue |>
  pivot_longer(c(diff_mes, diff_rhy), names_to = "component", values_to = "diff")
ggsave(file.path(out_dir, "diff_vs_n.pdf"), width = 10, height = 5,
       ggplot(diff_long, aes(n, diff)) + geom_point(aes(size = n_rhythmic)) +
         geom_hline(yintercept = 0, lty = 2) + facet_wrap(~component, scales = "free_y") +
         theme_minimal() +
         labs(x = "donors", y = "mean h2: rhythmic - non-rhythmic genes (Bonferroni)",
              size = "rhythmic genes"))

grp_long <- per_tissue |>
  filter(n_rhythmic > 0) |>
  transmute(tissue = reorder(tissue, n), n_rhythmic,
            `h2_mesor rhythmic` = h2_mes_rhythmic, `h2_mesor other` = h2_mes_other,
            `h2_rhy rhythmic` = h2_rhy_rhythmic, `h2_rhy other` = h2_rhy_other) |>
  pivot_longer(-c(tissue, n_rhythmic), names_to = c("component", "group"), names_sep = " ",
               values_to = "mean")
ggsave(file.path(out_dir, "mean_h2_by_group.pdf"), width = 10, height = 12,
       ggplot(grp_long, aes(mean, tissue, col = group)) + geom_point() +
         geom_vline(xintercept = 0, lty = 2) + facet_wrap(~component, scales = "free_x") +
         theme_minimal() + labs(x = "mean h2", y = "tissue (ordered by donors)"))

message("Wrote ", nrow(per_gene), " gene x tissue rows (", length(unique(per_gene$tissue)),
        " tissues) and plots to ", out_dir)
