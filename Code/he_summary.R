# Tissue means of the step 04c Haseman-Elston estimates: observed vs genotype
# shuffles, and vs GCTA REML (step 04) on the same genes.
#
#   Rscript he_summary.R [--perm-seed=<n>]
# Reads results/<label>/he/chunk_*.tsv (label from RHYH2_CONFIG; use the config of
# the GCTA run, e.g. config_perm_rhythm.R) and the GCTA fits (env GCTA_SUMMARY,
# default summary/<label>/per_gene_h2.tsv.gz; unconstrained, status ok).
# Writes to summary/<label>/he/:
#   he_tissue_means.csv  per tissue: mean h2_rhy and h2_mesor, HE observed, HE
#                        shuffled (mean over shuffles), observed - shuffled
#                        (paired by gene, SE across genes), GCTA on its converged
#                        fits, HE on the same genes, % of fits GCTA did not converge
#   he_pooled.csv        the same, averaged over tissues (each tissue weight 1)
#   he_tissue_means.pdf  tissue means against n donors: h2_rhy, then h2_mesor
# SEs treat genes within a tissue as independent; nearby genes share SNPs, so
# they are somewhat optimistic.

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "R", "functions.R"))
suppressPackageStartupMessages(library(ggplot2))
load_config()
args <- parse_args()
perm_seed <- if (is.null(args$`perm-seed`)) NA else as.integer(args$`perm-seed`)
label <- run_label(perm_seed)
p <- out_paths(OUT_DIR, label)
out_dir <- file.path(p$summary, "he")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

files <- list.files(file.path(p$results, "he"), "^chunk_\\d+\\.tsv$", full.names = TRUE)
if (length(files) == 0) stop("No step 04c chunks in ", file.path(p$results, "he"))
he <- map(files, \(f) read_tsv(f, progress = FALSE, show_col_types = FALSE,
                               col_select = c(tissue, gene_id, n, shuffle, h2_mes, h2_rhy))) |>
  list_rbind()
message(length(files), " chunks, ", sum(he$shuffle == 0), " gene x tissue fits, ",
        n_distinct(he$shuffle) - 1, " shuffles each, ", sum(is.na(he$h2_rhy)), " NA estimates")

per_gene <- he |>
  group_by(tissue, gene_id) |>
  summarise(n = n[1],
            obs_rhy = h2_rhy[shuffle == 0], obs_mes = h2_mes[shuffle == 0],
            shuf_rhy = mean(h2_rhy[shuffle > 0]), shuf_mes = mean(h2_mes[shuffle > 0]), .groups = "drop") |>
  filter(!is.na(obs_rhy), !is.na(shuf_rhy))

gcta_file <- Sys.getenv("GCTA_SUMMARY", unset = file.path(p$summary, "per_gene_h2.tsv.gz"))
if (file.exists(gcta_file)) {
  gcta <- read_tsv(gcta_file, progress = FALSE, show_col_types = FALSE,
                   col_select = any_of(c("tissue", "mode", "gene_id", "status", "h2_local", "h2_rhy"))) |>
    filter(mode == "unconstrained") |>
    transmute(tissue, gene_id, gcta_ok = status == "ok" & !is.na(h2_rhy),
              gcta_rhy = if_else(gcta_ok, h2_rhy, NA_real_), gcta_mes = if_else(gcta_ok, h2_local, NA_real_))
  per_gene <- left_join(per_gene, gcta, by = c("tissue", "gene_id"))
  message("GCTA fits: ", gcta_file, " (", sum(per_gene$gcta_ok, na.rm = TRUE), " converged on the HE genes)")
} else {
  message("No GCTA fits at ", gcta_file, ": HE only")
  per_gene <- mutate(per_gene, gcta_ok = NA, gcta_rhy = NA_real_, gcta_mes = NA_real_)
}

se <- \(x) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))
tissue_means <- per_gene |>
  group_by(tissue) |>
  summarise(n = n[1], n_genes = n(),
            he_rhy = mean(obs_rhy), se_he_rhy = se(obs_rhy),
            shuf_rhy = mean(shuf_rhy), diff_rhy = he_rhy - shuf_rhy, se_diff_rhy = se(obs_rhy - shuf_rhy),
            he_mes = mean(obs_mes), se_he_mes = se(obs_mes),
            shuf_mes = mean(shuf_mes), diff_mes = he_mes - shuf_mes, se_diff_mes = se(obs_mes - shuf_mes),
            pct_gcta_failed = 100 * mean(!gcta_ok, na.rm = TRUE),
            gcta_rhy = mean(gcta_rhy, na.rm = TRUE), he_rhy_gcta_ok = mean(obs_rhy[gcta_ok %in% TRUE]),
            gcta_mes = mean(gcta_mes, na.rm = TRUE), he_mes_gcta_ok = mean(obs_mes[gcta_ok %in% TRUE]),
            .groups = "drop") |>
  mutate(z_rhy = diff_rhy / se_diff_rhy, p_rhy = 2 * pnorm(-abs(z_rhy)),
         z_mes = diff_mes / se_diff_mes, p_mes = 2 * pnorm(-abs(z_mes))) |>
  arrange(n)
write_csv(tissue_means, file.path(out_dir, "he_tissue_means.csv"))

pooled <- tissue_means |>
  summarise(n_tissues = n(),
            across(c(he_rhy, shuf_rhy, diff_rhy, he_mes, shuf_mes, diff_mes,
                     gcta_rhy, he_rhy_gcta_ok, gcta_mes, he_mes_gcta_ok, pct_gcta_failed), \(x) mean(x, na.rm = TRUE)),
            se_diff_rhy = sqrt(sum(se_diff_rhy^2)) / n(), se_diff_mes = sqrt(sum(se_diff_mes^2)) / n()) |>
  mutate(z_rhy = diff_rhy / se_diff_rhy, z_mes = diff_mes / se_diff_mes)
write_csv(pooled, file.path(out_dir, "he_pooled.csv"))

cat("\nAveraged over tissues (each tissue weight 1):\n")
print(as.data.frame(pooled), digits = 3, row.names = FALSE)
cat("\nPer tissue, h2_rhy (HE observed, HE shuffled, difference and its z; GCTA converged vs HE on the same genes):\n")
print(as.data.frame(tissue_means |> select(tissue, n, n_genes, he_rhy, shuf_rhy, diff_rhy, z_rhy,
                                           pct_gcta_failed, gcta_rhy, he_rhy_gcta_ok)),
      digits = 2, row.names = FALSE)

# ---- figure -----------------------------------------------------------------
long <- tissue_means |>
  select(tissue, n, he_rhy, shuf_rhy, gcta_rhy, he_mes, shuf_mes, gcta_mes) |>
  pivot_longer(-c(tissue, n), names_to = c("source", "component"), names_sep = "_") |>
  mutate(source = factor(source, c("he", "shuf", "gcta"),
                         c("HE, observed (all genes)", "HE, genotype shuffled", "GCTA REML, converged fits")),
         component = factor(component, c("rhy", "mes"), c("h2_rhy", "h2_mesor")))
cols <- c("#2a6fb0", "#9aa5b1", "#d1603d")
pdf(file.path(out_dir, "he_tissue_means.pdf"), width = 7, height = 5)
for (cmp in levels(long$component)) {
  print(ggplot(filter(long, component == cmp, !is.na(value)), aes(n, value, colour = source)) +
          geom_hline(yintercept = 0, colour = "grey70") +
          geom_point(size = 1.8) +
          scale_x_log10() +
          scale_colour_manual(values = cols, name = NULL) +
          labs(x = "donors in tissue (log scale)", y = paste("tissue mean", cmp),
               title = paste("Tissue mean", cmp, "by estimator"),
               subtitle = "One point per tissue and estimator") +
          theme_bw() + theme(legend.position = "bottom"))
}
invisible(dev.off())
message("Wrote he_tissue_means.csv, he_pooled.csv and he_tissue_means.pdf to ", out_dir)
