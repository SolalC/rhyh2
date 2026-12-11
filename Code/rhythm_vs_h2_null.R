# Is the lower h2_rhy of strongly rhythmic genes genetic, or produced by the method?
#
# Repeats rhythm_vs_h2.R's threshold curves (mean h2_rhy of rhythmic vs other
# genes, by expression-rhythm p threshold) on GCTA fits of genotype-permuted
# data, keeping each gene's observed expression-rhythm call. Permutation (step
# 03 --perm-seed) shuffles genotype labels within tissue; expression, covariates
# (PEER, sex, cos/sin of phase) and phase stay together. So true h2_rhy = 0 for
# every gene, while the population rhythm, the phase estimates, the PEER factors
# and the expression transformation are all kept. If the permuted curves also
# dip for strongly rhythmic genes, the dip comes from the method, not genetics.
# Also tests the rhythmic - other difference pooled over tissues
# (within tissue, robust SE) at each threshold, observed and permuted.
#
# Two modes (from Code/, after the rhythm_vs_h2.R --tissue-index tasks):
#   Rscript rhythm_vs_h2_null.R --genes=1
#       writes summary/rhythm_vs_h2/perm_genes.txt: genes with expression-rhythm
#       p < 1e-3 in any tissue, plus a random 10% of the others (seed SEED).
#       Then run steps 03-04 with RHYH2_CONFIG=config_perm_rhythm.R and PERM_SEED=<n>.
#   Rscript rhythm_vs_h2_null.R
#       reads every results/<label>/perm<n>/chunk_*.tsv of the GCTA rhythmic run
#       (label from RHYH2_CONFIG, so use config_perm_rhythm.R here too) and the
#       observed GCTA fits (per_gene_h2.tsv.gz, as rhythm_vs_h2.R); writes to summary/rhythm_vs_h2/:
#         null_per_gene.csv          per gene x tissue x source
#         null_by_threshold.csv      mean h2_rhy and h2_mesor by group, threshold, source
#         null_pooled_difference.csv rhythmic - other within tissue, pooled, by threshold and source;
#                                    SD of h2_rhy for rhythmic and other genes
#         null_threshold_curves.pdf  page 1: pooled differences; then one page per tissue
# Fits kept as in rhythm_vs_h2.R: unconstrained, status ok, h2_rhy present.
# Summaries only: no donor-level data.

source(file.path("R", "functions.R"))
load_config()
suppressPackageStartupMessages(library(ggplot2))
args <- parse_args()
rvh <- file.path(OUT_DIR, "summary", "rhythm_vs_h2")
# observed GCTA fits (as rhythm_vs_h2.R: env GCTA_SUMMARY, default the observed
# peer_rhythm GCTA run) joined with the expression rhythm tests (tissues/*.csv)
gcta_file <- Sys.getenv("GCTA_SUMMARY", unset = file.path(
  OUT_DIR, "summary", "local_rhythmic", "peer_rhythm", "observed", "per_gene_h2.tsv.gz"))
rt_files <- list.files(file.path(rvh, "tissues"), "\\.csv$", full.names = TRUE)
if (!length(rt_files)) stop("No rhythm tests in ", file.path(rvh, "tissues"), ": run rhythm_vs_h2.R --tissue-index first")
rt <- map(rt_files, \(f) read_csv(f, show_col_types = FALSE, progress = FALSE, col_select = c(tissue, gene_id, p_lrt))) |>
  list_rbind()
obs <- read_tsv(gcta_file, progress = FALSE, col_select = any_of(c("tissue", "mode", "gene_id", "status", "h2_local", "h2_rhy", "lrt")),
                col_types = cols(tissue = "c", mode = "c", gene_id = "c", status = "c", .default = "d")) |>
  filter(mode == "unconstrained", status == "ok", !is.na(h2_rhy), !is.na(lrt)) |>
  inner_join(rename(rt, p_lrt_expr = p_lrt), by = c("tissue", "gene_id")) |>
  select(tissue, gene_id, h2_rhy, h2_local, p_lrt_expr)
message("Observed: ", nrow(obs), " GCTA fits with a rhythm test, ", n_distinct(obs$tissue), " tissues (", gcta_file, ")")

# ---- gene list for the permutation run ----------------------------------------
if (!is.null(args$genes)) {
  rhythmic <- obs |> filter(p_lrt_expr < 1e-3) |> distinct(gene_id) |> pull()
  others <- setdiff(unique(obs$gene_id), rhythmic)
  set.seed(SEED)
  keep <- c(rhythmic, sample(others, round(0.1 * length(others))))
  write_lines(sort(keep), file.path(rvh, "perm_genes.txt"))
  n_fits <- obs |> filter(gene_id %in% keep) |> nrow()
  message("Wrote ", file.path(rvh, "perm_genes.txt"), ": ", length(rhythmic), " genes rhythmic (p < 1e-3) in >= 1 tissue + ",
          length(keep) - length(rhythmic), " others = ", length(keep), " genes (", n_fits, " gene x tissue fits; observed run: ",
          nrow(obs), ")")
  quit(save = "no")
}

# ---- permuted fits ---------------------------------------------------------------
perm_root <- file.path(OUT_DIR, "results", dirname(run_label(1)))   # results/<model>/<cov source>[/<engine>]
perm_dirs <- list.dirs(perm_root, recursive = FALSE)
perm_dirs <- perm_dirs[grepl("/perm\\d+$", perm_dirs) & dir.exists(perm_dirs)]
if (!length(perm_dirs)) message("No perm<n> results in ", perm_root,
                                ": observed curves and pooled test only")
perm <- map(perm_dirs, \(d) {
  files <- list.files(d, "^chunk_\\d+\\.tsv$", full.names = TRUE)
  message(basename(d), ": ", length(files), " chunks")
  map(files, \(f) read_tsv(f, progress = FALSE, col_select = any_of(c("tissue", "mode", "gene_id", "status", "h2_local", "h2_rhy")),
                           col_types = cols(tissue = "c", mode = "c", gene_id = "c", status = "c", .default = "d"))) |>
    list_rbind() |>
    mutate(source = paste("permuted,", basename(d)))
}) |> list_rbind(ptype = tibble(tissue = character(), mode = character(), gene_id = character(), status = character(),
                                h2_local = double(), h2_rhy = double(), source = character()))
if (nrow(perm)) print(as.data.frame(count(perm, source, ok = status == "ok" & mode == "unconstrained" & !is.na(h2_rhy))))
perm <- perm |> filter(mode == "unconstrained", status == "ok", !is.na(h2_rhy)) |> select(source, tissue, gene_id, h2_rhy, h2_local)

calls <- select(obs, tissue, gene_id, p_lrt_expr)
per_gene <- bind_rows(
  obs |> transmute(source = "observed", tissue, gene_id, h2_rhy, h2_local),
  perm,
  if (n_distinct(perm$source) > 1)
    perm |> group_by(tissue, gene_id) |> summarise(h2_rhy = mean(h2_rhy), h2_local = mean(h2_local), .groups = "drop") |>
      mutate(source = "permuted, mean over seeds")) |>
  inner_join(calls, by = c("tissue", "gene_id"))
# the observed curve on the permuted genes only, so observed and permuted compare like with like
if (nrow(perm)) per_gene <- bind_rows(per_gene, per_gene |> filter(source == "observed") |>
                        semi_join(perm, by = c("tissue", "gene_id")) |> mutate(source = "observed, permuted genes"))
write_csv(per_gene, file.path(rvh, "null_per_gene.csv"))

# ---- threshold curves --------------------------------------------------------
by_thr <- per_gene |>
  group_by(source, tissue) |>
  group_modify(\(d, key) {
    thr <- sort(unique(c(0.05 / nrow(d), 1e-5, 1e-4, 1e-3, 0.01, 0.05, 0.1, 0.2)))
    map(thr, \(a) d |>
          mutate(rhythmic = p_lrt_expr < a) |>
          group_by(rhythmic) |>
          summarise(n_genes = n(), mean_h2_rhy = mean(h2_rhy), se_rhy = sd(h2_rhy) / sqrt(n()),
                    mean_h2_mes = mean(h2_local), se_mes = sd(h2_local) / sqrt(n()), .groups = "drop") |>
          mutate(threshold = a, bonferroni = a == 0.05 / nrow(d), .before = 1)) |>
      list_rbind()
  }) |>
  ungroup()
write_csv(by_thr, file.path(rvh, "null_by_threshold.csv"))

# rhythmic - other, pooled over tissues: OLS of h2_rhy on the rhythmic indicator
# with tissue fixed effects (each tissue compared with itself), computed within
# tissue (h2_rhy and the indicator centred per tissue), with a
# heteroscedasticity-robust (HC1) SE. Small rhythmic groups get no weight of
# their own SD, so a group of 3 genes with similar values cannot dominate.
# Genes share donors and phases within a tissue, so the SE is still optimistic.
# sd_rhythmic / sd_other: SD of h2_rhy around its tissue x group mean; a larger
# SD for rhythmic genes means their estimates are noisier.
lev_num <- c(1e-5, 1e-4, 1e-3, 0.01, 0.05, 0.1, 0.2)
lev <- c("Bonferroni", formatC(lev_num, format = "g"))
pg <- per_gene |> group_by(source, tissue) |> mutate(bonf = 0.05 / n()) |> ungroup()
pooled <- map(lev, \(lv) {
  pg |>
    mutate(rhythmic = p_lrt_expr < if (lv == "Bonferroni") bonf else as.numeric(lv)) |>
    group_by(source, tissue) |>
    filter(any(rhythmic), any(!rhythmic)) |>
    mutate(r = rhythmic - mean(rhythmic), h = h2_rhy - mean(h2_rhy)) |>
    group_by(source, tissue, rhythmic) |>
    mutate(dev = h2_rhy - mean(h2_rhy)) |>
    group_by(source) |>
    summarise(level = lv, n_tissues = n_distinct(tissue), n_rhythmic = sum(rhythmic), n_genes = n(),
              diff = sum(r * h) / sum(r^2),
              se = sqrt(sum(r^2 * (h - diff * r)^2) / sum(r^2)^2 * n() / (n() - n_tissues - 1)),
              sd_rhythmic = sqrt(mean(dev[rhythmic]^2)), sd_other = sqrt(mean(dev[!rhythmic]^2)),
              .groups = "drop")
}) |>
  list_rbind() |>
  mutate(z = diff / se, p = 2 * pnorm(-abs(z)), level = factor(level, lev)) |>
  arrange(source, level)
write_csv(pooled, file.path(rvh, "null_pooled_difference.csv"))
print(as.data.frame(select(pooled, source, level, n_tissues, n_rhythmic, diff, se, p, sd_rhythmic, sd_other)), digits = 3)

# ---- plots ---------------------------------------------------------------------
pdf(file.path(rvh, "null_threshold_curves.pdf"), width = 12, height = 6)
print(ggplot(pooled, aes(level, diff, colour = source, group = source)) +
        geom_hline(yintercept = 0, linetype = "dashed") +
        geom_pointrange(aes(ymin = diff - se, ymax = diff + se),
                        position = position_dodge(width = 0.6)) +
        labs(x = "expression rhythm threshold", y = "h2_rhy: rhythmic - other genes\n(within tissue, pooled; +- robust SE)",
             title = "Rhythmic minus other genes: observed and genotype-permuted GCTA fits") +
        theme_minimal(base_size = 12) + theme(legend.position = "top", legend.title = element_blank()))
for (t in sort(unique(by_thr$tissue))) {
  d <- by_thr |> filter(tissue == t) |>
    mutate(level = factor(if_else(bonferroni, "Bonferroni", formatC(threshold, format = "g")), lev))
  print(ggplot(d, aes(level, mean_h2_rhy, colour = rhythmic, group = rhythmic)) +
          geom_hline(yintercept = 0, linetype = "dashed") +
          geom_pointrange(aes(ymin = mean_h2_rhy - se_rhy, ymax = mean_h2_rhy + se_rhy)) + geom_line() +
          geom_text(data = filter(d, rhythmic), aes(label = n_genes), vjust = -1.2, size = 2.5, show.legend = FALSE) +
          facet_wrap(~source, nrow = 1, scales = "free_y") +
          labs(x = "expression rhythm threshold", y = "mean h2_rhy (+- SE)", title = t, caption = "numbers: rhythmic genes") +
          theme_minimal(base_size = 10) + theme(axis.text.x = element_text(angle = 90, hjust = 1)))
}
invisible(dev.off())
message("Wrote ", file.path(rvh, "null_threshold_curves.pdf"))
