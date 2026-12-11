# Config for the GCTA genotype-permutation null of the rhythmic model, used by
# rhythm_vs_h2_null.R: config.R, then GCTA (not MPH), unconstrained fits only,
# and the gene list written by `Rscript rhythm_vs_h2_null.R --genes=1` instead of
# a random PERM_GENE_FRACTION. Select it with
#   export RHYH2_CONFIG=<Code folder>/config_perm_rhythm.R
# before submitting steps 03-05 with PERM_SEED=<n>. Results go to the
# local_rhythmic/<cov source>/perm<n> label, next to the observed GCTA run.
source(file.path(code_dir(), "config.R"), local = globalenv())
REML_ENGINE    <- "gcta"
REML_MODES     <- "unconstrained"
PERM_GENE_LIST <- file.path(OUT_DIR, "summary", "rhythm_vs_h2", "perm_genes.txt")
