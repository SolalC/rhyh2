# Config for the rhythmic model with the covariates of the GTEx QTL analysis
# (as in the cd-eQTL paper): donor sex, WGS platform (HiSeq 2000 or HiSeq X),
# WGS library construction protocol (PCR-based or PCR-free), 10 PEER factors and
# 5 genotype PCs, plus cos and sin of the phase as fixed effects.
#   The 10 PEER factors are re-estimated per tissue with cos and sin of the phase
# as known covariates (step 00), in their own folder: a 10-factor fit is not the
# first 10 factors of the 15-factor one, and step 00 skips tissues already done.
#   GCTA, unconstrained fits only. Results go to the label
# local_rhythmic/peer_rhythm_qtlcov/observed; genotypes, GRMs and genes are shared
# with the other runs. Select it for every step with
#   sbatch --export=ALL,RHYH2_CONFIG=<Code folder>/config_qtlcov.R <script>.slurm
# (also read by peer/run_peer.R under PEER's R 3.4, so base R only here).
cfg <- Sys.getenv("RHYH2_CONFIG")
if (!nzchar(cfg)) stop("Set RHYH2_CONFIG to the path of config_qtlcov.R")
source(file.path(dirname(normalizePath(cfg)), "config.R"), local = globalenv())

MODEL          <- "local_rhythmic"
COV_SOURCE     <- "peer_rhythm"
COV_LABEL      <- "peer_rhythm_qtlcov"
N_FACTORS      <- 10
PEER_N_FACTORS <- 10
PEER_COV_DIR   <- file.path(OUT_DIR, "peer_rhythm_n10")
N_GENO_PCS     <- 5
USE_SEX        <- TRUE
TECH_COVS      <- c("platform", "pcr")    # row names in the GTEx covariate files
REML_ENGINE    <- "gcta"
REML_MODES     <- "unconstrained"
