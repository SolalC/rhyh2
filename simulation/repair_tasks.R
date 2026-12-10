# Repair scenario CSVs written by sim_rhythmic.R before commit fixing failed-fit rows.
# Replicates were appended one row at a time, but a failed fit had 15 columns
# and a successful one 26, so the header (taken from the first replicate) did not
# match every row. Each line is re-read by its field count with the right names.
# Originals are kept as <file>.bak.
#
# Usage (from simulation/): Rscript repair_tasks.R [--out=<folder>]

suppressPackageStartupMessages({ library(dplyr); library(purrr); library(readr) })
kv <- regmatches(commandArgs(TRUE), regexec("^--([^=]+)=(.*)$", commandArgs(TRUE)))
args <- setNames(map(kv, 3), map_chr(kv, 2))
out_dir <- args$out %||% "/scratch/user/uqschauq/rhyh2/wheeler2016/sim_rhythmic"

base <- c("scenario", "h2_mes", "h2_rhy", "A", "n_causal", "rep", "gene_id", "chr", "n_snps",
          "n_causal_used", "causal", "p_rhythm_expr")
fit  <- c("h2_mes_hat", "se_mes", "h2_rhy_hat", "se_rhy", "var_g1", "var_g2", "var_e", "vp",
          "logL", "lrt", "n")
tail_cols <- c("status", "reml_alg", "message")
cols_ok <- c(base, fit, tail_cols)        # 26
cols_failed <- c(base, tail_cols)         # 15
types <- cols(chr = "c", causal = "c", gene_id = "c", status = "c", message = "c", .default = "d")

files <- list.files(file.path(out_dir, "tasks"), "^scenario_\\d+\\.csv(\\.partial)?$", full.names = TRUE)
n_fixed <- 0
for (f in files) {
  lines <- read_lines(f)
  lines <- lines[!startsWith(lines, "scenario,")]               # header line(s)
  nf <- count.fields(textConnection(lines), sep = ",", quote = "\"")
  if (any(!nf %in% c(26, 15))) stop(f, ": unexpected field counts ", paste(unique(nf), collapse = ", "))
  parse <- \(l, nm) if (length(l)) read_csv(I(paste(l, collapse = "\n")), col_names = nm,
                                             col_types = types, na = "NA", progress = FALSE)
  d <- bind_rows(parse(lines[nf == 26], cols_ok), parse(lines[nf == 15], cols_failed)) |>
    select(all_of(cols_ok)) |> arrange(rep)
  header_ok <- identical(strsplit(read_lines(f, n_max = 1), ",")[[1]], cols_ok)
  if (header_ok && all(nf == 26)) next                           # already consistent
  file.copy(f, paste0(f, ".bak"), overwrite = FALSE)
  write_csv(d, f, na = "NA")
  n_fixed <- n_fixed + 1
  message(basename(f), ": ", sum(nf == 26), " ok + ", sum(nf == 15), " failed rows rewritten")
}
message(n_fixed, " of ", length(files), " files repaired")
