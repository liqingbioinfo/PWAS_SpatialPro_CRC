#!/usr/bin/env Rscript
# =============================================================================
# 3_pwas_db.R -- collect the per-chromosome stage-2 output into one SPrediXcan
#                prediction-model DB.
#
# Writes, in PWAS$output_dir:
#   <prefix>_model_summaries.csv   all chromosomes, one row per protein
#   <prefix>_cov.txt.gz            GENE RSID1 RSID2 VALUE
#   <prefix>.db                    SQLite with tables "extra" and "weights"
#
# Usage
#   Rscript 3_pwas_db.R --config config/pwas.example.yaml
# MODEL SELECTION. A protein model enters the DB -- and therefore the
# SPrediXcan association -- only when its CROSS-VALIDATED COEFFICIENT OF
# DETERMINATION exceeds the threshold: R2_global > 0.01 by default. Config key
# and flag are named after the column they act on:
#   PWAS$model_filter$min_R2_global   config threshold (0.01 by default)
#   --min-r2-global <x>               overrides it; "off" keeps every model
#   Rscript 3_pwas_db.R --config $CFG                       # R2_global > 0.01
#   Rscript 3_pwas_db.R --config $CFG --min-r2-global 0.05
#   Rscript 3_pwas_db.R --config $CFG --min-r2-global off
# Two further filters are opt-in and inclusive (>= / <=), on the
# correlation-based statistics MetaXcan/PredictDB report:
#   --min-pred-perf-r2 0.01     pred_perf_R2 (= cor(y, yhat)^2) >= 0.01
#   --max-pred-perf-pval 0.05   pred_perf_pval <= 0.05
#
# Adapted from src/twas_example/WeightsSummaryToDB.R. The schema is unchanged
# (extra: gene, genename, pred.perf.r2, pred.perf.pval, pred.perf.qval,
# n.snps.in.model, R2_global, r_squared_global, r.global; weights: rsid, gene,
# weight, ref_allele, eff_allele), so SPrediXcan reads it as-is. What is new:
# the cell-type argument is gone, n_samples is carried through when stage 2
# wrote it, and the model filters below can drop weak models at DB build time.
# =============================================================================

suppressPackageStartupMessages({
  library(yaml)
  library(data.table)
  library(dplyr)
  library(DBI)
  library(RSQLite)
})

script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (!length(f)) return(getwd())
  dirname(normalizePath(sub("^--file=", "", f[1]), mustWork = FALSE))
}

parse_args <- function(argv) {
  # Flags are named after the model-summary columns they act on.
  out <- list(config = NULL, min_R2_global = NA_real_, R2_global_given = FALSE,
              min_pred_perf_R2 = NA_real_, max_pred_perf_pval = NA_real_)
  i <- 1L
  while (i <= length(argv)) {
    a <- argv[[i]]
    if (a == "--config") { out$config <- argv[[i + 1L]]; i <- i + 2L }
    else if (a == "--min-r2-global") {
      # Any non-numeric value (e.g. "off", "none") disables the filter.
      out$min_R2_global <- suppressWarnings(as.numeric(argv[[i + 1L]]))
      out$R2_global_given <- TRUE
      i <- i + 2L
    }
    else if (a == "--min-pred-perf-r2") {
      out$min_pred_perf_R2 <- suppressWarnings(as.numeric(argv[[i + 1L]])); i <- i + 2L
    }
    else if (a == "--max-pred-perf-pval") {
      out$max_pred_perf_pval <- suppressWarnings(as.numeric(argv[[i + 1L]])); i <- i + 2L
    }
    else if (a %in% c("--min-cv-r2", "--min-r2", "--max-pval")) {
      stop("flag ", a, " was renamed for consistency with the column names: ",
           "--min-cv-r2 -> --min-r2-global, --min-r2 -> --min-pred-perf-r2, ",
           "--max-pval -> --max-pred-perf-pval", call. = FALSE)
    }
    else stop("unknown argument: ", a, call. = FALSE)
  }
  out
}

opt <- parse_args(commandArgs(trailingOnly = TRUE))
SRC <- script_dir()
source(file.path(SRC, "pwas_funcs.R"))

if (is.null(opt$config)) die("pass the config with --config PATH (template: config/pwas.example.yaml)")
if (!file.exists(opt$config)) die("config not found: ", opt$config)

cfg <- yaml::read_yaml(opt$config)
remap <- cfg$PATH_REMAP %||% list()
P <- cfg$PWAS %||% die("the cohort config has no PWAS block: ", opt$config)

prefix <- P$model_prefix %||% die("PWAS$model_prefix is required")
output_dir <- resolve_path(P$output_dir %||% die("PWAS$output_dir is required"), remap)
chroms <- as.character(P$chromosomes %||% cfg$CHROMS)

# Default model selection: cross-validated coefficient of determination > 0.01.
if (!is.null(cfg_get(cfg, c("PWAS", "model_filter", "min_cv_r2")))) {
  die("PWAS$model_filter$min_cv_r2 was renamed to min_R2_global, after the ",
      "column it is compared against. Update ", opt$config)
}
min_R2_global <- if (isTRUE(opt$R2_global_given)) {
  opt$min_R2_global
} else {
  suppressWarnings(as.numeric(
    cfg_get(cfg, c("PWAS", "model_filter", "min_R2_global"), 0.01)))
}

cat("Config       :", normalizePath(opt$config, mustWork = FALSE), "\n")
cat("Model prefix :", prefix, "\n")
cat("Input/output :", output_dir, "\n")
cat("Chromosomes  :", paste(chroms, collapse = ","), "\n")

#' Tab/space-tolerant reader for the append-mode stage-2 text output: keeps only
#' rows with exactly the expected field count.
read_strict <- function(path, n_fields) {
  if (!file.exists(path)) {
    cat("  missing ->", path, "\n")
    return(NULL)
  }
  lines <- readLines(path, warn = FALSE)
  parts <- strsplit(gsub("[ \t]+", "\t", lines), "\t")
  ok <- parts[vapply(parts, length, integer(1)) == n_fields]
  if (!length(ok)) {
    cat("  no valid", n_fields, "field rows ->", path, "\n")
    return(NULL)
  }
  as.data.frame(
    fread(input = paste(vapply(ok, paste, character(1), collapse = "\t"), collapse = "\n")),
    stringsAsFactors = FALSE
  )
}

# ------------------------------------------------------------- summaries ----
required_summary <- c("gene", "gene_name", "pred_perf_R2", "pred_perf_pval",
                      "n_snps_in_model", "R2_global", "r_squared_global")

# A chromosome pilot must never replace a complete M2 database.
if (identical(P$trainer, "2_xwas_models_covar.R")) {
  for (ch in chroms) {
    files <- file.path(output_dir, paste0(prefix, "_chr", ch, "_",
                       c("model_summaries", "weights", "covariances"), ".txt"))
    missing <- files[!file.exists(files) | file.size(files) == 0]
    if (length(missing)) die("Missing or empty chromosome output: ", missing[1])
  }
}

summaries <- NULL
cat("\n-- model summaries --\n")
for (ch in chroms) {
  f <- file.path(output_dir, paste0(prefix, "_chr", ch, "_model_summaries.txt"))
  if (!file.exists(f)) { cat("  missing ->", f, "\n"); next }
  d <- as.data.frame(fread(f, check.names = FALSE), stringsAsFactors = FALSE)
  miss <- setdiff(required_summary, names(d))
  if (length(miss)) {
    die("chr", ch, " summary lacks column(s): ", paste(miss, collapse = ", "),
        "\nFile: ", f, "\nObserved: ", paste(names(d), collapse = ", "))
  }
  keep <- intersect(c(required_summary, "n_samples",
                      "cv_R2_centred_avg", "cv_R2_centred_sd"), names(d))
  summaries <- rbind(summaries, d[, keep, drop = FALSE])
}
if (is.null(summaries) || !nrow(summaries)) {
  die("no model-summary rows collected from ", output_dir)
}

for (nm in setdiff(names(summaries), c("gene", "gene_name"))) {
  summaries[[nm]] <- suppressWarnings(as.numeric(summaries[[nm]]))
}
summaries$gene <- as.character(summaries$gene)
summaries$gene_name <- as.character(summaries$gene_name)

n_all <- nrow(summaries)
summaries <- summaries[is.finite(summaries$r_squared_global), , drop = FALSE]
cat("Rows with a fitted model  :", nrow(summaries), "/", n_all, "\n")

if (is.finite(opt$min_pred_perf_R2)) {
  before <- nrow(summaries)
  summaries <- summaries[is.finite(summaries$pred_perf_R2) &
                           summaries$pred_perf_R2 >= opt$min_pred_perf_R2, , drop = FALSE]
  cat("pred_perf_R2 >=", opt$min_pred_perf_R2, "       :", nrow(summaries), "/", before,
      "models kept (cor(y,yhat)^2)\n")
}
if (is.finite(min_R2_global)) {
  # R2_global = 1 - sum((y-yhat)^2)/sum((y-mean(y))^2) over the held-out
  # predictions: the CROSS-VALIDATED COEFFICIENT OF DETERMINATION. Unlike
  # pred_perf_R2 it is not refit on an intercept/slope, so it penalises
  # miscalibration and can be negative. Strictly greater than the threshold,
  # matching the usual "R2 > 0.01" model-selection rule.
  before <- nrow(summaries)
  summaries <- summaries[is.finite(summaries$R2_global) &
                           summaries$R2_global > min_R2_global, , drop = FALSE]
  cat("R2_global >", min_R2_global, "          :", nrow(summaries), "/", before,
      "models kept (cross-validated R2)\n")
} else {
  cat("R2_global filter          : disabled; every fitted model is kept\n")
}
if (is.finite(opt$max_pred_perf_pval)) {
  before <- nrow(summaries)
  summaries <- summaries[is.finite(summaries$pred_perf_pval) &
                           summaries$pred_perf_pval <= opt$max_pred_perf_pval, , drop = FALSE]
  cat("pred_perf_pval <=", opt$max_pred_perf_pval, "     :", nrow(summaries), "/", before,
      "models kept\n")
}
if (!nrow(summaries)) die("no models remain after filtering.")

# one row per gene: keep the best-predicting model (highest cross-validated correlation)
summaries <- summaries %>% arrange(desc(r_squared_global)) %>% distinct(gene, .keep_all = TRUE)

extra <- summaries %>%
  transmute(
    gene = gene,
    genename = gene_name,
    pred.perf.r2 = pred_perf_R2,
    pred.perf.pval = pred_perf_pval,
    # The chromosome summaries carry no q-value; the TWAS example kept
    # pred.perf.qval as a copy of the p-value and that is preserved here so
    # SPrediXcan output does not change meaning between the two pipelines.
    pred.perf.qval = pred_perf_pval,
    n.snps.in.model = n_snps_in_model,
    R2_global = R2_global,
    r_squared_global = r_squared_global,
    r.global = r_squared_global
  )
if ("n_samples" %in% names(summaries)) extra$n_samples <- summaries$n_samples
for (nm in c("cv_R2_centred_avg", "cv_R2_centred_sd")) {
  if (nm %in% names(summaries)) extra[[nm]] <- summaries[[nm]]
}

summary_csv <- file.path(output_dir, paste0(prefix, "_model_summaries.csv"))
fwrite(extra, summary_csv, row.names = FALSE, col.names = TRUE)

# --------------------------------------------------------------- weights ----
cat("\n-- weights --\n")
weights <- NULL
for (ch in chroms) {
  f <- file.path(output_dir, paste0(prefix, "_chr", ch, "_weights.txt"))
  d <- read_strict(f, 6)
  if (is.null(d)) next
  need <- c("gene_id", "rsid", "varID", "ref", "effect", "beta")
  miss <- setdiff(need, names(d))
  if (length(miss)) {
    die("chr", ch, " weights lack column(s): ", paste(miss, collapse = ", "), "\nFile: ", f)
  }
  weights <- rbind(weights, d[, c("rsid", "gene_id", "beta", "ref", "effect"), drop = FALSE])
}
if (is.null(weights) || !nrow(weights)) die("no model-weight rows collected from ", output_dir)

weights <- weights %>%
  transmute(
    rsid = as.character(rsid),
    gene = as.character(gene_id),
    weight = suppressWarnings(as.numeric(beta)),
    ref_allele = toupper(as.character(ref)),
    eff_allele = toupper(as.character(effect))
  ) %>%
  filter(!is.na(weight))

bad <- is.na(weights$ref_allele) | is.na(weights$eff_allele) |
  weights$ref_allele == "" | weights$eff_allele == "" |
  weights$ref_allele == weights$eff_allele
if (any(bad)) die("invalid ref/effect alleles in ", sum(bad), " weight row(s).")

# weight is fitted on the dosage of eff_allele, which is exactly what
# SPrediXcan assumes.
weights <- weights %>% distinct(gene, rsid, .keep_all = TRUE)
weights <- weights[weights$gene %in% extra$gene, , drop = FALSE]
cat("Weight rows               :", nrow(weights), "for",
    length(unique(weights$gene)), "proteins\n")
if (!nrow(weights)) die("no weight rows remain for the retained models.")

# ------------------------------------------------------------ covariances ---
cat("\n-- covariances --\n")
covars <- NULL
for (ch in chroms) {
  f <- file.path(output_dir, paste0(prefix, "_chr", ch, "_covariances.txt"))
  d <- read_strict(f, 4)
  if (is.null(d)) next
  need <- c("gene_id", "rsid1", "rsid2", "corvarianceValues")
  miss <- setdiff(need, names(d))
  if (length(miss)) {
    die("chr", ch, " covariances lack column(s): ", paste(miss, collapse = ", "), "\nFile: ", f)
  }
  covars <- rbind(covars, d[, need, drop = FALSE])
}
if (is.null(covars) || !nrow(covars)) die("no covariance rows collected from ", output_dir)

covars <- covars %>%
  transmute(GENE = as.character(gene_id), RSID1 = as.character(rsid1),
            RSID2 = as.character(rsid2), VALUE = suppressWarnings(as.numeric(corvarianceValues))) %>%
  filter(!is.na(VALUE)) %>%
  distinct(GENE, RSID1, RSID2, .keep_all = TRUE)
covars <- covars[covars$GENE %in% extra$gene, , drop = FALSE]
cat("Covariance rows           :", nrow(covars), "\n")

# SPrediXcan reads the covariance gzipped. fwrite compresses in-process, so no
# external gzip binary is required (the TWAS example shelled out to gzip).
cov_file <- file.path(output_dir, paste0(prefix, "_cov.txt"))
cov_gz <- paste0(cov_file, ".gz")
for (f in c(cov_file, cov_gz)) if (file.exists(f)) file.remove(f)
gz_ok <- tryCatch({
  fwrite(covars, cov_gz, sep = " ", row.names = FALSE, col.names = TRUE,
         compress = "gzip")
  TRUE
}, error = function(e) FALSE)
if (!gz_ok) {
  # Older data.table without compress=: write plain and gzip externally.
  fwrite(covars, cov_file, sep = " ", row.names = FALSE, col.names = TRUE)
  if (system2("gzip", c("-f", cov_file)) != 0L || !file.exists(cov_gz)) {
    die("could not gzip the covariance file: ", cov_file)
  }
}

# ------------------------------------------------------------------- DB -----
dbfile <- file.path(output_dir, paste0(prefix, ".db"))
if (file.exists(dbfile)) file.remove(dbfile)
db <- dbConnect(SQLite(), dbname = dbfile)
dbWriteTable(db, "extra", as.data.frame(extra), row.names = FALSE)
dbWriteTable(db, "weights", as.data.frame(weights), row.names = FALSE)

extra_fields <- dbListFields(db, "extra")
dbDisconnect(db)

missing_fields <- setdiff(c("R2_global", "r_squared_global"), extra_fields)
if (length(missing_fields)) {
  die("DB extra table is missing field(s): ", paste(missing_fields, collapse = ", "))
}

cat("\n==============================================================\n")
cat("extra fields :", paste(extra_fields, collapse = ", "), "\n")
cat("models in DB :", nrow(extra), "\n")
cat("summary csv  :", summary_csv, "\n")
cat("covariance   :", paste0(cov_file, ".gz"), "\n")
cat("model DB     :", dbfile, "\n")
cat("==============================================================\n")
