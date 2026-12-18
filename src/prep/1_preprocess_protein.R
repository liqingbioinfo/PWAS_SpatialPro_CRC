#!/usr/bin/env Rscript
# =============================================================================
# 1_preprocess_protein.R -- VUMC colon protein (N323) expression preprocessing
#
# Replaces the 2025 ad-hoc Python notebook cells. Every input and output path
# is read from the YAML config; nothing is hard-coded here.
#
#   Step 1  keep Protein + sample columns, shorten protein IDs
#   Step 2  back-transform log2 intensities to the raw scale   (2^x)
#   Step 3  drop proteins with > max_missing_frac missing
#   Step 4  per-sample median normalisation, scaled to the largest median
#   Step 5  subset to the analysis cohort listed in the covariates file
#   Step 6  write raw-scale, log2 and (optional) inverse-normal matrices
#   Step 7  write a complete-case copy for PEER factor estimation
#
# Usage
#   Rscript src/prep/1_preprocess_protein.R [--config PATH] [--phenotype Pro]
#                                    [--no-int] [--dry-run]
#
# Defaults to src/config/config_crc_protein_vumc.yaml relative to the repo root.
# =============================================================================

suppressPackageStartupMessages({
  library(yaml)
  library(data.table)
})

# ------------------------------------------------------------------ helpers --

log_msg <- function(...) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), paste0(...)))
  flush.console()
}

die <- function(...) stop(paste0(...), call. = FALSE)

#' Rewrite a config path through PATH_REMAP (longest matching prefix wins).
#'
#' A rule is applied only if its replacement side is present on THIS
#' filesystem (the replacement itself, or the directory above it, exists).
#' That lets one config be shared between the cluster and a local machine:
#' off-machine rules simply do not fire and the native path is used.
resolve_path <- function(path, remap) {
  if (is.null(path) || is.null(remap) || length(remap) == 0L) return(path)
  keys <- names(remap)
  hit  <- keys[startsWith(path, keys)]
  while (length(hit) > 0L) {
    key <- hit[which.max(nchar(hit))]
    new <- file.path.norm(paste0(remap[[key]], substring(path, nchar(key) + 1L)))
    if (file.exists(remap[[key]]) || dir.exists(dirname(new))) return(new)
    hit <- setdiff(hit, key)          # replacement not on this machine, try next
  }
  path
}

file.path.norm <- function(p) gsub("//+", "/", gsub("\\\\", "/", p))

#' Protein ID "sp|A0A024RBG1|NUD4B_HUMAN" -> "NUD4B".
#' Falls back to the original string if the ID does not have `field` parts.
shorten_protein_id <- function(x, field = 3L) {
  parts <- strsplit(x, "|", fixed = TRUE)
  vapply(seq_along(parts), function(i) {
    p <- parts[[i]]
    if (length(p) < field) return(x[i])
    sub("_.*$", "", p[field])
  }, character(1))
}

#' Rank-based inverse normal transform of one vector, NAs kept as NA.
#' Ties get their average rank; qnorm(rank / (n + 1)) as in scipy's recipe.
int_vector <- function(x) {
  ok <- !is.na(x)
  n  <- sum(ok)
  if (n == 0L) return(x)
  x[ok] <- qnorm(rank(x[ok], ties.method = "average") / (n + 1))
  x
}

#' Produce a matrix with no missing values, for tools that cannot accept NA
#' (PEER being the motivating case: the Nature Protocols protocol states that
#' missing data are not supported and must be dropped or imputed).
#'
#' Only "complete_proteins" is supported -- keep proteins observed in every
#' sample. Imputation is deliberately NOT offered: this project estimates PEER
#' factors on the complete subset and then residualises all proteins by
#' per-protein OLS on their observed samples (M2/03 3_xwas_models_covar.R), so
#' no value is ever fabricated.
#'
#' Returns list(mat, note); mat is proteins x samples with Protein in column 1.
make_complete <- function(dt, samp, strategy) {
  if (!identical(strategy, "complete_proteins"))
    die("PREPROCESS$complete_strategy must be complete_proteins or none ",
        "(imputation is not supported in this pipeline)")
  n_before <- nrow(dt)
  keep <- rowSums(is.na(as.matrix(dt[, samp, with = FALSE]))) == 0L
  if (!any(keep)) die("no protein is complete across all samples")
  list(mat  = dt[keep],
       note = sprintf("complete_proteins: kept %d of %d proteins (%.1f%%), no values imputed",
                      sum(keep), n_before, 100 * mean(keep)))
}

# --------------------------------------------------------------------- args --

parse_args <- function(argv) {
  out <- list(config = NULL, phenotype = "Pro", no_int = FALSE, dry_run = FALSE)
  i <- 1L
  while (i <= length(argv)) {
    a <- argv[[i]]
    if (a == "--config")         { out$config    <- argv[[i + 1L]]; i <- i + 2L }
    else if (a == "--phenotype") { out$phenotype <- argv[[i + 1L]]; i <- i + 2L }
    else if (a == "--no-int")    { out$no_int    <- TRUE;           i <- i + 1L }
    else if (a == "--dry-run")   { out$dry_run   <- TRUE;           i <- i + 1L }
    else die("unknown argument: ", a)
  }
  out
}

#' Built-in PREPROCESS defaults. A config with no PREPROCESS block (or a
#' partial one) runs on these; the effective values are always logged.
preprocess_defaults <- function() list(
  sample_col_patterns  = c("TX", "Vandy"),
  input_is_log2        = TRUE,
  max_missing_frac     = 0.5,
  missing_filter_scope = "all_samples",
  missing_comparison   = "ge",   # matches the 2025 Python pipeline
  protein_id_field     = 3L,
  run_int              = FALSE,   # no INT anywhere in this pipeline; opt in per cohort
  int_transpose        = TRUE,
  int_index_col_name   = "",
  complete_strategy    = "none"    # none | complete_proteins
)

#' Locate a config when --config was not given: look for config/*.yaml beside
#' the script, then one and two directories up (src/ may sit at the repo root
#' or inside a cohort folder).
default_config <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
  here <- if (length(f) == 1L) dirname(normalizePath(f, mustWork = FALSE)) else getwd()
  for (base in c(here, dirname(here), dirname(dirname(here)))) {
    hits <- Sys.glob(file.path(base, "config", "config_crc_protein_vumc.yaml"))
    if (length(hits) == 1L) return(hits)
    if (length(hits) > 1L)
      die("several configs under ", file.path(base, "config"),
          " - pass one with --config:\n  ", paste(hits, collapse = "\n  "))
  }
  die("no config found near ", here, "; pass one with --config PATH")
}

# --------------------------------------------------------------------- main --

main <- function(argv = commandArgs(trailingOnly = TRUE)) {

  opt <- parse_args(argv)
  cfg_path <- if (is.null(opt$config)) default_config() else opt$config
  if (!file.exists(cfg_path)) die("config not found: ", cfg_path)
  log_msg("config        : ", cfg_path)

  cfg   <- yaml::read_yaml(cfg_path)
  if (!is.list(cfg)) die("invalid YAML: expected a top-level mapping in ", cfg_path)
  log_msg("config sections: ", paste(names(cfg), collapse = ", "))
  remap <- cfg$PATH_REMAP

  # PREPROCESS is optional: start from the built-in defaults and let the
  # config override individual keys.
  pp <- preprocess_defaults()
  if (is.null(cfg$PREPROCESS)) {
    log_msg("NOTE: config has no PREPROCESS block - using built-in defaults")
  } else {
    if (!is.list(cfg$PREPROCESS)) die("PREPROCESS must be a YAML mapping")
    pp <- utils::modifyList(pp, cfg$PREPROCESS)
  }
  if (!is.numeric(pp$max_missing_frac) || length(pp$max_missing_frac) != 1L ||
      is.na(pp$max_missing_frac) || pp$max_missing_frac < 0 || pp$max_missing_frac > 1)
    die("PREPROCESS$max_missing_frac must be between 0 and 1")
  if (!pp$missing_filter_scope %in% c("cohort", "all_samples"))
    die("PREPROCESS$missing_filter_scope must be cohort or all_samples")
  if (!pp$missing_comparison %in% c("ge", "gt"))
    die("PREPROCESS$missing_comparison must be ge or gt")
  if (!(pp$complete_strategy %||% "none") %in% c("none", "complete_proteins"))
    die("PREPROCESS$complete_strategy must be none or complete_proteins")

  # Paths come from PREPROCESS, NOT from PHENOTYPES. In this project
  # PHENOTYPES$Pro$raw_file / $processed_file describe the DOWNSTREAM
  # PEER + tensorQTL stage (its raw_file is this script's log2 output), so
  # reusing those keys here would silently feed an already-normalised matrix
  # back through normalisation.
  in_file  <- resolve_path(pp$input_file, remap)
  cov_file <- resolve_path(pp$covariates_file %||% cfg$COVARIATES, remap)
  out_raw  <- resolve_path(pp$output_raw_file,  remap)
  out_log2 <- resolve_path(pp$output_log2_file, remap)
  out_int  <- resolve_path(pp$output_int_file,  remap)
  out_cplog2 <- resolve_path(pp$output_complete_log2_file, remap)
  out_cpint  <- resolve_path(pp$output_complete_int_file,  remap)
  run_int  <- isTRUE(pp$run_int) && !opt$no_int

  if (is.null(in_file))
    die("config has no PREPROCESS$input_file (the source annot_file.csv).\n",
        "       Note PHENOTYPES$Pro$raw_file is the DOWNSTREAM stage's input\n",
        "       (this script's log2 output) and must not be used here.")
  if (is.null(out_log2)) die("config has no PREPROCESS$output_log2_file")
  if (is.null(cov_file))
    die("config has neither PREPROCESS$covariates_file nor a top-level COVARIATES")

  log_msg("cohort        : ", cfg$COHORT)
  log_msg("input_file    : ", in_file)
  log_msg("covariates    : ", cov_file)
  par_keys <- setdiff(names(pp), c("input_file", "covariates_file",
                                   "output_raw_file", "output_log2_file", "output_int_file"))
  log_msg("parameters    : ", paste(sprintf("%s=%s", par_keys,
          vapply(pp[par_keys], function(v) paste(v, collapse = ","), character(1))),
          collapse = "  "))
  if (is.null(out_raw))
    log_msg("NOTE: no PREPROCESS$output_raw_file - raw-scale matrix will not be written")
  if (run_int && is.null(out_int))
    log_msg("NOTE: no PREPROCESS$output_int_file - INT matrix will not be written")
  if (!identical(pp$complete_strategy %||% "none", "none") &&
      is.null(out_cplog2) && is.null(out_cpint))
    log_msg("NOTE: complete_strategy is set but neither output_complete_log2_file",
            " nor output_complete_int_file is configured - nothing will be written")

  # Consistency check against the downstream stage, if it is configured.
  dn <- cfg$PHENOTYPES[[opt$phenotype]]$raw_file
  if (!is.null(dn) && !is.null(pp$output_log2_file) && !identical(dn, pp$output_log2_file))
    log_msg("NOTE: PHENOTYPES$", opt$phenotype, "$raw_file is not this run's log2 output;\n",
            "      downstream expects ", dn)
  for (f in c(in_file, cov_file)) if (!file.exists(f)) die("missing input: ", f)
  if (opt$dry_run) { log_msg("dry run - inputs resolve, stopping."); return(invisible(NULL)) }

  # -- Step 1: load, keep Protein + sample columns, shorten IDs ---------------
  log_msg("reading ", basename(in_file), " ...")
  dt <- data.table::fread(in_file, header = TRUE, showProgress = FALSE)
  if (!"Protein" %in% names(dt)) die("input_file has no 'Protein' column")

  pat      <- pp$sample_col_patterns
  is_samp  <- Reduce(`|`, lapply(pat, function(p) grepl(p, names(dt), fixed = TRUE)))
  samp_col <- setdiff(names(dt)[is_samp], "Protein")
  log_msg(sprintf("  %d rows x %d cols; %d sample columns matched %s",
                  nrow(dt), ncol(dt), length(samp_col),
                  paste(sprintf("'%s'", pat), collapse = "/")))
  if (length(samp_col) == 0L) die("no sample columns matched sample_col_patterns")

  dt <- dt[, c("Protein", samp_col), with = FALSE]
  dt[, Protein := shorten_protein_id(as.character(Protein), pp$protein_id_field %||% 3L)]
  dup <- sum(duplicated(dt$Protein))
  if (dup > 0L) log_msg("  WARNING: ", dup, " duplicated protein symbols after ID shortening")

  # numeric coercion, once, in place
  for (j in samp_col) if (!is.numeric(dt[[j]])) set(dt, j = j, value = as.numeric(dt[[j]]))

  # -- Step 2: log2 -> raw intensities ---------------------------------------
  if (isTRUE(pp$input_is_log2)) {
    log_msg("back-transforming log2 -> raw (2^x)")
    for (j in samp_col) set(dt, j = j, value = 2^dt[[j]])
  }

  # -- Step 3: drop proteins with too much missingness ------------------------
  cov_dt <- data.table::fread(cov_file, header = TRUE, showProgress = FALSE)
  if (!"ProteinSampleIDs" %in% names(cov_dt)) die("covariates file has no 'ProteinSampleIDs' column")
  cohort <- as.character(cov_dt$ProteinSampleIDs)
  if (anyNA(cohort) || anyDuplicated(cohort) || length(cohort) == 0L)
    die("ProteinSampleIDs must be nonempty, unique, and without missing values")
  miss_from <- if (identical(pp$missing_filter_scope, "cohort")) intersect(cohort, samp_col) else samp_col

  if (length(miss_from) == 0L) die("no samples available for missingness filtering")
  n_miss <- rowSums(is.na(as.matrix(dt[, miss_from, with = FALSE])))
  thr    <- pp$max_missing_frac * length(miss_from)
  # "gt": drop when missing fraction is strictly greater than the threshold
  #       (literal reading of "remove protein with > 50% missing").
  # "ge": drop at the threshold too - reproduces the 2025 Python pipeline,
  #       which used `n_missing < 332/2` and so also dropped exactly-50% rows.
  cmp  <- pp$missing_comparison %||% "gt"
  keep <- if (identical(cmp, "ge")) n_miss < thr else n_miss <= thr
  log_msg(sprintf("missingness over %d samples (scope=%s, drop if %s %.1f): keep %d of %d, drop %d",
                  length(miss_from), pp$missing_filter_scope %||% "all_samples",
                  if (identical(cmp, "ge")) ">=" else ">", thr,
                  sum(keep), length(keep), sum(!keep)))
  dt <- dt[keep]
  if (nrow(dt) == 0L) die("all proteins removed by missingness filter")

  # -- Step 4: per-sample median normalisation --------------------------------
  med <- vapply(samp_col, function(j) stats::median(dt[[j]], na.rm = TRUE), numeric(1))
  if (any(!is.finite(med) | med <= 0)) die("non-positive or non-finite sample median for: ",
                                paste(names(med)[!is.finite(med) | med <= 0], collapse = ", "))
  max_med <- max(med)
  log_msg(sprintf("median normalisation: sample medians %.4g - %.4g, scaling to max",
                  min(med), max_med))
  for (j in samp_col) set(dt, j = j, value = dt[[j]] / med[[j]] * max_med)

  # -- Step 5: subset to the analysis cohort ----------------------------------
  absent <- setdiff(cohort, samp_col)
  if (length(absent) > 0L)
    die(length(absent), " covariate samples absent from input_file, e.g. ",
        paste(utils::head(absent, 3), collapse = ", "))
  dt <- dt[, c("Protein", cohort), with = FALSE]
  log_msg(sprintf("cohort subset : %d proteins x %d samples", nrow(dt), length(cohort)))

  # -- Step 6: write outputs ---------------------------------------------------
  write_matrix <- function(x, path, label) {
    if (is.null(path)) { log_msg("  (no config path for ", label, " - skipped)"); return(invisible()) }
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    data.table::fwrite(x, path, showProgress = FALSE)
    log_msg(sprintf("  wrote %-9s %s (%.1f MB)", label, path, file.size(path) / 1e6))
  }

  write_matrix(dt, out_raw, "raw")

  log_msg("log2 transform")
  for (j in cohort) set(dt, j = j, value = log2(dt[[j]]))
  write_matrix(dt, out_log2, "log2")

  # Rank-based INT of a proteins x samples table, honouring int_transpose.
  int_table <- function(x) {
    m <- as.matrix(x[, cohort, with = FALSE])
    m <- t(vapply(seq_len(nrow(m)), function(i) int_vector(m[i, ]), numeric(ncol(m))))
    dimnames(m) <- list(x$Protein, cohort)
    if (isTRUE(pp$int_transpose)) {
      o <- data.table::as.data.table(t(m))
      data.table::setnames(o, x$Protein)
      o <- cbind(data.table::data.table(id = cohort), o)
      data.table::setnames(o, "id", pp$int_index_col_name %||% "")
      o
    } else {
      cbind(data.table::data.table(Protein = x$Protein), data.table::as.data.table(m))
    }
  }

  if (run_int) {
    log_msg("inverse normal transform (per protein, across samples)")
    write_matrix(int_table(dt), out_int, "INT")
  }

  # -- Step 7: complete (no-missing) matrices for PEER -------------------------
  # PEER does not accept missing values (Stegle et al. 2012: "Missing data are
  # not supported ... dropped before the protocol, or ... imputed"), so this
  # writes a gap-free copy. The log2 matrix above is left untouched.
  strategy <- pp$complete_strategy %||% "none"
  if (!identical(strategy, "none")) {
    log_msg("building complete matrix (strategy=", strategy, ")")
    cm <- make_complete(dt, cohort, strategy)
    log_msg("  ", cm$note)
    n_na <- sum(is.na(as.matrix(cm$mat[, cohort, with = FALSE])))
    if (n_na > 0L) die("complete matrix still holds ", n_na, " missing values")
    log_msg(sprintf("  verified: %d proteins x %d samples, 0 missing values",
                    nrow(cm$mat), length(cohort)))
    write_matrix(cm$mat, out_cplog2, "cplx-log2")
    if (run_int) write_matrix(int_table(cm$mat), out_cpint, "cplx-INT")
  }

  log_msg("done.")
  invisible(NULL)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# Run only when invoked as a script (Rscript src/prep/1_preprocess_protein.R ...).
# Sourcing the file just defines main() so it can be called interactively, e.g.
#   source("src/prep/1_preprocess_protein.R"); main(c("--config", "config/...yaml"))
if (any(grepl("^--file=", commandArgs(trailingOnly = FALSE)))) main()
