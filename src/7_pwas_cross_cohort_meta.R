#!/usr/bin/env Rscript
# =============================================================================
# 7_pwas_cross_cohort_meta.R -- Cauchy (ACAT) meta-analysis of the stage-6 PWAS
#                               results across cohorts.
#
# One protein, several independent cohorts (VUMC N323 and GTEx N107), one GWAS
# ancestry at a time. For each GWAS cohort listed in every config it reads
#   <PWAS$association$output_dir>/<PWAS$model_prefix>.<GWAS>.PWAS.csv
# or an explicit PWAS$association$result_files$<GWAS> path when configured.
# PWAS$association$meta_gene_column selects the cross-cohort join key (default:
# gene). Set gene_name in both configs when model IDs use different systems.
# keeps models with R2_global above the threshold, resolves duplicate genes by
# smallest p-value, outer-joins on gene, and combines the available p-values
# with ACAT.
#
# Usage
#   Rscript 7_pwas_cross_cohort_meta.R \
#     --config ../01_VUMC_colon_protein/config/config_crc_protein_vumc.yaml \
#     --config ../02_GTEx_colon_protein/config/config_crc_protein_gtex.yaml \
#     --output-dir /data/l2_bioinfo1/liq17/CRC_proteins_2026/pwas_cross_cohort_meta
#   ... --gwas-cohort EUR        # one ancestry only (default: all shared ones)
#   ... --min-r2-global 0.05     # override the per-config model_filter value
#
# IMPORTANT -- never meta-analyse across the EUR and Multi GWAS. Multi contains
# the EUR samples, so combining them inflates significance. Each GWAS cohort is
# therefore processed, and written out, separately; this mirrors the TWAS
# example keeping Cauchy_Meta_..._EUR and ..._Multi in different directories.
#
# Port of src/twas_example/Genes_CauchyMeta_NL_cohort_fixed.R. Differences: no
# cell-type axis (one protein model set per cohort), cohorts and paths come from
# the same YAMLs the rest of the pipeline uses, and any number of cohorts >= 2
# is accepted rather than exactly two.
# =============================================================================

suppressPackageStartupMessages({
  library(yaml)
  library(data.table)
  library(dplyr)
})

die <- function(...) stop(paste0(...), call. = FALSE)
`%||%` <- function(a, b) if (is.null(a)) b else a

cfg_get <- function(cfg, keys, default = NULL) {
  cur <- cfg
  for (k in keys) {
    if (!is.list(cur) || is.null(cur[[k]])) return(default)
    cur <- cur[[k]]
  }
  cur
}

# Same prefix rewrite as resolve_path() in the python stages, so one YAML serves
# both the cluster and a local checkout. (Defined here rather than sourced from
# 4a_pwas_funcs.R to keep this stage free of the glmnet dependency.)
resolve_path <- function(path, remap) {
  if (is.null(path) || !length(remap)) return(path)
  keys <- names(remap)
  keys <- keys[vapply(keys, function(k) startsWith(path, k), logical(1))]
  if (!length(keys)) return(path)
  keys <- keys[order(nchar(keys), decreasing = TRUE)]
  for (k in keys) {
    new <- paste0(remap[[k]], substring(path, nchar(k) + 1L))
    new <- gsub("\\\\", "/", new)
    new <- gsub("//", "/", new, fixed = TRUE)
    if (dir.exists(remap[[k]]) || dir.exists(dirname(new))) return(new)
  }
  path
}

# ------------------------------------------------------------------- ACAT --
# Aggregated Cauchy association test (Liu & Xie 2020). Use the reference
# implementation when the ACAT package is installed -- the TWAS example used it,
# so results stay comparable -- and otherwise fall back to the identical
# unweighted formula implemented here. The run logs which one was used.
ACAT_available <- requireNamespace("ACAT", quietly = TRUE)

#' Equal-weight ACAT with the published small-p / large-statistic handling.
acat_internal <- function(p) {
  p <- p[is.finite(p)]
  n <- length(p)
  if (n == 0L) return(NA_real_)
  if (n == 1L) return(p)
  w <- rep(1 / n, n)

  is_small <- p < 1e-16
  stat <- 0
  if (any(is_small))  stat <- stat + sum((w[is_small] / p[is_small]) / pi)
  if (any(!is_small)) stat <- stat + sum(w[!is_small] * tan((0.5 - p[!is_small]) * pi))

  if (stat > 1e15) (1 / stat) / pi else 1 - pcauchy(stat)
}

#' Combine the p-values a gene actually has. NAs are dropped BEFORE the call --
#' the example hit exactly this: dplyr::case_when() evaluates its right-hand
#' sides eagerly, so an ACAT() inside it still receives NAs.
combine_acat <- function(...) {
  p <- c(...)
  p <- p[!is.na(p)]
  if (!length(p)) return(NA_real_)

  # ACAT is undefined at p = 0 and the package rejects p = 1; clamp both into
  # the open interval instead of dropping the gene.
  p[p <= 0] <- .Machine$double.xmin
  p[p >= 1] <- 1 - 1e-16

  if (length(p) == 1L) return(p)
  if (ACAT_available) ACAT::ACAT(p) else acat_internal(p)
}

# --------------------------------------------------------------------- args --
script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (!length(f)) return(getwd())
  dirname(normalizePath(sub("^--file=", "", f[1]), mustWork = FALSE))
}

parse_args <- function(argv) {
  out <- list(configs = character(0), output_dir = NULL, gwas_cohort = NULL,
              min_r2_global = NA_real_, r2_given = FALSE)
  i <- 1L
  while (i <= length(argv)) {
    a <- argv[[i]]
    if (a == "--config")            { out$configs <- c(out$configs, argv[[i + 1L]]); i <- i + 2L }
    else if (a == "--output-dir")   { out$output_dir  <- argv[[i + 1L]];             i <- i + 2L }
    else if (a == "--gwas-cohort")  { out$gwas_cohort <- argv[[i + 1L]];             i <- i + 2L }
    else if (a == "--min-r2-global"){
      out$min_r2_global <- suppressWarnings(as.numeric(argv[[i + 1L]]))
      out$r2_given <- TRUE
      i <- i + 2L
    }
    else die("unknown argument: ", a)
  }
  out
}

opt <- parse_args(commandArgs(trailingOnly = TRUE))
if (length(opt$configs) < 2L) {
  die("pass at least two cohort configs, each with its own --config PATH")
}
if (is.null(opt$output_dir)) die("pass --output-dir PATH")

missing_cfg <- opt$configs[!file.exists(opt$configs)]
if (length(missing_cfg)) die("config not found:\n  ", paste(missing_cfg, collapse = "\n  "))

# --------------------------------------------------------------- cohorts ----
cohorts <- lapply(opt$configs, function(path) {
  cfg <- yaml::read_yaml(path)
  remap <- cfg$PATH_REMAP %||% list()
  P <- cfg$PWAS %||% die("the cohort config has no PWAS block: ", path)
  A <- P$association %||% die("the config has no PWAS$association block: ", path)

  label <- as.character(cfg$COHORT %||% P$model_prefix)
  label <- gsub("[^A-Za-z0-9]+", "_", label)

  gwas <- vapply(A$gwas %||% list(), function(g) as.character(g$name), character(1))
  if (!length(gwas)) die("PWAS$association$gwas lists no cohort in ", path)

  list(
    path = path,
    label = label,
    prefix = P$model_prefix %||% die("PWAS$model_prefix is required in ", path),
    asso_dir = resolve_path(A$output_dir %||% die("PWAS$association$output_dir is required in ", path), remap),
    result_files = lapply(A$result_files %||% list(), resolve_path, remap = remap),
    meta_gene_column = A$meta_gene_column %||% "gene",
    gwas = gwas,
    min_r2 = suppressWarnings(as.numeric(cfg_get(cfg, c("PWAS", "model_filter", "min_R2_global"), 0.01)))
  )
})

labels <- vapply(cohorts, function(x) x$label, character(1))
if (anyDuplicated(labels)) {
  die("cohort labels are not unique: ", paste(labels, collapse = ", "),
      " -- set a distinct COHORT in each config")
}
join_columns <- vapply(cohorts, function(x) x$meta_gene_column, character(1))
if (length(unique(join_columns)) != 1L) {
  die("PWAS$association$meta_gene_column must match across all cohort configs")
}

shared_gwas <- Reduce(intersect, lapply(cohorts, function(x) x$gwas))
if (!length(shared_gwas)) {
  die("the configs share no GWAS cohort name; found: ",
      paste(unique(unlist(lapply(cohorts, function(x) x$gwas))), collapse = ", "))
}
if (!is.null(opt$gwas_cohort)) {
  if (!opt$gwas_cohort %in% shared_gwas) {
    die("--gwas-cohort ", opt$gwas_cohort, " is not shared by all configs; shared: ",
        paste(shared_gwas, collapse = ", "))
  }
  shared_gwas <- opt$gwas_cohort
}

min_r2 <- if (isTRUE(opt$r2_given)) opt$min_r2_global else max(vapply(cohorts, function(x) x$min_r2, numeric(1)))

output_dir <- opt$output_dir
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

cat("==============================================================\n")
cat("PWAS cross-cohort Cauchy meta (stage 7)\n")
cat("==============================================================\n")
cat("Cohorts        :", paste(labels, collapse = " + "), "\n")
cat("GWAS cohorts   :", paste(shared_gwas, collapse = ", "),
    "(each meta-analysed SEPARATELY)\n")
cat("R2_global >    :", min_r2, "\n")
cat("ACAT source    :", if (ACAT_available) "ACAT package" else "internal equal-weight implementation", "\n")
cat("Output dir     :", output_dir, "\n")

# ----------------------------------------------------------------- read -----
required_cols <- c("gene", "pvalue", "zscore", "R2_global")
optional_cols <- c("gene_name", "genename", "effect_size", "n_snps_used", "pred_perf_r2")

read_pwas <- function(co, gwas) {
  f <- co$result_files[[gwas]] %||%
    file.path(co$asso_dir, paste0(co$prefix, ".", gwas, ".PWAS.csv"))
  if (!file.exists(f)) die("stage-6 result not found: ", f)
  d <- as.data.frame(fread(f, check.names = FALSE), stringsAsFactors = FALSE)

  miss <- setdiff(required_cols, names(d))
  if (length(miss)) {
    die(co$label, " ", gwas, " result lacks column(s): ", paste(miss, collapse = ", "),
        "\nFile: ", f, "\nObserved: ", paste(names(d), collapse = ", "))
  }

  if (!co$meta_gene_column %in% names(d)) {
    die("Configured meta_gene_column missing: ", co$meta_gene_column, " in ", f)
  }
  d$model_gene_id <- as.character(d$gene)
  d$gene <- trimws(as.character(d[[co$meta_gene_column]]))
  if (anyNA(d$gene) || any(!nzchar(d$gene))) {
    die("Missing/empty cross-cohort gene keys in ", f)
  }
  for (nm in c("pvalue", "zscore", "R2_global")) d[[nm]] <- suppressWarnings(as.numeric(d[[nm]]))

  name_col <- intersect(c("gene_name", "genename"), names(d))
  d$.genename <- if (length(name_col)) as.character(d[[name_col[1]]]) else NA_character_

  n_raw <- nrow(d)
  d <- d[!is.na(d$pvalue), , drop = FALSE]
  n_p <- nrow(d)
  d <- d[!is.na(d$R2_global) & d$R2_global > min_r2, , drop = FALSE]
  n_r2 <- nrow(d)

  if (anyDuplicated(d$gene)) {
    d <- d %>% arrange(pvalue) %>% distinct(gene, .keep_all = TRUE)
  }

  cat("  ", formatC(co$label, width = -14), ": ", nrow(d), " / ", n_raw,
      " genes kept (", n_raw - n_p, " without a p-value, ",
      n_p - n_r2, " below the R2_global cutoff, ",
      n_r2 - nrow(d), " duplicate rows resolved by smallest p-value)\n", sep = "")

  keep <- intersect(c("gene", "model_gene_id", ".genename", "pvalue", "zscore", "R2_global",
                      "effect_size", "n_snps_used"), names(d))
  d <- d[, keep, drop = FALSE]
  names(d)[names(d) != "gene"] <- paste0(sub("^\\.", "", names(d)[names(d) != "gene"]),
                                         "_", co$label)
  d
}

# ----------------------------------------------------------------- meta -----
summaries <- list()

for (gwas in shared_gwas) {
  cat("\n-- GWAS cohort", gwas, "--\n")
  per <- lapply(cohorts, read_pwas, gwas = gwas)

  meta <- Reduce(function(a, b) merge(a, b, by = "gene", all = TRUE), per)

  p_cols <- paste0("pvalue_", labels)
  z_cols <- paste0("zscore_", labels)
  name_cols <- intersect(paste0("genename_", labels), names(meta))

  # One gene symbol column: the first non-missing across cohorts.
  if (length(name_cols)) {
    nm <- as.data.frame(meta[, name_cols, drop = FALSE], stringsAsFactors = FALSE)
    meta$genename <- apply(nm, 1, function(r) {
      r <- r[!is.na(r) & nzchar(r)]
      if (length(r)) r[1] else NA_character_
    })
  } else {
    meta$genename <- NA_character_
  }

  pm <- as.matrix(meta[, p_cols, drop = FALSE])
  zm <- as.matrix(meta[, z_cols, drop = FALSE])

  meta$n_cohorts <- rowSums(!is.na(pm))
  meta$META_P <- vapply(seq_len(nrow(meta)), function(i) combine_acat(pm[i, ]), numeric(1))

  # Which cohorts contributed, and which one carries the smallest p-value.
  meta$META_SOURCE <- apply(pm, 1, function(r) {
    hit <- labels[!is.na(r)]
    if (!length(hit)) NA_character_
    else if (length(hit) == length(labels)) paste(hit, collapse = "+")
    else paste0(paste(hit, collapse = "+"), "_only")
  })
  meta$`P driven` <- apply(pm, 1, function(r) {
    if (all(is.na(r))) NA_character_ else labels[which.min(r)]
  })

  # Direction concordance of the PWAS z-scores across the contributing cohorts.
  meta$PWAS_zscore_direction <- apply(zm, 1, function(r) {
    s <- sign(r[!is.na(r)])
    s <- s[s != 0]
    if (length(s) < 2L) NA_character_
    else if (length(unique(s)) == 1L) "Same_direction"
    else "Different_direction"
  })

  meta$META_P_BH <- p.adjust(meta$META_P, method = "BH")

  front <- c("gene", "genename", "META_P", "META_P_BH", "META_SOURCE", "P driven",
             "PWAS_zscore_direction", "n_cohorts")
  rest <- setdiff(names(meta), c(front, name_cols))
  meta <- meta[, c(front, rest), drop = FALSE]
  meta <- meta[order(meta$META_P, na.last = TRUE), , drop = FALSE]

  out_file <- file.path(output_dir, paste0("PWAS_CauchyMeta.", gwas, ".csv"))
  fwrite(meta, out_file, na = "NA")

  n_all <- sum(meta$n_cohorts == length(labels))
  n_both_z <- sum(rowSums(!is.na(zm)) == length(labels))
  n_same <- sum(meta$PWAS_zscore_direction == "Same_direction", na.rm = TRUE)
  n_diff <- sum(meta$PWAS_zscore_direction == "Different_direction", na.rm = TRUE)
  n_bonf <- sum(meta$META_P < 0.05 / nrow(meta), na.rm = TRUE)
  n_bh <- sum(meta$META_P_BH < 0.05, na.rm = TRUE)

  cat("Genes in the meta        :", nrow(meta), "\n")
  cat("  present in all cohorts :", n_all, "\n")
  cat("  with all z-scores      :", n_both_z, "\n")
  cat("  same z direction       :", n_same, "\n")
  cat("  different z direction  :", n_diff, "\n")
  cat("Significant META_P       :", n_bonf, "Bonferroni (0.05/", nrow(meta), "), ",
      n_bh, "BH q<0.05\n")
  cat("Written                  :", out_file, "\n")

  summaries[[gwas]] <- data.frame(
    GWAS_cohort = gwas,
    Cohorts = paste(labels, collapse = "+"),
    R2_global_filter = paste(">", min_r2),
    ACAT_source = if (ACAT_available) "ACAT_package" else "internal",
    Genes_in_meta = nrow(meta),
    Genes_in_all_cohorts = n_all,
    Genes_with_all_zscores = n_both_z,
    Genes_same_zscore_direction = n_same,
    Genes_different_zscore_direction = n_diff,
    Significant_bonferroni_0.05 = n_bonf,
    Significant_BH_0.05 = n_bh,
    stringsAsFactors = FALSE
  )
  for (i in seq_along(cohorts)) {
    summaries[[gwas]][[paste0("Genes_kept_", labels[i])]] <- nrow(per[[i]])
  }
}

summary_file <- file.path(output_dir, "PWAS_CauchyMeta.summary.csv")
fwrite(rbindlist(summaries, fill = TRUE), summary_file)
cat("\n==============================================================\n")
cat("summary :", summary_file, "\n")
cat("==============================================================\n")
