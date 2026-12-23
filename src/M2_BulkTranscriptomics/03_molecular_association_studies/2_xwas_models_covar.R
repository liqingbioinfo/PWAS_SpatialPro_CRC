#!/usr/bin/env Rscript
# M2/03 stage 2 for GTEx and VUMC. From this directory:
# Rscript 2_xwas_models_covar.R --config ../../config/config_crc_protein_vumc.yaml --chrom 22 [--dry-run]
# Rscript 2_xwas_models_covar.R --config ../../config/config_crc_protein_gtex.yaml --chrom 22 [--dry-run]
# Legacy addCovPEER1_noinv: regress on covariates + supplied PEER factors
# separately per observed phenotype before CV. No imputation or INT.
# M2 conventions: strand-aware TSS, COUNTED dosage, Ensembl IDs, balanced folds.
# Packages come from this folder's renv library (Rscript setup_renv.R; .Rprofile activates it when run from here).
# To use a renv project elsewhere instead: export PWAS_RENV_ACTIVATE=/path/to/renv/activate.R
if (nzchar(Sys.getenv("PWAS_RENV_ACTIVATE"))) source(Sys.getenv("PWAS_RENV_ACTIVATE"))

# --------------------------------------------------------------------- args --
script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (!length(f)) return(getwd())
  dirname(normalizePath(sub("^--file=", "", f[1]), mustWork = FALSE))
}

parse_args <- function(argv) {
  out <- list(config = NULL, chrom = NULL, dry_run = FALSE)
  i <- 1L
  while (i <= length(argv)) {
    a <- argv[[i]]
    if (a == "--config")        { out$config  <- argv[[i + 1L]]; i <- i + 2L }
    else if (a == "--chrom")    { out$chrom   <- argv[[i + 1L]]; i <- i + 2L }
    else if (a == "--dry-run")  { out$dry_run <- TRUE;           i <- i + 1L }
    else stop("unknown argument: ", a, call. = FALSE)
  }
  out
}

opt <- parse_args(commandArgs(trailingOnly = TRUE))
SRC <- script_dir()
source(file.path(SRC, "pwas_funcs.R"))

if (is.null(opt$config)) die("pass the config with --config PATH (template: ../../config/config_crc_protein_vumc.yaml)")
if (!file.exists(opt$config)) die("config not found: ", opt$config)
if (is.null(opt$chrom)) die("pass the chromosome with --chrom N")

cfg <- yaml::read_yaml(opt$config)
remap <- cfg$PATH_REMAP %||% list()
rp <- function(p) resolve_path(p, remap)

P <- cfg$PWAS
if (is.null(P)) die("the cohort config has no PWAS block: ", opt$config)

chrom <- as.character(opt$chrom)
chroms <- as.character(P$chromosomes %||% cfg$CHROMS)
if (!chrom %in% chroms) {
  die("chromosome ", chrom, " is not in PWAS$chromosomes / CHROMS (",
      paste(chroms, collapse = ","), ")")
}

# ------------------------------------------------------------- resolve cfg --
prefix <- P$model_prefix %||% die("PWAS$model_prefix is required")
output_dir <- rp(P$output_dir %||% die("PWAS$output_dir is required"))
phenotype_file <- rp(P$phenotype_file %||% cfg$PHENOTYPES$Pro$raw_file %||%
  die("PHENOTYPES.Pro.raw_file required"))
# GTEx supplies stage 2's combined terms x donors TSV. VUMC supplies
# separate donors x terms CSVs. Never adjust a precomputed residual matrix.
design_file <- rp(P$design_file)
if (!is.null(design_file)) {
  if (is.null(P$phenotype_file) || !is.null(P$peer_file))
    die("Use PWAS.phenotype_file and design_file together without peer_file")
  adjust_files <- design_file
} else {
  cov_file_in <- rp(P$covariates_file %||% cfg$COVARIATES %||% die("COVARIATES required"))
  peer_file <- rp(P$peer_file %||% die("PWAS.peer_file required"))
  adjust_files <- c(cov_file_in, peer_file)
}
gene_annot_file <- rp(P$gene_annot_file %||% cfg$gene_annot_file %||%
  die("PWAS$gene_annot_file (or top-level gene_annot_file) is required"))

geno_cfg <- P$genotype %||% list()
traw_template <- rp(geno_cfg$traw_template %||% cfg$GENOTYPE$plink_prefix %||%
  die("GENOTYPE.plink_prefix must point to the chromosome .traw template"))
genotype_file <- fill_template(traw_template, list(chrom = chrom))

map_cfg <- P$feature_mapping %||% list(mode = "gencode")
if (!is.null(map_cfg$file)) map_cfg$file <- rp(map_cfg$file)

smap_cfg <- P$sample_map %||% die("PWAS$sample_map is required")
smap_cfg$file <- rp(smap_cfg$file)
snp_filter_file <- if (!is.null(P$snp_filter_rsid_file)) {
  fill_template(rp(P$snp_filter_rsid_file), list(chrom = chrom))
} else NULL
# Column holding the rsID in that file: a column NAME (read with header) or a
# 1-based index. Defaults to 1 for a bare one-column rsID list.
snp_filter_col <- P$snp_filter_rsid_column %||% 1L

M <- P$model %||% list()
maf <- M$maf %||% 0.05
n_times <- as.integer(M$n_times %||% 3L)
n_k_folds <- as.integer(M$n_k_folds %||% 10L)
cis_window <- M$cis_window %||% 1e6
alpha <- M$alpha %||% 0.5
seed <- as.integer(M$seed %||% 20250209L)
min_df <- as.integer(M$min_residual_df %||% cfg$PWAS_PREP$RESIDUALS$min_residual_df %||% 0L)
min_common_samples <- as.integer(M$min_common_samples %||% 0L)
min_cis_snps <- as.integer(M$min_cis_snps %||% 2L)
if (min_df < 0 || n_k_folds < 3 || n_times < 1 || min_cis_snps < 2 || min_common_samples < 0 ||
    maf < 0 || maf > .5 || alpha < 0 || alpha > 1 || cis_window < 0)
  die("Invalid PWAS.model settings")
cat("==============================================================\n")
cat("XWAS with per-feature covariate adjustment\n")
cat("==============================================================\n")
cat("Config            :", normalizePath(opt$config, mustWork = FALSE), "\n")
cat("Cohort            :", cfg$COHORT %||% NA, "\n")
cat("Model prefix      :", prefix, "\n")
cat("Chromosome        :", chrom, "\n")
cat("Output dir        :", output_dir, "\n")
cat("Phenotype         :", phenotype_file, "\nAdjustment inputs :", adjust_files, "\nResidual df above :", min_df, "\n")
cat("Genotype (.traw)  :", genotype_file, "\n")
cat("Gene annotation   :", gene_annot_file, "\n")
cat("Sample map        :", smap_cfg$file, "\n")
cat("Feature mapping   :", map_cfg$mode %||% "gencode",
    if (!is.null(map_cfg$file)) paste0(" <- ", map_cfg$file) else "", "\n")
cat("SNP filter        :", snp_filter_file %||% "none",
    if (!is.null(snp_filter_file)) paste0(" [rsID column: ", snp_filter_col, "]") else "", "\n")
cat("MAF / folds / rep :", maf, "/", n_k_folds, "/", n_times, "\n")
cat("cis window / alpha:", cis_window, "(TSS +/-, strand-aware) /", alpha, "\n")
cat("min samples/SNPs  :", min_common_samples, "/", min_cis_snps, "\n")
cat("Seed              :", seed, "\n")

required <- c(phenotype_file, adjust_files, genotype_file, gene_annot_file, smap_cfg$file,
              snp_filter_file,
              if (identical(tolower(map_cfg$mode %||% "gencode"), "mapping_file")) map_cfg$file)
missing <- required[!file.exists(required)]
if (length(missing)) die("required input file(s) do not exist:\n  ",
                         paste(missing, collapse = "\n  "))

if (!is.null(design_file) && file.mtime(design_file) < file.mtime(phenotype_file)) {
  if (!isTRUE(P$allow_older_design))
    die("Stale design. Run PWAS_PREP stage 2 again before training.")
  message("WARNING: design predates phenotype. Reusing existing PEER factors as configured.")
}
if (isTRUE(opt$dry_run)) {
  cat("\n--dry-run: all inputs resolved and present; nothing computed.\n")
  quit(save = "no", status = 0)
}

# First column holds sample IDs. Preserve leading zeros and accept either
# protein or genotype IDs using the same mapping as the phenotype matrix.
read_adjusters <- function(path, columns, sample_map) {
  z <- fread(path, data.table = FALSE, check.names = FALSE,
             colClasses = list(character = 1L), na.strings = c("", "NA"))
  ids <- trimws(z[[1]])
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
    die("Missing or duplicate sample IDs in ", path)
  z <- z[, -1, drop = FALSE]
  columns <- columns %||% names(z)
  if (!length(columns) || anyDuplicated(names(z)) || anyDuplicated(columns) ||
      !all(columns %in% names(z))) die("Check adjustment columns in ", path)
  z <- z[, columns, drop = FALSE]
  if (!all(vapply(z, is.numeric, logical(1)))) die("Expected numeric columns in ", path)
  mat <- t(as.matrix(z))
  colnames(mat) <- ids
  t(rename_protein_samples(mat, sample_map, drop_unmapped = TRUE)$matrix)
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
# ------------------------------------------------------------------- input --
cat("\n-- inputs --\n")
gene_annot <- load_gene_annotation(
  gene_annot_file, chrom,
  cache_dir = rp(P$annotation_cache_dir %||% file.path(output_dir, "annotation_cache")),
  use_cache = P$use_annotation_cache %||% TRUE
)

pro <- read_protein_matrix(phenotype_file)

# VUMC lookup tables can list several releases for one UniProt entry.
# Restrict to this chromosome's GENCODE records before picking a match.
if (identical(map_cfg$mode, "mapping_file")) {
  tab <- fread(map_cfg$file, data.table = FALSE)
  fcol <- map_cfg$feature_column %||% names(tab)[1]
  gcol <- map_cfg$gene_id_column %||% "gene_id"
  if (!all(c(fcol, gcol) %in% names(tab))) die("Invalid feature mapping columns")
  base_id <- function(x) sub("[.][0-9]+$", "", trimws(x))
  idx <- match(base_id(tab[[gcol]]), base_id(gene_annot$geneid))
  key <- trimws(tab[[fcol]])
  suffix <- map_cfg$feature_suffix %||% ""
  if (nzchar(suffix)) {
    hit <- endsWith(key, suffix) & !is.na(key)
    key[hit] <- substr(key[hit], 1L, nchar(key[hit]) - nchar(suffix))
  }
  valid <- which(!is.na(idx))
  gene_idx <- idx[valid[match(rownames(pro), key[valid])]]
  feature_map <- data.frame(input_feature = rownames(pro),
                            geneid = gene_annot$geneid[gene_idx],
                            genename = gene_annot$genename[gene_idx],
                            mapping_type = ifelse(is.na(gene_idx), NA, "mapping_file"))
} else {
  feature_map <- map_features_to_genes(rownames(pro), gene_annot, map_cfg)
}
fwrite(feature_map,
       file.path(output_dir, paste0(prefix, "_chr", chrom, "_feature_gene_mapping.txt")),
       sep = "\t", na = "NA")

mapped <- !is.na(feature_map$geneid)
cat("Features on chr", chrom, "       :", sum(mapped), "/", nrow(feature_map), "\n")
for (ty in unique(feature_map$mapping_type[mapped])) {
  cat("  ", formatC(ty, width = -18), ":",
      sum(feature_map$mapping_type == ty, na.rm = TRUE), "\n")
}
if (!any(mapped)) die("No protein features mapped to a gene on chromosome ", chrom, ".")

pro <- pro[mapped, , drop = FALSE]
fm <- feature_map[mapped, , drop = FALSE]

sample_map <- read_sample_map(smap_cfg)
ren <- rename_protein_samples(pro, sample_map,
                              drop_unmapped = smap_cfg$drop_unmapped %||% TRUE)
pro <- ren$matrix
fwrite(ren$audit,
       file.path(output_dir, paste0(prefix, "_chr", chrom, "_protein_genotype_mapping.txt")),
       sep = "\t", na = "NA")

geno <- read_traw_genotype(genotype_file, colnames(pro), geno_cfg)
gt <- geno$gt
annot <- geno$annot

if (!is.null(snp_filter_file)) {
  rsids <- read_rsid_filter(snp_filter_file, snp_filter_col)
  keep <- tolower(annot$SNP) %in% rsids
  cat("After rsID filter         :", sum(keep), "/", nrow(annot), "variants\n")
  if (!any(keep)) die("No variants survived the rsID filter: ", snp_filter_file)
  gt <- gt[, keep, drop = FALSE]
  annot <- annot[keep, , drop = FALSE]
}

# Canonical subject order = sample-map row order.
common <- sample_map$genotype_id[
  sample_map$genotype_id %in% colnames(pro) & sample_map$genotype_id %in% rownames(gt)
]
cat("Common subjects           :", length(common), "\n")
if (length(common) < min_common_samples) {
  die("only ", length(common), " subjects with both protein and genotype; ",
      "PWAS$model$min_common_samples is ", min_common_samples)
}

gt <- gt[common, , drop = FALSE]
pro <- pro[, common, drop = FALSE]

matched <- sample_map[match(common, sample_map$genotype_id), , drop = FALSE]
if (!is.null(design_file)) {
  terms <- read_protein_matrix(design_file)
  known <- cfg$PWAS_PREP$COVARIATES$columns
  if (anyDuplicated(rownames(terms)) || !all(known %in% rownames(terms)) ||
      !any(grepl("^PEER[0-9]+$", rownames(terms))))
    die("Check covariate and PEER term names in ", design_file)
  if (!all(common %in% colnames(terms))) die("Missing donors in ", design_file)
  design <- cbind(intercept = 1, t(terms[, common, drop = FALSE]))
} else {
  covs <- read_adjusters(cov_file_in, P$covariate_columns, sample_map)
  peers <- read_adjusters(peer_file, P$peer_columns, sample_map)
  design <- cbind(intercept = 1, covs[match(common, rownames(covs)), , drop = FALSE],
                  peers[match(common, rownames(peers)), , drop = FALSE])
}
matched$complete_adjusters <- rowSums(!is.finite(design)) == 0
cat("Complete adjustment rows  :", sum(matched$complete_adjusters), "/", length(common),
    "with", ncol(design) - 1L, "terms plus intercept\n")
if (sum(matched$complete_adjusters) < max(3L, min_common_samples))
  die("Insufficient matched covariate and PEER rows. Check sample IDs.")
fwrite(matched, file.path(output_dir, paste0(prefix, "_chr", chrom, "_matched_samples.txt")),
       sep = "\t")

# MAF on matched donors. Delay missing-dosage exclusion until the feature
# subset is known so a missing call in an excluded donor cannot remove a SNP.
af <- colMeans(gt, na.rm = TRUE) / 2
keep <- is.finite(af) & af >= maf & af <= 1 - maf
if (!any(keep)) die("No variants pass MAF")
gt <- gt[, keep, drop = FALSE]
annot <- annot[keep, , drop = FALSE]
rm(geno)
# ------------------------------------------------------------------ output --
summary_file <- file.path(output_dir, paste0(prefix, "_chr", chrom, "_model_summaries.txt"))
weights_file <- file.path(output_dir, paste0(prefix, "_chr", chrom, "_weights.txt"))
cov_file     <- file.path(output_dir, paste0(prefix, "_chr", chrom, "_covariances.txt"))

# Columns 1-14 are exactly the TWAS example's; n_samples is appended because a
# protein residual can be NA, so the fitted sample size varies between proteins.
summary_cols <- c("gene", "gene_name", "alpha", "cv_mse", "lambda_iteration",
                  "lambda_min", "n_snps_in_model", "cv_R2_avg", "cv_R2_sd",
                  "in_sample_R2", "pred_perf_R2", "pred_perf_pval", "R2_global",
                  "r_squared_global", "n_samples",
                  "cv_R2_centred_avg", "cv_R2_centred_sd")
write(summary_cols, file = summary_file, ncol = length(summary_cols), sep = "\t")
write(c("gene_id", "rsid", "varID", "ref", "effect", "beta"),
      file = weights_file, ncol = 6, sep = "\t")
write(c("gene_id", "rsid1", "rsid2", "corvarianceValues"),
      file = cov_file, ncol = 4, sep = " ")

# ------------------------------------------------------------------- model --
set.seed(seed)
genes <- fm$geneid
gene_names <- fm$genename
n_genes <- length(genes)
cat("\n-- modelling", n_genes, "proteins on chr", chrom, "--\n")

n_fitted <- 0L; n_with_weights <- 0L; n_skipped <- 0L; n_failed <- 0L

obs_counts <- rowSums(is.finite(pro[, matched$complete_adjusters, drop = FALSE]))
# Keep the best-covered feature per gene after sample alignment.
ord <- order(fm$geneid, -obs_counts, fm$input_feature)
selected <- sort(ord[!duplicated(fm$geneid[ord])])
for (i in selected) {
  gene <- genes[i]
  gene_name <- gene_names[i]
  feature <- fm$input_feature[i]

  model_summary <- c(gene, gene_name, alpha, NA, NA, NA, 0, NA, NA, NA, NA, NA,
                     NA, NA, 0, NA, NA)
  obs <- which(matched$complete_adjusters & is.finite(pro[i, ]))
  n_obs <- length(obs)
  model_summary[15] <- n_obs
  status <- tryCatch({
    if (n_obs < max(3L, min_common_samples)) {
      "insufficient samples"
    } else {
      fit <- lm.fit(design[obs, , drop = FALSE], as.numeric(pro[i, obs]))
      y <- fit$residuals
      if (fit$df.residual <= min_df) {
        "insufficient residual degrees of freedom"
      } else if (sd(y) <= .Machine$double.eps * max(abs(pro[i, obs]))) {
        "no residual variation"
      } else {
        cis <- get_cis_genotype(gt, annot, get_gene_tss(gene_annot, gene), cis_window)
        x <- cis[obs, , drop = FALSE]
        usable <- vapply(x, function(v) all(is.finite(v)) && sd(v) > 0, logical(1))
        x <- x[, usable, drop = FALSE]
        if (ncol(x) < min_cis_snps) {
          "too few complete polymorphic SNPs"
        } else {
          folds <- make_cv_folds(n_obs, n_k_folds, n_times)
          en <- do_elastic_net(x, y, folds$folds, n_times, alpha)
          ev <- evaluate_performance(x, y, en$cv_fit, en$best_lam_ind,
                                     en$best_lambda, folds$folds, folds$k)
          n_fitted <- n_fitted + 1L

          model_summary <- c(
            gene, as.character(gene_name), alpha, en$min_avg_cvm,
            en$best_lam_ind, en$best_lambda, ev$n_weights,
            ev$R2_mean, ev$R2_sd, ev$inR2, ev$pred_perf_rsq,
            ev$pred_perf_pval, ev$R2_global, ev$r_squared_global, n_obs,
            ev$cv_R2_centred_avg, ev$cv_R2_centred_sd
          )

          if (ev$n_weights > 0) {
            info <- annot %>%
              filter(varID %in% ev$weighted_snps) %>%
              select(SNP, varID, ref, effect)
            if (!nrow(info)) die("no weighted SNP matched the annotation for ", gene)
            info$gene <- gene
            info <- info %>%
              merge(data.frame(weights = ev$weights, varID = ev$weighted_snps),
                    by = "varID") %>%
              select(gene, SNP, varID, ref, effect, weights)

            write.table(info, file = weights_file, append = TRUE, quote = FALSE,
                        col.names = FALSE, row.names = FALSE, sep = "\t")
            do_covariance(gene, x, info$SNP, info$varID, cov_file)
            n_with_weights <- n_with_weights + 1L
          }
          "fitted"
        }
      }
    }
  }, error = function(e) {
    n_failed <<- n_failed + 1L
    message("Feature ", feature, " (", gene, ") failed: ", conditionMessage(e))
    "failed"
  })
  if (!status %in% c("fitted", "failed")) n_skipped <- n_skipped + 1L
  cat(feature, gene, "n =", n_obs, status, "\n")
  write(model_summary, file = summary_file, append = TRUE,
        ncol = length(summary_cols), sep = "\t")
}
cat("Selected", length(selected), "fitted", n_fitted, "with weights", n_with_weights,
    "skipped", n_skipped, "failed", n_failed, "\n")
if (n_failed || !n_fitted) die("Check model log before building the database")
