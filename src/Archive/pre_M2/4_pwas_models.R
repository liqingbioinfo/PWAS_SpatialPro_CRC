#!/usr/bin/env Rscript
# =============================================================================
# 4_pwas_models.R -- cis elastic-net PROTEIN prediction models, one chromosome
#                    per invocation.
#
# Stage 4 of the CRC proteins pipeline. Input is the stage-3 PEER residual
# matrix (PEER$residuals_file) plus the cohort genotype in PLINK .traw form;
# output is the per-chromosome model summary / weights / covariance triplet
# that stage 5 turns into an SPrediXcan model DB.
#
# Usage
#   Rscript 4_pwas_models.R --config ../01_VUMC_colon_protein/config/config_crc_protein_vumc.yaml --chrom 1
#   Rscript 4_pwas_models.R --config config/config_crc_protein_gtex.yaml  --chrom 1
#   Rscript 4_pwas_models.R --config $CFG --chrom 1 --dry-run     # resolve inputs only
#
# Every path comes from the cohort YAML (PWAS block); nothing is hard-coded.
# Adapted from src/twas_example/TWAS_modelbuilding_scTWAS.R -- see the header of
# 4a_pwas_funcs.R for what changed and why.
# =============================================================================
source("/data/l2_bioinfo1/liq17/CRC_proteins_2026/src/renv/activate.R")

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
source(file.path(SRC, "4a_pwas_funcs.R"))

if (is.null(opt$config)) {
  hits <- Sys.glob(file.path(dirname(SRC), "*", "config", "config_crc_protein_*.yaml"))
  if (length(hits) != 1L) {
    die("pass the cohort config with --config PATH",
        if (length(hits)) paste0("\ncandidates:\n  ", paste(hits, collapse = "\n  ")) else "")
  }
  opt$config <- hits[1]
}
if (!file.exists(opt$config)) die("config not found: ", opt$config)
if (is.null(opt$chrom)) die("pass the chromosome with --chrom N")

cfg <- yaml::read_yaml(opt$config)
if (!is.null(cfg$LEGACY_PWAS_TF51)) cfg[c("COHORT", "PWAS")] <- cfg$LEGACY_PWAS_TF51[c("COHORT", "PWAS")]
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
residuals_file <- rp(P$residuals_file %||% cfg_get(cfg, c("PEER", "residuals_file")) %||%
  die("PWAS$residuals_file (or PEER$residuals_file) is required"))
gene_annot_file <- rp(P$gene_annot_file %||% cfg$gene_annot_file %||%
  die("PWAS$gene_annot_file (or top-level gene_annot_file) is required"))

geno_cfg <- P$genotype %||% list()
traw_template <- rp(geno_cfg$traw_template %||%
  die("PWAS$genotype$traw_template is required"))
genotype_file <- fill_template(traw_template, list(chrom = chrom))

map_cfg <- P$feature_mapping %||% list(mode = "gencode")
if (!is.null(map_cfg$file)) map_cfg$file <- rp(map_cfg$file)

smap_cfg <- P$sample_map %||% die("PWAS$sample_map is required")
smap_cfg$file <- rp(smap_cfg$file)

# snp_annotation was REMOVED. Variant ref/effect/pos always come from the .traw
# itself (effect = COUNTED, ref = ALT), and the model SNP space is restricted by
# the rsID allow-list below -- never by swapping in an external annotation.
if (!is.null(P$snp_annotation)) {
  die("PWAS$snp_annotation is no longer supported; delete it from ", opt$config, ".\n",
      "  Variant alleles and positions are read from the .traw directly.\n",
      "  To restrict the model SNP space to an rsID list, use:\n",
      "    PWAS$snp_filter_rsid_file   : the list (e.g. CRC_51TFs_EUR1218K.occupancy.tsv)\n",
      "    PWAS$snp_filter_rsid_column : the column holding the rsID (e.g. \"SNP\")")
}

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
seed <- 20250209
min_common_samples <- as.integer(M$min_common_samples %||% 100L)
min_cis_snps <- as.integer(M$min_cis_snps %||% 2L)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

cat("==============================================================\n")
cat("PWAS model building (stage 4)\n")
cat("==============================================================\n")
cat("Config            :", normalizePath(opt$config, mustWork = FALSE), "\n")
cat("Cohort            :", cfg$COHORT %||% NA, "\n")
cat("Model prefix      :", prefix, "\n")
cat("Chromosome        :", chrom, "\n")
cat("Output dir        :", output_dir, "\n")
cat("Protein residuals :", residuals_file, "\n")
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

required <- c(residuals_file, genotype_file, gene_annot_file, smap_cfg$file,
              snp_filter_file,
              if (identical(tolower(map_cfg$mode %||% "gencode"), "mapping_file")) map_cfg$file)
missing <- required[!file.exists(required)]
if (length(missing)) die("required input file(s) do not exist:\n  ",
                         paste(missing, collapse = "\n  "))

if (isTRUE(opt$dry_run)) {
  cat("\n--dry-run: all inputs resolved and present; nothing computed.\n")
  quit(save = "no", status = 0)
}

# ------------------------------------------------------------------- input --
cat("\n-- inputs --\n")
gene_annot <- load_gene_annotation(
  gene_annot_file, chrom,
  cache_dir = rp(P$annotation_cache_dir %||% file.path(output_dir, "annotation_cache")),
  use_cache = P$use_annotation_cache %||% TRUE
)

pro <- read_protein_matrix(residuals_file)

feature_map <- map_features_to_genes(rownames(pro), gene_annot, map_cfg)
fwrite(feature_map,
       file.path(output_dir, paste0(prefix, "_chr", chrom, "_feature_gene_mapping.txt")),
       sep = "\t", na = "NA")

mapped <- !is.na(feature_map$geneid)
cat("Features on chr", chrom, "       :", sum(mapped), "/", nrow(feature_map), "\n")
for (ty in c("geneid_exact", "geneid_no_version", "gene_symbol")) {
  cat("  ", formatC(ty, width = -18), ":",
      sum(feature_map$mapping_type == ty, na.rm = TRUE), "\n")
}
if (!any(mapped)) die("No protein features mapped to a gene on chromosome ", chrom, ".")

pro <- pro[mapped, , drop = FALSE]
fm <- feature_map[mapped, , drop = FALSE]

# One phenotype per gene: when several proteins map to the same gene keep the
# one with the most observed samples (ties broken by feature ID, so the choice
# is reproducible), and record what was dropped.
if (anyDuplicated(fm$geneid)) {
  n_obs <- rowSums(!is.na(pro))
  ord <- order(fm$geneid, -n_obs, fm$input_feature)
  keep_idx <- ord[!duplicated(fm$geneid[ord])]
  cat("Duplicate gene mappings   :", nrow(fm) - length(keep_idx), "features dropped\n")
  pro <- pro[sort(keep_idx), , drop = FALSE]
  fm <- fm[sort(keep_idx), , drop = FALSE]
}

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
  # annot$SNP is the rsID SPrediXcan keys on: from the .traw SNP column under
  # source: traw, or from the annotation's SNP column under source: file.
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

fil <- filter_genotype(gt, annot, maf, geno_cfg)
gt <- fil$gt; annot <- fil$annot

fwrite(sample_map[match(common, sample_map$genotype_id), , drop = FALSE],
       file.path(output_dir, paste0(prefix, "_chr", chrom, "_matched_samples.txt")),
       sep = "\t")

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

for (i in seq_len(n_genes)) {
  gene <- genes[i]
  gene_name <- gene_names[i]
  feature <- fm$input_feature[i]

  model_summary <- c(gene, gene_name, alpha, NA, NA, NA, 0, NA, NA, NA, NA, NA,
                     NA, NA, 0, NA, NA)

  res <- tryCatch({
    tss <- get_gene_tss(gene_annot, gene)
    cis_gt <- get_cis_genotype(gt, annot, tss, cis_window)

    y_all <- as.numeric(pro[i, ])
    obs <- which(is.finite(y_all))
    n_obs <- length(obs)
    model_summary[15] <- n_obs

    if (ncol(cis_gt) < min_cis_snps) {
      n_skipped <- n_skipped + 1L
    } else if (n_obs < min_common_samples) {
      n_skipped <- n_skipped + 1L
    } else {
      # Fit on this protein's observed subjects only; nothing is imputed.
      y <- y_all[obs]
      x <- cis_gt[obs, , drop = FALSE]

      # A variant can be monomorphic inside the observed subset; glmnet's
      # standardisation divides by sd, so drop those columns first.
      sds <- apply(as.matrix(x), 2, sd)
      x <- x[, is.finite(sds) & sds > 0, drop = FALSE]

      if (ncol(x) < min_cis_snps) {
        n_skipped <- n_skipped + 1L
      } else {
        folds <- make_cv_folds(n_obs, n_k_folds, n_times)
        if (is.null(folds)) {
          n_skipped <- n_skipped + 1L
        } else {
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
        }
      }
    }
    TRUE
  }, error = function(e) {
    n_failed <<- n_failed + 1L
    message("Protein ", feature, " (", gene, ") failed: ", conditionMessage(e))
    FALSE
  })

  write(model_summary, file = summary_file, append = TRUE,
        ncol = length(summary_cols), sep = "\t")

  if (i %% 25L == 0L || i == n_genes) {
    cat("  ", i, "/", n_genes, " fitted=", n_fitted, " with_weights=", n_with_weights,
        " skipped=", n_skipped, " failed=", n_failed, "\n", sep = "")
  }
}

cat("\n==============================================================\n")
cat("chr", chrom, "done\n")
cat("  proteins considered :", n_genes, "\n")
cat("  models fitted       :", n_fitted, "\n")
cat("  with >=1 SNP weight :", n_with_weights, "\n")
cat("  skipped (SNPs/n)    :", n_skipped, "\n")
cat("  failed              :", n_failed, "\n")
cat("  summaries           :", summary_file, "\n")
cat("  weights             :", weights_file, "\n")
cat("  covariances         :", cov_file, "\n")
cat("==============================================================\n")
