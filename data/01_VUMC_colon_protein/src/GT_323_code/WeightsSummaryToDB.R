#!/usr/bin/env Rscript

library(data.table)
library(DBI)
library(RSQLite)

# Run this analysis from the script's directory:
#   Rscript WeightsSummaryToDB.R
# Or supply an input directory and prefix explicitly:
#   Rscript WeightsSummaryToDB.R PWAS_202611/TFTWAS_EUR180K/addCovPEER1_noinv CRC_MedianNorm_323_EUR180K
# Usage: Rscript WeightsSummaryToDB.R INPUT_DIR INPUT_PREFIX
#        [OUTPUT_DIR] [off] [OUTPUT_PREFIX]
# All fitted models are retained, without any R2/correlation/P-value threshold.
# All summary rows, including untrained placeholders, are kept in the database's
# model_summaries_all table. S-PrediXcan uses fitted models in extra and weights.
# asso.sh appends separate global metrics after S-PrediXcan.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 1L || length(args) > 5L) {
  stop('Usage: Rscript WeightsSummaryToDB.R [INPUT_DIR INPUT_PREFIX [OUTPUT_DIR] [off] [OUTPUT_PREFIX]]', call. = FALSE)
}
if (length(args) >= 4L && tolower(args[4]) != 'off') {
  stop('All models are retained; argument 4 must be off (no performance filter).', call. = FALSE)
}
wk <- if (length(args) >= 2L) args[1] else
  file.path('PWAS_202611', 'TFTWAS_EUR180K', 'addCovPEER1_noinv')
model_prefix <- if (length(args) >= 2L) args[2] else 'CRC_MedianNorm_323_EUR180K'
output_dir <- if (length(args) >= 3L) args[3] else wk
prefix <- if (length(args) >= 5L) args[5] else model_prefix
chroms <- 1:22
stopifnot(dir.exists(wk), nzchar(prefix), basename(prefix) == prefix)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Read by column name, never by column position. Preserve feature/SNP IDs.
read_chr <- function(ch, suffix) {
  f <- file.path(wk, paste0(model_prefix, '_chr', ch, '_', suffix, '.txt'))
  if (!file.exists(f) || file.info(f)$size == 0) stop('Missing/empty input: ', f)
  if (suffix == 'covariances') {
    # Covariance headers use spaces, while their data rows use tabs.
    # Parse the header separately so fread detects the data delimiter correctly.
    header <- strsplit(trimws(readLines(f, n = 1L, warn = FALSE)), '[[:space:]]+')[[1]]
    if (anyDuplicated(header)) stop('Duplicate column names: ', f)
    d <- fread(f, skip = 1L, header = FALSE, colClasses = 'character',
               na.strings = c('NA', 'NaN', ''), fill = FALSE, check.names = FALSE)
    if (ncol(d) != length(header)) stop('Covariance header/data column count mismatch: ', f)
    setnames(d, header)
  } else {
    d <- fread(f, colClasses = 'character', na.strings = c('NA', 'NaN', ''),
               fill = FALSE, check.names = FALSE)
  }
  if (anyDuplicated(names(d))) stop('Duplicate column names: ', f)
  d
}
field <- function(d, aliases, required = TRUE) {
  hit <- intersect(aliases, names(d))
  if (length(hit)) return(d[[hit[1]]])
  if (required) stop('Missing column: ', paste(aliases, collapse = ' / '))
  rep(NA_character_, nrow(d))
}
num <- function(x) {
  y <- suppressWarnings(as.numeric(x))
  if (any(!is.na(x) & is.na(y))) stop('Non-numeric value in numeric field')
  y
}
valid_id <- function(x) !is.na(x) & nzchar(x) & !grepl('[[:space:]]', x)

# I. Model summaries -----------------------------------------------------------
cat('\n-- Model summaries --\n')
extra <- rbindlist(lapply(chroms, function(ch) {
  d <- read_chr(ch, 'model_summaries')
  x <- data.table(
    gene = field(d, c('gene_id', 'gene')),
    genename = field(d, c('gene_name', 'genename'), FALSE),
    # Keep the standard regression R-squared separate from global predictive R2.
    pred.perf.R2 = num(field(d, c('pred_perf_R2', 'pred_perf_r2', 'pred.perf.R2', 'pred.perf.r2'), FALSE)),
    pred.perf.pval = num(field(d, c('pred_perf_pval', 'pred.perf.pval'), FALSE)),
    pred.perf.qval = num(field(d, c('pred_perf_qval', 'pred.perf.qval'), FALSE)),
    n.snps.in.model = num(field(d, c('n_snps_in_model', 'n.snps.in.model'), FALSE)),
    R2_global = num(field(d, 'R2_global')),
    r.global = num(field(d, c('r_global', 'r.global'), FALSE)),
    # Match the example's legacy name: this is signed correlation, NOT r^2.
    r_squared_global = num(field(d, c('r_global', 'r.global', 'r_squared_global'), FALSE)),
    chrom = rep(ch, nrow(d))
  )
  for (nm in c('n_samples', 'cv_R2_centred_avg', 'cv_R2_centred_sd')) {
    if (nm %in% names(d)) x[[nm]] <- num(d[[nm]])
  }
  x
}), fill = TRUE)
# Preserve every summary record for auditing, including zero-SNP placeholders.
model_summaries_all <- copy(extra)
# A usable prediction model must contain SNP weights. Do not filter performance.
# This removes the untrained CUX1 placeholder while retaining its fitted model.
extra <- extra[!is.na(n.snps.in.model) & n.snps.in.model > 0]
extra[, chrom := NULL]
extra <- unique(extra)
if (!nrow(extra)) stop('No fitted models with SNP weights were found')
if (any(!valid_id(extra$gene))) stop('Invalid model feature IDs')
if (anyDuplicated(extra$gene)) stop('Conflicting model summaries for the same feature; resolve upstream')
extra[is.na(genename) | genename == '', genename := gene]
for (nm in c('pred.perf.R2', 'pred.perf.pval', 'pred.perf.qval')) {
  if (all(is.na(extra[[nm]]))) warning('No values supplied for ', nm, '; keeping NA')
}

# II. SNP weights -------------------------------------------------------------
cat('\n-- SNP weights --\n')
weights <- rbindlist(lapply(chroms, function(ch) {
  d <- read_chr(ch, 'weights')
  d <- d[field(d, c('gene_id', 'gene')) %chin% extra$gene]
  data.table(
    rsid = field(d, 'rsid'),
    gene = field(d, c('gene_id', 'gene')),
    weight = num(field(d, c('beta', 'weight'))),
    ref_allele = toupper(field(d, c('ref', 'ref_allele'))),
    eff_allele = toupper(field(d, c('effect', 'alt', 'eff_allele')))
  )
}))
weights <- unique(weights)
if (!nrow(weights)) stop('No SNP weights for retained models')
if (any(!valid_id(weights$gene) | !valid_id(weights$rsid) | !is.finite(weights$weight) |
        !valid_id(weights$ref_allele) | !valid_id(weights$eff_allele) |
        weights$ref_allele == weights$eff_allele)) stop('Invalid SNP weights or alleles')
if (anyDuplicated(weights, by = c('gene', 'rsid'))) stop('Conflicting weights for a gene/rsid pair')
if (!setequal(extra$gene, weights$gene)) stop('Some retained models lack SNP weights')
counts <- weights[, .(actual_n = .N), by = gene]
n <- counts$actual_n[match(extra$gene, counts$gene)]
if (any(!is.na(extra$n.snps.in.model) & extra$n.snps.in.model != n)) {
  stop('Reported n_snps_in_model does not match actual SNP weights')
}
extra[, n.snps.in.model := n]
setorder(weights, gene, rsid)

# III. SNP covariances --------------------------------------------------------
cat('\n-- SNP covariances --\n')
covars <- rbindlist(lapply(chroms, function(ch) {
  d <- read_chr(ch, 'covariances')
  d <- d[field(d, c('gene_id', 'gene', 'GENE')) %chin% extra$gene]
  data.table(
    GENE = field(d, c('gene_id', 'gene', 'GENE')),
    RSID1 = field(d, c('rsid1', 'RSID1')),
    RSID2 = field(d, c('rsid2', 'RSID2')),
    VALUE = num(field(d, c('corvarianceValues', 'covarianceValues', 'VALUE')))
  )
}))
# Keep only SNPs in the retained model, using feature-specific SNP keys.
covars <- covars[weights[, .(GENE = gene, RSID1 = rsid)], on = .(GENE, RSID1), nomatch = 0L]
covars <- covars[weights[, .(GENE = gene, RSID2 = rsid)], on = .(GENE, RSID2), nomatch = 0L]
if (!nrow(covars) || any(!is.finite(covars$VALUE))) stop('Missing or invalid covariances')
# Canonicalize pairs so full and triangular covariance inputs both work.
covars[RSID1 > RSID2, c('RSID1', 'RSID2') := .(RSID2, RSID1)]
covars <- unique(covars)
if (anyDuplicated(covars, by = c('GENE', 'RSID1', 'RSID2'))) stop('Conflicting covariance values')
if (any(covars[RSID1 == RSID2, VALUE] <= 0)) stop('Non-positive SNP variance')
observed <- covars[, .(pairs = .N), by = GENE]
expected <- counts[, .(GENE = gene, pairs = as.double(actual_n) * (actual_n + 1) / 2)]
pairs <- observed$pairs[match(expected$GENE, observed$GENE)]
if (anyNA(pairs) || any(pairs != expected$pairs)) stop('Incomplete covariance matrix for one or more models')
setorder(covars, GENE, RSID1, RSID2)
setorder(extra, gene)

# IV. Export MetaXcan files ----------------------------------------------------
# Stage all files before replacing existing outputs.
write_outputs <- function() {
  tmp <- tempfile(pattern = '.model_', tmpdir = output_dir)
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  dbfile <- file.path(tmp, paste0(prefix, '.db'))
  db <- dbConnect(SQLite(), dbname = dbfile)
  tryCatch({
    dbWithTransaction(db, {
      dbWriteTable(db, 'extra', as.data.frame(extra))
      dbWriteTable(db, 'weights', as.data.frame(weights))
      dbWriteTable(db, 'model_summaries_all', as.data.frame(model_summaries_all))
      dbExecute(db, 'CREATE UNIQUE INDEX extra_gene ON extra(gene)')
      dbExecute(db, 'CREATE UNIQUE INDEX weights_gene_rsid ON weights(gene, rsid)')
      dbExecute(db, 'CREATE INDEX weights_rsid ON weights(rsid)')
    })
  }, finally = dbDisconnect(db))
  fwrite(extra, file.path(tmp, paste0(prefix, '_model_summaries.csv')))
  fwrite(covars, file.path(tmp, paste0(prefix, '_cov.txt.gz')), sep = '\t', compress = 'gzip')
  files <- list.files(tmp, full.names = TRUE)
  if (!all(file.rename(files, file.path(output_dir, basename(files))))) stop('Could not publish all output files')
}
write_outputs()
cat('\nModels:', nrow(extra), '\nWeights:', nrow(weights), '\nCovariances:', nrow(covars), '\n')
cat('DB: ', file.path(output_dir, paste0(prefix, '.db')), '\n', sep = '')
cat('Covariance: ', file.path(output_dir, paste0(prefix, '_cov.txt.gz')), '\n', sep = '')
cat('Summary: ', file.path(output_dir, paste0(prefix, '_model_summaries.csv')), '\n', sep = '')
