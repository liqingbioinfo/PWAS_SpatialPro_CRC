#!/usr/bin/env Rscript
# Run after 01c in the environment containing tensorQTL.
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
script_dir <- dirname(normalizePath(script_file))
source(file.path(script_dir, "qtl_config.R"))
source(file.path(script_dir, "coloc.R"))  # read_tasks uses the same GWAS window as coloc/SMR
opt <- qtl_inputs(commandArgs(TRUE))
settings <- utils::modifyList(opt$cfg$tensorqtl_defaults, opt$q[["tensorqtl"]] %||% list())
geno <- opt$path("tensorqtl_gwasloci_regions")
pheno <- opt$path("lm_cis_trans_tensorqtl_pheno")
output <- opt$path("tensorqtl_gwasloci_trans_parquet")
suffix <- ".trans_qtl_pairs.parquet"
if (!endsWith(output, suffix)) stop("Expected an output ending in ", suffix)
prefix <- substr(output, 1L, nchar(output) - nchar(suffix))
if (!nzchar(prefix) || endsWith(prefix, suffix)) stop("Invalid tensorQTL prefix: ", prefix)
if (!endsWith(pheno, ".pheno.txt.gz")) stop("Expected 01c .pheno.txt.gz output")
maf <- settings$maf_threshold
if (!is.numeric(maf) || length(maf) != 1L || !is.finite(maf) || maf < 0 || maf >= 0.5)
    stop("Invalid tensorqtl_defaults.maf_threshold")
if (!identical(settings$mode, "trans") || !isTRUE(settings$pval_threshold == 1))
    stop("Expected trans mode with pval_threshold 1 to retain regional pairs")
flank <- opt$q$lm_flank_bp
if (!is.numeric(flank) || length(flank) != 1L || !is.finite(flank) || flank <= 0)
    stop("Invalid lm_flank_bp")
# Use only the loci represented by BF hits. Each feature is tested against the
# union of these windows. coloc and SMR then select its specific lead pairs.
tasks <- data.table::rbindlist(lapply(c("cis","trans"), function(mode)
    read_tasks(opt$path(paste0("lm_", mode)), mode, flank)), fill = TRUE)
if (!nrow(tasks)) stop("No BF-significant associations")
regions <- unique(tasks[, .(chrom = as.integer(coloc_chr), start = coloc_start, end = coloc_end)])
data.table::setorder(regions, chrom, start, end)
regions[, locus := paste0("lead_", .I)]
region_file <- paste0(prefix, ".BF_leads.bed1")
subset_prefix <- paste0(prefix, ".BF_leads")
plink <- Sys.getenv("PLINK2_BIN", unset = settings$plink2_bin)
plink_args <- c("--pfile", geno, "--extract", "bed1", region_file, "--make-pgen",
                "--out", subset_prefix)
python <- Sys.getenv("TENSORQTL_PYTHON", unset = settings$python_bin)
args <- c("-m", "tensorqtl", subset_prefix, pheno, prefix, "--mode", settings$mode,
          if (isTRUE(settings$dosages)) "--dosages",
          "--maf_threshold", as.character(maf), "--pval_threshold", "1")
message(nrow(regions), " GWAS lead windows, +/- ", flank, " bp")
message(paste(shQuote(c(plink, plink_args)), collapse = " "))
message(paste(shQuote(c(python, args)), collapse = " "))
required <- c(pheno, paste0(geno, c(".pgen", ".pvar", ".psam")))
missing <- required[!file.exists(required) | file.size(required) == 0]
if (length(missing)) stop("Missing/empty tensorQTL inputs:\n", paste(missing, collapse = "\n"))
psam <- read.delim(paste0(geno, ".psam"), check.names = FALSE, colClasses = "character")
names(psam) <- sub("^#", "", names(psam))
if (!"IID" %in% names(psam) || anyDuplicated(psam$IID)) stop("Need unique PSAM IIDs")
con <- gzfile(pheno, "rt")
lines <- readLines(con, warn = FALSE)
close(con)
if (length(lines) < 2L) stop("No phenotype rows in ", pheno)
if (!setequal(sub("\t.*", "", lines[-1]), as.character(tasks$gene_id)))
    stop("Selected phenotypes do not match the BF tables. Rerun 01c.")
ids <- strsplit(lines[1], "\t", fixed = TRUE)[[1]][-1]
if (!length(ids) || anyDuplicated(ids)) stop("Missing or duplicated phenotype sample IDs")
unmatched <- setdiff(ids, psam$IID)
if (length(unmatched)) stop(length(unmatched), " phenotype IDs absent from PSAM. Check sample mapping.")
message(length(ids), " phenotype samples matched. Output: ", output)
if (opt$dry) quit(save = "no")
dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
data.table::fwrite(regions, region_file, sep = "\t", col.names = FALSE)
status <- system2(plink, shQuote(plink_args))
if (status != 0L) stop("PLINK 2 extraction failed with status ", status)
# A prefiltered source PGEN may cover a different set of loci.
variants <- data.table::fread(paste0(subset_prefix, ".pvar"), skip = "#CHROM",
                             select = 1:2, header = TRUE)
positions <- split(variants[[2]], chr(variants[[1]]))
covered <- vapply(seq_len(nrow(regions)), function(i) {
    pos <- positions[[as.character(regions$chrom[i])]]
    any(pos >= regions$start[i] & pos <= regions$end[i])
}, logical(1))
if (!all(covered)) stop(sum(!covered), " BF lead windows contain no variants. Check ",
                        geno, " against ", region_file)
status <- system2(python, shQuote(args))
if (status != 0L) stop("tensorQTL exited with status ", status)
if (!file.exists(output) || !file.size(output)) stop("Expected output missing: ", output)
