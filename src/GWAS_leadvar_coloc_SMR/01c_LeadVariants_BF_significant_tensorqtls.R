#!/usr/bin/env Rscript
# Extract significant features by exact phenotype ID using the cohort YAML.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file)), "qtl_config.R"))
opt <- qtl_inputs(args)
# Use the same regional genotype panel as run_tensorqtl.R.
psam_file <- paste0(opt$path("tensorqtl_gwasloci_regions"), ".psam")
if (!file.exists(psam_file)) stop("Missing genotype PSAM: ", psam_file)
psam <- read.delim(psam_file, check.names = FALSE, colClasses = "character")
names(psam) <- sub("^#", "", names(psam))
if (sum(names(psam) == "IID") != 1L || !nrow(psam) ||
    anyNA(psam$IID) || any(!nzchar(trimws(psam$IID))) || anyDuplicated(psam$IID))
  stop("Expected unique, nonempty genotype IIDs in ", psam_file)
# Reuse the exact phenotype keys from stage 01. No feature positions or GTF needed.
matrix_file <- opt$q[["tensorqtl_matrix_file"]]
if (is.null(matrix_file) && opt$analysis == "Expr") matrix_file <- opt$cfg$TWAS$residuals_file
id_col <- if (is.null(matrix_file)) 4L else 1L
bed_file <- if (is.null(matrix_file)) opt$path("tensorqtl_bed_file") else matrix_file
if (is.null(bed_file)) stop("Missing TWAS.residuals_file")
csv_files <- c(cis = opt$path("lm_cis"), trans = opt$path("lm_trans"))
output_file <- opt$path("lm_cis_trans_tensorqtl_pheno")
for (path in c(bed_file, csv_files)) {
  if (!file.exists(path)) stop("File not found: ", path)
}

if (!grepl("\\.pheno\\.txt\\.gz$", output_file, ignore.case = TRUE)) {
  stop("Output filename must end with .pheno.txt.gz")
}

report_file <- sub(
  "\\.pheno\\.txt\\.gz$", "_mapping_report.csv",
  output_file, ignore.case = TRUE
)

# Combine requested symbols, retaining their cis/trans membership.
requested <- rbindlist(lapply(names(csv_files), function(source) {
  x <- fread(csv_files[[source]], na.strings = NULL)

  if (!"gene_id" %in% names(x)) {
    stop("Missing gene_id column: ", csv_files[[source]])
  }

  symbols <- trimws(as.character(x$gene_id))
  symbols <- unique(symbols[!is.na(symbols) & nzchar(symbols)])

  data.table(
    gene_name = symbols,
    source = rep(source, length(symbols))
  )
}))

requested <- requested[
  , .(source = paste(sort(unique(source)), collapse = ";")),
  by = gene_name
]

if (!nrow(requested)) stop("Neither BF table contains significant phenotypes.")

values <- fread(bed_file, check.names = FALSE, na.strings = NULL,
                colClasses = list(character = id_col))
if (ncol(values) <= id_col) stop("Missing sample columns in ", bed_file)
ids <- values[[id_col]]
if (anyDuplicated(ids)) stop("Duplicate phenotype IDs in ", bed_file)
idx <- match(requested$gene_name, ids)
if (anyNA(idx)) stop("BF IDs missing from phenotype matrix: ",
                     paste(head(requested$gene_name[is.na(idx)]), collapse = ", "))
phenotypes <- values[idx, seq.int(id_col, ncol(values)), with = FALSE]
setnames(phenotypes, 1L, "gene_id")
report <- copy(requested)
report[, status := "matched_direct"]
rm(values)

# Write gene_id and sample columns only, so TensorQTL skips distance-based cis filtering.
write_gzip_pheno <- function(x, path) {
  con <- gzfile(path, open = "wt")
  on.exit(close(con))
  write.table(
    as.data.frame(x),
    file = con,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE,
    na = ""
  )
}

if (!nrow(phenotypes) || anyDuplicated(phenotypes$gene_id))
  stop("Empty or ambiguous tensorQTL phenotype IDs. Check the phenotype matrix.")
# Resolve protein aliases before matching. Preserve phenotype column order.
sample_map <- if (opt$analysis == "Protein") opt$q$sample_map else NULL
donors <- qtl_sample_ids(names(phenotypes)[-1L], sample_map)
keep <- donors %in% psam$IID
message(opt$cfg$COHORT, " ", opt$analysis, ": retained ", sum(keep), "/",
        length(donors), " phenotype donors, excluded ", sum(!keep),
        " absent from ", psam_file)
if (!any(keep)) stop("No phenotype donors match genotype IIDs in ", psam_file)
phenotypes <- phenotypes[, c(1L, which(keep) + 1L), with = FALSE]
setnames(phenotypes, c("gene_id", donors[keep]))

if (anyDuplicated(names(phenotypes)) ||
    !all(vapply(phenotypes[, -1L, with = FALSE],
                function(x) is.numeric(x) && all(is.finite(x)), logical(1))))
  stop("Require unique sample names and finite numeric residuals")
if (opt$dry) {
  message(nrow(phenotypes), " BF phenotypes and ", ncol(phenotypes)-1L,
          " samples validated. Planned output: ", output_file)
  quit(save = "no")
}
dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
write_gzip_pheno(phenotypes, output_file)
fwrite(report, report_file)

message("Requested unique IDs: ", nrow(requested))
message("Extracted phenotype rows: ", nrow(phenotypes))
message("Phenotypes: ", output_file)
message("Mapping report: ", report_file)
