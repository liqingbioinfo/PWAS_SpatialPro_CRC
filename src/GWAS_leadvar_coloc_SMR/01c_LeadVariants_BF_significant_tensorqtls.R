#!/usr/bin/env Rscript
# Extract significant features for tensorQTL. The five positional arguments remain supported.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
opt <- NULL
if (any(startsWith(args, "--"))) {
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
  gtf_file <- NULL
  output_file <- opt$path("lm_cis_trans_tensorqtl_pheno")
} else {
  if (length(args) != 5L) stop("Supply --config FILE --analysis TYPE or BED CIS TRANS GTF OUTPUT")
  bed_file <- args[1]
  csv_files <- c(cis = args[2], trans = args[3])
  gtf_file <- args[4]
  output_file <- args[5]
}
for (path in c(bed_file, csv_files, gtf_file)) {
  if (!file.exists(path)) stop("File not found: ", path)
}

if (!grepl("\\.pheno\\.txt\\.gz$", output_file, ignore.case = TRUE)) {
  stop("Output filename must end with .pheno.txt.gz")
}

report_file <- sub(
  "\\.pheno\\.txt\\.gz$", "_mapping_report.csv",
  output_file, ignore.case = TRUE
)

read_text <- function(path) {
  con <- if (grepl("\\.gz$", path, ignore.case = TRUE)) {
    gzfile(path, "rt")
  } else {
    file(path, "rt")
  }

  on.exit(close(con))
  readLines(con, warn = FALSE)
}

get_attribute <- function(attributes, key) {
  pattern <- paste0('(?:^|;)[[:space:]]*', key, ' "([^"]+)"')
  matches <- regmatches(
    attributes,
    regexec(pattern, attributes, perl = TRUE)
  )

  vapply(matches, function(x) {
    if (length(x) >= 2L) x[2] else NA_character_
  }, character(1))
}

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

# YAML mode: read the same matrix as the regression, never derive locations.
if (!is.null(opt)) {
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
} else {
# Legacy positional mode also supports symbol-to-Ensembl conversion.

# IDs present verbatim in the BED's 4th column need no GTF lookup.
bed_feature_ids <- fread(
  text = read_text(bed_file), sep = "\t", header = TRUE, select = 4L,
  colClasses = "character", na.strings = NULL, check.names = FALSE
)[[1L]]
direct_ids <- intersect(requested$gene_name, bed_feature_ids)
gtf_symbols <- setdiff(requested$gene_name, direct_ids)
message("Requested IDs found verbatim in BED: ", length(direct_ids),
        " | left for GTF symbol lookup: ", length(gtf_symbols))
rm(bed_feature_ids)

annotation <- data.table(ensembl_id = character(0), gene_name = character(0))
if (length(gtf_symbols)) {
# Read GTF gene annotations.
message("Reading GTF...")
gtf_lines <- read_text(gtf_file)
gtf_lines <- gtf_lines[
  !startsWith(gtf_lines, "#") &
    grepl("^[^\t]*\t[^\t]*\tgene\t", gtf_lines)
]

if (!length(gtf_lines)) stop("No gene records found in GTF.")

gtf <- fread(
  text = gtf_lines,
  sep = "\t",
  header = FALSE,
  quote = "",
  select = 9L,
  col.names = "attributes"
)
rm(gtf_lines)

annotation <- unique(data.table(
  ensembl_id = sub(
    "\\.[0-9]+$", "",
    get_attribute(gtf$attributes, "gene_id")
  ),
  gene_name = get_attribute(gtf$attributes, "gene_name")
))

annotation <- annotation[
  !is.na(ensembl_id) & !is.na(gene_name) & nzchar(gene_name)
]
rm(gtf)
}

selected_mapping <- annotation[
  gene_name %in% gtf_symbols
]

conflicts <- selected_mapping[
  , .(n_symbols = uniqueN(gene_name)), by = ensembl_id
][n_symbols > 1L]

if (nrow(conflicts)) {
  stop(
    "Multiple requested symbols map to the same Ensembl ID: ",
    paste(conflicts$ensembl_id, collapse = ", ")
  )
}

# Read expression BED.
message("Reading expression BED...")
expression <- fread(
  text = read_text(bed_file),
  sep = "\t",
  header = TRUE,
  colClasses = "character",
  na.strings = NULL,
  check.names = FALSE
)

if (ncol(expression) < 5L) stop("Expected BED columns: chromosome, start, end, gene_id, samples...")
if (names(expression)[4L] != "gene_id") {
  if ("gene_id" %in% names(expression)) stop("BED has gene_id, but not as its 4th column.")
  message("BED 4th column '", names(expression)[4L], "' used as gene_id")
  setnames(expression, 4L, "gene_id")
}

bed_ids <- sub("\\.[0-9]+$", "", expression$gene_id)

# Select each input BED row once, preserving input order: verbatim ID matches first,
# then GTF symbol matches for the IDs that were not found verbatim.
direct_idx <- which(expression$gene_id %in% direct_ids)
gtf_idx <- setdiff(which(bed_ids %in% selected_mapping$ensembl_id), direct_idx)
indices <- sort(c(direct_idx, gtf_idx))
extracted <- copy(expression[indices])

relabel <- indices %in% gtf_idx
extracted[relabel, gene_id := selected_mapping$gene_name[
  match(bed_ids[indices[relabel]], selected_mapping$ensembl_id)
]]

# Build one mapping report.
report <- rbindlist(lapply(requested$gene_name, function(symbol) {
  mapped <- selected_mapping[
    gene_name == symbol, unique(ensembl_id)
  ]
  present <- intersect(mapped, bed_ids)

  status <- if (symbol %in% direct_ids) {
    "matched_direct"
  } else if (!length(mapped)) {
    "not_in_gtf"
  } else if (!length(present)) {
    "not_in_bed"
  } else if (length(present) > 1L) {
    "multiple_bed_matches"
  } else {
    "matched"
  }

  data.table(
    gene_name = symbol,
    source = requested[gene_name == symbol, source],
    ensembl_ids = paste(mapped, collapse = ";"),
    bed_gene_ids = if (symbol %in% direct_ids) symbol else paste(
      unique(expression$gene_id[bed_ids %in% present]),
      collapse = ";"
    ),
    status = status
  )
}))

phenotypes <- extracted[, seq.int(4L, ncol(extracted)), with = FALSE]
}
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
  stop("Empty or ambiguous tensorQTL phenotype IDs. Check BED and GTF mapping.")
if (!is.null(opt)) {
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
}
dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
write_gzip_pheno(phenotypes, output_file)
fwrite(report, report_file)

message("Requested unique IDs: ", nrow(requested))
message("Extracted phenotype rows: ", nrow(phenotypes))
message("Phenotypes: ", output_file)
message("Mapping report: ", report_file)
