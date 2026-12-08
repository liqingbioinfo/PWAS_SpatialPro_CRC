#!/usr/bin/env Rscript
# Bonferroni filtering of lead-variant regressions, separately by GWAS cohort
# and cis/trans class. Combined outputs retain these cohort-specific cutoffs.
# From src/:
# Rscript GWAS_leadvar_coloc_SMR/01b_LeadVariants_BF_significant.R --config config/config_cra_vumc.yaml --analysis Expr --cohort ALL
# Rscript GWAS_leadvar_coloc_SMR/01b_LeadVariants_BF_significant.R --config config/config_cra_vumc.yaml --analysis APA --cohort ALL
# Rscript GWAS_leadvar_coloc_SMR/01b_LeadVariants_BF_significant.R --config config/config_cra_vumc.yaml --analysis Splice --cohort ALL
# Expr reads Expr_QTLs.lm_outdir/Expr_<cohort>_leadvar_expr_lm.csv;
# APA reads APA_QTLs.lm_outdir/APA_<cohort>_leadvar_apa_lm.csv;
# Splice reads Splice_QTLs.lm_outdir/Splice_<cohort>_leadvar_splice_lm.csv.
# --dry-run checks the selected input files and their headers.

suppressPackageStartupMessages({
    library(data.table)
    library(yaml)
})
`%||%` <- function(a, b) if (is.null(a)) b else a
die <- function(...) stop(..., call. = FALSE)

opt <- list(config = NULL, analysis = "Expr", cohort = "ALL", dry_run = FALSE)
args <- if (exists("BF_ARGS")) BF_ARGS else commandArgs(trailingOnly = TRUE)
i <- 1L
while (i <= length(args)) {
    flag <- args[i]
    if (flag == "--dry-run") {
        opt$dry_run <- TRUE
        i <- i + 1L
        next
    }
    if (!flag %in% c("--config", "--analysis", "--cohort")) die("Unknown argument: ", flag)
    if (i == length(args) || startsWith(args[i + 1L], "--")) die("Missing value for ", flag)
    opt[[sub("^--", "", flag)]] <- args[i + 1L]
    i <- i + 2L
}
if (is.null(opt$config)) die("Pass --config config/config_cra_vumc.yaml")
ANALYSES <- c(expr = "Expr", apa = "APA", splice = "Splice")
akey <- tolower(opt$analysis)
if (!akey %in% names(ANALYSES)) die("--analysis supports Expr, APA or Splice")
ANALYSIS <- unname(ANALYSES[akey])
cfg <- read_yaml(opt$config)
if (ANALYSIS == "Expr") {
    QNAME <- "Expr_QTLs"
    Q <- cfg$Expr_QTLs %||% cfg$Expr_QTL %||% die("Config has no Expr_QTLs block")
} else if (ANALYSIS == "APA") {
    QNAME <- "APA_QTLs"
    Q <- cfg$APA_QTLs %||% cfg$APA_QTL %||% die("Config has no APA_QTLs block")
} else {
    QNAME <- "Splice_QTLs"
    Q <- cfg$Splice_QTLs %||% cfg$Splice_QTL %||% die("Config has no Splice_QTLs block")
}
gwas <- cfg$TWAS$association$gwas %||% cfg$ASSOCIATION_DEFAULTS$gwas
if (!length(gwas)) die("Config has no association GWAS cohorts")
cohorts <- vapply(gwas, function(x) x$name %||% die("GWAS cohort needs a name"), character(1))
if (anyDuplicated(toupper(cohorts))) die("Duplicate GWAS cohort names")
if (toupper(opt$cohort) != "ALL") {
    selected <- match(toupper(strsplit(opt$cohort, ",", fixed = TRUE)[[1]]), toupper(cohorts))
    if (anyNA(selected)) die("--cohort must be ALL or one of: ", paste(cohorts, collapse = ", "))
    cohorts <- cohorts[unique(selected)]
}

RES_DIR <- Sys.getenv("BF_RES_DIR", unset = Q$lm_outdir %||% "")
if (!nzchar(RES_DIR)) die(QNAME, "$lm_outdir is required")
OUT_DIR <- Sys.getenv("BF_OUT_DIR", unset = Q$bf_outdir %||% RES_DIR)
CHUNK <- suppressWarnings(as.integer(Sys.getenv("BF_CHUNK", unset = as.character(Q$bf_chunk %||% 500000L))))
PREFILTER <- suppressWarnings(as.numeric(Sys.getenv("BF_PREFILTER", unset = as.character(Q$bf_prefilter %||% 1e-4))))
ALPHA <- Q$bf_alpha %||% 0.05
if (length(CHUNK) != 1L || is.na(CHUNK) || CHUNK < 1L) die("bf_chunk must be a positive integer")
if (length(PREFILTER) != 1L || !is.finite(PREFILTER) || PREFILTER <= 0 || PREFILTER > 1)
    die("bf_prefilter must be in (0, 1]")
if (length(ALPHA) != 1L || !is.numeric(ALPHA) || !is.finite(ALPHA) || ALPHA <= 0 || ALPHA > 1)
    die("bf_alpha must be in (0, 1]")

prefix <- function(cohort) paste(ANALYSIS, cohort, sep = "_")
res_file <- function(cohort) file.path(RES_DIR, paste0(prefix(cohort), "_leadvar_", tolower(ANALYSIS), "_lm.csv"))
out_file <- function(cohort, suffix) file.path(OUT_DIR, paste0(prefix(cohort), "_", suffix, ".csv"))
CIS_LAB <- paste0("leadvar_cis", ANALYSIS)
TRANS_LAB <- paste0("leadvar_trans", ANALYSIS)

# Do not use Expr_QTLs.bed_file: the current config points to protein data.
# Optional BED export requires an explicitly configured RNA phenotype BED.
BED_FILE <- Q$bf_bed_file
BED_OUT_DIR <- Q$bf_bed_outdir %||% OUT_DIR
GENE_GTF <- cfg$TWAS$gene_annot_file %||% cfg$gene_annot_file
required <- vapply(cohorts, res_file, character(1))
# Expr BED rows are keyed on gene IDs, so symbols need the GTF; APA and Splice BED
# rows are keyed on the feature (APA site / intron) ID itself and are matched verbatim.
if (!is.null(BED_FILE)) required <- c(required, BED_FILE,
    if (ANALYSIS == "Expr") GENE_GTF %||% die("gene_annot_file is required for Expr BED exports"))
missing <- required[!file.exists(required)]
if (length(missing)) die("Missing input files:\n", paste(missing, collapse = "\n"))
for (cohort in cohorts) {
    hdr <- names(fread(res_file(cohort), nrows = 0L, check.names = FALSE))
    if (!all(c("Cis_Trans", "gene_id", "p") %in% hdr))
        die("Missing Cis_Trans/gene_id/p columns: ", res_file(cohort))
}
message("Analysis: ", ANALYSIS, " | cohorts: ", paste(cohorts, collapse = ", "))
message("Results: ", RES_DIR, " | outputs: ", OUT_DIR)
message("Bonferroni alpha: ", ALPHA, "; separate cis/trans correction within each cohort")
if (opt$dry_run) {
    message("--dry-run: selected input paths and regression headers are valid; no outputs written.")
    quit(save = "no", status = 0)
}
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Stream all rows for denominators; keep only low-p candidates in memory.
# Missing p-values remain in the test counts, matching the previous conservative rule.
scan_file <- function(path, keep_thresh, cohort) {
    con <- file(path, "r")
    on.exit(close(con))
    hdr <- readLines(con, n = 1L, warn = FALSE)
    empty <- fread(path, nrows = 0L, check.names = FALSE)
    n_cis <- n_trans <- n_other <- n_rows <- n_missing_p <- 0
    candidates <- list()
    repeat {
        lines <- readLines(con, n = CHUNK, warn = FALSE)
        if (!length(lines)) break
        dt <- fread(text = paste(c(hdr, lines), collapse = "\n"),
                    check.names = FALSE, showProgress = FALSE)
        pvals <- suppressWarnings(as.numeric(dt$p))
        if (any(!is.na(dt$p) & !is.finite(pvals)) || any(pvals < 0 | pvals > 1, na.rm = TRUE))
            die("Invalid p-values in ", path)
        dt[, p := pvals]
        if ("GWAS_cohort" %in% names(dt) && any(is.na(dt$GWAS_cohort) | dt$GWAS_cohort != cohort))
            die("GWAS_cohort does not match ", cohort, " in ", path)
        if ("CellType" %in% names(dt) && any(is.na(dt$CellType) | dt$CellType != ANALYSIS))
            die("CellType does not match ", ANALYSIS, " in ", path)
        n_rows <- n_rows + nrow(dt)
        n_cis <- n_cis + sum(dt$Cis_Trans == CIS_LAB, na.rm = TRUE)
        n_trans <- n_trans + sum(dt$Cis_Trans == TRANS_LAB, na.rm = TRUE)
        n_other <- n_other + sum(!dt$Cis_Trans %in% c(CIS_LAB, TRANS_LAB))
        n_missing_p <- n_missing_p + sum(is.na(pvals))
        hit <- dt[is.finite(p) & p <= keep_thresh & Cis_Trans %in% c(CIS_LAB, TRANS_LAB)]
        if (nrow(hit)) candidates[[length(candidates) + 1L]] <- hit
    }
    list(n_rows = n_rows, n_cis = n_cis, n_trans = n_trans,
         n_other = n_other, n_missing_p = n_missing_p,
         cand = if (length(candidates)) rbindlist(candidates) else empty)
}

# RNA BED exports use the GTF to translate residual-CSV gene symbols to Ensembl IDs.
# The BED body and sample columns are preserved verbatim.
if (!is.null(BED_FILE)) {
    dir.create(BED_OUT_DIR, recursive = TRUE, showWarnings = FALSE)
    gene_map <- list()
    if (ANALYSIS == "Expr") {
    head_lines <- readLines(GENE_GTF, n = 50L, warn = FALSE)
    n_skip <- sum(cumsum(!startsWith(head_lines, "#")) == 0L)
    gm <- fread(GENE_GTF, sep = "\t", header = FALSE, skip = n_skip, quote = "",
                select = c(3L, 9L), col.names = c("feature", "attr"))
    gm <- gm[feature == "gene"]
    gm[, gene_id := sub('.*gene_id "([^"]+)".*', "\\1", attr)]
    gm[, gene_name := sub('.*gene_name "([^"]+)".*', "\\1", attr)]
    gm <- gm[grepl('gene_name "', attr), .(gene_id, gene_name)]
    gene_map <- split(gm$gene_id, gm$gene_name)
    rm(gm)
    }
    con <- if (grepl("[.]gz$", BED_FILE)) gzfile(BED_FILE, "rt") else file(BED_FILE, "rt")
    bed_header <- readLines(con, n = 1L, warn = FALSE)
    bed_body <- readLines(con, warn = FALSE)
    close(con)
    if (!length(bed_header) || length(strsplit(bed_header, "\t")[[1]]) < 5L)
        die("RNA BED needs chromosome/start/end/gene ID plus sample columns")
    bed_ids <- sub("^(?:[^\t]*\t){3}([^\t]*)\t.*$", "\\1", bed_body, perl = TRUE)
    bed_base <- if (ANALYSIS == "Expr") sub("[.][0-9]+$", "", bed_ids) else bed_ids
}
write_subset_bed <- function(ids, cohort, cls) {
    ids <- unique(as.character(ids))
    targets <- if (ANALYSIS == "Expr")
        lapply(ids, function(id) sub("[.][0-9]+$", "", unique(c(id, gene_map[[id]]))))
    else as.list(ids)
    keep <- bed_base %in% unique(unlist(targets))
    absent <- ids[!vapply(targets, function(x) any(x %in% bed_base), logical(1))]
    stem <- file.path(BED_OUT_DIR, paste0(prefix(cohort), "_sig", cls))
    con <- gzfile(paste0(stem, ".tensorqtl.bed.gz"), "wt")
    writeLines(c(bed_header, bed_body[keep]), con)
    close(con)
    writeLines(absent, paste0(stem, ".absent_genes.txt"))
    message("  ", cls, " RNA BED: ", sum(keep), " rows; ", length(absent), " requested genes absent")
}

cis_list <- trans_list <- summaries <- list()
for (cohort in cohorts) {
    path <- res_file(cohort)
    message(cohort, ": scanning ", round(file.size(path) / 2^30, 2), " GB")
    s <- scan_file(path, PREFILTER, cohort)
    cutoff_cis <- if (s$n_cis > 0) ALPHA / s$n_cis else NA_real_
    cutoff_trans <- if (s$n_trans > 0) ALPHA / s$n_trans else NA_real_
    cutoffs <- c(cutoff_cis, cutoff_trans)
    if (any(cutoffs > PREFILTER, na.rm = TRUE)) {
        loose <- max(cutoffs, na.rm = TRUE)
        message("  re-scanning at ", loose, " to include all significance candidates")
        s$cand <- scan_file(path, loose, cohort)$cand
    }
    cand <- s$cand
    if (!"GWAS_cohort" %in% names(cand)) cand[, GWAS_cohort := rep(cohort, .N)]
    cis <- if (is.na(cutoff_cis)) cand[0] else cand[Cis_Trans == CIS_LAB & p < cutoff_cis]
    trans <- if (is.na(cutoff_trans)) cand[0] else cand[Cis_Trans == TRANS_LAB & p < cutoff_trans]
    cis[, bonferroni_cutoff := rep(cutoff_cis, .N)]
    trans[, bonferroni_cutoff := rep(cutoff_trans, .N)]
    setorder(cis, p)
    setorder(trans, p)
    fwrite(cis, out_file(cohort, "cis_BFsig"))
    fwrite(trans, out_file(cohort, "trans_BFsig"))
    cis_list[[cohort]] <- cis
    trans_list[[cohort]] <- trans
    summary <- data.table(
        Analysis = ANALYSIS, GWAS_cohort = cohort, alpha = ALPHA,
        n_tests_total = s$n_rows, n_tests_cis = s$n_cis, n_tests_trans = s$n_trans,
        n_tests_unclassified = s$n_other, n_missing_p = s$n_missing_p,
        bonferroni_cutoff_cis = cutoff_cis, bonferroni_cutoff_trans = cutoff_trans,
        n_significant_cis = nrow(cis), n_significant_trans = nrow(trans),
        n_unique_genes_cis = uniqueN(cis$gene_id), n_unique_genes_trans = uniqueN(trans$gene_id))
    fwrite(summary, out_file(cohort, "BF_summary"))
    summaries[[cohort]] <- summary
    if (!is.null(BED_FILE)) {
        write_subset_bed(cis$gene_id, cohort, "cis")
        write_subset_bed(trans$gene_id, cohort, "trans")
    }
    message("  cis: ", nrow(cis), "/", s$n_cis, " (p < ", signif(cutoff_cis, 5),
            "); trans: ", nrow(trans), "/", s$n_trans, " (p < ", signif(cutoff_trans, 5), ")")
}
if (length(cohorts) > 1L) {
    fwrite(rbindlist(cis_list, use.names = TRUE, fill = TRUE), out_file(paste(cohorts, collapse ="_"), "cis_BFsig"))
    fwrite(rbindlist(trans_list, use.names = TRUE, fill = TRUE), out_file(paste(cohorts, collapse ="_"), "trans_BFsig"))
    fwrite(rbindlist(summaries), out_file(paste(cohorts, collapse ="_"), "BF_summary"))
}
message("Done. Outputs: ", OUT_DIR)
