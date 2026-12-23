# Shared by the VUMC lead-variant and tensorQTL steps.
qtl_names <- c(expr = "Expr", apa = "APA", splice = "Splice", protein = "Protein")

qtl_inputs <- function(args) {
    dry <- "--dry-run" %in% args
    args <- args[args != "--dry-run"]
    if (length(args) != 4L || !setequal(args[c(1,3)], c("--config", "--analysis")))
        stop("Usage: --config FILE --analysis Expr|APA|Splice|Protein [--dry-run]")
    cfg <- yaml::read_yaml(args[match("--config", args) + 1L])
    analysis <- unname(qtl_names[tolower(args[match("--analysis", args) + 1L])])
    if (is.na(analysis)) stop("Expected Expr, APA, Splice or Protein")
    section <- paste0(analysis, "_QTLs")
    q <- cfg[[section]]
    if (is.null(q)) stop("Missing ", section)
    path <- function(key) {
        x <- q[[key]]
        if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x))
            stop("Missing ", section, ".", key)
        x
    }
    list(cfg = cfg, q = q, analysis = analysis, path = path, dry = dry)
}

# IDs may already be genotype IIDs. Map protein aliases consistently in 01 and 01c.
qtl_sample_ids <- function(ids, map) {
    ids <- as.character(ids)
    if (!is.null(map)) {
        tbl <- data.table::fread(map$file, colClasses = "character", check.names = FALSE)
        src <- tbl[[map$protein_id_column]]
        dst <- tbl[[map$genotype_id_column]]
        if (is.null(src) || is.null(dst) || anyNA(src) || anyNA(dst) ||
            any(!nzchar(src)) || any(!nzchar(dst)) || anyDuplicated(src) || anyDuplicated(dst))
            stop("Expected a one-to-one sample map with both configured ID columns")
        i <- match(ids, src)
        if (any(!is.na(i) & ids %in% dst & ids != dst[i]))
            stop("Ambiguous protein/genotype ID in sample map")
        ids[!is.na(i)] <- dst[i[!is.na(i)]]
    }
    if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
        stop("Missing or duplicate phenotype sample IDs after mapping")
    ids
}
