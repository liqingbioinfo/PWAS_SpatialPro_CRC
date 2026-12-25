# Rebuild a combined table from the original manifest, runner statuses and .smr files.
# Use character columns to preserve IDs, allele labels and the original precision.
read_tsv <- function(path) {
    read.delim(path, quote = "", comment.char = "", check.names = FALSE,
               colClasses = "character", fill = FALSE)
}

collect_smr <- function(manifest) {
    stopifnot(endsWith(manifest, ".manifest.tsv"))
    stem <- sub("[.]manifest[.]tsv$", "", manifest)
    m <- read_tsv(manifest)
    s <- read_tsv(paste0(stem, ".run_status.tsv"))
    stopifnot(all(c("task_out_prefix", "status") %in% names(m)),
              all(c("smr_file", "run_status", "message", "log_file", "n_ld_snps") %in% names(s)))
    # Legacy skipped tasks can all have the same placeholder NA.smr path.
    valid <- !is.na(m$task_out_prefix) & nzchar(m$task_out_prefix)
    m$smr_file <- ifelse(valid, paste0(m$task_out_prefix, ".smr"), NA_character_)
    if (anyDuplicated(m$smr_file[valid]) ||
        anyDuplicated(s$smr_file[s$smr_file %in% m$smr_file[valid]]))
        stop("Ambiguous SMR file paths in manifest or run status")
    idx <- match(m$smr_file, s$smr_file)
    idx[!valid] <- NA_integer_
    if ("message" %in% names(m)) names(m)[names(m) == "message"] <- "prep_message"
    for (nm in c("run_status", "n_ld_snps", "log_file", "message")) m[[nm]] <- s[[nm]][idx]
    fields <- c("b_SMR", "se_SMR", "p_SMR", "p_HEIDI", "nsnp_HEIDI")
    for (nm in fields) m[[nm]] <- rep(NA_character_, nrow(m))
    clean <- function(x) gsub("[\\t\\r\\n]+", " ", x, perl = TRUE)
    for (i in seq_len(nrow(m))) {
        if (!identical(m$status[i], "prepared")) {
            m$run_status[i] <- "SKIPPED_PREP"
            m$message[i] <- paste0("prep_status=", m$status[i])
            if ("prep_message" %in% names(m) && !is.na(m$prep_message[i]) && nzchar(m$prep_message[i]))
                m$message[i] <- paste(m$message[i], clean(m$prep_message[i]))
            next
        }
        if (is.na(m$run_status[i]) || !nzchar(m$run_status[i])) {
            m$run_status[i] <- "NOT_REPORTED"
            m$message[i] <- "No matching runner status"
            next
        }
        if (m$run_status[i] != "COMPLETED") next
        f <- m$smr_file[i]
        if (!file.exists(f) || !isTRUE(file.size(f) > 0)) {
            m$run_status[i] <- "NO_SMR_OUTPUT"
            m$message[i] <- "Missing or empty .smr file"
            next
        }
        z <- tryCatch(read_tsv(f), error = identity)
        if (inherits(z, "error")) {
            m$run_status[i] <- "SMR_READ_ERROR"
            m$message[i] <- clean(conditionMessage(z))
            next
        }
        if (!nrow(z)) {
            m$run_status[i] <- "NO_SMR_OUTPUT"
            m$message[i] <- "Header-only .smr file"
            next
        }
        if (nrow(z) != 1L || !all(fields %in% names(z)) ||
            !is.finite(suppressWarnings(as.numeric(z$p_SMR[1])))) {
            m$run_status[i] <- "INVALID_SMR_OUTPUT"
            m$message[i] <- if (nrow(z) != 1L) paste("Unexpected result rows:", nrow(z)) else
                if (!all(fields %in% names(z))) paste("Missing columns:", paste(setdiff(fields, names(z)), collapse = ", ")) else
                "No finite SMR P value"
            next
        }
        for (nm in names(z)) {
            if (!nm %in% names(m)) m[[nm]] <- rep(NA_character_, nrow(m))
            m[[nm]][i] <- z[[nm]]
        }
        if (!is.finite(suppressWarnings(as.numeric(z$p_HEIDI))))
            m$message[i] <- "SMR estimate available, HEIDI P unavailable"
    }
    path <- paste0(stem, ".SMR_HEIDI.results.tsv")
    write.table(m, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    message("Wrote ", nrow(m), " associations to ", path)
    invisible(m)
}

if (sys.nframe() == 0L) collect_smr(commandArgs(TRUE)[1])
