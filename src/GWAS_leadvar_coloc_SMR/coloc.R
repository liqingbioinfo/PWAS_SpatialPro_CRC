#!/usr/bin/env Rscript
# Rscript GWAS_leadvar_coloc_SMR/coloc.R --config config/config_crc_protein_vumc.yaml --analysis Expr
# Rscript GWAS_leadvar_coloc_SMR/coloc.R --config config/config_crc_protein_vumc.yaml --analysis APA
# --analysis Expr / APA / Splice / Protein reads <analysis>_QTLs. APA/Splice feature IDs are matched to
# tensorQTL phenotype_id verbatim (gene_key only strips ENSG version suffixes).
# Outputs: <lm_cis/lm_trans basename without .csv>.coloc.csv in <lm_outdir>/coloc.
# Requires data.table, yaml, arrow, coloc (and R.utils for fread of gzip files).
# Both cis and trans candidate lists use the configured GWAS-loci QTL source.
# Missing pairs in a sparse/trans-filtered tensorQTL output cannot be recovered.

num <- function(x) suppressWarnings(as.numeric(x))
chr <- function(x) sub("^chr", "", trimws(as.character(x)), ignore.case = TRUE)
gene_key <- function(x) sub("^(ENSG[0-9]+)\\.[0-9]+$", "\\1", as.character(x))
`%||%` <- function(x, y) if (is.null(x)) y else x

progress <- function(...) {
    message(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), ...)
    flush.console()
}

parse_args <- function(args) {
    out <- list(config = "config/config_crc_protein_vumc.yaml", analysis = "Protein")
    if (any(args %in% c("-h", "--help"))) {
        cat("Usage: Rscript coloc.R --config config/config_crc_protein_vumc.yaml --analysis Expr|APA|Splice|Protein\n")
        return(NULL)
    }
    while (length(args)) {
        key <- sub("^--", "", args[1])
        if (!args[1] %in% c("--config", "--analysis") || length(args) < 2L)
            stop("Expected --config FILE or --analysis Expr|APA|Splice|Protein; got: ", args[1])
        out[[key]] <- args[2]
        args <- args[-c(1, 2)]
    }
    analyses <- c(expr = "Expr", apa = "APA", splice = "Splice", protein = "Protein")
    akey <- tolower(out$analysis)
    if (!akey %in% names(analyses)) stop("Supported analysis: Expr, APA, Splice or Protein")
    out$analysis <- unname(analyses[akey])
    out
}

require_columns <- function(x, required, label) {
    missing <- setdiff(required, names(x))
    if (length(missing)) stop(label, " missing columns: ", paste(missing, collapse = ", "))
}

qtl_columns <- function(cols) {
    selected <- if (all(c("b", "b_se", "pval") %in% cols)) {
        c(beta = "b", se = "b_se", p = "pval")
    } else if (all(c("slope", "slope_se", "pval_nominal") %in% cols)) {
        c(beta = "slope", se = "slope_se", p = "pval_nominal")
    } else stop("QTL source needs b/b_se/pval or slope/slope_se/pval_nominal")
    selected
}

parse_variant <- function(x) {
    # Accept rsID;chr1_123_A_G and rsID;chr1:123:A:G (or coordinates alone).
    coord <- sub("^[^;]+;", "", as.character(x))
    parts <- data.table::tstrsplit(gsub(":", "_", coord, fixed = TRUE), "_", fixed = TRUE)
    if (length(parts) != 4L) stop("Expected variant coordinates chr_pos_REF_ALT: ", x[1])
    data.table::data.table(
        SNP = ifelse(grepl(";", x, fixed = TRUE), tolower(sub(";.*$", "", x)), NA_character_),
        CHR = chr(parts[[1]]), POS = num(parts[[2]]),
        REF = toupper(parts[[3]]), ALT = toupper(parts[[4]]))
}

resolve_qtl_files <- function(path) {
    if (dir.exists(path)) {
        files <- list.files(path, "[.]parquet$", full.names = TRUE, recursive = TRUE)
    } else if (file.exists(path)) {
        files <- path
    } else {
        # tensorQTL takes an output prefix and appends .trans_qtl_pairs.parquet.
        files <- paste0(path, c(".trans_qtl_pairs.parquet", ".trans_qtl_pairs.txt.gz"))
        files <- files[file.exists(files)]
        # Prefer parquet if --output_text also produced a copy of the same pairs.
        if (length(files)) files <- files[1]
    }
    if (!length(files)) stop("QTL source not found: ", path,
                            " (expected a parquet file/directory or tensorQTL output prefix)")
    files
}

read_gene_map <- function(path, wanted = NULL) {
    if (!is.null(wanted) && all(grepl("^ENSG[0-9]+$", gene_key(wanted)))) {
        progress("Task genes are Ensembl IDs; skipping GTF symbol mapping")
        return(NULL)
    }
    if (is.null(path) || !file.exists(path)) return(NULL)
    progress("Reading gene annotation: ", path)
    started <- proc.time()[[3]]
    # Read only GTF gene records in chunks; expression tasks may use gene symbols
    # while tensorQTL phenotype_id uses versioned Ensembl gene IDs.
    con <- if (grepl("[.]gz$", path)) gzfile(path) else file(path)
    on.exit(close(con))
    acc <- list(); n_lines <- 0; last_report <- -Inf
    repeat {
        lines <- readLines(con, n = 100000L, warn = FALSE)
        if (!length(lines)) break
        n_lines <- n_lines + length(lines)
        elapsed <- proc.time()[[3]] - started
        if (elapsed - last_report >= 10) {
            progress("GTF: ", n_lines, " lines read; elapsed ", round(elapsed), "s")
            last_report <- elapsed
        }
        lines <- lines[grepl("^[^#][^\t]*\t[^\t]*\tgene\t", lines)]
        if (!length(lines)) next
        fields <- strsplit(lines, "\t", fixed = TRUE)
        attrs <- vapply(fields, `[`, character(1), 9L)
        has <- grepl('gene_id "[^"]+"', attrs) & grepl('gene_name "[^"]+"', attrs)
        acc[[length(acc) + 1L]] <- data.table::data.table(
            id = gene_key(sub('.*gene_id "([^"]+)".*', "\\1", attrs[has])),
            symbol = sub('.*gene_name "([^"]+)".*', "\\1", attrs[has]))
    }
    out <- unique(data.table::rbindlist(acc))
    progress("Gene annotation ready: ", nrow(out), " mappings; elapsed ",
             round(proc.time()[[3]] - started), "s")
    out
}

read_tasks <- function(path, mode, flank) {
    progress("Reading ", mode, " task table: ", path)
    x <- data.table::fread(path)
    progress("Read ", nrow(x), " ", mode, " tasks")
    require_columns(x, c("GWAS_cohort", "gene_id"), path)
    # A Bonferroni screen may yield hits in only one of the two classes.
    if (!nrow(x)) {
        x[, `:=`(coloc_mode = character(), coloc_chr = character(),
                 coloc_lead_bp = numeric(), coloc_start = numeric(), coloc_end = numeric())]
        return(x)
    }
    if (all(c("GWAS_CHR", "GWAS_BP") %in% names(x))) {
        chrom <- chr(x$GWAS_CHR); bp <- num(x$GWAS_BP)
    } else {
        require_columns(x, "GWAS_ID", path)
        lead <- parse_variant(x$GWAS_ID)
        chrom <- lead$CHR; bp <- lead$POS
    }
    if (any(!chrom %in% as.character(1:22) | !is.finite(bp) | bp < 1))
        stop("Invalid lead variant chromosome/position in ", path)
    x[, `:=`(coloc_mode = mode, coloc_chr = chrom, coloc_lead_bp = bp,
             coloc_start = pmax(1, bp - flank), coloc_end = bp + flank)]
    x
}

read_gwas <- function(spec, chrom) {
    files <- list.files(spec$dir, pattern = spec$pattern, full.names = TRUE)
    # Select a chromosome token, so chr1 never matches chr10 or chr11.
    files <- files[grepl(paste0("(^|[._])chr", chrom, "([._]|$)"), basename(files))]
    if (length(files) != 1L) stop("Expected one ", spec$name, " chr", chrom,
                                 " GWAS file; found ", length(files), " in ", spec$dir)
    progress("Reading GWAS ", spec$name, " chr", chrom, ": ", files)
    started <- proc.time()[[3]]
    g <- data.table::fread(files, showProgress = TRUE)
    progress("GWAS loaded: ", nrow(g), " rows; elapsed ", round(proc.time()[[3]] - started), "s")
    require_columns(g, c("RSID", "A1", "A2", "BETA", "SE", "P"), files)
    pos <- if ("SNP_CHR_POS" %in% names(g)) {
        num(sub("^[^:]+:", "", g$SNP_CHR_POS))
    } else if ("POS" %in% names(g)) num(g$POS) else if ("BP" %in% names(g)) num(g$BP) else {
        stop("GWAS needs SNP_CHR_POS, POS or BP: ", files)
    }
    out <- data.table::data.table(SNP = tolower(trimws(g$RSID)), POS = pos,
        A1 = toupper(g$A1), A2 = toupper(g$A2), BETA = num(g$BETA),
        SE = num(g$SE), P = num(g$P),
        FRQ = if ("FRQ" %in% names(g)) num(g$FRQ) else NA_real_,
        N = if ("N" %in% names(g)) num(g$N) else NA_real_)
    out <- out[is.finite(POS) & is.finite(BETA) & is.finite(SE) & SE > 0 &
        is.finite(P) & P >= 0 & P <= 1 & grepl("^rs[0-9]+$", SNP) &
        A1 %in% c("A", "C", "G", "T") & A2 %in% c("A", "C", "G", "T") & A1 != A2]
    # Keep positional/allelic alternatives until harmonization, not just one rsID.
    out <- unique(out[order(P)], by = c("SNP", "POS", "A1", "A2"))
    progress("GWAS QC complete: ", nrow(out), " variants; elapsed ", round(proc.time()[[3]] - started), "s")
    out
}

read_qtls <- function(files, tasks, mapping, batch_size) {
    # Map a symbol only if it denotes one gene; never pool distinct Ensembl genes.
    wanted <- unique(gene_key(tasks$gene_id))
    aliases <- data.table::data.table(alias = wanted, target = wanted)
    if (!is.null(mapping) && nrow(mapping)) {
        m <- mapping[mapping$symbol %in% wanted]
        ambiguous <- m[, .(n = data.table::uniqueN(id)), by = symbol][n > 1L, symbol]
        if (length(ambiguous)) stop("Ambiguous GTF gene symbols: ", paste(ambiguous, collapse = ", "))
        aliases <- unique(rbind(aliases, data.table::data.table(alias = m$id, target = m$symbol)))
    }
    if (anyDuplicated(aliases$alias)) stop("Gene aliases map to multiple task genes")
    windows <- tasks[, .(lo = min(coloc_start), hi = max(coloc_end)),
                     by = .(target = gene_key(gene_id), CHR = coloc_chr)]
    windows[, key := paste(target, CHR, sep = "|")]
    acc <- list(); n_seen <- 0; n_kept <- 0; n_batch <- 0L
    started <- proc.time()[[3]]; last_report <- -Inf
    consume <- function(q) {
        q <- data.table::as.data.table(q)
        require_columns(q, c("phenotype_id", "variant_id"), "QTL source")
        effect_cols <- qtl_columns(names(q))
        q[, target := aliases$target[match(gene_key(phenotype_id), aliases$alias)]]
        q <- q[!is.na(target)]
        if (!nrow(q)) return(invisible(NULL))
        parsed <- parse_variant(q$variant_id)
        k <- match(paste(q$target, parsed$CHR, sep = "|"), windows$key)
        ok <- !is.na(k) & is.finite(parsed$POS) &
            parsed$POS >= windows$lo[k] & parsed$POS <= windows$hi[k]
        ok[is.na(ok)] <- FALSE
        if (!any(ok)) return(invisible(NULL))
        kept <- cbind(q[ok, .(target, phenotype_id)], parsed[ok])
        kept[, `:=`(BETA = num(q[[effect_cols['beta']]][ok]),
                    SE = num(q[[effect_cols['se']]][ok]), P = num(q[[effect_cols['p']]][ok]),
                    AF = if ("af" %in% names(q)) num(q$af[ok]) else NA_real_)]
        acc[[length(acc) + 1L]] <<- kept
        n_kept <<- n_kept + nrow(kept)
    }
    report_batch <- function(q) {
        n_batch <<- n_batch + 1L
        n_seen <<- n_seen + nrow(q)
        consume(q)
        elapsed <- proc.time()[[3]] - started
        if (elapsed - last_report >= 10) {
            progress("QTL batch ", n_batch, ": ", n_seen, " rows scanned; ", n_kept,
                     " regional rows retained; elapsed ", round(elapsed), "s")
            last_report <<- elapsed
        }
    }
    for (path in files) {
        progress("Scanning QTL source: ", path)
        if (!grepl("[.]parquet$", path)) {
            report_batch(data.table::fread(path, showProgress = TRUE))
            next
        }
        ds <- arrow::open_dataset(path, format = "parquet")
        progress("Parquet dataset opened; preparing batch reader")
        cols <- ds$schema$names
        qtl_columns(cols)
        require_columns(as.list(stats::setNames(rep(NA, length(cols)), cols)),
                        c("phenotype_id", "variant_id"), path)
        # Normalize versioned IDs after reading each batch; an exact Arrow gene
        # filter would silently discard ENSG IDs with unlisted version suffixes.
        projection <- intersect(cols, c("phenotype_id", "variant_id", "b", "b_se", "pval",
                                         "slope", "slope_se", "pval_nominal", "af"))
        reader <- arrow::Scanner$create(ds, projection = projection,
                                        batch_size = batch_size)$ToRecordBatchReader()
        progress("QTL batch reader ready; fetching first batch (", batch_size, " rows maximum)")
        repeat {
            batch <- reader$read_next_batch()
            if (is.null(batch)) break
            report_batch(as.data.frame(batch))
        }
    }
    progress("QTL scan complete: ", n_seen, " rows scanned; ", n_kept,
             " regional rows retained; elapsed ", round(proc.time()[[3]] - started), "s")
    if (!length(acc)) return(data.table::data.table())
    progress("Combining retained QTL batches and applying QC")
    q <- data.table::rbindlist(acc)
    q <- q[is.finite(BETA) & is.finite(SE) & SE > 0 & is.finite(P) & P >= 0 & P <= 1 &
           REF %in% c("A", "C", "G", "T") & ALT %in% c("A", "C", "G", "T") & REF != ALT]
    # Missing rsIDs can be matched through chromosome/position/alleles below.
    q <- unique(q[order(P)], by = c("target", "phenotype_id", "CHR", "POS", "REF", "ALT"))
    progress("QTL QC complete: ", nrow(q), " rows; elapsed ", round(proc.time()[[3]] - started), "s")
    q
}

harmonize <- function(g, q) {
    x <- merge(g, q, by = "POS", suffixes = c("_g", "_q"), allow.cartesian = TRUE)
    if (!nrow(x)) return(x)
    # Coordinates must agree even when rsIDs match; allow coordinate-only QTL IDs.
    x <- x[is.na(SNP_q) | SNP_g == SNP_q]
    comp <- function(x) chartr("ACGT", "TGCA", x)
    same <- with(x, (A1 == ALT & A2 == REF) | (comp(A1) == ALT & comp(A2) == REF))
    flip <- with(x, (A1 == REF & A2 == ALT) | (comp(A1) == REF & comp(A2) == ALT))
    ambiguous <- with(x, paste0(A1, A2) %in% c("AT", "TA", "CG", "GC"))
    x[, aligned_beta := ifelse(flip, -BETA_q, BETA_q)]
    x <- x[(same | flip) & !ambiguous]
    unique(x[order(P_g, P_q)], by = "SNP_g")
}

gwas_sample_sizes <- function(spec) {
    counts <- lapply(c("N_case", "N_control", "N_total"), function(key) {
        value <- num(spec[[key]])
        if (length(value) != 1L || !is.finite(value) || value <= 0)
            stop("GWAS ", spec$name, ": missing or invalid ", key)
        value
    })
    names(counts) <- c("N_case", "N_control", "N_total")
    if (abs(counts$N_case + counts$N_control - counts$N_total) > 1e-6)
        stop("GWAS ", spec$name, ": N_total must equal N_case + N_control")
    counts$s <- counts$N_case / counts$N_total
    counts
}

coloc_gwas_dataset <- function(matched, counts) {
    list(beta = matched$BETA_g, varbeta = matched$SE_g^2,
         snp = matched$SNP_g, type = "cc", N = counts$N_total, s = counts$s)
}

run_one <- function(row, g, q, settings, gwas_counts) {
    result <- data.table::data.table(coloc_status = "no_qtl_variant_in_window",
        coloc_n_gwas = 0L, coloc_n_qtl = 0L, coloc_n_overlap = 0L,
        coloc_nsnps = NA_real_, coloc_qtl_sdY = num(settings$qtl_sdY),
        coloc_PP.H0.abf = NA_real_, coloc_PP.H1.abf = NA_real_, coloc_PP.H2.abf = NA_real_,
        coloc_PP.H3.abf = NA_real_, coloc_PP.H4.abf = NA_real_)
    gw <- g[POS >= row$coloc_start & POS <= row$coloc_end]
    result$coloc_n_gwas <- nrow(gw)
    if (!nrow(q)) return(result)
    eq <- q[target == gene_key(row$gene_id) & CHR == row$coloc_chr &
            POS >= row$coloc_start & POS <= row$coloc_end]
    result$coloc_n_qtl <- nrow(eq)
    if (!nrow(eq)) return(result)
    if (data.table::uniqueN(gene_key(eq$phenotype_id)) > 1L)
        stop("Multiple QTL phenotypes map to gene ", row$gene_id)
    matched <- harmonize(gw, eq)
    result$coloc_n_overlap <- nrow(matched)
    result$coloc_status <- "too_few_overlap_snps"
    if (nrow(matched) < settings$min_overlap_snps) return(result)
    # Each row uses the sample counts from its cohort's YAML GWAS entry.
    # Quantitative expression sdY remains explicit in YAML.
    fit <- coloc::coloc.abf(
        dataset1 = coloc_gwas_dataset(matched, gwas_counts),
        dataset2 = list(beta = matched$aligned_beta, varbeta = matched$SE_q^2,
                        snp = matched$SNP_g, type = "quant", sdY = settings$qtl_sdY),
        p1 = settings$p1, p2 = settings$p2, p12 = settings$p12)
    for (key in names(fit$summary)) result[[paste0("coloc_", key)]] <- unname(fit$summary[key])
    result$coloc_status <- "coloc_completed"
    result
}

main <- function(args = commandArgs(trailingOnly = TRUE)) {
    progress("coloc.R started; R ", getRversion(), "; PID ", Sys.getpid())
    opt <- parse_args(args)
    if (is.null(opt)) return(invisible(NULL))
    for (pkg in c("data.table", "yaml", "arrow", "coloc")) {
        progress("Loading R package: ", pkg)
        if (!requireNamespace(pkg, quietly = TRUE)) stop("Install required R package: ", pkg)
        progress("Package ready: ", pkg, " ", utils::packageVersion(pkg))
    }
    progress("Reading config: ", opt$config)
    cfg <- yaml::read_yaml(opt$config)
    qname <- paste0(opt$analysis, "_QTLs")
    section <- cfg[[qname]]
    if (is.null(section)) stop("Missing ", qname, " configuration")
    for (key in c("lm_cis", "lm_trans", "lm_flank_bp", "lm_outdir", "tensorqtl_gwasloci_trans_parquet"))
        if (is.null(section[[key]])) stop("Missing ", qname, "$", key)
    flank <- num(section$lm_flank_bp)
    if (length(flank) != 1L || !is.finite(flank) || flank <= 0) stop("Invalid lm_flank_bp")
    settings <- utils::modifyList(list(min_overlap_snps = 50L, batch_size = 250000L,
        p1 = 1e-4, p2 = 1e-4, p12 = 1e-5), section$coloc %||% list())
    if (is.null(settings$qtl_sdY) || length(settings$qtl_sdY) != 1L ||
        !is.finite(settings$qtl_sdY) || settings$qtl_sdY <= 0)
        stop("Set ", qname, "$coloc$qtl_sdY to the QTL phenotype standard deviation")
    for (key in c("min_overlap_snps", "batch_size"))
        if (length(settings[[key]]) != 1L || !is.finite(settings[[key]]) || settings[[key]] < 1)
            stop("Invalid coloc setting: ", key)
    for (key in c("p1", "p2", "p12"))
        if (length(settings[[key]]) != 1L || !is.finite(settings[[key]]) ||
            settings[[key]] <= 0 || settings[[key]] >= 1) stop("Invalid coloc prior: ", key)
    tasks <- data.table::rbindlist(lapply(c("cis", "trans"), function(mode)
        read_tasks(section[[paste0("lm_", mode)]], mode, flank)), fill = TRUE)
    if (!nrow(tasks)) stop("No rows in lm_cis/lm_trans")
    tasks[, task_id := seq_len(.N)]
    specs <- cfg$GWAS_SS %||% cfg$ASSOCIATION_DEFAULTS$gwas
    spec_names <- vapply(specs, function(x) x$name, character(1))
    if (anyDuplicated(spec_names)) stop("Duplicate ASSOCIATION_DEFAULTS GWAS names")
    names(specs) <- spec_names
    if (any(!tasks$GWAS_cohort %in% names(specs))) stop("Unconfigured GWAS cohort in task tables")
    # Validate before reading the large parquet or GWAS files.
    cohort_counts <- lapply(specs[unique(tasks$GWAS_cohort)], gwas_sample_sizes)
    for (cohort in names(cohort_counts)) {
        counts <- cohort_counts[[cohort]]
        progress("GWAS ", cohort, ": N_case=", counts$N_case,
                 "; N_control=", counts$N_control, "; N_total=", counts$N_total,
                 "; case fraction=", signif(counts$s, 6))
    }
    files <- resolve_qtl_files(section$tensorqtl_gwasloci_trans_parquet)
    progress("Tasks ready: ", nrow(tasks), "; flank +/-", flank, " bp; QTL batch size ", settings$batch_size)
    # Task lists and tensorQTL source use the same IDs (Expr: gene symbols from 01c;
    # APA/Splice: verbatim feature IDs). Only Ensembl version suffixes are normalized.
    progress("Matching task gene_id directly to QTL phenotype_id; GTF mapping disabled")
    qtls <- read_qtls(files, tasks, mapping = NULL, batch_size = as.integer(settings$batch_size))
    found_genes <- if (nrow(qtls)) unique(qtls$target) else character()
    missing_genes <- setdiff(unique(gene_key(tasks$gene_id)), found_genes)
    progress(opt$analysis, " features with regional QTL data: ", length(found_genes), "/",
             length(unique(gene_key(tasks$gene_id))))
    if (length(missing_genes))
        progress("No matching regional QTL data for: ", paste(missing_genes, collapse = ", "))
    results <- vector("list", nrow(tasks))
    total_rows <- nrow(tasks)
    completed_rows <- 0L
    tests_started <- proc.time()[[3]]
    progress("Starting coloc tests: 0/", total_rows, " rows completed")
    # Group tasks so each cohort/chromosome GWAS file is loaded only once.
    groups <- split(seq_len(nrow(tasks)), paste(tasks$GWAS_cohort, tasks$coloc_chr, sep = "|"))
    for (indices in groups) {
        first <- tasks[indices[1]]
        g <- read_gwas(specs[[first$GWAS_cohort]], first$coloc_chr)
        for (i in indices) {
            row <- tasks[i]
            current_row <- completed_rows + 1L
            row_started <- proc.time()[[3]]
            # Execution order is grouped by cohort/chromosome; input row i may
            # jump, so use a separate counter for monotonically increasing progress.
            progress("Coloc row ", current_row, "/", total_rows, " START | input row ", i,
                    " | ", row$coloc_mode, " | ", row$GWAS_cohort, " | ", row$gene_id,
                    " | chr", row$coloc_chr, ":", row$coloc_start, "-", row$coloc_end)
            counts <- cohort_counts[[row$GWAS_cohort]]
            results[[i]] <- tryCatch(run_one(row, g, qtls, settings, counts), error = function(e) {
                data.table::data.table(coloc_status = paste0("ERROR: ", conditionMessage(e)))
            })
            # Retain the actual cohort sample sizes for successful, skipped and
            # failed rows, independently of per-variant GWAS N columns.
            results[[i]][, `:=`(coloc_gwas_N_case = counts$N_case,
                               coloc_gwas_N_control = counts$N_control,
                               coloc_gwas_N_total = counts$N_total,
                               coloc_gwas_s = counts$s)]
            completed_rows <- current_row
            r <- results[[i]]
            details <- if (identical(r$coloc_status, "coloc_completed"))
                paste0(" | overlap SNPs=", r$coloc_n_overlap,
                       " | PP.H4=", signif(r$coloc_PP.H4.abf, 4)) else ""
            progress("Coloc row ", completed_rows, "/", total_rows, " DONE (",
                    sprintf("%.1f", 100 * completed_rows / total_rows), "%) | ",
                    r$coloc_status, details, " | row elapsed=",
                    round(proc.time()[[3]] - row_started, 1), "s | tests elapsed=",
                    round(proc.time()[[3]] - tests_started, 1), "s")
        }
    }
    out <- cbind(tasks, data.table::rbindlist(results, fill = TRUE))
    out[, task_id := NULL]
    outdir <- settings$output_dir %||% file.path(section$lm_outdir, "coloc")
    if (!dir.exists(outdir) && !dir.create(outdir, recursive = TRUE)) stop("Cannot create ", outdir)
    for (mode in c("cis", "trans")) {
        # Expr_EUR_ALL_cis_BFsig.csv -> Expr_EUR_ALL_cis_BFsig.coloc.csv (likewise APA_/Splice_).
        path <- file.path(outdir, sub("[.]csv$", ".coloc.csv", basename(section[[paste0("lm_", mode)]])))
        data.table::fwrite(out[coloc_mode == mode], path)
        message("Wrote: ", path)
    }
    if (any(startsWith(out$coloc_status, "ERROR:"))) stop("Some coloc rows failed; inspect coloc_status in outputs")
    invisible(out)
}

if (sys.nframe() == 0L) main()
