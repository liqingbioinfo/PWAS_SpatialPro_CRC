#!/usr/bin/env Rscript
# Colocalisation between TWAS-significant genes and a cis-QTL source, one test per gene.
#
# Rscript Omics_coloc_SMR/coloc.R --config config/config_crc_protein_vumc.yaml [--qtl FILE_OR_DIR]
#
# Inputs (paths default to the config; override with the options below):
#   TWAS csv     gene, gene_name, pvalue, zscore, effect_size
#                default: PWAS$association$result_files$<cohort>
#   cis QTLs     tensorQTL cis_qtl_pairs parquet: a file, a directory or a tensorQTL prefix
#                (phenotype_id = versioned Ensembl gene ID, variant_id = rsID;chr_pos_ref_alt)
#   GWAS         GWAS_SS entry <cohort>: dir + pattern, one file per chromosome
#   GTF          default gene_annot_file. Maps TWAS symbols to Ensembl IDs and gives each TSS.
#
# Options: --sig_genes CSV  --gwas_cohort EUR  --gwas_dir DIR  --gtf GTF
#          (--sig_genes, --gwas_dir and --gtf replace the ACCRE paths in the config for local runs)
#          --p_threshold P  (default: no filter, every TWAS gene is tested)
#          --flank_bp 500000  (half-window around each gene TSS)
#          --qtl_sdY 1  --min_overlap_snps 50  --batch_size 250000  --p1 --p2 --p12
#          --outdir DIR  (default Omics_coloc_SMR/results)
#
# Allele harmonisation, GWAS/QTL readers and the coloc wrapper are copied from
# GWAS_leadvar_coloc_SMR/coloc.R, so this folder runs on its own. Output:
# <outdir>/omics_coloc_<cohort>_cis.coloc.csv, one row per TWAS gene, with coloc_status
# explaining every row that was not tested.

script_dir <- function() {
    f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
    if (length(f)) dirname(normalizePath(f[1], winslash = "/")) else
        normalizePath("Omics_coloc_SMR", winslash = "/", mustWork = FALSE)
}

# ---- Shared helpers copied from GWAS_leadvar_coloc_SMR/coloc.R (keep in sync if that file changes) ----
num <- function(x) suppressWarnings(as.numeric(x))
chr <- function(x) sub("^chr", "", trimws(as.character(x)), ignore.case = TRUE)
gene_key <- function(x) sub("^(ENSG[0-9]+)\\.[0-9]+$", "\\1", as.character(x))
`%||%` <- function(x, y) if (is.null(x)) y else x

progress <- function(...) {
    message(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), ...)
    flush.console()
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
    # Per-chromosome QTL files (PWAS nominal cis pairs): {chrom} is expanded to chr1..chr22,
    # and only the files that exist are used. Missing chromosomes are reported, not fatal.
    if (grepl("{chrom}", path, fixed = TRUE)) {
        chroms <- as.character(1:22)
        candidates <- vapply(chroms, function(k) gsub("{chrom}", k, path, fixed = TRUE), character(1))
        present <- file.exists(candidates)
        progress("Per-chromosome QTL files found: ", sum(present), "/22")
        if (any(!present)) progress("No QTL file for chr: ", paste(chroms[!present], collapse = ", "))
        if (!any(present)) stop("No per-chromosome QTL files match: ", path)
        return(candidates[present])
    }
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


omics_usage <- paste(
    "Usage: Rscript Omics_coloc_SMR/coloc.R --config CONFIG [--qtl FILE_OR_DIR]",
    "  [--sig_genes CSV] [--gwas_cohort EUR] [--gtf GTF] [--p_threshold P]",
    "  [--flank_bp BP] [--qtl_sdY SD] [--outdir DIR]")

omics_options <- c("config", "qtl", "sig_genes", "gwas_cohort", "gwas_dir", "gtf", "p_threshold",
                   "flank_bp", "qtl_sdY", "outdir", "min_overlap_snps", "batch_size",
                   "p1", "p2", "p12")

parse_options <- function(args, allowed) {
    out <- list()
    while (length(args)) {
        if (length(args) < 2L || !startsWith(args[1], "--"))
            stop("Expected --option VALUE pairs; got: ", args[1])
        key <- sub("^--", "", args[1])
        if (!key %in% allowed) stop("Unknown option: --", key, "\n", omics_usage)
        out[[key]] <- args[2]
        args <- args[-c(1, 2)]
    }
    out
}

positive_number <- function(x, label) {
    v <- num(x)
    if (length(v) != 1L || !is.finite(v) || v <= 0) stop("Invalid ", label, ": ", x)
    v
}

read_phenotype_ids <- function(file) {
    if (grepl("[.]parquet$", file))
        return(as.character(arrow::read_parquet(file, col_select = "phenotype_id")[[1]]))
    as.character(data.table::fread(file, select = "phenotype_id")[[1]])
}

# Gene records only, restricted to the TWAS symbols; TSS is the 5' end of the gene.
read_gtf_genes <- function(path, wanted) {
    progress("Reading gene annotation for ", length(wanted), " TWAS symbols: ", path)
    started <- proc.time()[[3]]
    # Open explicitly: an unopened connection is reopened by every readLines() call,
    # which would re-read the first lines forever.
    con <- if (grepl("[.]gz$", path)) gzfile(path, "r") else file(path, "r")
    on.exit(close(con))
    acc <- list()
    repeat {
        lines <- readLines(con, n = 100000L, warn = FALSE)
        if (!length(lines)) break
        lines <- lines[grepl("^[^#][^\t]*\t[^\t]*\tgene\t", lines)]
        if (!length(lines)) next
        f <- strsplit(lines, "\t", fixed = TRUE)
        attrs <- vapply(f, `[`, character(1), 9L)
        name <- sub('.*gene_name "([^"]+)".*', "\\1", attrs)
        keep <- grepl('gene_name "', attrs) & grepl('gene_id "', attrs) & name %in% wanted
        if (!any(keep)) next
        f <- f[keep]
        acc[[length(acc) + 1L]] <- data.table::data.table(
            chrom = chr(vapply(f, `[`, character(1), 1L)),
            start = num(vapply(f, `[`, character(1), 4L)),
            end = num(vapply(f, `[`, character(1), 5L)),
            strand = vapply(f, `[`, character(1), 7L),
            gene_id = gene_key(sub('.*gene_id "([^"]+)".*', "\\1", attrs[keep])),
            gene_name = name[keep])
    }
    if (!length(acc))
        return(data.table::data.table(chrom = character(), gene_id = character(),
                                      gene_name = character(), tss = numeric()))
    out <- unique(data.table::rbindlist(acc))
    out[, tss := ifelse(strand == "-", end, start)]
    progress("Gene annotation matches: ", nrow(out), "; elapsed ",
             round(proc.time()[[3]] - started), "s")
    out
}

# Symbol -> Ensembl ID. Prefer IDs present in the QTL source (resolves duplicated
# annotations such as pseudoautosomal copies); flag symbols that stay ambiguous.
resolve_genes <- function(sig, gtf, qtl_ids) {
    cand <- gtf[gene_name %in% sig$gene_name]
    hits <- cand[gene_id %in% qtl_ids | gene_name %in% qtl_ids]
    per_symbol <- hits[, .(n_qtl_ids = data.table::uniqueN(gene_id)), by = gene_name]
    first <- hits[!duplicated(gene_name), .(gene_name, gene_id, chrom, tss, strand)]
    map <- merge(data.table::data.table(gene_name = unique(sig$gene_name)), first,
                 by = "gene_name", all.x = TRUE, sort = FALSE)
    map <- merge(map, per_symbol, by = "gene_name", all.x = TRUE, sort = FALSE)
    map[, map_status := data.table::fcase(
        is.na(gene_id) & gene_name %in% cand$gene_name, "gene_not_in_qtl_source",
        is.na(gene_id), "symbol_not_in_gtf",
        n_qtl_ids > 1L, "ambiguous_gene_symbol",
        default = "ok")]
    map
}

build_tasks <- function(sig, map, flank, cohort) {
    x <- merge(sig, map, by = "gene_name", all.x = TRUE, sort = FALSE)
    x[, `:=`(GWAS_cohort = cohort, coloc_mode = "cis", coloc_chr = chrom,
             coloc_lead_bp = tss, coloc_start = pmax(1, tss - flank),
             coloc_end = tss + flank)]
    x
}

# Everything shared by coloc and SMR: config, GWAS sample sizes, TWAS genes,
# gene mapping, task windows and the regional QTL table.
omics_inputs <- function(opt) {
    for (pkg in c("data.table", "yaml", "arrow", "coloc", "R.utils")) {
        progress("Loading R package: ", pkg)
        if (!requireNamespace(pkg, quietly = TRUE)) stop("Install required R package: ", pkg)
    }
    cfg_path <- opt[["config"]] %||% "config/config_crc_protein_vumc.yaml"
    progress("Reading config: ", cfg_path)
    cfg <- yaml::read_yaml(cfg_path)
    cohort <- opt[["gwas_cohort"]] %||% "EUR"
    specs <- Filter(function(s) identical(s$name, cohort), cfg$GWAS_SS %||% list())
    if (length(specs) != 1L) stop("Config GWAS_SS needs exactly one entry named ", cohort)
    spec <- specs[[1]]
    # Config GWAS paths are ACCRE paths; --gwas_dir points at a local copy of the same files.
    if (!is.null(opt[["gwas_dir"]])) spec$dir <- opt[["gwas_dir"]]
    counts <- gwas_sample_sizes(spec)
    progress("GWAS ", cohort, ": N_case=", counts$N_case, "; N_control=", counts$N_control,
             "; N_total=", counts$N_total, "; case fraction=", signif(counts$s, 6))

    sig_path <- opt[["sig_genes"]] %||% cfg$PWAS$association$result_files[[cohort]]
    if (is.null(sig_path))
        stop("No TWAS file: pass --sig_genes or set PWAS$association$result_files$", cohort)
    gtf_path <- opt[["gtf"]] %||% cfg$gene_annot_file
    if (is.null(gtf_path)) stop("No GTF: pass --gtf or set gene_annot_file in the config")
    flank <- positive_number(opt[["flank_bp"]] %||% cfg$PWAS$mol_coloc_smr$flank_bp %||% "500000", "flank_bp")

    progress("Reading TWAS table: ", sig_path)
    twas <- data.table::fread(sig_path)
    require_columns(twas, c("gene_name", "pvalue"), sig_path)
    # No filtering by default: every TWAS gene is tested and downstream filtering is left to the user.
    # --p_threshold P restricts the run to pvalue < P.
    if (is.null(opt[["p_threshold"]])) {
        sig <- twas
        progress("TWAS genes: ", nrow(twas), "; no p-value filter applied")
    } else {
        p_thr <- positive_number(opt[["p_threshold"]], "p_threshold")
        sig <- twas[pvalue < p_thr]
        progress("TWAS genes: ", nrow(twas), "; p < ", signif(p_thr, 3), ": ", nrow(sig))
    }
    if (!nrow(sig)) stop("No TWAS genes selected")

    # qtl_sdY = 1 by default: the QTL phenotype is the PEER-residual, inverse-normal (INT) protein
    # file from config/config_crc_protein_vumc.yaml (PQTL.RESIDUALS inverse_normal: true), so its SD is about 1.
    # Override with --qtl_sdY or the config key only if the QTL phenotype changes.
    settings <- utils::modifyList(list(qtl_sdY = 1, min_overlap_snps = 50L,
        batch_size = 250000L, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5),
        cfg$PWAS$mol_coloc_smr$coloc %||% list())
    for (key in c("qtl_sdY", "min_overlap_snps", "batch_size", "p1", "p2", "p12"))
        if (!is.null(opt[[key]])) settings[[key]] <- positive_number(opt[[key]], key)
    settings$min_overlap_snps <- as.integer(settings$min_overlap_snps)
    settings$batch_size <- as.integer(settings$batch_size)

    # --qtl overrides the config; by default use the per-chromosome cis-QTL files in the config.
    qtl_path <- opt[["qtl"]] %||% cfg$PWAS$mol_coloc_smr$mol_cis_qtls
    if (is.null(qtl_path)) stop("No cis-QTL source: pass --qtl or set PWAS$mol_coloc_smr$mol_cis_qtls")
    qtl_files <- resolve_qtl_files(qtl_path)
    progress("QTL source: ", paste(qtl_files, collapse = "; "))
    qtl_ids <- unique(gene_key(unlist(lapply(qtl_files, read_phenotype_ids))))
    progress("QTL phenotypes: ", length(qtl_ids))

    gtf <- read_gtf_genes(gtf_path, unique(sig$gene_name))
    map <- resolve_genes(sig, gtf, qtl_ids)
    tab <- map[, .N, by = map_status]
    progress("Gene mapping: ", paste(tab$map_status, tab$N, sep = "=", collapse = ", "))
    tasks <- build_tasks(sig, map, flank, cohort)
    ok <- which(tasks$map_status == "ok")
    progress("Genes ready to test: ", length(ok), "/", nrow(tasks))
    # GTEx BEDs use gene symbols. Preserve GTF IDs for the tasks and SMR.
    aliases <- map[map_status == "ok" & gene_name %in% qtl_ids,
                   .(symbol = gene_id, id = gene_name)]
    qtls <- if (length(ok)) read_qtls(qtl_files, tasks[ok], mapping = aliases,
                                      batch_size = settings$batch_size) else data.table::data.table()
    list(opt = opt, cfg = cfg, cohort = cohort, spec = spec, counts = counts,
         settings = settings, tasks = tasks, qtls = qtls, flank = flank, sig_path = sig_path)
}

# Runs task_fun(row, gwas, inputs) for each mapped gene, grouped by GWAS chromosome
# so every chromosome file is read once. Failures are recorded, not fatal.
omics_run_tasks <- function(inp, task_fun, label, status_col) {
    tasks <- inp$tasks
    results <- vector("list", nrow(tasks))
    tests <- which(tasks$map_status == "ok")
    groups <- split(tests, tasks$coloc_chr[tests])
    total <- length(tests); done <- 0L; started <- proc.time()[[3]]
    for (chrom in names(groups)) {
        g <- tryCatch(read_gwas(inp$spec, chrom), error = function(e) e)
        for (i in groups[[chrom]]) {
            done <- done + 1L
            row <- tasks[i]
            progress(label, " ", done, "/", total, " START | ", row$gene_name, " (",
                     row$gene_id, ") | chr", chrom, ":", row$coloc_start, "-", row$coloc_end)
            results[[i]] <- if (inherits(g, "error")) {
                r <- data.table::data.table(x = paste0("ERROR: GWAS read failed: ", conditionMessage(g)))
                data.table::setnames(r, "x", status_col); r
            } else tryCatch(task_fun(row, g, inp), error = function(e) {
                r <- data.table::data.table(x = paste0("ERROR: ", conditionMessage(e)))
                data.table::setnames(r, "x", status_col); r
            })
            progress(label, " ", done, "/", total, " DONE | ", results[[i]][[status_col]][1],
                     " | elapsed=", round(proc.time()[[3]] - started, 1), "s")
        }
    }
    results
}

# One row per TWAS gene: task columns, then the per-gene result. Genes that were
# never tested carry their mapping status in status_col.
omics_bind <- function(inp, results, status_col) {
    rows <- lapply(seq_len(nrow(inp$tasks)), function(i) {
        r <- results[[i]]
        if (is.null(r)) {
            r <- data.table::data.table(x = inp$tasks$map_status[i])
            data.table::setnames(r, "x", status_col)
        }
        r
    })
    cbind(inp$tasks, data.table::rbindlist(rows, fill = TRUE))
}

run_omics_coloc <- function(opt) {
    inp <- omics_inputs(opt)
    results <- omics_run_tasks(inp, function(row, g, inp)
        run_one(row, g, inp$qtls, inp$settings, inp$counts), "Coloc gene", "coloc_status")
    out <- omics_bind(inp, results, "coloc_status")
    out[, `:=`(coloc_gwas_N_case = inp$counts$N_case, coloc_gwas_N_control = inp$counts$N_control,
               coloc_gwas_N_total = inp$counts$N_total, coloc_gwas_s = inp$counts$s)]
    outdir <- opt[["outdir"]] %||% file.path(script_dir(), "results")
    if (!dir.exists(outdir) && !dir.create(outdir, recursive = TRUE)) stop("Cannot create ", outdir)
    path <- file.path(outdir, paste0("omics_coloc_", inp$cohort, "_cis.coloc.csv"))
    data.table::fwrite(out, path)
    message("Wrote: ", path)
    if (any(startsWith(out$coloc_status, "ERROR:")))
        stop("Some coloc rows failed; inspect coloc_status in ", path)
    invisible(out)
}

main <- function(args = commandArgs(trailingOnly = TRUE)) {
    progress("coloc.R started; R ", getRversion(), "; PID ", Sys.getpid())
    if (any(args %in% c("-h", "--help"))) { cat(omics_usage, "\n"); return(invisible(NULL)) }
    opt <- parse_options(args, omics_options)
    run_omics_coloc(opt)
}

if (sys.nframe() == 0L) main()
