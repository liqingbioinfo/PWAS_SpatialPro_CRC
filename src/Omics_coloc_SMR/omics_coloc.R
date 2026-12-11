#!/usr/bin/env Rscript
# Colocalisation between TWAS-significant genes and a cis-QTL source, one test per gene.
#
# Rscript Omics_coloc_SMR/omics_coloc.R --config config/config_crc_protein_vumc.yaml --qtl FILE_OR_DIR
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
# Allele harmonisation and the coloc wrapper come from GWAS_leadvar_coloc_SMR/coloc.R,
# which is sourced here and not run. Output: <outdir>/omics_coloc_<cohort>_cis.coloc.csv,
# one row per TWAS gene, with coloc_status explaining every row that was not tested.

script_dir <- function() {
    f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
    if (length(f)) dirname(normalizePath(f[1], winslash = "/")) else
        normalizePath("Omics_coloc_SMR", winslash = "/", mustWork = FALSE)
}
source(file.path(script_dir(), "..", "GWAS_leadvar_coloc_SMR", "coloc.R"))

omics_usage <- paste(
    "Usage: Rscript Omics_coloc_SMR/omics_coloc.R --config CONFIG --qtl FILE_OR_DIR",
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
    hits <- cand[gene_id %in% qtl_ids]
    per_symbol <- hits[, .(n_qtl_ids = data.table::uniqueN(gene_id)), by = gene_name]
    first <- hits[!duplicated(gene_name), .(gene_name, gene_id, chrom, tss)]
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
    flank <- positive_number(opt[["flank_bp"]] %||% "500000", "flank_bp")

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

    settings <- utils::modifyList(list(qtl_sdY = 1, min_overlap_snps = 50L,
        batch_size = 250000L, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5),
        cfg$Expr_QTLs$coloc %||% list())
    for (key in c("qtl_sdY", "min_overlap_snps", "batch_size", "p1", "p2", "p12"))
        if (!is.null(opt[[key]])) settings[[key]] <- positive_number(opt[[key]], key)
    settings$min_overlap_snps <- as.integer(settings$min_overlap_snps)
    settings$batch_size <- as.integer(settings$batch_size)

    qtl_files <- resolve_qtl_files(opt[["qtl"]])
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
    qtls <- if (length(ok)) read_qtls(qtl_files, tasks[ok], mapping = NULL,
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
    progress("omics_coloc.R started; R ", getRversion(), "; PID ", Sys.getpid())
    if (any(args %in% c("-h", "--help"))) { cat(omics_usage, "\n"); return(invisible(NULL)) }
    opt <- parse_options(args, omics_options)
    if (is.null(opt[["qtl"]])) stop("--qtl is required\n", omics_usage)
    run_omics_coloc(opt)
}

if (sys.nframe() == 0L) main()
