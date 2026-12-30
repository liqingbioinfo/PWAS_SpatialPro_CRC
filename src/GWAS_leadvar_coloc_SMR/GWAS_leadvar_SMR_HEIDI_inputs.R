#!/usr/bin/env Rscript
# Shared Expr/APA/Splice/Protein readers and allele harmonization; sourcing coloc.R does not run it.
# --analysis picks <analysis>_QTLs; outputs are SMR_HEIDI.<analysis>.{cis,trans,cis_and_trans}.*
smr_source_file <- if (sys.nframe() == 0L) {
    sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
} else sys.frame(1)$ofile
source(file.path(dirname(normalizePath(smr_source_file)), "coloc.R"), local = TRUE)

smr_defaults <- function() list(
    min_overlap_snps = 3L, batch_size = 250000L,
    peqtl_smr = 5e-8, peqtl_heidi = 1.57e-3, heidi_mtd = 1L,
    heidi_min_m = 3L, heidi_max_m = 20L, ld_lower_limit = 0.05,
    ld_upper_limit = 0.9, maf = 0.01, diff_freq = 0.20,
    diff_freq_prop = 0.10, thread_num = 8L, plink2_bin = "plink2")

smr_abs <- function(path) normalizePath(path, winslash = "/", mustWork = FALSE)

smr_ld_prefix <- function(cfg, cohort, chrom) {
    key <- switch(as.character(cohort), EUR = "smr_ld_eur", ALL = "smr_ld_all", Multi = "smr_ld_all",
                  stop("No SMR LD reference configured for cohort: ", cohort))
    template <- cfg[[key]]
    if (!is.character(template) || length(template) != 1L || is.na(template) || !nzchar(template))
        stop("Missing config setting: ", key)
    chrom <- chr(chrom)
    if (length(chrom) != 1L || !chrom %in% as.character(1:22)) stop("Invalid LD chromosome")
    # YAML keeps ${chrom} literal; substitute in R, without shell expansion.
    prefix <- gsub("${chrom}", chrom, template, fixed = TRUE)
    prefix <- gsub("{chrom}", chrom, prefix, fixed = TRUE)
    smr_abs(prefix)
}

smr_read_bim <- function(prefix) {
    b <- data.table::fread(paste0(prefix, ".bim"), header = FALSE)
    if (ncol(b) != 6L) stop("Expected six BIM columns: ", prefix)
    data.table::setnames(b, c("CHR", "ID", "CM", "POS", "A1", "A2"))
    b
}

smr_ld_frequencies <- function(prefix, outdir, plink2, label) {
    # Recompute for this preparation: stale frequency files must never be reused.
    out <- file.path(outdir, paste0("LD_frequencies_", label))
    log <- paste0(out, ".command.log")
    status <- system2(plink2, c("--bfile", shQuote(prefix), "--freq", "--out", shQuote(out)),
                      stdout = log, stderr = log)
    if (status != 0L || !file.exists(paste0(out, ".afreq")))
        stop("PLINK2 frequency calculation failed; see ", log)
    f <- data.table::fread(paste0(out, ".afreq"))
    require_columns(f, c("#CHROM", "ID", "REF", "ALT", "ALT_FREQS"), "PLINK2 afreq")
    # Coordinates/alleles prevent an rsID alias from attaching a different variant.
    bim <- smr_read_bim(prefix)
    if (anyDuplicated(bim$ID) || anyDuplicated(f$ID)) stop("Duplicate IDs in LD reference")
    f[, `:=`(CHR = chr(get("#CHROM")), POS = num(bim$POS[match(ID, bim$ID)]),
             AF = num(ALT_FREQS), SNP = tolower(sub(";.*$", "", ID)))]
    f[is.finite(AF) & AF > 0 & AF < 1,
      .(SNP, CHR, POS, REF = toupper(REF), ALT = toupper(ALT), AF)]
}

smr_align_frequency <- function(x, ld) {
    x[, qtl_freq := ifelse(A1 == ALT | chartr("ACGT", "TGCA", A1) == ALT, AF, 1 - AF)]
    valid <- function(v) is.finite(v) & v > 0 & v < 1
    x[, ld_freq := NA_real_]
    if (!is.null(ld) && nrow(ld)) {
        # Reuse the exact positional, rsID and strand rules used for effect sizes.
        f <- data.table::copy(ld)
        f[, `:=`(BETA = 0, SE = 1, P = 1)]
        z <- harmonize(x[, .(SNP = SNP_g, POS, A1, A2, BETA = 0, SE = 1, P = 1)], f)
        if (nrow(z)) {
            freq <- ifelse(z$A1 == z$ALT | chartr("ACGT", "TGCA", z$A1) == z$ALT,
                           z$AF, 1 - z$AF)
            x[, ld_freq := freq[match(SNP_g, z$SNP_g)]]
        }
    }
    x[, qtl_freq := ifelse(valid(qtl_freq), qtl_freq, ld_freq)]
    # When GWAS FRQ is unavailable use the explicitly recorded LD reference AF.
    x[, gwas_freq := ifelse(valid(FRQ), FRQ, ld_freq)]
    # Instruments and HEIDI candidates must also exist in the chosen LD panel
    # at the same position with compatible alleles.
    x[valid(ld_freq) & valid(qtl_freq) & valid(gwas_freq)]
}

smr_prepare_one <- function(row, g, q, ld, settings, prefix, outdir, cohort_name, analysis = "Expr") {
    m <- as.list(row)
    m$analysis_group <- analysis
    m$mode <- row$coloc_mode
    m$cell_type <- cohort_name
    m$gene <- row$gene_id
    m$cohort <- row$GWAS_cohort
    m$eqtl_source <- paste0(cohort_name, "_", analysis)
    m$chromosome <- row$coloc_chr
    m$region_start <- row$coloc_start
    m$region_end <- row$coloc_end
    m$probe_bp <- row$coloc_lead_bp
    m$pfile_prefix <- NA_character_  # retained for legacy manifest compatibility
    m$bfile_prefix <- prefix
    m$ld_format <- "bfile"
    m$ld_cohort <- row$GWAS_cohort
    m$cis_wind <- ceiling(settings$flank / 1000)
    m$status <- "no_qtl_variant_in_window"
    for (key in c("target_SNP", "gwas_ma", "eqtl_esd", "eqtl_flist", "beqtl_prefix",
                  "snplist", "task_out_prefix")) m[[key]] <- NA_character_
    for (key in names(smr_defaults())) m[[key]] <- settings[[key]]
    # Assign a unique path before any early return, including skipped tasks.
    taskdir <- file.path(outdir, sprintf("%s_%06d", row$coloc_mode, row$task_id))
    base <- file.path(taskdir, analysis)
    m$task_out_prefix <- paste0(base, ".SMR_HEIDI")
    gw <- g[POS >= row$coloc_start & POS <= row$coloc_end]
    eq <- if (nrow(q)) q[target == gene_key(row$gene_id) & CHR == row$coloc_chr &
                         POS >= row$coloc_start & POS <= row$coloc_end] else q
    m$n_gwas_region <- nrow(gw)
    m$n_qtl_region <- nrow(eq)
    m$n_overlap_harmonized <- 0L
    if (!nrow(eq)) return(data.table::as.data.table(m))
    if (data.table::uniqueN(gene_key(eq$phenotype_id)) > 1L)
        stop("Multiple QTL phenotypes map to gene ", row$gene_id)
    matched <- harmonize(gw, eq)
    m$n_overlap_harmonized <- nrow(matched)
    if (nrow(matched) < settings$min_overlap_snps) {
        m$status <- "too_few_harmonized_overlap_snps"
        return(data.table::as.data.table(m))
    }
    matched <- smr_align_frequency(matched, ld[CHR == row$coloc_chr])
    m$n_frequency_complete <- nrow(matched)
    if (nrow(matched) < settings$min_overlap_snps) {
        m$status <- "too_few_snps_with_frequency"
        return(data.table::as.data.table(m))
    }
    # Instrument = strongest regional eQTL, not necessarily the GWAS lead SNP.
    data.table::setorder(matched, P_q, SNP_g)
    target <- matched[1]
    m$target_SNP <- target$SNP_g
    m$target_pos <- target$POS
    m$target_eQTL_p <- target$P_q
    m$target_GWAS_p <- target$P_g
    m$n_gwas_frequency_from_ld <- sum(!is.finite(matched$FRQ) | matched$FRQ <= 0 | matched$FRQ >= 1)
    if (!dir.exists(taskdir) && !dir.create(taskdir, recursive = TRUE)) stop("Cannot create ", taskdir)
    m$gwas_ma <- paste0(base, ".gwas.ma")
    m$eqtl_esd <- paste0(base, ".eqtl.esd")
    m$eqtl_flist <- paste0(base, ".eqtl.flist")
    m$beqtl_prefix <- paste0(base, ".besd_input")
    m$snplist <- paste0(base, ".harmonized_snps.txt")
    # Avoid reusing BESD/LD products if configuration, inputs or target changed.
    if (any(file.exists(paste0(m$beqtl_prefix, c(".besd", ".esi", ".epi")))) ||
        any(file.exists(paste0(m$task_out_prefix, c(".LDref.bed", ".LDref.bim", ".LDref.fam")))))
        stop("Existing SMR/LD products in ", taskdir, "; choose a fresh smr.output_dir")
    data.table::fwrite(matched[, .(SNP = SNP_g, A1, A2, freq = gwas_freq,
        b = BETA_g, se = SE_g, p = pmax(P_g, .Machine$double.xmin), n = N)],
        m$gwas_ma, sep = "\t", na = "NA", quote = FALSE)
    data.table::fwrite(matched[order(POS), .(Chr = as.integer(row$coloc_chr), SNP = SNP_g,
        Bp = POS, A1, A2, Freq = qtl_freq, Beta = aligned_beta, se = SE_q,
        p = pmax(P_q, .Machine$double.xmin))], m$eqtl_esd, sep = "\t", quote = FALSE)
    data.table::fwrite(data.table::data.table(Chr = as.integer(row$coloc_chr),
        ProbeID = paste0(analysis, "_", row$task_id), GeneticDistance = 0,
        ProbeBp = row$coloc_lead_bp, Gene = row$gene_id, Orientation = "+",
        PathOfEsd = m$eqtl_esd), m$eqtl_flist, sep = "\t", quote = FALSE)
    data.table::fwrite(matched[, .(SNP_g)], m$snplist, col.names = FALSE, quote = FALSE)
    data.table::fwrite(matched, paste0(base, ".harmonization_qc.tsv"), sep = "\t")
    m$status <- "prepared"
    data.table::as.data.table(m)
}

smr_expr_main <- function(args = commandArgs(trailingOnly = TRUE)) {
    if (any(args %in% c("--help", "-h"))) {
        message("Usage: Rscript GWAS_leadvar_SMR_HEIDI_inputs.R --config config/config_crc_protein_vumc.yaml --analysis Expr|APA|Splice|Protein")
        return(invisible(NULL))
    }
    opt <- parse_args(args)
    if (is.null(opt)) return(invisible(NULL))
    for (pkg in c("data.table", "yaml", "arrow"))
        if (!requireNamespace(pkg, quietly = TRUE)) stop("Install required R package: ", pkg)
    cfg <- yaml::read_yaml(opt$config)
    analysis <- opt$analysis
    qname <- paste0(analysis, "_QTLs")
    section <- cfg[[qname]]
    if (is.null(section)) stop("Missing ", qname, " configuration")
    for (key in c("lm_cis", "lm_trans", "lm_flank_bp", "lm_outdir",
                  "tensorqtl_gwasloci_trans_parquet"))
        if (is.null(section[[key]])) stop("Missing ", qname, "$", key)
    settings <- utils::modifyList(smr_defaults(), section$smr %||% list())
    settings$flank <- num(section$lm_flank_bp)
    for (key in c("flank", "batch_size", "min_overlap_snps", "thread_num", "heidi_min_m", "heidi_max_m"))
        if (length(settings[[key]]) != 1L || !is.finite(settings[[key]]) || settings[[key]] < 1)
            stop("Invalid SMR setting: ", key)
    tasks <- data.table::rbindlist(lapply(c("cis", "trans"), function(mode)
        read_tasks(section[[paste0("lm_", mode)]], mode, settings$flank)), fill = TRUE)
    if (!nrow(tasks)) stop("No rows in lm_cis/lm_trans")
    tasks[, task_id := seq_len(.N)]
    specs <- cfg$GWAS_SS %||% cfg$ASSOCIATION_DEFAULTS$gwas
    names(specs) <- vapply(specs, function(x) x$name, character(1))
    if (anyDuplicated(names(specs))) stop("Duplicate GWAS names")
    if (any(!tasks$GWAS_cohort %in% names(specs))) stop("Unconfigured GWAS cohort in task tables")
    groups <- split(seq_len(nrow(tasks)), paste(tasks$GWAS_cohort, tasks$coloc_chr, sep = "|"))
    # Validate all required cohort/chromosome panels before the large QTL scan.
    for (indices in groups) {
        first <- tasks[indices[1]]
        prefix <- smr_ld_prefix(cfg, first$GWAS_cohort, first$coloc_chr)
        if (!all(file.exists(paste0(prefix, c(".bed", ".bim", ".fam")))))
            stop("LD BED/BIM/FAM not found: ", prefix)
        progress("SMR/HEIDI LD reference ", first$GWAS_cohort, " chr", first$coloc_chr, ": ", prefix)
    }
    files <- resolve_qtl_files(section$tensorqtl_gwasloci_trans_parquet)
    # Expr task tables and the configured QTL source share gene symbols.
    # Match directly, using the same Ensembl-version normalization as coloc.
    progress("Matching task gene_id directly to QTL phenotype_id; GTF mapping disabled")
    qtls <- read_qtls(files, tasks, mapping = NULL, batch_size = as.integer(settings$batch_size))
    outdir <- smr_abs(settings$output_dir %||% file.path(section$lm_outdir, "SMR_HEIDI"))
    if (!dir.exists(outdir) && !dir.create(outdir, recursive = TRUE)) stop("Cannot create ", outdir)
    results <- vector("list", nrow(tasks))
    completed <- 0L
    for (indices in groups) {
        first <- tasks[indices[1]]
        prefix <- smr_ld_prefix(cfg, first$GWAS_cohort, first$coloc_chr)
        ld <- smr_ld_frequencies(prefix, outdir, Sys.getenv("PLINK2_BIN", settings$plink2_bin),
                                 paste0(first$GWAS_cohort, "_chr", first$coloc_chr))
        g <- read_gwas(specs[[first$GWAS_cohort]], first$coloc_chr)
        for (i in indices) {
            completed <- completed + 1L
            progress("Preparing ", analysis, " SMR [", completed, "/", nrow(tasks), "] ", tasks$gene_id[i],
                     " | ", tasks$GWAS_cohort[i], " | LD=", prefix)
            results[[i]] <- smr_prepare_one(tasks[i], g, qtls, ld, settings, prefix, outdir,
                                            cfg$COHORT %||% analysis, analysis)
        }
    }
    manifest <- data.table::rbindlist(results, fill = TRUE)
    path <- file.path(outdir, paste0("SMR_HEIDI.", analysis, ".cis_and_trans.manifest.tsv"))
    for (mode_name in c("cis", "trans"))
        data.table::fwrite(manifest[mode == mode_name],
            file.path(outdir, paste0("SMR_HEIDI.", analysis, ".", mode_name, ".manifest.tsv")),
            sep = "\t", na = "NA", quote = FALSE)
    data.table::fwrite(manifest, path, sep = "\t", na = "NA", quote = FALSE)
    message("Wrote ", nrow(manifest), " tasks: ", path)
    # The shell wrapper uses a sidecar so renv/package startup output cannot
    # accidentally become part of the manifest filename.
    path_file <- Sys.getenv("SMR_MANIFEST_PATH_FILE", "")
    if (nzchar(path_file)) writeLines(path, path_file)
    cat(path, "\n", sep = "")
    invisible(manifest)
}

if (exists("SMR_ARGS", inherits = FALSE)) {
    smr_expr_main(SMR_ARGS)
} else if (sys.nframe() == 0L) {
    smr_expr_main()
}
