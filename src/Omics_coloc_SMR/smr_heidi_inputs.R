#!/usr/bin/env Rscript
# Prepares SMR/HEIDI inputs for TWAS genes against the cis-QTL source used by coloc.R.
# Mirrors GWAS_leadvar_SMR_HEIDI_inputs.R: this script writes per-gene files and a manifest;
# smr_heidi_run.sh then runs SMR and HEIDI from the manifest.
#
# Rscript Omics_coloc_SMR/smr_heidi_inputs.R --config config/config_crc_protein_vumc.yaml [--qtl FILE_OR_DIR] [options]
#   Input options are the same as coloc.R (--sig_genes, --gwas_cohort, --gwas_dir, --gtf, --p_threshold,
#   --flank_bp, --outdir). Extra options: --plink2_bin plink2  --smr_min_overlap 3  --heidi_min_m 3
#   Default outdir: Omics_coloc_SMR/smr_heidi
#
# Per gene, using GWAS and QTL SNPs in TSS +/- flank_bp:
#   - the SMR instrument (target SNP) is the harmonised cis SNP with the smallest QTL P value;
#   - the BESD probe sits at the gene TSS; cis-wind = flank_bp / 1000 kb;
#   - regional LD is extracted with plink2 from the cohort 1000G panel (smr_ld_eur / smr_ld_all);
#   - GWAS frequencies come from the GWAS FRQ column when numeric, otherwise from that panel.
# Per-gene files go to <outdir>/tasks/<cohort>_<gene>/ (gwas.ma, eqtl.esd, eqtl.flist, SNP list, LD, logs).
# Manifest: <outdir>/smr_heidi_manifest_<cohort>.tsv, one row per TWAS gene, with smr_status.
# Run next: bash Omics_coloc_SMR/smr_heidi_run.sh --manifest <outdir>/smr_heidi_manifest_EUR.tsv

script_dir <- function() {
    f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
    if (length(f)) dirname(normalizePath(f[1], winslash = "/")) else
        normalizePath("Omics_coloc_SMR", winslash = "/", mustWork = FALSE)
}
# coloc.R supplies the input readers, gene mapping, harmonisation and the task runner.
source(file.path(script_dir(), "coloc.R"))

smr_options <- c("plink2_bin", "smr_min_overlap", "heidi_min_m")

smr_settings <- function(opt) {
    d <- list(plink2_bin = "plink2", smr_min_overlap = 3, heidi_min_m = 3)
    for (k in names(d)) if (!is.null(opt[[k]])) d[[k]] <- opt[[k]]
    d$plink2_bin <- as.character(d$plink2_bin)
    for (k in c("smr_min_overlap", "heidi_min_m")) d[[k]] <- positive_number(d[[k]], k)
    d
}

# SMR LD prefix for the cohort and chromosome, from the config templates.
smr_ld_prefix <- function(cfg, cohort, chrom) {
    key <- switch(cohort, EUR = "smr_ld_eur", ALL = "smr_ld_all", Multi = "smr_ld_all",
                  stop("No SMR LD reference for cohort: ", cohort))
    template <- cfg[[key]]
    if (is.null(template)) stop("Missing config setting: ", key)
    gsub("{chrom}", chrom, gsub("${chrom}", chrom, template, fixed = TRUE), fixed = TRUE)
}

run_tool <- function(bin, args, log) system2(bin, args, stdout = log, stderr = log)

smr_status_row <- function(status, ...) data.table::data.table(smr_status = status, ...)

# One gene: writes the task files and returns a manifest row (smr_status = "prepared" on success).
smr_prepare <- function(row, g, inp) {
    s <- inp$smr
    chrom <- row$coloc_chr
    gw <- g[POS >= row$coloc_start & POS <= row$coloc_end]
    eq <- inp$qtls[target == gene_key(row$gene_id) & CHR == chrom &
                   POS >= row$coloc_start & POS <= row$coloc_end]
    if (!nrow(eq)) return(smr_status_row("no_qtl_variant_in_window"))
    m <- harmonize(gw, eq)
    n_overlap <- nrow(m)
    if (n_overlap < s$smr_min_overlap)
        return(smr_status_row("too_few_overlap_snps", smr_n_overlap = n_overlap))

    task_dir <- file.path(inp$outdir, "tasks", paste0(inp$cohort, "_", row$gene_name))
    dir.create(task_dir, recursive = TRUE, showWarnings = FALSE)

    # Regional LD from the cohort panel: keep only SNPs the panel contains.
    snplist <- file.path(task_dir, "snplist.txt")
    data.table::fwrite(data.table::data.table(SNP = m$SNP_g), snplist, col.names = FALSE)
    ld <- file.path(task_dir, "LDref")
    ld_status <- run_tool(s$plink2_bin, c("--bfile", shQuote(smr_ld_prefix(inp$cfg, inp$cohort, chrom)),
        "--extract", shQuote(snplist), "--make-bed", "--out", shQuote(ld)),
        file.path(task_dir, "plink2_ld.log"))
    if (ld_status != 0 || !file.exists(paste0(ld, ".bim")))
        return(smr_status_row("ld_extraction_failed", smr_n_overlap = n_overlap))
    ld_snps <- data.table::fread(paste0(ld, ".bim"), header = FALSE)$V2
    m <- m[SNP_g %in% ld_snps]
    if (nrow(m) < s$heidi_min_m)
        return(smr_status_row("too_few_ld_snps", smr_n_overlap = n_overlap, smr_n_ld = nrow(m)))

    # Frequencies of the GWAS A1 allele from the panel (ALT_FREQS is the ALT allele).
    freq_base <- file.path(task_dir, "LDfreq")
    if (run_tool(s$plink2_bin, c("--bfile", shQuote(ld), "--freq", "--out", shQuote(freq_base)),
                 file.path(task_dir, "plink2_freq.log")) != 0 ||
        !file.exists(paste0(freq_base, ".afreq")))
        return(smr_status_row("ld_freq_failed", smr_n_overlap = n_overlap, smr_n_ld = nrow(m)))
    af <- data.table::fread(paste0(freq_base, ".afreq"))
    data.table::setnames(af, 1L, "CHROM")
    ai <- match(m$SNP_g, af$ID)
    alt_f <- af$ALT_FREQS[ai]
    ref_a <- toupper(af$REF[ai]); alt_a <- toupper(af$ALT[ai])
    a1 <- toupper(m$A1)
    ld_freq <- ifelse(a1 == alt_a, alt_f, ifelse(a1 == ref_a, 1 - alt_f, NA_real_))
    gwas_f <- m$FRQ
    ma_freq <- ifelse(is.finite(gwas_f) & gwas_f > 0 & gwas_f < 1, gwas_f, ld_freq)
    m[, `:=`(freq_ma = ma_freq, freq_esd = ld_freq)]
    keep <- is.finite(m$freq_ma) & is.finite(m$freq_esd) &
        is.finite(m$BETA_g) & is.finite(m$SE_g) & m$SE_g > 0 & is.finite(m$P_g) &
        is.finite(m$aligned_beta) & is.finite(m$SE_q) & m$SE_q > 0 & is.finite(m$P_q)
    m <- m[keep]
    if (nrow(m) < s$heidi_min_m)
        return(smr_status_row("too_few_ld_snps", smr_n_overlap = n_overlap, smr_n_ld = nrow(m)))

    # Instrument: smallest-P cis eQTL in the window (it is in the LD panel by construction).
    target <- m[order(P_q, P_g)][1]

    # GWAS .ma: SNP A1 A2 freq b se p n, A1-oriented.
    ma <- file.path(task_dir, "gwas.ma")
    data.table::fwrite(data.table::data.table(SNP = m$SNP_g, A1 = m$A1, A2 = m$A2,
        freq = m$freq_ma, b = m$BETA_g, se = m$SE_g, p = m$P_g, n = inp$counts$N_total),
        ma, sep = "\t", quote = FALSE, na = "NA")

    # QTL .esd: Beta and Freq oriented to the GWAS A1 allele, sorted by position.
    esd <- file.path(task_dir, "eqtl.esd")
    e <- data.table::data.table(Chr = as.integer(chrom), SNP = m$SNP_g,
        Bp = as.integer(round(m$POS)), A1 = m$A1, A2 = m$A2, Freq = m$freq_esd,
        Beta = m$aligned_beta, se = m$SE_q, p = m$P_q)
    data.table::fwrite(e[order(Bp, SNP)], esd, sep = "\t", quote = FALSE, na = "NA")

    # BESD probe list: probe at the GTF TSS (gene end for minus-strand genes), gene reported by
    # Ensembl ID, orientation taken from the GTF strand.
    flist <- file.path(task_dir, "eqtl.flist")
    orientation <- if (identical(row$strand, "-")) "-" else "+"
    data.table::fwrite(data.table::data.table(Chr = as.integer(chrom), ProbeID = row$gene_name,
        GeneticDistance = 0, ProbeBp = as.integer(round(row$tss)), Gene = gene_key(row$gene_id),
        Orientation = orientation, PathOfEsd = normalizePath(esd, winslash = "/", mustWork = FALSE)),
        flist, sep = "\t", quote = FALSE, na = "NA")

    smr_status_row("prepared", smr_n_overlap = n_overlap, smr_n_ld = nrow(m),
        smr_target_snp = target$SNP_g,
        task_dir = normalizePath(task_dir, winslash = "/", mustWork = FALSE),
        gwas_ma = normalizePath(ma, winslash = "/", mustWork = FALSE),
        eqtl_flist = normalizePath(flist, winslash = "/", mustWork = FALSE),
        cis_wind_kb = ceiling(inp$flank / 1000))
}

run_smr_inputs <- function(opt) {
    inp <- omics_inputs(opt)
    inp$smr <- smr_settings(opt)
    inp$outdir <- opt[["outdir"]] %||% file.path(script_dir(), "smr_heidi")
    inp$smr$work_dir <- file.path(inp$outdir, "tasks")
    dir.create(file.path(inp$outdir, "tasks"), recursive = TRUE, showWarnings = FALSE)
    results <- omics_run_tasks(inp, function(row, g, inp) smr_prepare(row, g, inp),
                               "SMR prep gene", "smr_status")
    out <- omics_bind(inp, results, "smr_status")
    path <- file.path(inp$outdir, paste0("smr_heidi_manifest_", inp$cohort, ".tsv"))
    data.table::fwrite(out, path, sep = "\t", quote = FALSE, na = "NA")
    message("Wrote: ", path)
    if (any(startsWith(out$smr_status, "ERROR:")))
        stop("Some SMR prep rows failed; inspect smr_status in ", path)
    invisible(out)
}

main <- function(args = commandArgs(trailingOnly = TRUE)) {
    progress("smr_heidi_inputs.R started; R ", getRversion(), "; PID ", Sys.getpid())
    if (any(args %in% c("-h", "--help"))) { cat(omics_usage, "\n"); return(invisible(NULL)) }
    opt <- parse_options(args, c(omics_options, smr_options))
    run_smr_inputs(opt)
}

if (sys.nframe() == 0L) main()
