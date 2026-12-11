#!/usr/bin/env Rscript
# SMR + HEIDI for TWAS-significant genes, against the same cis-QTL source as omics_coloc.R.
#
# Rscript Omics_coloc_SMR/omics_smr_heidi.R --config config/config_crc_protein_vumc.yaml --qtl FILE_OR_DIR [options]
#
# Per gene, using the GWAS and QTL SNPs in TSS +/- flank_bp:
#   - the SMR instrument (target SNP) is the harmonised cis SNP with the smallest QTL P value;
#   - the BESD probe sits at the gene TSS, and --cis-wind = flank_bp / 1000 kb;
#   - regional LD is extracted with plink2 from the cohort 1000G panel (smr_ld_eur / smr_ld_all);
#   - GWAS frequencies come from the GWAS FRQ column when numeric, otherwise from that LD panel.
# Per-gene files go to <outdir>/tasks/<cohort>_<gene>/ (.ma, .esd, .flist, SNP list, LD, logs).
# Unless --run_smr FALSE is given, the run then calls smr --make-besd and smr --heidi.
#
# Options: --smr_bin smr  --plink2_bin plink2  --run_smr TRUE|FALSE  --thread_num 8
#          --peqtl_smr 5e-8  --peqtl_heidi 1.57e-3  --heidi_mtd 1  --heidi_min_m 3
#          --heidi_max_m 20  --ld_lower 0.05  --ld_upper 0.9  --maf 0.01
#          --diff_freq 0.20  --diff_freq_prop 0.05  --smr_min_overlap 3
#          plus the input options of omics_coloc.R (--sig_genes, --gwas_cohort, --gtf,
#          --p_threshold, --flank_bp, --outdir; default outdir Omics_coloc_SMR/smr_heidi).
# Output: <outdir>/omics_smr_heidi_<cohort>.tsv, one row per TWAS gene.

# omics_coloc.R supplies the input readers, gene mapping and task runner.
source(file.path(dirname(normalizePath(sub("^--file=", "",
    grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")),
    "omics_coloc.R"))

smr_options <- c("smr_bin", "plink2_bin", "run_smr", "thread_num", "peqtl_smr",
                 "peqtl_heidi", "heidi_mtd", "heidi_min_m", "heidi_max_m", "ld_lower",
                 "ld_upper", "maf", "diff_freq", "diff_freq_prop", "smr_min_overlap")

smr_settings <- function(opt) {
    d <- list(smr_bin = "smr", plink2_bin = "plink2", run_smr = TRUE, thread_num = 8,
              peqtl_smr = 5e-8, peqtl_heidi = 1.57e-3, heidi_mtd = 1, heidi_min_m = 3,
              heidi_max_m = 20, ld_lower = 0.05, ld_upper = 0.9, maf = 0.01,
              diff_freq = 0.20, diff_freq_prop = 0.05, smr_min_overlap = 3)
    for (k in names(d)) if (!is.null(opt[[k]])) d[[k]] <- opt[[k]]
    d$run_smr <- toupper(as.character(d$run_smr)) %in% c("TRUE", "T", "1", "YES")
    for (k in setdiff(names(d), c("smr_bin", "plink2_bin", "run_smr")))
        d[[k]] <- positive_number(d[[k]], k)
    d
}

# SMR LD prefix for the cohort and chromosome, from the config templates.
smr_ld_prefix <- function(cfg, cohort, chrom) {
    key <- switch(cohort, EUR = "smr_ld_eur", ALL = "smr_ld_all",
                  stop("No SMR LD reference for cohort: ", cohort))
    template <- cfg[[key]]
    if (is.null(template)) stop("Missing config setting: ", key)
    gsub("{chrom}", chrom, gsub("${chrom}", chrom, template, fixed = TRUE), fixed = TRUE)
}

# Returns the exit status; stdout and stderr go to a per-task log.
run_tool <- function(bin, args, log) system2(bin, args, stdout = log, stderr = log)

smr_status_row <- function(status, ...) data.table::data.table(smr_status = status, ...)

# One gene. Returns a one-row table with smr_status and the SMR output columns.
smr_task <- function(row, g, inp) {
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

    task_dir <- file.path(s$work_dir, paste0(inp$cohort, "_", row$gene_name))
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
    n_ld <- nrow(m)
    if (n_ld < s$heidi_min_m)
        return(smr_status_row("too_few_ld_snps", smr_n_overlap = n_overlap, smr_n_ld = n_ld))

    # Allele frequencies of the GWAS A1 allele from the panel (ALT_FREQS is the ALT allele).
    freq_base <- file.path(task_dir, "LDfreq")
    if (run_tool(s$plink2_bin, c("--bfile", shQuote(ld), "--freq", "--out", shQuote(freq_base)),
                 file.path(task_dir, "plink2_freq.log")) != 0 ||
        !file.exists(paste0(freq_base, ".afreq")))
        return(smr_status_row("ld_freq_failed", smr_n_overlap = n_overlap, smr_n_ld = n_ld))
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

    # Instrument = smallest-P cis eQTL in the window; it must be inside the LD panel (it is, by construction).
    target <- m[order(P_q, P_g)][1]

    # GWAS .ma: SNP A1 A2 freq b se p n (A1-oriented, as in the existing SMR prep).
    ma <- file.path(task_dir, "gwas.ma")
    data.table::fwrite(data.table::data.table(SNP = m$SNP_g, A1 = m$A1, A2 = m$A2,
        freq = m$freq_ma, b = m$BETA_g, se = m$SE_g, p = m$P_g, n = inp$counts$N_total),
        ma, sep = "\t", quote = FALSE, na = "NA")

    # QTL .esd: Beta/Freq oriented to the GWAS A1 allele, sorted by position.
    esd <- file.path(task_dir, "eqtl.esd")
    e <- data.table::data.table(Chr = as.integer(chrom), SNP = m$SNP_g,
        Bp = as.integer(round(m$POS)), A1 = m$A1, A2 = m$A2, Freq = m$freq_esd,
        Beta = m$aligned_beta, se = m$SE_q, p = m$P_q)
    data.table::fwrite(e[order(Bp, SNP)], esd, sep = "\t", quote = FALSE, na = "NA")

    # BESD probe list: probe at the gene TSS, gene reported by Ensembl ID.
    flist <- file.path(task_dir, "eqtl.flist")
    data.table::fwrite(data.table::data.table(Chr = as.integer(chrom), ProbeID = row$gene_name,
        GeneticDistance = 0, ProbeBp = as.integer(round(row$tss)), Gene = gene_key(row$gene_id),
        Orientation = "+", PathOfEsd = normalizePath(esd, winslash = "/", mustWork = FALSE)),
        flist, sep = "\t", quote = FALSE, na = "NA")

    base <- list(smr_n_overlap = n_overlap, smr_n_ld = nrow(m), smr_target_snp = target$SNP_g)
    if (!s$run_smr) return(do.call(smr_status_row, c(list("prepared"), base)))

    besd <- file.path(task_dir, "beqtl")
    if (run_tool(s$smr_bin, c("--eqtl-flist", shQuote(flist), "--make-besd", "--out", shQuote(besd)),
                 file.path(task_dir, "smr_make_besd.log")) != 0)
        return(do.call(smr_status_row, c(list("make_besd_failed"), base)))

    out_prefix <- file.path(task_dir, "smr")
    smr_file <- paste0(out_prefix, ".smr")
    if (file.exists(smr_file)) file.remove(smr_file)
    smr_args <- c("--bfile", shQuote(ld), "--gwas-summary", shQuote(ma),
        "--beqtl-summary", shQuote(besd), "--target-snp", target$SNP_g,
        "--cis-wind", as.character(ceiling(inp$flank / 1000)),
        "--peqtl-smr", as.character(s$peqtl_smr), "--peqtl-heidi", as.character(s$peqtl_heidi),
        "--heidi-mtd", as.character(s$heidi_mtd), "--heidi-min-m", as.character(s$heidi_min_m),
        "--heidi-max-m", as.character(s$heidi_max_m), "--ld-lower-limit", as.character(s$ld_lower),
        "--ld-upper-limit", as.character(s$ld_upper), "--maf", as.character(s$maf),
        "--diff-freq", as.character(s$diff_freq), "--diff-freq-prop", as.character(s$diff_freq_prop),
        "--thread-num", as.character(s$thread_num), "--out", shQuote(out_prefix))
    if (run_tool(s$smr_bin, smr_args, file.path(task_dir, "smr_heidi.log")) != 0)
        return(do.call(smr_status_row, c(list("smr_failed"), base)))
    if (!file.exists(smr_file) || file.size(smr_file) == 0)
        return(do.call(smr_status_row, c(list("no_smr_output"), base)))

    res <- do.call(smr_status_row, c(list("COMPLETED"), base))
    sm <- data.table::fread(smr_file)
    if (nrow(sm)) {
        sm <- sm[1]
        data.table::setnames(sm, paste0("smr_", names(sm)))
        res <- cbind(res, sm)
    }
    res
}

run_omics_smr <- function(opt) {
    inp <- omics_inputs(opt)
    inp$smr <- smr_settings(opt)
    outdir <- opt[["outdir"]] %||% file.path(script_dir(), "smr_heidi")
    inp$smr$work_dir <- file.path(outdir, "tasks")
    dir.create(inp$smr$work_dir, recursive = TRUE, showWarnings = FALSE)
    if (!inp$smr$run_smr) progress("run_smr FALSE: writing SMR inputs only")
    results <- omics_run_tasks(inp, smr_task, "SMR gene", "smr_status")
    out <- omics_bind(inp, results, "smr_status")
    path <- file.path(outdir, paste0("omics_smr_heidi_", inp$cohort, ".tsv"))
    data.table::fwrite(out, path, sep = "\t")
    message("Wrote: ", path)
    if (any(startsWith(out$smr_status, "ERROR:")))
        stop("Some SMR rows failed; inspect smr_status in ", path)
    invisible(out)
}

main <- function(args = commandArgs(trailingOnly = TRUE)) {
    progress("omics_smr_heidi.R started; R ", getRversion(), "; PID ", Sys.getpid())
    if (any(args %in% c("-h", "--help"))) { cat(omics_usage, "\n"); return(invisible(NULL)) }
    opt <- parse_options(args, c(omics_options, smr_options))
    if (is.null(opt[["qtl"]])) stop("--qtl is required\n", omics_usage)
    run_omics_smr(opt)
}

if (sys.nframe() == 0L) main()
