#!/usr/bin/env Rscript
# Complete-case molecular phenotype ~ lead-variant dosage, cis and trans features.
# From src/:
# Rscript GWAS_leadvar_coloc_SMR/01_LeadVariants_Profile_lm_complete.R --config config/config_crc_protein_vumc.yaml --analysis Protein --cohort EUR --chrom 22
# Omit --chrom for all configured chromosomes; --dry-run checks input paths.
# --cohort defaults to ALL, with separate EUR and ALL output files.
# Expr uses TWAS residuals/genotype, Expr_QTLs.lm_outdir, and association lead lists.
# APA uses APA_QTLs.tensorqtl_bed_file (tensorQTL BED of APA residuals, with feature
# coordinates read from the BED itself), APA_QTLs.lm_outdir, the APAWAS/TWAS genotype
# block and the same association lead lists. Output layout mirrors Expr: one row per
# feature x lead variant, labelled leadvar_cisAPA / leadvar_transAPA.
# Splice works like APA: Splice_QTLs.tensorqtl_bed_file (LeafCutter intron BED, IDs
# chr:start:end:clu_N_strand:ENSG...), Splice_QTLs.lm_outdir, the ASWAS/TWAS GWAS
# settings, labelled leadvar_cisSplice / leadvar_transSplice. Gene symbols for the
# ENSG part of each intron ID come from gene_annot_file.

suppressPackageStartupMessages({
    library(data.table)
    # fread loads R.utils on demand for gzip input. Plain text needs no codec.
    library(yaml)
})

`%||%` <- function(a, b) if (is.null(a)) b else a
die <- function(...) stop(..., call. = FALSE)
opt <- list(config = NULL, analysis = "Protein", cohort = "ALL", chrom = NULL, dry_run = FALSE)
args <- commandArgs(trailingOnly = TRUE)
i <- 1L
while (i <= length(args)) {
    flag <- args[i]
    if (flag == "--dry-run") {
        opt$dry_run <- TRUE
        i <- i + 1L
        next
    }
    if (!flag %in% c("--config", "--analysis", "--cohort", "--chrom", "--chroms"))
        die("Unknown argument: ", flag)
    if (i == length(args) || startsWith(args[i + 1L], "--"))
        die("Missing value for ", flag)
    key <- if (flag == "--chroms") "chrom" else sub("^--", "", flag)
    opt[[key]] <- args[i + 1L]
    i <- i + 2L
}
if (is.null(opt$config)) die("Pass --config config/config_crc_protein_vumc.yaml")
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file)), "qtl_config.R"))
ANALYSES <- qtl_names
akey <- tolower(opt$analysis)
if (!akey %in% names(ANALYSES)) die("--analysis supports Expr, APA, Splice or Protein")
analysis <- unname(ANALYSES[akey])
config <- read_yaml(opt$config)
QNAME <- paste0(analysis, "_QTLs")
Q <- config[[QNAME]] %||% config[[paste0(analysis, "_QTL")]] %||% die("Missing ", QNAME)
model <- switch(analysis, Expr = "TWAS", APA = "APAWAS", Splice = "ASWAS", Protein = "PWAS")
P <- config[[model]]
if (is.null(P) && analysis != "Protein") P <- config$TWAS
# A <QTL block>$genotype overrides the model block; per cohort the .traw files are the same.
# Exact lookup: R's $ would otherwise partially match genotype_22chrs (a path string).
geno_block <- function(x) { g <- x[["genotype", exact = TRUE]]; if (is.list(g)) g else NULL }
GENO <- geno_block(Q) %||% geno_block(P) %||% die("Config has no genotype block for ", analysis)
gwas <- config$GWAS_SS %||% P$association$gwas %||% config$ASSOCIATION_DEFAULTS$gwas
if (!length(gwas)) die("Config has no association GWAS cohorts")
cohort_names <- vapply(gwas, function(x) x$name %||% die("GWAS cohort needs a name"), character(1))
if (anyDuplicated(toupper(cohort_names))) die("Duplicate GWAS cohort names")
if (toupper(opt$cohort) != "ALL") {
    selected <- match(toupper(strsplit(opt$cohort, ",", fixed = TRUE)[[1]]), toupper(cohort_names))
    if (anyNA(selected)) die("--cohort must be ALL or one of: ", paste(cohort_names, collapse = ", "))
    gwas <- gwas[unique(selected)]
}
lead_files <- vapply(gwas, function(x) x$lead_variants %||%
    die("Missing lead_variants for cohort ", x$name), character(1))
CHROMS <- if (is.null(opt$chrom)) config$CHROMS %||% 1:22 else
    suppressWarnings(as.integer(strsplit(opt$chrom, ",", fixed = TRUE)[[1]]))
CHROMS <- unique(as.integer(CHROMS))
if (!length(CHROMS) || anyNA(CHROMS) || any(!CHROMS %in% 1:22))
    die("Chromosomes must be integers from 1 to 22 (e.g. --chrom 21,22)")
FLANK <- Q$lm_flank_bp %||% 500000
if (length(FLANK) != 1L || !is.numeric(FLANK) || !is.finite(FLANK) || FLANK < 0)
    die(QNAME, "$lm_flank_bp must be a nonnegative number")

# Expr phenotypes: residual CSV plus GTF coordinates. APA/Splice/Protein phenotypes: tensorQTL BED,
# whose first three columns already carry the feature coordinates. Splice reads the GTF
# only to turn the ENSG part of each intron ID into a gene symbol.
if (analysis == "Expr") {
    PHENO_FILE <- P$residuals_file %||% die("TWAS$residuals_file is required")
    GENE_GTF <- P$gene_annot_file %||% config$gene_annot_file %||%
        die("gene_annot_file is required for the expression CSV")
} else {
    PHENO_FILE <- Q$tensorqtl_bed_file %||% Q$pheno_bed_file %||% Q$bed_file %||%
        die(QNAME, "$tensorqtl_bed_file is required (tensorQTL BED of ", analysis, " residuals)")
    GENE_GTF <- if (analysis == "Splice")
        Q$gene_annot_file %||% P$gene_annot_file %||% config$gene_annot_file else NULL
}
TRAW_TEMPLATE <- GENO$traw_template %||% die("genotype$traw_template is required")
if (!grepl("{chrom}", TRAW_TEMPLATE, fixed = TRUE)) die("traw_template must contain {chrom}")
traw_file <- function(chrom) gsub("{chrom}", as.character(chrom), TRAW_TEMPLATE, fixed = TRUE)
OUT_DIR <- Sys.getenv("LEADVAR_OUT_DIR", unset = Q$lm_outdir %||% "")
if (!nzchar(OUT_DIR)) die(QNAME, "$lm_outdir is required")
CIS_LAB <- paste0("leadvar_cis", analysis)
TRANS_LAB <- paste0("leadvar_trans", analysis)
# APA also reports the transcript and gene symbol parsed out of the feature ID;
# Splice reports the gene symbol, LeafCutter cluster and Ensembl gene ID.
FEATURE_EXTRA <- switch(analysis,
    Expr   = character(0), Protein = character(0),
    APA    = c("gene_name", "transcript_id"),
    Splice = c("gene_name", "cluster_id", "ensembl_gene_id"))

message("Analysis    : ", analysis)
message("Phenotypes  : ", PHENO_FILE)
message("Genotype template: ", TRAW_TEMPLATE)
message("Lead variants: ", paste(lead_files, collapse = ", "))
message("Output dir  : ", OUT_DIR)
required <- c(PHENO_FILE, GENE_GTF, lead_files, if (analysis == "Protein") Q$sample_map$file)
missing <- required[!file.exists(required)]
if (length(missing)) die("Missing input files:\n", paste(missing, collapse = "\n"))

# Preserve all source rows/columns; use internal columns for rsID and coordinates.
read_leads <- function(path) {
    lead <- fread(path, check.names = FALSE)
    rscol <- names(lead)[tolower(names(lead)) == "rsid"]
    if (length(rscol) != 1L) die("Lead table needs an rsID column: ", path)
    lead[, .rsid := trimws(as.character(get(rscol)))]
    if (all(c("CHR", "BP") %in% names(lead))) {
        lead[, .chr := suppressWarnings(as.integer(sub("^chr", "", as.character(CHR))))]
        lead[, .bp := suppressWarnings(as.numeric(BP))]
    } else {
        if (!"ID" %in% names(lead)) die("Lead table needs ID (chr:pos:ref:alt) or CHR/BP: ", path)
        parts <- tstrsplit(as.character(lead$ID), ":", fixed = TRUE)
        if (length(parts) < 2L) die("Invalid chr:pos variant IDs in ", path)
        lead[, .chr := suppressWarnings(as.integer(sub("^chr", "", parts[[1]])))]
        lead[, .bp := suppressWarnings(as.numeric(parts[[2]]))]
    }
    if (anyNA(lead$.chr) || any(!lead$.chr %in% 1:22) ||
        any(!is.finite(lead$.bp) | lead$.bp <= 0) ||
        anyNA(lead$.rsid) || any(!nzchar(lead$.rsid)))
        die("Lead table has invalid rsIDs or coordinates: ", path)
    lead[, .row := .I]
    lead
}
lead_tables <- lapply(lead_files, read_leads)
needed_chroms <- intersect(CHROMS, unique(unlist(lapply(lead_tables, function(x) x$.chr))))
required <- vapply(needed_chroms, traw_file, character(1))
missing <- required[!file.exists(required)]
if (length(missing)) die("Missing genotype files:\n", paste(missing, collapse = "\n"))
for (j in seq_along(gwas)) message(gwas[[j]]$name, ": ", nrow(lead_tables[[j]]), " lead rows")
if (opt$dry_run) {
    message("--dry-run: all input paths exist; no models fitted or outputs written.")
    quit(save = "no", status = 0)
}
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# Phenotypes
#   Expr: CSV, first column = gene ID/symbol, remaining columns = samples.
#         Coordinates come from the configured GTF, not the protein QTL BED file.
#   APA : tensorQTL BED, columns 1-4 = #chr/start/end/APA feature id, then samples.
#         Coordinates are the BED interval as written (start is 0-based, which is
#         immaterial against the +/- lm_flank_bp cis window), so no GTF is read.
# ------------------------------------------------------------------------------
if (analysis == "Expr") {

expr <- fread(PHENO_FILE, check.names = FALSE)
if (ncol(expr) < 2L) die("Expression CSV needs a gene column and sample columns")
features <- as.character(expr[[1]])
expr_samples <- names(expr)[-1L]
if (anyDuplicated(features) || anyDuplicated(expr_samples))
    die("Expression CSV has duplicate feature or sample IDs")

head_lines <- readLines(GENE_GTF, n = 50L, warn = FALSE)
n_skip <- sum(cumsum(!startsWith(head_lines, "#")) == 0L)
annot <- fread(GENE_GTF, sep = "\t", header = FALSE, skip = n_skip, quote = "",
               select = c(1L, 3L, 4L, 5L, 9L),
               col.names = c("gene_chr", "feature", "gene_start", "gene_end", "attr"))
annot <- annot[feature == "gene"]
annot[, gene_id := sub('.*gene_id "([^"]+)".*', "\\1", attr)]
annot[, gene_name := sub('.*gene_name "([^"]+)".*', "\\1", attr)]
annot[!grepl('gene_name "', attr), gene_name := NA_character_]
annot[, gene_chr := sub("^chr", "", gene_chr)]
idx <- match(features, annot$gene_id)
need <- is.na(idx)
idx[need] <- match(sub("[.][0-9]+$", "", features[need]),
                   sub("[.][0-9]+$", "", annot$gene_id))
need <- is.na(idx)
idx[need] <- match(features[need], annot$gene_name)
keep <- !is.na(idx)
message("Genes mapped to GTF: ", sum(keep), " / ", length(features))
if (!any(keep)) die("No expression features mapped to the configured GTF")
gene_info <- annot[idx[keep], .(gene_id, gene_chr, gene_start, gene_end)]
# Keep the expression feature ID in results, matching the supplied residual CSV.
gene_info[, gene_id := features[keep]]
expr <- expr[keep, ..expr_samples]
rm(annot)

} else {

bed <- fread(PHENO_FILE, check.names = FALSE, showProgress = FALSE)
if (ncol(bed) < 5L) die(analysis, " BED needs chr/start/end/feature plus sample columns")
setnames(bed, 1:4, c(".bed_chr", ".bed_start", ".bed_end", ".feature"))
features <- as.character(bed$.feature)
expr_samples <- names(bed)[-(1:4)]
if (anyDuplicated(features) || anyDuplicated(expr_samples))
    die(analysis, " BED has duplicate feature or sample IDs")
gene_info <- data.table(
    gene_id    = features,
    gene_chr   = sub("^chr", "", as.character(bed$.bed_chr)),
    gene_start = suppressWarnings(as.numeric(bed$.bed_start)),
    gene_end   = suppressWarnings(as.numeric(bed$.bed_end)))
if (anyNA(gene_info$gene_start) || anyNA(gene_info$gene_end))
    die("Non-numeric start/end coordinates in ", PHENO_FILE)
if (analysis == "Protein") {
    # Preserve the BED feature ID and interval; no RNA-specific ID parsing.
    expr <- bed[, ..expr_samples]
    expr_samples <- qtl_sample_ids(expr_samples, Q$sample_map)
    setnames(expr, expr_samples)
    rm(bed)
} else if (analysis == "APA") {
# Feature IDs carry transcript and gene symbol in one of two forms, e.g.
#   ENST00000449005.5:LINC01128_chr1:853391-853626
#   ENST00000440038.6|RP4-669L17.10|chr1|-_chr1:494464-494898
# Anything that does not follow either form keeps gene_name = NA.
stem <- sub("_chr[0-9XYMT]+:[0-9]+-[0-9]+$", "", features)
rest <- sub("^[^|:]*[|:]", "", stem)
gene_info[, transcript_id := sub("[|:].*$", "", stem)]
gene_info[, gene_name := ifelse(rest == stem, NA_character_, sub("[|:].*$", "", rest))]
expr <- bed[, ..expr_samples]
rm(bed, stem, rest)
message("APA features with a gene symbol: ", sum(!is.na(gene_info$gene_name)),
        " / ", nrow(gene_info))
} else {
# LeafCutter intron IDs: chr:start:end:clu_<N>_<strand>:<ENSG...>, e.g.
#   chr1:17055:17233:clu_8_-:ENSG00000227232.5
# The gene field may list several comma-separated genes, or be absent/NA.
parts <- strsplit(features, ":", fixed = TRUE)
nf <- lengths(parts)
gene_info[, cluster_id := ifelse(nf >= 4L, vapply(parts, `[`, "", 4L), NA_character_)]
ens <- ifelse(nf >= 5L, vapply(parts, function(x) paste(x[-(1:4)], collapse = ":"), ""), NA_character_)
ens[ens %in% c("", "NA", ".")] <- NA_character_
gene_info[, ensembl_gene_id := ens]
gene_info[, gene_name := NA_character_]
if (!is.null(GENE_GTF) && file.exists(GENE_GTF)) {
    head_lines <- readLines(GENE_GTF, n = 50L, warn = FALSE)
    n_skip <- sum(cumsum(!startsWith(head_lines, "#")) == 0L)
    gm <- fread(GENE_GTF, sep = "\t", header = FALSE, skip = n_skip, quote = "",
                select = c(3L, 9L), col.names = c("feature", "attr"))
    gm <- gm[feature == "gene" & grepl('gene_name "', attr)]
    sym <- setNames(sub('.*gene_name "([^"]+)".*', "\\1", gm$attr),
                    sub("[.][0-9]+$", "", sub('.*gene_id "([^"]+)".*', "\\1", gm$attr)))
    rm(gm)
    gene_info[!is.na(ensembl_gene_id), gene_name := vapply(
        strsplit(ensembl_gene_id, ",", fixed = TRUE), function(g) {
            s <- unname(sym[sub("[.][0-9]+$", "", g)])
            s <- s[!is.na(s)]
            if (length(s)) paste(unique(s), collapse = ",") else NA_character_
        }, character(1))]
}
expr <- bed[, ..expr_samples]
rm(bed, parts, nf, ens)
message("Splice introns with a gene ID: ", sum(!is.na(gene_info$ensembl_gene_id)),
        " | with a gene symbol: ", sum(!is.na(gene_info$gene_name)), " / ", nrow(gene_info))
}

}

if (!all(vapply(expr, is.numeric, logical(1))) || any(!is.finite(as.matrix(expr))))
    die("This complete-case script requires finite numeric ", analysis, " residuals")
message("Features: ", nrow(gene_info), " | phenotype samples: ", length(expr_samples))


# ------------------------------------------------------------------------------
# Vectorised simple regression: expression ~ genotype, one genotype, all genes.
# Identical to lm(y ~ g) per gene (intercept + slope), computed in closed form.
# ------------------------------------------------------------------------------

lm_all_genes <- function(Y, g) {
    ok <- is.finite(g)
    n  <- sum(ok)
    if (n < 10 || length(unique(g[ok])) < 2)
        return(NULL)

    gc  <- g[ok] - mean(g[ok])
    Sgg <- sum(gc^2)
    if (Sgg <= 0)
        return(NULL)

    Yo  <- if (all(ok)) Y else Y[, ok, drop = FALSE]
    Yc  <- Yo - rowMeans(Yo)

    num  <- as.vector(Yc %*% gc)
    beta <- num / Sgg
    rss  <- pmax(rowSums(Yc^2) - num^2 / Sgg, 0)
    dfr  <- n - 2
    se   <- sqrt((rss / dfr) / Sgg)
    tval <- beta / se

    list(n = n, beta = beta, se = se, t = tval,
         p = 2 * pt(-abs(tval), dfr))
}


# ------------------------------------------------------------------------------
# Per chromosome: pull each lead variant's genotype row out of the .traw and
# regress every gene on it. Results are appended to one CSV as they are produced.
# ------------------------------------------------------------------------------

# Match exact sample IDs first, then PLINK FID_IID forms as in stage 4.
match_samples <- function(raw_ids, target_ids) {
    vapply(raw_ids, function(id) {
        if (id %in% target_ids) return(id)
        if ((GENO$sample_id_mode %||% "auto") != "auto") return(NA_character_)
        hit <- target_ids[paste0(target_ids, "_", target_ids) == id]
        if (length(hit) == 1L) return(hit)
        hit <- target_ids[endsWith(id, paste0("_", target_ids))]
        if (length(hit) == 1L) hit else NA_character_
    }, character(1), USE.NAMES = FALSE)
}

run_cohort <- function(cohort, lead, lead_file) {
    OUT_CSV <- file.path(OUT_DIR, sprintf("%s_%s_leadvar_%s_lm.csv", analysis, cohort, tolower(analysis)))
    LOG_TXT <- sub("[.]csv$", ".log", OUT_CSV)
    gwas_cols <- setdiff(names(lead), c(".rsid", ".chr", ".bp", ".row"))
    message("Cohort: ", cohort, " | output: ", OUT_CSV)
    if (file.exists(OUT_CSV)) file.remove(OUT_CSV)

    n_written  <- 0L
    n_tested   <- 0L
    n_missing  <- character(0)
    first_write <- TRUE

    for (chrom in CHROMS) {

        lead_chr <- lead[.chr == chrom]
        if (nrow(lead_chr) == 0) next

        TRAW <- traw_file(chrom)
        if (!file.exists(TRAW)) {
            warning("missing traw for chr", chrom, ": ", TRAW)
            next
        }

        # Read key columns once; dosage rows are loaded only for lead variants.
        traw_hdr <- names(fread(TRAW, nrows = 0, check.names = FALSE))
        fixed_cols <- c("CHR", "SNP", "(C)M", "POS", "COUNTED", "ALT")
        if (!all(fixed_cols %in% traw_hdr)) die("Missing PLINK .traw columns in ", TRAW)
        traw_key <- fread(TRAW, select = c("CHR", "SNP", "POS"), check.names = FALSE)
        sep <- GENO$snp_id_separator
        if (!is.null(sep) && nzchar(sep)) {
            parts <- tstrsplit(as.character(traw_key$SNP), sep, fixed = TRUE)
            field <- as.integer(GENO$snp_id_rsid_field %||% 1L)
            if (is.na(field) || field < 1L || field > length(parts))
                die("Invalid genotype snp_id_rsid_field")
            traw_key[, SNP := parts[[field]]]
        }
        geno_cols <- setdiff(traw_hdr, fixed_cols)
        traw_samples <- match_samples(geno_cols, expr_samples)
        if (anyDuplicated(traw_samples[!is.na(traw_samples)]))
            die("Multiple genotype columns match the same expression sample in ", TRAW)

        # Samples shared by expression and genotype, in expression order
        use_samples <- intersect(expr_samples, traw_samples)
        if (length(use_samples) < 10)
            stop("only ", length(use_samples), " samples shared between expression and chr", chrom, " genotype")

        Y <- as.matrix(expr[, ..use_samples])
        geno_col_for_sample <- geno_cols[match(use_samples, traw_samples)]

        message("chr", chrom, ": ", nrow(lead_chr), " lead variant(s), ",
                length(use_samples), " shared samples")

        for (k in seq_len(nrow(lead_chr))) {

            rs <- lead_chr$.rsid[k]
            bp <- lead_chr$.bp[k]

            # rsID first, then chr:pos for variants the genotype calls differently
            hit <- which(traw_key$SNP == rs)
            matched_by <- "rsID"
            if (length(hit) == 0) {
                hit <- which(traw_key$POS == bp)
                matched_by <- "chr:pos"
            }
            if (length(hit) == 0) {
                n_missing <- c(n_missing, rs)
                message("  ", rs, " (chr", chrom, ":", bp, ") not in genotype after QC; skipped")
                next
            }
            if (length(hit) > 1L) {
                warning("Ambiguous genotype match for ", rs, " on chr", chrom, "; skipped")
                next
            }

            # Read just that genotype row (skip = data row index, header is line 1)
            gt_row <- fread(TRAW, skip = hit, nrows = 1, header = FALSE,
                            col.names = traw_hdr, check.names = FALSE)
            g <- as.numeric(unlist(gt_row[1, ..geno_col_for_sample]))

            fit <- lm_all_genes(Y, g)
            if (is.null(fit)) {
                message("  ", rs, ": genotype not usable (monomorphic or too few calls); skipped")
                next
            }

            cis <- gene_info$gene_chr == as.character(chrom) &
                   gene_info$gene_end   >= (bp - FLANK) &
                   gene_info$gene_start <= (bp + FLANK)

            out <- data.table(
                CellType   = analysis,
                GWAS_cohort = cohort,
                lead_row   = lead_chr$.row[k],
                lead_chr   = chrom,
                matched_by = matched_by,
                geno_SNP   = gt_row$SNP[1],
                geno_POS   = gt_row$POS[1],
                COUNTED    = gt_row$COUNTED[1],
                ALT        = gt_row$ALT[1],
                gene_id    = gene_info$gene_id,
                gene_chr   = gene_info$gene_chr,
                gene_start = gene_info$gene_start,
                gene_end   = gene_info$gene_end,
                Cis_Trans  = ifelse(cis, CIS_LAB, TRANS_LAB),
                n          = fit$n,
                beta       = fit$beta,
                se         = fit$se,
                t          = fit$t,
                p          = fit$p
            )

            # APA/Splice only: annotation parsed out of the feature ID
            for (cc in FEATURE_EXTRA)
                set(out, j = cc, value = gene_info[[cc]])

            # every column of the GWAS table, carried through unchanged
            for (cc in gwas_cols)
                set(out, j = paste0("GWAS_", cc), value = lead_chr[[cc]][k])

            setcolorder(out, c("CellType", "GWAS_cohort", "lead_row", paste0("GWAS_", gwas_cols), "matched_by",
                               "geno_SNP", "geno_POS", "COUNTED", "ALT",
                               "gene_id", FEATURE_EXTRA, "gene_chr", "gene_start", "gene_end",
                               "Cis_Trans", "n", "beta", "se", "t", "p"))
            out[, lead_chr := NULL]

            fwrite(out, OUT_CSV, append = !first_write, col.names = first_write)
            first_write <- FALSE

            n_written <- n_written + nrow(out)
            n_tested  <- n_tested + 1L

            message("  ", rs, " (", matched_by, "): ", nrow(out), " features, ",
                    sum(cis), " cis, min p = ", signif(min(fit$p), 3))
        }

        rm(Y, traw_key); gc(verbose = FALSE)
    }


    # ------------------------------------------------------------------------------
    # Run log
    # ------------------------------------------------------------------------------

    writeLines(c(
        paste0("analysis=", analysis),
        paste0("gwas_cohort=", cohort),
        paste0("config=", normalizePath(opt$config)),
        paste0("phenotype_file=", PHENO_FILE),
        paste0("genotype_template=", TRAW_TEMPLATE),
        paste0("leadvar_table=", lead_file),
        paste0("chromosomes=", paste(CHROMS, collapse = ",")),
        paste0("flank_bp=", FLANK),
        paste0("n_features=", nrow(gene_info)),
        paste0("n_lead_variants_in_table=", nrow(lead)),
        paste0("n_lead_variants_tested=", n_tested),
        paste0("n_lead_variants_absent_from_genotype=", length(n_missing)),
        paste0("lead_variants_absent=", paste(n_missing, collapse = ",")),
        paste0("n_rows_written=", n_written),
        paste0("output_csv=", OUT_CSV)
    ), LOG_TXT)

    message("Done: ", n_tested, " lead variant(s) x ", nrow(gene_info), " features = ",
            n_written, " rows -> ", OUT_CSV)
}

for (j in seq_along(gwas)) {
    run_cohort(gwas[[j]]$name, lead_tables[[j]], lead_files[j])
}
