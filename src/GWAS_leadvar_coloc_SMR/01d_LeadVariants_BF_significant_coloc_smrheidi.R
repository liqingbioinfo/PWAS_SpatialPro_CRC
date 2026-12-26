#!/usr/bin/env Rscript
# Combine the Bonferroni-significant lead-variant regressions (cis + trans) with
# colocalisation and SMR/HEIDI evidence for the same association, then flag which
# associations carry orthogonal causal support.
#
# The lm tables are authoritative: coloc and SMR are LEFT-joined onto them, so
# every BF-significant association survives and missing evidence stays NA.
#
# From src/:
# Rscript GWAS_leadvar_coloc_SMR/01d_LeadVariants_BF_significant_coloc_smrheidi.R \
#     --config config/config_crc_protein_vumc.yaml --analysis Expr
# Rscript GWAS_leadvar_coloc_SMR/01d_LeadVariants_BF_significant_coloc_smrheidi.R \
#     --config config/config_crc_protein_vumc.yaml --analysis APA
# --analysis Expr / APA / Splice / Protein reads lm_cis, lm_trans, coloc_res and SMR_res from
# Expr_QTLs / APA_QTLs / Splice_QTLs / Protein_QTLs. APA and Splice feature IDs are joined verbatim.
# --dry-run checks the selected input files and their headers, then exits.

suppressPackageStartupMessages({
    library(data.table)
    library(yaml)
})
`%||%` <- function(a, b) if (is.null(a)) b else a
die <- function(...) stop(..., call. = FALSE)

opt <- list(config = NULL, analysis = "Protein", out_dir = NULL, dry_run = FALSE)
args <- if (exists("COLOC_SMR_ARGS")) COLOC_SMR_ARGS else commandArgs(trailingOnly = TRUE)
i <- 1L
while (i <= length(args)) {
    flag <- args[i]
    if (flag == "--dry-run") {
        opt$dry_run <- TRUE
        i <- i + 1L
        next
    }
    if (!flag %in% c("--config", "--analysis", "--out-dir")) die("Unknown argument: ", flag)
    if (i == length(args) || startsWith(args[i + 1L], "--")) die("Missing value for ", flag)
    opt[[gsub("-", "_", sub("^--", "", flag))]] <- args[i + 1L]
    i <- i + 2L
}
if (is.null(opt$config)) die("Pass --config config/config_crc_protein_vumc.yaml")
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file)), "qtl_config.R"))
ANALYSES <- qtl_names
akey <- tolower(opt$analysis)
if (!akey %in% names(ANALYSES)) die("--analysis supports Expr, APA, Splice or Protein")
ANALYSIS <- unname(ANALYSES[akey])
cfg <- read_yaml(opt$config)
QNAME <- paste0(ANALYSIS, "_QTLs")
Q <- cfg[[QNAME]] %||% cfg[[paste0(ANALYSIS, "_QTL")]] %||% die("Config has no ", QNAME, " block")
COHORT <- cfg$COHORT %||% ""

# Rewrite a config path through PATH_REMAP, longest matching prefix first, so the
# same YAML serves the cluster and a local checkout (mirrors resolve_path in
# 4a_pwas_funcs.R).
PATH_REMAP <- cfg$PATH_REMAP %||% list()
resolve_path <- function(path, remap = PATH_REMAP) {
    if (is.null(path) || !length(remap)) return(path)
    keys <- names(remap)
    keys <- keys[vapply(keys, function(k) startsWith(path, k), logical(1))]
    if (!length(keys)) return(path)
    keys <- keys[order(nchar(keys), decreasing = TRUE)]
    for (k in keys) {
        new <- paste0(remap[[k]], substring(path, nchar(k) + 1L))
        new <- gsub("\\\\", "/", new)
        new <- gsub("//", "/", new, fixed = TRUE)
        if (dir.exists(remap[[k]]) || dir.exists(dirname(new))) return(new)
    }
    path
}

# Config result blocks are keyed by cohort (coloc_res$cis_vumc, SMR_res$cis_trans_vumc).
# Prefer the key for this COHORT, fall back to a regex match, then to a lone entry.
pick_entry <- function(block, stem, label) {
    if (!length(block)) die("Config has no ", QNAME, "$", label, " block")
    nms <- names(block) %||% character(0)
    exact <- paste0(stem, "_", tolower(COHORT))
    if (nzchar(COHORT) && exact %in% nms) return(block[[exact]])
    hit <- nms[startsWith(nms, paste0(stem, "_")) | nms == stem]
    if (length(hit) == 1L) return(block[[hit]])
    if (length(hit) > 1L)
        die(QNAME, "$", label, " has several '", stem, "' entries (",
            paste(hit, collapse = ", "), "); set COHORT in the config to disambiguate")
    if (length(block) == 1L) return(block[[1L]])
    die(QNAME, "$", label, " has no '", stem, "' entry; found: ", paste(nms, collapse = ", "))
}

LM_CIS <- resolve_path(Sys.getenv("CS_LM_CIS", unset = Q$lm_cis %||% die(QNAME, "$lm_cis is required")))
LM_TRANS <- resolve_path(Sys.getenv("CS_LM_TRANS", unset = Q$lm_trans %||% die(QNAME, "$lm_trans is required")))
COLOC_CIS <- resolve_path(Sys.getenv("CS_COLOC_CIS", unset = pick_entry(Q$coloc_res, "cis", "coloc_res")))
COLOC_TRANS <- resolve_path(Sys.getenv("CS_COLOC_TRANS", unset = pick_entry(Q$coloc_res, "trans", "coloc_res")))
SMR_RES <- resolve_path(Sys.getenv("CS_SMR_RES", unset = pick_entry(Q$SMR_res, "cis_trans", "SMR_res")))

OUT_DIR <- opt$out_dir %||% Sys.getenv("CS_OUT_DIR", unset = "")
configured_output <- resolve_path(Q$lm_coloc_SMR_res)
use_config_output <- !nzchar(OUT_DIR) && !is.null(configured_output) && nzchar(configured_output)
if (!nzchar(OUT_DIR)) OUT_DIR <- if (use_config_output) dirname(configured_output) else dirname(LM_CIS)
# Output stem follows the lm inputs: Expr_EUR_ALL_cis_BFsig.csv -> Expr_EUR_ALL
STEM <- sub("_cis_BFsig[.]csv$", "", basename(LM_CIS))
if (identical(STEM, basename(LM_CIS))) STEM <- paste(ANALYSIS, "leadvar", sep = "_")
OUT_MAIN <- if (use_config_output) configured_output else
    file.path(OUT_DIR, paste0(STEM, "_cis_trans_BFsig.coloc_smrheidi.csv"))
if (!endsWith(OUT_MAIN, ".csv")) die("Expected a .csv output: ", OUT_MAIN)
OUT_SUMMARY <- sub("[.]csv$", ".summary.csv", OUT_MAIN)

# One association = one phenotype x GWAS cohort x lead variant x gene x cis/trans class.
KEY <- c("CellType", "GWAS_cohort", "GWAS_rsID", "gene_id", "Cis_Trans")
COLOC_KEEP <- c("nsnps", "PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf")
SMR_FILE_COLS <- c("target_SNP", "b_SMR", "se_SMR", "p_SMR", "p_HEIDI", "nsnp_HEIDI")
# BF_cutoff and n_tests are derived here, not read from the SMR table.
SMR_KEEP <- c("target_SNP", "b_SMR", "se_SMR", "p_SMR", "BF_cutoff", "p_HEIDI", "nsnp_HEIDI", "n_tests")

env_num <- function(var, default, label) {
    v <- Sys.getenv(var, unset = "")
    x <- suppressWarnings(as.numeric(if (nzchar(v)) v else default))
    if (length(x) != 1L || !is.finite(x)) die(label, " must be a finite number")
    x
}
PP4_MIN <- env_num("CS_PP4_MIN", Q$support_pp4_min %||% 0.8, "support_pp4_min")
HEIDI_MIN <- env_num("CS_HEIDI_MIN", Q$support_heidi_min %||% 0.05, "support_heidi_min")
SMR_ALPHA <- env_num("CS_SMR_ALPHA", Q$support_smr_alpha %||% 0.05, "support_smr_alpha")
if (PP4_MIN <= 0 || PP4_MIN > 1) die("support_pp4_min must be in (0, 1]")
if (HEIDI_MIN < 0 || HEIDI_MIN > 1) die("support_heidi_min must be in [0, 1]")
if (SMR_ALPHA <= 0 || SMR_ALPHA > 1) die("support_smr_alpha must be in (0, 1]")

inputs <- c(lm_cis = LM_CIS, lm_trans = LM_TRANS, coloc_cis = COLOC_CIS,
            coloc_trans = COLOC_TRANS, smr = SMR_RES)
missing <- inputs[!file.exists(inputs)]
if (length(missing))
    die("Missing input files:\n", paste(names(missing), missing, sep = ": ", collapse = "\n"))

# Lead regression preserves the source rsID capitalization. Normalize each input
# independently, including header-only tables, without changing files on disk.
read_associations <- function(path, select = NULL, nrows = Inf) {
    hdr <- names(fread(path, nrows = 0L, check.names = FALSE))
    id <- hdr[tolower(hdr) == "gwas_rsid"]
    if (length(id) != 1L) die("Expected exactly one GWAS_rsID or GWAS_RSID column: ", path)
    if (!is.null(select)) select[select == "GWAS_rsID"] <- id
    dt <- fread(path, select = select, nrows = nrows, check.names = FALSE)
    setnames(dt, id, "GWAS_rsID")
    dt
}

# Coloc outputs may carry the posteriors bare or already prefixed with 'coloc_'.
# Resolve each requested column to its source name; emit it prefixed either way.
coloc_src <- function(hdr, col) {
    for (cand in c(paste0("coloc_", col), col)) if (cand %in% hdr) return(cand)
    NA_character_
}
check_coloc <- function(path) {
    hdr <- names(read_associations(path, nrows = 0L))
    if (!all(KEY %in% hdr)) die("Missing join columns (", paste(setdiff(KEY, hdr), collapse = ", "), "): ", path)
    src <- vapply(COLOC_KEEP, function(c) coloc_src(hdr, c), character(1))
    if (anyNA(src)) die("Missing coloc columns (", paste(COLOC_KEEP[is.na(src)], collapse = ", "), "): ", path)
    src
}
src_cis <- check_coloc(COLOC_CIS)
src_trans <- check_coloc(COLOC_TRANS)
smr_hdr <- names(read_associations(SMR_RES, nrows = 0L))
if (!all(KEY %in% smr_hdr))
    die("Missing join columns (", paste(setdiff(KEY, smr_hdr), collapse = ", "), "): ", SMR_RES)
if (!all(SMR_FILE_COLS %in% smr_hdr))
    die("Missing SMR columns (", paste(setdiff(SMR_FILE_COLS, smr_hdr), collapse = ", "), "): ", SMR_RES)

message("Analysis: ", ANALYSIS, " | cohort block: ", COHORT)
message("lm cis:      ", LM_CIS)
message("lm trans:    ", LM_TRANS)
message("coloc cis:   ", COLOC_CIS)
message("coloc trans: ", COLOC_TRANS)
message("SMR/HEIDI:   ", SMR_RES)
message("Support rules: coloc PP.H4 > ", PP4_MIN,
        "; SMR p < ", SMR_ALPHA, "/n_tests and HEIDI p > ", HEIDI_MIN)
if (opt$dry_run) {
    message("--dry-run: input paths and headers are valid; no outputs written.")
    quit(save = "no", status = 0)
}
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------ lm tables --
read_lm <- function(path, label) {
    dt <- read_associations(path)
    if (!nrow(dt)) message("  note: ", label, " has no BF-significant rows")
    if (!all(KEY %in% names(dt)))
        die("Missing join columns (", paste(setdiff(KEY, names(dt)), collapse = ", "), "): ", path)
    dt
}
lm_cis <- read_lm(LM_CIS, "lm cis")
lm_trans <- read_lm(LM_TRANS, "lm trans")
lm <- rbindlist(list(lm_cis, lm_trans), use.names = TRUE, fill = TRUE)
if (!nrow(lm)) die("No BF-significant lm rows to annotate")
n_lm <- nrow(lm)
dup_lm <- lm[, .N, by = KEY][N > 1L]
if (nrow(dup_lm))
    die("lm tables have ", nrow(dup_lm), " duplicated association keys; cannot annotate unambiguously")

# ------------------------------------------------------- coloc evidence (left) --
read_coloc <- function(path, src) {
    dt <- read_associations(path, select = unique(c(KEY, unname(src))))
    for (col in COLOC_KEEP) if (!identical(src[[col]], paste0("coloc_", col)))
        setnames(dt, src[[col]], paste0("coloc_", col))
    setcolorder(dt, c(KEY, paste0("coloc_", COLOC_KEEP)))
    dt
}
coloc <- rbindlist(list(read_coloc(COLOC_CIS, src_cis), read_coloc(COLOC_TRANS, src_trans)),
                   use.names = TRUE)
coloc <- unique(coloc, by = KEY)
dup_coloc <- coloc[, .N, by = KEY][N > 1L]
if (nrow(dup_coloc)) die("coloc tables have conflicting duplicate keys; refusing to inflate lm rows")

# ------------------------------------------------- SMR/HEIDI evidence (left) --
diagnostics <- intersect(c("run_status", "message", "log_file", "smr_file"), smr_hdr)
smr <- read_associations(SMR_RES, select = c(KEY, SMR_FILE_COLS, diagnostics))
if (!"run_status" %in% names(smr)) smr[, run_status := "COMPLETED"]
if (!"message" %in% names(smr)) smr[, message := NA_character_]
smr[, message := as.character(message)]
# Preserve the selected instrument for failed attempts, never count stale estimates.
estimates <- setdiff(SMR_FILE_COLS, "target_SNP")
smr[is.na(run_status) | run_status != "COMPLETED", (estimates) := NA]
smr[, p_SMR := suppressWarnings(as.numeric(p_SMR))]
smr[, p_HEIDI := suppressWarnings(as.numeric(p_HEIDI))]
# Multiple-testing burden = SMR tests actually performed (finite p_SMR).
SMR_N_TESTS <- sum(is.finite(smr$p_SMR))
SMR_BF_CUTOFF <- if (SMR_N_TESTS) SMR_ALPHA / SMR_N_TESTS else NA_real_
dup_smr <- smr[, .N, by = KEY][N > 1L]
if (nrow(dup_smr))
    die("SMR table has ", nrow(dup_smr), " duplicated association keys; refusing to inflate lm rows")
setcolorder(smr, c(KEY, SMR_FILE_COLS))

# -------------------------------------------------------------------- combine --
out <- merge(lm, coloc, by = KEY, all.x = TRUE, sort = FALSE)
out <- merge(out, smr, by = KEY, all.x = TRUE, sort = FALSE)
out[is.na(run_status), `:=`(run_status = "NOT_REPORTED", message = "No matching SMR status available")]
if (nrow(out) != n_lm) die("Join changed the lm row count (", n_lm, " -> ", nrow(out), ")")
# Study-level constants: carried on every row, including associations SMR did not test.
out[, `:=`(BF_cutoff = SMR_BF_CUTOFF, n_tests = SMR_N_TESTS)]

pp4 <- out[["coloc_PP.H4.abf"]]
out[, coloc_support := !is.na(pp4) & pp4 > PP4_MIN]
out[, SMR_HEIDI_support := !is.na(p_SMR) & !is.na(p_HEIDI) &
        p_SMR < SMR_BF_CUTOFF & p_HEIDI > HEIDI_MIN]
out[, support_coloc0p8_or_SMR := coloc_support | SMR_HEIDI_support]

# APA/Splice annotation columns from 01 (gene_name, transcript_id, cluster_id, ...) follow gene_id.
lead_cols <- intersect(c(KEY, "lead_row", "GWAS_ID", "geno_SNP", "gene_name", "transcript_id",
                         "cluster_id", "ensembl_gene_id", "gene_chr", "gene_start",
                         "gene_end", "n", "beta", "se", "t", "p", "bonferroni_cutoff"), names(out))
flag_cols <- c("coloc_support", "SMR_HEIDI_support", "support_coloc0p8_or_SMR")
ev_cols <- c(paste0("coloc_", COLOC_KEEP), SMR_KEEP)
rest_cols <- setdiff(names(out), c(lead_cols, ev_cols, flag_cols))
setcolorder(out, c(lead_cols, rest_cols, ev_cols, flag_cols))
setorderv(out, c("GWAS_cohort", "Cis_Trans", "p"), c(1L, 1L, 1L))
fwrite(out, OUT_MAIN)

# -------------------------------------------------------------------- summary --
tally <- function(d) data.table(
    n_associations = nrow(d),
    n_genes = uniqueN(d$gene_id),
    n_lead_variants = uniqueN(d$GWAS_rsID),
    n_coloc_tested = sum(!is.na(d[["coloc_PP.H4.abf"]])),
    n_coloc_support = sum(d$coloc_support),
    n_smr_tested = sum(is.finite(d$p_SMR)),
    n_smr_without_estimate = sum(!is.finite(d$p_SMR)),
    n_smr_heidi_support = sum(d$SMR_HEIDI_support),
    n_support_either = sum(d$support_coloc0p8_or_SMR),
    n_support_both = sum(d$coloc_support & d$SMR_HEIDI_support),
    n_genes_support_either = uniqueN(d[support_coloc0p8_or_SMR == TRUE]$gene_id))
summary <- rbind(
    out[, c(.(Analysis = ANALYSIS), tally(.SD)), by = .(GWAS_cohort, Cis_Trans), .SDcols = names(out)],
    out[, c(.(GWAS_cohort = "ALL_COHORTS", Cis_Trans = "cis_and_trans", Analysis = ANALYSIS), tally(.SD))],
    use.names = TRUE)
summary[, `:=`(pp4_min = PP4_MIN, smr_alpha = SMR_ALPHA, smr_n_tests = SMR_N_TESTS,
               smr_BF_cutoff = SMR_BF_CUTOFF, heidi_min = HEIDI_MIN)]
fwrite(summary, OUT_SUMMARY)

message("SMR multiple testing: n_tests = ", SMR_N_TESTS, "; BF_cutoff = ", signif(SMR_BF_CUTOFF, 5))
message("Combined ", nrow(out), " BF-significant associations (cis ",
        nrow(lm_cis), ", trans ", nrow(lm_trans), ")")
message("  coloc tested: ", sum(!is.na(out[["coloc_PP.H4.abf"]])),
        "; PP.H4 > ", PP4_MIN, ": ", sum(out$coloc_support))
message("  SMR tested: ", sum(!is.na(out$p_SMR)),
        "; SMR+HEIDI support: ", sum(out$SMR_HEIDI_support))
message("  either coloc or SMR/HEIDI: ", sum(out$support_coloc0p8_or_SMR),
        " (", uniqueN(out[support_coloc0p8_or_SMR == TRUE]$gene_id), " genes)")
message("Done. Outputs:\n  ", OUT_MAIN, "\n  ", OUT_SUMMARY)
