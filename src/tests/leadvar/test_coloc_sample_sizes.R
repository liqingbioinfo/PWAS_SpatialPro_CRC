# Rscript tests/leadvar/test_coloc_sample_sizes.R config/config_crc_protein_vumc.yaml
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
source(file.path(dirname(normalizePath(script)), "../../GWAS_leadvar_coloc_SMR/coloc.R"))

eur <- gwas_sample_sizes(list(name = "EUR", N_case = 20, N_control = 80, N_total = 100))
all <- gwas_sample_sizes(list(name = "ALL", N_case = 60, N_control = 140, N_total = 200))
stopifnot(eur$s == 0.2, all$s == 0.3)
matched <- list(BETA_g = c(0.1, 0.2), SE_g = c(0.01, 0.02), SNP_g = c("rs1", "rs2"))
for (counts in list(eur, all)) {
    ds <- coloc_gwas_dataset(matched, counts)
    stopifnot(ds$N == counts$N_total, ds$s == counts$N_case / counts$N_total,
              ds$type == "cc", identical(ds$beta, matched$BETA_g),
              identical(ds$varbeta, matched$SE_g^2))
}
for (bad in list(
    list(name = "EUR", N_case = 20, N_control = 80),
    list(name = "EUR", N_case = -1, N_control = 80, N_total = 79),
    list(name = "EUR", N_case = 20, N_control = 80, N_total = 101),
    list(name = "EUR", N_case = NA, N_control = 80, N_total = 100))) {
    stopifnot(inherits(try(gwas_sample_sizes(bad), silent = TRUE), "try-error"))
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args)) {
    stopifnot(requireNamespace("yaml", quietly = TRUE))
    specs <- yaml::read_yaml(args[1])$GWAS_SS
    names(specs) <- vapply(specs, function(x) x$name, character(1))
    for (cohort in c("EUR", "Multi")) {
        counts <- gwas_sample_sizes(specs[[cohort]])
        ds <- coloc_gwas_dataset(matched, counts)
        stopifnot(ds$N == specs[[cohort]]$N_total,
                  ds$s == specs[[cohort]]$N_case / specs[[cohort]]$N_total)
        cat(cohort, ": N=", ds$N, ", s=", ds$s, "\n", sep = "")
    }
}
cat("Coloc GWAS sample-size checks passed\n")
