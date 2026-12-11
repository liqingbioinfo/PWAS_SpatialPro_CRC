# diag_overlap.R: count variants surviving each harmonisation step for one gene
# usage: Rscript diag_overlap.R QTL_FILE GENE_ID CHR LO HI
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE)
qfile <- a[1]; gene <- sub("\\.[0-9]+$", "", a[2]); chr <- a[3]
lo <- as.numeric(a[4]); hi <- as.numeric(a[5])
gwas <- sprintf("/data/l2_bioinfo1/liq17/Cancer_GWAS_SS/CRC_GWAS_SS/Metal_202608/GC_Final/processed/EUR/rsid_annotated_CHRPOS/final_gc_maf0.01_CRC_EUR_META_1.chr%s.chrpos.rsid.assoc.dosage.gz", chr)
comp <- function(x) chartr("ACGT", "TGCA", x)

q <- as.data.table(arrow::read_parquet(qfile, col_select = c("phenotype_id", "variant_id")))
q <- q[sub("\\.[0-9]+$", "", phenotype_id) == gene]
v <- tstrsplit(sub("^[^;]+;", "", q$variant_id), ":", fixed = TRUE)
q[, `:=`(SNP = tolower(sub(";.*$", "", variant_id)), CHR = sub("^chr", "", v[[1]]),
         POS = as.numeric(v[[2]]), REF = toupper(v[[3]]), ALT = toupper(v[[4]]))]
qw <- q[CHR == chr & POS >= lo & POS <= hi]
cat("1. QTL rows for gene:", nrow(q), "| in window:", nrow(qw), "\n")

g <- fread(gwas)
g[, `:=`(SNP = tolower(RSID), POS = as.numeric(sub("^[^:]+:", "", SNP_CHR_POS)))]
gw <- g[POS >= lo & POS <= hi & grepl("^rs[0-9]+$", SNP)]
cat("2. GWAS rows in window with rsID:", nrow(gw), "\n")

m <- merge(gw[, .(POS, gSNP = SNP, A1 = toupper(A1), A2 = toupper(A2))],
           qw[, .(POS, qSNP = SNP, REF, ALT)], by = "POS")
cat("3. Same position in both:", nrow(m), "\n")
if (!nrow(m)) { cat("QTL POS sample:\n"); print(head(qw$POS)); cat("GWAS POS sample:\n"); print(head(gw$POS)) }

m <- m[is.na(qSNP) | gSNP == qSNP]
cat("4. After rsID agreement:", nrow(m), "\n")

ok <- with(m, (A1 == REF & A2 == ALT) | (A1 == ALT & A2 == REF) |
              (comp(A1) == REF & comp(A2) == ALT) | (comp(A1) == ALT & comp(A2) == REF))
amb <- with(m, paste0(A1, A2) %in% c("AT", "TA", "CG", "GC"))
cat("5. Alleles match on either strand:", sum(ok), "| after dropping ambiguous A/T, C/G:", sum(ok & !amb), "\n")
