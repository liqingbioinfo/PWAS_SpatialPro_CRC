#!/usr/bin/env Rscript
# Run from src with Rscript GWAS_leadvar_coloc_SMR/01e_crc_protein_results.R
# Add --gwas on ACCRE to read the configured chromosome-level summary statistics.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(TRUE)
stopifnot(all(args %in% "--gwas"))
source("GWAS_leadvar_coloc_SMR/coloc.R")
base <- "../data/xQTLs_Genes/Protein_QTLs"
cfg <- yaml::read_yaml("config/config_crc_protein_vumc.yaml")
mapping <- "../data/01_VUMC_colon_protein/M2_VUMC/run_records/slurm_15496202/pwas_models_covar"
files <- list.files(mapping, pattern = "_feature_gene_mapping.txt$", full.names = TRUE)
stopifnot(length(files) > 0)
symbols <- unique(rbindlist(lapply(files, fread, select = c("geneid","genename"))))
symbols <- symbols[!is.na(geneid) & !is.na(genename)]
stopifnot(!anyDuplicated(symbols$geneid))

# The legacy source_to_cohort convention selects a follow-up GWAS. The
# PMID source label alone does not establish ancestry or exclusivity.
panel <- c(EUR_additional="EUR", MULTI_additional="Multi", PMID38670944_238signal="Multi")
key <- c("GWAS_cohort","GWAS_rsID","gene_id","Cis_Trans")
read_cohort <- function(cohort) {
    folder <- file.path(base, cohort)
    run <- file.path(folder, "SMR_HEIDI_10pct")
    x <- fread(file.path(run,"Protein_EUR_Multi_cis_trans_BFsig.coloc_smrheidi.csv"))
    x[, c("log_file","smr_file") := NULL]
    x[, `:=`(Cohort=cohort, Analysis="Protein", gene_name=gene_id)]
    if (cohort=="VUMC") x[, gene_name := symbols$genename[match(gene_id,symbols$geneid)]]
    stopifnot(!anyNA(x$gene_name), !anyDuplicated(x, by=key), all(x$p <= x$bonferroni_cutoff))
    coloc <- rbindlist(lapply(c("cis","trans"), function(mode)
        fread(file.path(folder,"coloc",paste0("Protein_EUR_Multi_",mode,"_BFsig.coloc.csv")))))
    smr <- fread(file.path(run,"SMR_HEIDI.Protein.cis_and_trans.SMR_HEIDI.results.tsv"))
    stopifnot(all(smr$diff_freq_prop==0.10),all(smr$diff_freq==0.20))
    for (d in list(coloc,smr)) {
        setnames(d,"GWAS_RSID","GWAS_rsID")
        stopifnot(!anyDuplicated(d,by=key), fsetequal(x[,..key],d[,..key]))
    }
    x <- merge(x, coloc[,c(key,"coloc_status","coloc_gwas_N_case","coloc_gwas_N_control",
                           "coloc_gwas_N_total"),with=FALSE],by=key)
    x <- merge(x,smr[,c(key,"target_pos","target_GWAS_p","target_eQTL_p","A1","A2",
                        "b_GWAS","se_GWAS","p_GWAS","diff_freq_prop"),with=FALSE],by=key)
    setnames(x,c("GWAS_P","A1","A2","b_GWAS","se_GWAS","p_GWAS"),
             c("lead_list_P","instrument_A1","instrument_A2","instrument_GWAS_beta",
               "instrument_GWAS_se","instrument_GWAS_P"))
    x[, followup_panel := unname(panel[GWAS_Source])]
    stopifnot(!anyNA(x$followup_panel),all(x$n_tests==sum(is.finite(x$p_SMR))),
              all(x$coloc_support==(x$coloc_PP.H4.abf>0.8)),
              all(x$SMR_HEIDI_support==(is.finite(x$p_SMR) & is.finite(x$p_HEIDI) &
                  x$p_SMR < 0.05/x$n_tests & x$p_HEIDI > 0.05)))
    x[, `:=`(source_matched=GWAS_cohort==followup_panel,
             SMR_P_Bonferroni=pmin(1,p_SMR*n_tests),
             SMR_HEIDI_status=fcase(!is.finite(p_SMR),run_status,!is.finite(p_HEIDI),"Missing HEIDI",
                                    default="Complete"),
             support_both=coloc_support & SMR_HEIDI_support)]
    setnames(x,"support_coloc0p8_or_SMR","support_either")
    x
}
x <- rbindlist(lapply(c("VUMC","GTEx"),read_cohort),use.names=TRUE)
pair <- c("Cohort","GWAS_rsID","gene_id","Cis_Trans")
check <- x[,.(n=.N, panels=uniqueN(GWAS_cohort), fits=uniqueN(.SD),selected=sum(source_matched)),
           by=pair,.SDcols=c("COUNTED","ALT","beta","se","p","GWAS_Source","lead_list_P")]
stopifnot(all(check$n==2 & check$panels==2 & check$fits==1 & check$selected==1))
x[,both_methods_in_both_cohorts := uniqueN(Cohort[support_both])==2,
  by=.(GWAS_cohort,GWAS_rsID,gene_name,Cis_Trans)]

# Do not substitute the shared discovery P or a different instrument's effect
# for a lead variant's GWAS result. Report coverage explicitly.
ids <- c("GWAS_cohort","GWAS_rsID","GWAS_CHR","GWAS_BP")
leads <- unique(x[,c(ids,"GWAS_SNP","GWAS_Source","lead_list_P","followup_panel",
                     "coloc_gwas_N_case","coloc_gwas_N_control","coloc_gwas_N_total"),with=FALSE])
stopifnot(!anyDuplicated(leads,by=ids))
leads[, `:=`(GWAS_EFFECT=NA_character_,GWAS_OTHER=NA_character_,GWAS_BETA=NA_real_,
             GWAS_SE=NA_real_,GWAS_release_P=NA_real_,GWAS_stats_source="Unavailable")]
same <- x[target_SNP==GWAS_rsID & target_pos==GWAS_BP & is.finite(target_GWAS_p)]
setorder(same, -support_both)
for (i in seq_len(nrow(leads))) {
    z <- same[leads[i],on=ids,nomatch=0L]
    if (!nrow(z)) next
    stopifnot(uniqueN(z$target_GWAS_p)==1)
    leads[i,`:=`(GWAS_release_P=z$target_GWAS_p[1],GWAS_stats_source="SMR target P")]
    z <- z[is.finite(instrument_GWAS_beta)]
    if (nrow(z)) leads[i,`:=`(GWAS_EFFECT=z$instrument_A1[1],GWAS_OTHER=z$instrument_A2[1],
        GWAS_BETA=z$instrument_GWAS_beta[1], GWAS_SE=z$instrument_GWAS_se[1],
        GWAS_stats_source="SMR target equals lead")]
}
for (spec in cfg$GWAS_SS) {
    for (chrom in unique(leads$GWAS_CHR[leads$GWAS_cohort==spec$name])) {
        if ("--gwas" %in% args) {
            g <- read_gwas(spec,chrom)
        } else {
            # A small subset of original METAL files is bundled locally.
            paths <- list.files("Omics_coloc_SMR",pattern=spec$pattern,full.names=TRUE)
            path <- paths[grepl(paste0("[.]chr",chrom,"[.]"),paths)]
            if (!length(path)) next
            stopifnot(length(path)==1)
            con <- gzfile(path,"rt")
            g <- fread(text=readLines(con,warn=FALSE))
            close(con)
            g[, `:=`(POS=as.numeric(sub("^[^:]+:","",SNP_CHR_POS)),SNP=RSID,
                     A1=toupper(A1),A2=toupper(A2))]
        }
        for (i in which(leads$GWAS_CHR==chrom & leads$GWAS_cohort==spec$name)) {
            z <- g[SNP==leads$GWAS_rsID[i] & POS==leads$GWAS_BP[i]]
            alleles <- tail(strsplit(leads$GWAS_SNP[i],":",fixed=TRUE)[[1]],2)
            z <- z[A1 %in% alleles & A2 %in% alleles & A1!=A2]
            if (!nrow(z)) next
            stopifnot(nrow(z)==1)
            leads[i,`:=`(GWAS_EFFECT=z$A1,GWAS_OTHER=z$A2,GWAS_BETA=z$BETA,GWAS_SE=z$SE,
                         GWAS_release_P=z$P,GWAS_stats_source="METAL")]
        }
    }
}
x <- merge(x,leads[,c(ids,"GWAS_EFFECT","GWAS_OTHER","GWAS_BETA","GWAS_SE",
                       "GWAS_release_P","GWAS_stats_source"),with=FALSE],by=ids)
setcolorder(x,c("Cohort","Analysis","GWAS_Source","GWAS_cohort","source_matched","gene_name",
                "gene_id","GWAS_rsID","GWAS_SNP","Cis_Trans","lead_list_P","GWAS_release_P",
                "GWAS_EFFECT","GWAS_OTHER","GWAS_BETA","GWAS_SE","GWAS_stats_source",
                "COUNTED","n","beta","se","p","bonferroni_cutoff","coloc_PP.H4.abf","target_SNP",
                "b_SMR","se_SMR","p_SMR","p_HEIDI","SMR_HEIDI_status","coloc_support",
                "SMR_HEIDI_support","support_either","support_both","both_methods_in_both_cohorts"))
setorder(x,-both_methods_in_both_cohorts,-support_both,-support_either,gene_name,GWAS_rsID,GWAS_cohort,Cohort)
counts <- function(d) d[,.(Analysis="Protein",LM_BF_significant=.N,unique_features=uniqueN(gene_id),
    unique_leads=uniqueN(GWAS_rsID),cis=sum(Cis_Trans=="leadvar_cisProtein"),
    trans=sum(Cis_Trans=="leadvar_transProtein"),coloc_support=sum(coloc_support),
    SMR_tests_in_group=sum(is.finite(p_SMR)),SMR_tests_for_correction=unique(n_tests),
    SMR_cutoff=unique(BF_cutoff),SMR_HEIDI_complete=sum(SMR_HEIDI_status=="Complete"),
    SMR_HEIDI_support=sum(SMR_HEIDI_support),either=sum(support_either),both=sum(support_both),
    proteins_both=uniqueN(gene_id[support_both])),by=.(Cohort,GWAS)]
write_results <- function(d,stem) {
    prefix <- file.path(base,paste0(stem,"_BFsig.coloc_smrheidi"))
    summary <- counts(rbind(copy(d)[,GWAS:=GWAS_cohort],copy(d)[,GWAS:="Combined"]))
    setorder(summary,Cohort,GWAS)
    fwrite(d,paste0(prefix,".csv"),na="NA")
    fwrite(summary,paste0(prefix,".summary.csv"),na="NA")
    print(summary[GWAS=="Combined"])
}
# One row per protein cohort, lead and phenotype. Pair the two follow-ups
# without assigning a published locus to either discovery ancestry.
fixed <- c(pair,"gene_name","GWAS_Source","GWAS_SNP","lead_list_P","n","COUNTED","ALT",
           "beta","se","p","bonferroni_cutoff")
wide <- unique(x[,..fixed])
stopifnot(nrow(wide)==nrow(check))
evidence <- c("GWAS_release_P","GWAS_EFFECT","GWAS_OTHER","GWAS_BETA","GWAS_SE",
              "GWAS_stats_source","coloc_PP.H4.abf","target_SNP","p_SMR","p_HEIDI",
              "SMR_HEIDI_status","support_both","both_methods_in_both_cohorts")
for (release in c("EUR","Multi")) {
    part <- x[GWAS_cohort==release,c(pair,evidence),with=FALSE]
    setnames(part,evidence,paste0(release,"_",evidence))
    wide <- merge(wide,part,by=pair)
}
stopifnot(nrow(wide)*2L==nrow(x))
wide[,joint_support_in := fcase(EUR_support_both & Multi_support_both,"EUR and Multi",
                                EUR_support_both,"EUR",Multi_support_both,"Multi",
                                default="No joint support recorded")]
setcolorder(wide,c("Cohort","gene_name","GWAS_rsID","GWAS_Source","Cis_Trans","joint_support_in"))
setorder(wide,Cohort,GWAS_Source,GWAS_rsID,gene_name)
fwrite(wide,file.path(base,"CRC_pQTL_EUR_Multi_paired_BFsig.csv"),na="NA")
write_results(x,"Protein_VUMC_GTEx")
write_results(x[source_matched==TRUE],"Protein_VUMC_GTEx_source_matched")
setorder(leads,GWAS_CHR,GWAS_BP,GWAS_cohort)
fwrite(leads,file.path(base,"CRC_GWAS_leads_BFsig.csv"),na="NA")
print(leads[,.N,by=GWAS_stats_source])
