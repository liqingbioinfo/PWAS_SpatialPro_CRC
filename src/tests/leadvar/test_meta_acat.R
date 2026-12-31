#!/usr/bin/env Rscript
# Tiny synthetic data only. Run from src with the real ACAT package.
source("GWAS_leadvar_coloc_SMR/02_leadvar_acat.R")
stopifnot(requireNamespace("ACAT",quietly=TRUE))
fails <- function(expr) inherits(try(force(expr),silent=TRUE),"try-error")
temp <- tempfile()
dir.create(temp)
gtf <- file.path(temp,"mini.gtf")
writeLines(c('# test',sprintf('1\t.\tgene\t1\t9\t.\t+\t.\tgene_id "ENSG%d.1"; gene_name "%s";',1:6,LETTERS[1:6]),
 '1\t.\ttranscript\t1\t9\t.\t+\t.\tgene_id "ENSG1.1"; transcript_id "ENST1.3"; gene_name "A";'),gtf)
ref <- gene_reference(gtf,"APA")
ft <- function(id,t="Protein",label="cohort1") feature_table(id,t,ref,label)
stopifnot(ft("A")$feature==ft("ENSG1.3")$feature,
          ft("ENSG1.2","Expr")$feature=="ENSG1",
          ft("chr1:1:3:clu_3_+:ENSG1.1","Splice")$feature=="chr1:1:3:ENSG1",
          ft("1:1:3:ENSG1","Splice")$feature=="chr1:1:3:ENSG1",
          ft("ENST1.2|A|chr1|+_chr1:2-4","APA")$feature==ft("ENST1.3:A_chr1:2-4","APA")$feature,
          fails(ft("ENST1.2:B_chr1:2-4","APA")), fails(ft(c("A","ENSG1.1"))),
          ft("unknown")$feature!=ft("unknown",label="cohort2")$feature)
cfg <- yaml::read_yaml("GWAS_leadvar_coloc_SMR/acat.yaml")
stopifnot(!is.null(cfg$analyses$Protein$lead_partition))
cfg$analyses$Protein <- list()
catalogue <- file.path(temp,"crc.csv")
# Each list has separate statistics and a different valid-test denominator.
cfg$cohorts <- list(cohort1=file.path(temp,"a.yaml"),cohort2=file.path(temp,"b.yaml"))
file <- file.path(temp,"config.yaml")
yaml::write_yaml(cfg,file)
args <- c("--config",file,"--analysis","Protein","--discovery","meta")
for (label in names(cfg$cohorts)) {
    first <- label=="cohort1"
    folder <- file.path(temp,if (first) "VUMC" else "GTEx")
    dir.create(folder)
    cf <- yaml::read_yaml(if (first) "config/config_crc_protein_vumc.yaml" else "config/config_crc_protein_gtex.yaml")
    cf$gene_annot_file <- gtf
    cf$CHROMS <- 1L
    cf$Protein_QTLs$lm_outdir <- folder
    for (i in 1:2) {
        a <- c("EUR","Multi")[i]
        cf$GWAS_SS[[i]]$dir <- temp
        cf$GWAS_SS[[i]]$lead_variants <- catalogue
        cf$GWAS_SS[[i]]$pattern <- paste0("^",a,"[.]chr1[.]tsv$")
        fwrite(data.table(RSID=c("rs1","rs2"),POS=c(10,20),A1=c("A","T"),A2=c("C","A"),
                          BETA=.1,SE=.01,P=.02),file.path(temp,paste0(a,".chr1.tsv")),sep="\t")
        x <- data.table(CellType="Protein",GWAS_cohort=a,GWAS_RSID=c(rep("rs1",4),"rs2"),
            GWAS_SNP=c(rep("chr1:10:C:A",4),"chr1:20:A:T"),geno_POS=c(rep(10,4),20),
            COUNTED=if(first) c(rep("C",4),"T") else c(rep("A",4),"T"),
            ALT=if(first) c(rep("A",4),"A") else c(rep("C",4),"A"),
            gene_id=if(first) paste0("ENSG",1:5,".2") else c("A","B","C","F","E"),
            Cis_Trans=c(rep("leadvar_cisProtein",4),"leadvar_transProtein"),
            beta=if(first) 1 else c(-2,2,2,2,2),se=.3,
            p=if(first) c(1e-5,.001,.5,.0001,.0002) else c(.00001,1e-6,.3,.5,.1))
        x[, GWAS_Source:=ifelse(GWAS_RSID=="rs1","MultiExtra","EURbase")]
        if(i==2) x <- x[1:3]
        if(i==2 && !first) x[3,p:=NA_real_]
        path <- file.path(folder,paste0("Protein_",a,"_leadvar_protein_lm.csv"))
        fwrite(x,path,na="NA")
        writeLines(c("chromosomes=1",paste0("n_rows_written=",nrow(x))),sub("[.]csv$",".log",path))
    }
    yaml::write_yaml(cf,cfg$cohorts[[label]],precision=17)
}
s <- settings(args)
main(c(args,"--step","check"))
main(args)
main(c(args,"--step","resume"))
# Both complete regression files include both leads. Select by the catalogue
# first, including a second Multi sentinel on the EUR boundary and an exact
# duplicate across panels. Run the complete split discovery on toy inputs.
raw <- data.table(RSID=c("rs1","rs2","rs1","rs3","rs4","rs5"),
    CHR=c(1,1,1,1,2,1),BP=c(10,20,10,19,10,42),
    Source=c("MultiExtra","EURbase","EURbase","MultiExtra","MultiExtra","Published"))
raw[,SNP:=paste0("chr",CHR,":",BP,":C:A")]
raw[RSID=="rs2",SNP:="chr1:20:A:T"]
fwrite(raw,catalogue)
splitcfg <- cfg
splitcfg$analyses$Protein <- list(lists=list(EUR=c("Published","EURbase"),Multi="MultiExtra"),
    lead_partition=list(overlap_bp=9))
splitargs <- args
splitargs[2] <- paste0(file,".split")
yaml::write_yaml(splitcfg,splitargs[2])
sp <- settings(splitargs)
audit <- function() crc_lead_partition(sp$specs,sp$conf$lists,sp$conf$lead_partition)
check <- audit()
stopifnot(check[1,reason]=="overlaps_EUR",check[4,reason]=="overlaps_EUR",
          check[5,reason]=="retained",check[6,GWAS_cohort]=="EUR")
fwrite(copy(raw)[1,Source:="unknown"],catalogue)
stopifnot(fails(audit()))
fwrite(raw[-3],catalogue)
main(c(splitargs,"--step","check"))
main(splitargs)
splitqc <- fread(file.path(sp$root,"discovery_summary.csv"))
splithits <- fread(file.path(sp$root,"selected.csv"))
stopifnot(all(splitqc$meta_n_tests==c(0,1,3,0)),
          all(splithits[GWAS_cohort=="EUR",GWAS_rsID]=="rs2"),
          all(splithits[GWAS_cohort=="Multi",GWAS_rsID]=="rs1"),
          !anyDuplicated(splithits,by=c("GWAS_rsID","feature")),
          file.exists(file.path(sp$root,"lead_assignment.csv")))
hits <- fread(file.path(s$root,"selected.csv"))
qc <- fread(file.path(s$root,"discovery_summary.csv"))
stopifnot(nrow(qc)==4, all(qc$meta_n_tests==c(5,1,3,0)),
    all(qc$meta_n_tests==qc$cohort1_only+qc$cohort2_only+qc$shared_ACAT),
    all(qc$concordant==c(1,0,1,0)),all(qc$discordant==c(1,0,1,0)),
    all(qc$unknown_direction==c(0,1,0,0)),
    all(hits[gene_id=="ENSG1",allele_flip_cohort1 & beta_original_cohort1==1 &
        beta_harmonized_cohort1== -1 & direction_consistent & selected_cohort=="VUMC"]),
    all(hits[gene_id=="ENSG2",!direction_consistent & selected_cohort=="GTEx"]),
    nrow(hits)==6, all(hits[gene_id=="ENSG4",p_meta==p_cohort1 & method=="cohort1_only"]),
    all(hits[gene_id=="ENSG5",is.na(direction_consistent) & ambiguous_cohort1]),
    all(hits$p_bonferroni==pmin(1,hits$p_meta*hits$meta_n_tests) |
        abs(hits$p_bonferroni-pmin(1,hits$p_meta*hits$meta_n_tests))<1e-12),
    !any(c("beta_meta","se_meta") %in% names(hits)))
expected <- pcauchy(mean(qcauchy(c(.001,1e-6),lower.tail=FALSE)),lower.tail=FALSE)
stopifnot(all(abs(hits[gene_id=="ENSG2",p_meta]/expected-1)<1e-8))
# Simulate regional results, including failed tests, with true native IDs.
for (path in readLines(file.path(s$root,"plan.txt"))) {
    q <- yaml::read_yaml(path)$Protein_QTLs
    dir.create(q$coloc$output_dir)
    dir.create(q$smr$output_dir)
    allrows <- list()
    for (mode in c("cis","trans")) {
        z <- fread(q[[paste0("lm_",mode)]])
        stopifnot(all(z$gene_id %in% c("ENSG1.2","B","ENSG4.2","ENSG5.2")))
        coloc <- copy(z)
        coloc[, `:=`(coloc_status="coloc_completed",coloc_PP.H4.abf=ifelse(feature=="ENSG1",.8,.95),
                      coloc_nsnps=200L)]
        fwrite(coloc,q$coloc_res[[mode]])
        allrows[[mode]] <- z
    }
    y <- rbindlist(allrows)
    y[, `:=`(target_SNP="rs1",run_status="COMPLETED",message="OK",p_SMR=.001,p_HEIDI=.3,nsnp_HEIDI=9L)]
    y[feature=="ENSG5",run_status:="SMR_FAILED"]
    y[feature=="ENSG2",p_HEIDI:=.05]
    fwrite(y,q$SMR_res$cis_trans,sep="\t")
}
final <- main(c(args,"--step","merge"))
reuse <- check_previous_run(sp)
stopifnot(reuse$reuse_tests)
reuse$catalogue <- audit()
reuse$root <- file.path(s$root,"reuse_test")
dir.create(reuse$root)
again <- reuse_discovery(reuse)
stopifnot(fsetequal(again[,..followup_key],splithits[,..followup_key]),
          all(fread(file.path(reuse$root,"discovery_summary.csv"))$meta_n_tests==splitqc$meta_n_tests))
pending <- reuse_evidence(reuse,again)
stopifnot(nrow(pending)==1L,pending$feature=="ENSG5")
# A failed previous test must stay in the plan. Simulate its new outcome.
prepare_followup(reuse,pending)
fwrite(again,file.path(reuse$root,"selected.csv"))
fwrite(reuse$catalogue,file.path(reuse$root,"lead_assignment.csv"))
for (path in readLines(file.path(reuse$root,"plan.txt"))) {
    q <- yaml::read_yaml(path)$Protein_QTLs
    dir.create(q$coloc$output_dir)
    dir.create(q$smr$output_dir)
    for (mode in c("cis","trans")) {
        z <- fread(q[[paste0("lm_",mode)]])
        z[, `:=`(coloc_status="coloc_completed",coloc_nsnps=200L,coloc_PP.H4.abf=.9)]
        fwrite(z,q$coloc_res[[mode]])
    }
    z[, `:=`(target_SNP="rs2",run_status="COMPLETED",message="OK",p_SMR=.001,p_HEIDI=.3,nsnp_HEIDI=9L)]
    fwrite(z,q$SMR_res$cis_trans,sep="\t")
}
stopifnot(nrow(merge_evidence(reuse))==nrow(again),validate_split(reuse))
# If every test already has evidence, the merge must work with an empty plan.
complete <- again[feature!="ENSG5"]
empty <- reuse_evidence(reuse,complete)
stopifnot(!nrow(empty))
prepare_followup(reuse,empty)
fwrite(complete,file.path(reuse$root,"selected.csv"))
fwrite(splitqc[GWAS_cohort=="EUR" & significant>0,significant:=0L][],
       file.path(reuse$root,"discovery_summary.csv"))
stopifnot(nrow(merge_evidence(reuse))==nrow(complete),validate_split(reuse))
stopifnot(nrow(final)==6,all(final$n_SMR==5),
          !any(final[feature=="ENSG1",coloc_support]),
          !any(final[feature %in% c("ENSG2","ENSG5"),SMR_HEIDI_support]),
          all(final$support_coloc_or_SMR), fails(main(args)))
stopifnot(fails(map_tests(rbind(read_lm(s,"cohort1","EUR"),read_lm(s,"cohort1","EUR")),
    data.table(GWAS_rsID=c("rs1","rs2"),GWAS_EFFECT=c("A","T"),GWAS_OTHER=c("C","A")),
    feature_table(paste0("ENSG",1:5,".2"),"Protein",ref,"cohort1"),"cohort1")))
# A missing secondary phenotype never forces the primary cohort to be dropped.
fixture <- read_lm(s,"cohort1","EUR")
fixture[, `:=`(GWAS_EFFECT=c(rep("A",4),"T"),GWAS_OTHER=c(rep("C",4),"A"))]
leads <- lead_reference(list(fixture,fixture[0]),NULL,"embedded")
map <- feature_table(fixture$gene_id,"Protein",ref,"cohort1")
all_one <- map_tests(copy(fixture),leads,map,"cohort1")
empty_two <- map_tests(copy(fixture[0]),leads,map,"cohort2")
one <- combine_tests(all_one,empty_two,leads,map,s,"EUR")
stopifnot(all(one$method=="cohort1_only"),all(one$p_meta==one$p_cohort1))
bad <- copy(fixture)
bad[1,COUNTED:="G"]
align_effects(bad)
stopifnot(bad$allele_status[1]=="allele_mismatch",is.na(bad$beta_harmonized[1]),
          bad$p[1]==fixture$p[1])

# All testing families below have no discoveries. The merge still emits headers
# and zero support counts, without requesting any regional jobs.
s0 <- s
s0$root <- file.path(temp,"none")
s0$conf$alpha <- 1e-30
dir.create(s0$root)
h0 <- discover(s0)
stopifnot(!nrow(h0))
fwrite(h0,file.path(s0$root,"selected.csv"))
prepare_followup(s0,h0)
stopifnot(!nrow(merge_evidence(s0)))

# Cohort discovery consumes the pre-existing hit lists without overwriting them.
sc <- settings(c("--config",file,"--discovery","cohort"))
for (label in sc$labels) {
    for (cls in c("cis","trans")) {
        p <- file.path(sc$dirs[[label]],paste0(cls,".csv"))
        sc$q[[label]][[paste0("lm_",cls)]] <- p
        fwrite(fixture[Cis_Trans==paste0("leadvar_",cls,"Protein")],p)
    }
}
originals <- unlist(lapply(sc$q,function(q) c(q$lm_cis,q$lm_trans)))
before <- tools::md5sum(originals)
prepare_followup(sc,NULL)
stopifnot(identical(before,tools::md5sum(originals)),
          length(readLines(file.path(sc$root,"plan.txt")))==2)
# Exercise the optional fresh LM branch on a 12-donor toy matrix, including
# both discovery modes. No actual genotype, phenotype or GWAS paths are used.
if (identical(Sys.getenv("ACAT_TEST_LM"),"1")) {
    donors <- paste0("donor",1:12)
    geno <- rep(0:2,4)
    tiny <- file.path(temp,"tiny")
    dir.create(tiny)
    fwrite(data.table(RSID="rs1",CHR=1,BP=10,SNP="chr1:10:C:A"),file.path(tiny,"lead.csv"))
    for (label in s$labels) {
        cf <- s$cfg[[label]]
        dir <- file.path(tiny,cf$leadvar_cohort)
        dir.create(dir)
        cf$GWAS_SS <- lapply(cf$GWAS_SS,function(spec) {
            spec$lead_variants <- file.path(tiny,"lead.csv")
            spec
        })
        q <- cf$Protein_QTLs
        q$lm_outdir <- dir
        q$genotype <- list(traw_template=file.path(dir,"chr{chrom}.traw"))
        q$tensorqtl_bed_file <- file.path(dir,"test.bed")
        q$tensorqtl_gwasloci_regions <- file.path(dir,"test")
        fwrite(data.table(IID=donors),file.path(dir,"test.psam"))
        traw <- data.table(CHR=1,SNP="rs1",cm=0,POS=10,COUNTED="C",ALT="A")
        setnames(traw,"cm","(C)M")
        traw[,(donors):=as.list(geno)]
        fwrite(traw,file.path(dir,"chr1.traw"),sep="\t")
        bed <- data.table(chr=1,start=8,end=12,id=if(label=="cohort1") "ENSG1.2" else "A")
        bed[,(donors):=as.list(geno+seq_along(geno)/100)]
        fwrite(bed,q$tensorqtl_bed_file,sep="\t")
        cf$Protein_QTLs <- q
        yaml::write_yaml(cf,cfg$cohorts[[label]],precision=17)
    }
    for (mode in c("meta","cohort")) {
        opts <- c("--config",file,"--discovery",mode,"--step","lm")
        main(opts)
        paths <- readLines(file.path(settings(opts)$root,"plan.txt"))
        stopifnot(length(paths)==if(mode=="meta") 1L else 2L)
        for (path in paths) {
            command <- c("GWAS_leadvar_coloc_SMR/01c_LeadVariants_BF_significant_tensorqtls.R",
                         "--config",path,"--analysis","Protein")
            stopifnot(system2(file.path(R.home("bin"),"Rscript"),shQuote(command))==0)
        }
    }
}
message("Synthetic cross-cohort tests passed")
