source("PWAS_LeadVarpQTLs_proteins_pqtls_eqtls_coloc_smr/analysis.R")
x <- discover()
stopifnot(sum(x$source=="Lead" & x$cohort=="vumc")==33)
g <- unique(x[grepl("^ENSG",input_id),.(gene_name,gene_id=input_id)])
g[, `:=`(chrom="1",strand="+",tss=1000000)]
y <- plan(x,g)
print(y[,.N,by=.(source,status)])
stopifnot(nrow(y)==114,uniqueN(y[source=="PWAS",task])==47)
r <- y[source=="PWAS"][1]
out <- tempfile()
dir.create(out)
f <- file.path(out,"test.csv")
fwrite(data.table(phenotype_id=r$gene_name,variant_id=paste0("rs",1:5,";chr1:",c(499999,500000,1000000,1500000,1500001),":A:G"),
       slope=.3,slope_se=.05,pval_nominal=1e-10,af=.2),f)
p <- read_qtls(f,r,data.table(symbol=r$gene_id,id=r$gene_name),5000)
e <- copy(p)
e[, `:=`(ALT="A",REF="G",AF=.8,BETA=-.3)]
z <- align(e,p)
stopifnot(nrow(z)==3,all(z$BETA_e==.3),max(abs(z$AF_e-.2))<1e-6)
stopifnot(nrow(region(p,transform(r,coloc_start=1000001)))==1)
system2 <- function(command,args,...){
    fwrite(data.table(1,c("rs2","rs3","rs4"),0,z$POS,"A","G"),paste0(tail(args,1),".bim") |> gsub(pattern="['\"]",replacement=""),col.names=FALSE,sep="\t")
    0
}
a <- analyze(r,e,p,data.table(id=r$gene_id,n=323,sd=.74),NULL,out,list(min_overlap_snps=50),"mock")

stopifnot(a$smr_status=="prepared",nrow(fread(a$gwas_ma))==3)
a[,PP.H4.abf:=NA_real_]
fwrite(r,file.path(out,"discovery.tsv"),sep="\t")
fwrite(a,file.path(out,"statistics.tsv"),sep="\t")
fwrite(data.table(gene_name=r$task,smr_status="COMPLETED"),file.path(out,"smr_heidi_run_status.tsv"),sep="\t")
fwrite(data.table(gene_name=r$task,b_SMR=.5,se_SMR=.01,p_SMR=.0002,p_HEIDI=.7,nsnp_HEIDI=4),file.path(out,"smr_heidi_results.tsv"),sep="\t")
summarize_run(out)
stopifnot(fread(file.path(out,"unique_tests.tsv"))$either_support)

# Verify the complete selection, including repeat records and missing SMR.
stopifnot(nrow(y)==114)
stats <- unique(y[,.(task)],by="task")
stats[, `:=`(coloc_status="too_few_shared_snps",PP.H4.abf=NA_real_,smr_status="no_strong_eqtl",
    task_dir=NA_character_,gwas_ma=NA_character_,eqtl_flist=NA_character_)]
fwrite(y,file.path(out,"discovery.tsv"),sep="\t")
fwrite(stats,file.path(out,"statistics.tsv"),sep="\t")
fwrite(stats[,.(gene_name=task,smr_status)],file.path(out,"smr_heidi_run_status.tsv"),sep="\t")
invisible(file.create(file.path(out,"smr_heidi_results.tsv")))
summarize_run(out)
stopifnot(nrow(fread(file.path(out,"discovery_results.tsv")))==114)
message("PASS")
