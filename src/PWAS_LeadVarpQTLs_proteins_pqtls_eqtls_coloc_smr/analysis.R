#!/usr/bin/env Rscript
# Run from src. The shared reader normalizes versioned ENSG IDs and streams Parquet.
library(data.table)
options(scipen=99)
source("Omics_coloc_SMR/coloc.R")
setDTthreads(1)
base <- "../data"
cfg <- lapply(c(vumc="vumc",gtex="gtex"),function(k)
    yaml::read_yaml(sprintf("config/config_crc_protein_%s.yaml",k)))
expand <- function(x,ch) gsub("{chrom}",ch,gsub("${chrom}",ch,x,fixed=TRUE),fixed=TRUE)

discover <- function(){
    meta <- file.path(base,"pwas_cross_cohort_meta/final_15496202_15496189")
    p <- rbindlist(lapply(c("EUR","Multi"),function(gw){
        x <- fread(file.path(meta,paste0("PWAS_CauchyMeta.",gw,".csv")))
        stopifnot(nrow(x)==2863,!anyDuplicated(x$gene),all(is.finite(x$META_P)))
        x <- x[META_P < .05/2863]
        stopifnot(nrow(x)==if(gw=="EUR") 39 else 40,
                  all(x[["P driven"]] %in% c("VUMC_N323","GTEx_N107_observed")))
        v <- x[["P driven"]]=="VUMC_N323"
        stopifnot(all(ifelse(v,x$pvalue_VUMC_N323,x$pvalue_GTEx_N107_observed)==
            pmin(x$pvalue_VUMC_N323,x$pvalue_GTEx_N107_observed,na.rm=TRUE)))
        x[,.(source="PWAS",release=gw,gene_name=gene,
            input_id=gene_key(ifelse(v,model_gene_id_VUMC_N323,model_gene_id_GTEx_N107_observed)),
            cohort=ifelse(v,"vumc","gtex"),discovery_p=META_P)]
    }))
    l <- fread(file.path(base,"xQTLs_Genes/Protein_QTLs/Protein_VUMC_GTEx_source_matched_BFsig.coloc_smrheidi.csv"))
    stopifnot(nrow(l)==35,all(l$source_matched),all(l$p<l$bonferroni_cutoff),
              uniqueN(l$gene_name)==32,uniqueN(p$gene_name)==47)
    l <- l[,.(source="Lead",release=GWAS_cohort,gene_name,input_id=gene_key(gene_id),
        cohort=tolower(Cohort),discovery_p=p,lead=GWAS_rsID,lead_chr=chr(GWAS_CHR),
        lead_bp=as.numeric(GWAS_BP),Cis_Trans)]
    x <- rbind(p,l,fill=TRUE)
    stopifnot(uniqueN(x$gene_name)==61,all(x$cohort %in% names(cfg)))
    x
}

plan <- function(x,gtf){
    ann <- unique(gtf[,.(gene_name,gene_id,chrom,tss,strand)])
    # Resolve by supplied ENSG where possible. Never choose an arbitrary duplicate symbol.
    ann <- ann[,if(.N==1L) .SD,by=gene_id]
    ids <- ann[,.(resolved=if(.N==1L) gene_id else NA_character_),by=gene_name]
    x[,gene_id:=ifelse(grepl("^ENSG",input_id),input_id,ids$resolved[match(gene_name,ids$gene_name)])]
    a <- ann[match(x$gene_id,ann$gene_id)]
    x[, `:=`(gene_chr=a$chrom,tss=a$tss,strand=a$strand)]
    x[, `:=`(coloc_chr=ifelse(source=="PWAS",gene_chr,lead_chr),
             center=ifelse(source=="PWAS",tss,lead_bp))]
    x[, `:=`(coloc_start=pmax(1,center-500000),coloc_end=center+500000)]
    x[,status:=fcase(is.na(tss)|is.na(center),"unmapped_gene_or_locus",
                    gene_chr!=coloc_chr,"no_cis_region_overlap",default="pending")]
    x[,task:=sprintf("Q%03d",.GRP),by=.(gene_name,gene_id,cohort,coloc_chr,center)]
    x
}

# Use actual cis-pair membership. A SNP must occur in both files for this gene.
region <- function(q,r){
    if(!nrow(q)) return(data.table())
    x <- q[target==r$gene_id & CHR==r$coloc_chr & between(POS,r$coloc_start,r$coloc_end)]
    if(uniqueN(x$phenotype_id)>1) stop("Multiple QTL phenotypes for ",r$gene_name)
    x
}
align <- function(e,p){
    if(!nrow(e)||!nrow(p)) return(data.table())
    clean <- function(x){
        y <- x[!duplicated(POS)&!duplicated(POS,fromLast=TRUE)]
        y[!paste0(REF,ALT) %in% c("AT","TA","CG","GC")]
    }
    z <- merge(clean(e),clean(p),by=c("CHR","POS"),suffixes=c("_e","_p"))
    z <- z[(ALT_e==ALT_p & REF_e==REF_p)|(ALT_e==REF_p & REF_e==ALT_p)]
    z <- z[is.na(SNP_e)|is.na(SNP_p)|SNP_e==SNP_p]
    z[, `:=`(BETA_e=ifelse(ALT_e==ALT_p,BETA_e,-BETA_e),
             AF_e=ifelse(ALT_e==ALT_p,AF_e,1-AF_e))]
    z
}
readbed <- function(path){
    b <- fread(path)
    stopifnot(ncol(b)>5)
    data.table(id=gene_key(b[[4]]),sd=apply(as.matrix(b[,5:ncol(b),with=FALSE]),1,sd),
               n=ncol(b)-4L)
}
scale_row <- function(b,r){
    x <- b[id %in% c(r$gene_id,r$gene_name)]
    if(nrow(x)!=1 || !is.finite(x$sd) || x$sd<=0) stop("Missing/ambiguous SD for ",r$gene_name)
    x
}
colocate <- function(m,ps,es,settings){
    ds <- function(b,se) list(beta=b,varbeta=se^2,type="quant",snp=as.character(m$POS))
    prot <- c(ds(m$BETA_p,m$SE_p),list(sdY=ps$sd,N=ps$n))
    expr <- ds(m$BETA_e,m$SE_e)
    if(!is.null(es)) expr$sdY <- es$sd else {
        expr$N <- as.numeric(Sys.getenv("EQTL_N"))
        expr$MAF <- pmin(m$AF_e,1-m$AF_e)
        stopifnot(is.finite(expr$N),expr$N>1,all(is.finite(expr$MAF)&expr$MAF>0))
    }
    fit <- coloc::coloc.abf(expr,prot,p1=settings$p1,p2=settings$p2,p12=settings$p12)
    as.list(fit$summary)
}

# Treat protein as the quantitative outcome (.ma) and RNA as exposure (.esd).
prepare <- function(m,r,n,out,ld){
    if(!any(m$P_e<5e-8)) return(list(smr_status="no_strong_eqtl"))
    dir <- file.path(out,"tasks",r$task)
    dir.create(dir,recursive=TRUE)
    dir <- normalizePath(dir)
    prefix <- file.path(dir,"LDref")
    logfile <- file.path(dir,"plink.log")
    rc <- system2(Sys.getenv("PLINK2_BIN","plink2"),c("--bfile",shQuote(ld),
        "--chr",r$coloc_chr,"--from-bp",r$coloc_start,"--to-bp",r$coloc_end,
        "--make-bed","--out",shQuote(prefix)),stdout=logfile,stderr=logfile)
    if(rc!=0) return(list(smr_status="ld_extraction_failed"))
    b <- fread(paste0(prefix,".bim"),header=FALSE,col.names=c("chrom","rs","cm","POS","a","b"))
    b <- b[!duplicated(rs)&!duplicated(rs,fromLast=TRUE)&!duplicated(POS)&!duplicated(POS,fromLast=TRUE)]
    z <- merge(m,b,by="POS")
    z <- z[((a==ALT_p & b==REF_p)|(b==ALT_p & a==REF_p)) & grepl("^rs[0-9]+$",rs) &
           (is.na(SNP_e)|rs==SNP_e) & (is.na(SNP_p)|rs==SNP_p) &
           is.finite(AF_e)&is.finite(AF_p)&between(AF_e,.01,.99)&between(AF_p,.01,.99)]
    if(nrow(z)<3) return(list(smr_status="insufficient_ld_or_af",n_ld=nrow(z)))
    top <- z[order(P_e,POS)][1]
    if(top$P_e>=5e-8) return(list(smr_status="no_strong_eqtl_in_ld",n_ld=nrow(z)))
    ma <- file.path(dir,"protein.ma")
    esd <- file.path(dir,"rna.esd")
    fl <- file.path(dir,"rna.flist")
    fwrite(z[,.(SNP=rs,A1=ALT_p,A2=REF_p,freq=AF_p,b=BETA_p,se=SE_p,p=pmax(P_p,1e-300),N=n)],ma,sep="\t")
    fwrite(z[,.(Chr=CHR,SNP=rs,Bp=POS,A1=ALT_p,A2=REF_p,Freq=AF_e,Beta=BETA_e,se=SE_e,p=pmax(P_e,1e-300))],esd,sep="\t")
    # Probe anchor is the requested window center. Gene TSS is recorded separately.
    fwrite(data.table(Chr=r$coloc_chr,ProbeID=r$task,GeneticDistance=0,ProbeBp=r$center,
        Gene=r$gene_id,Orientation=r$strand,PathOfEsd=esd),fl,sep="\t")
    list(smr_status="prepared",n_ld=nrow(z),smr_target_snp=top$rs,task_dir=dir,
         gwas_ma=ma,eqtl_flist=fl,cis_wind_kb=500)
}
analyze <- function(r,e,p,pbed,ebed,out,settings,ld){
    if(r$status!="pending") return(data.table(task=r$task,coloc_status=r$status,smr_status=r$status))
    er <- region(e,r); pr <- region(p,r)
    m <- align(er,pr)
    info <- list(task=r$task,n_eqtl=nrow(er),n_pqtl=nrow(pr),n_shared=nrow(m))
    if(!nrow(m)){
        why <- if(!nrow(er)||!nrow(pr)) "no_cis_pairs_in_window" else "no_harmonized_snps"
        return(as.data.table(c(info,list(coloc_status=why,smr_status=why))))
    }
    ps <- scale_row(pbed,r)
    es <- if(!is.null(ebed)) scale_row(ebed,r)
    info$protein_SD <- ps$sd
    info$expression_SD <- if(is.null(es)) NA_real_ else es$sd
    co <- if(nrow(m)<settings$min_overlap_snps) list(coloc_status="too_few_shared_snps") else
        tryCatch(c(list(coloc_status="complete"),colocate(m,ps,es,settings)),
                 error=function(err) list(coloc_status="coloc_error",reason=conditionMessage(err)))
    sm <- prepare(m,r,ps$n,out,ld)
    as.data.table(c(info,co,sm))
}
preflight <- function(x,out){
    active <- x[status=="pending"]
    files <- unique(active[,.(cohort,coloc_chr)])
    files[,rna:=expand(Sys.getenv("EQTL_PATH",cfg$gtex$vumc_cis_eqtls),coloc_chr),by=.(cohort,coloc_chr)]
    files[,protein:=expand(cfg[[cohort]]$PWAS$mol_coloc_smr$mol_cis_qtls,coloc_chr),by=.(cohort,coloc_chr)]
    files[,ld:=expand(Sys.getenv("LD_PREFIX",cfg[[cohort]]$smr_ld_eur),coloc_chr),by=.(cohort,coloc_chr)]
    files[,bed:=Sys.getenv(toupper(paste0(cohort,"_BED")),cfg[[cohort]]$Protein_QTLs$tensorqtl_bed_file),by=cohort]
    fwrite(files,file.path(out,"inputs.tsv"),sep="\t")
    paths <- unique(c(files$rna,files$protein,files$bed,paste0(files$ld,".bed"),
                      paste0(files$ld,".bim"),paste0(files$ld,".fam")))
    missing <- paths[!file.exists(paths)|file.access(paths,4)!=0|file.size(paths)==0]
    if(length(missing)) stop("Missing or unreadable inputs: ",paste(missing,collapse="\n"))
    for(f in unique(c(files$rna,files$protein))){
        cols <- arrow::open_dataset(f,format="parquet")$schema$names
        qtl_columns(cols)
        if(!all(c("phenotype_id","variant_id","af") %in% cols))
            stop("Check tensorQTL schema (including ALT frequency af) in ",f,": ",paste(cols,collapse=", "))
    }
}
compute <- function(x,out){
    for(pkg in c("coloc","arrow","R.utils")) stopifnot(requireNamespace(pkg,quietly=TRUE))
    file <- Sys.getenv("EQTL_BED")
    ebed <- if(nzchar(file)) readbed(file)
    if(is.null(ebed) && !isTRUE(as.numeric(Sys.getenv("EQTL_N"))>1)) stop("Supply EQTL_BED or EQTL_N (see README)")
    tasks <- unique(x,by="task")
    res <- list()
    for(k in unique(tasks$cohort)){
        cf <- cfg[[k]]
        bed <- readbed(Sys.getenv(toupper(paste0(k,"_BED")),cf$Protein_QTLs$tensorqtl_bed_file))
        stopifnot(all(bed$n==if(k=="gtex") 107 else 323))
        settings <- cf$PWAS$mol_coloc_smr$coloc
        active <- tasks[cohort==k & status=="pending"]
        for(ch in unique(active$coloc_chr)){
            rows <- active[coloc_chr==ch]
            aliases <- unique(rows[,.(symbol=gene_id,id=gene_name)])
            scan <- function(path) read_qtls(expand(path,ch),rows,aliases,settings$batch_size)
            e <- scan(Sys.getenv("EQTL_PATH",cfg$gtex$vumc_cis_eqtls))
            p <- scan(cf$PWAS$mol_coloc_smr$mol_cis_qtls)
            ld <- expand(Sys.getenv("LD_PREFIX",cf$smr_ld_eur),ch)
            for(j in seq_len(nrow(rows))){
                r <- rows[j]
                res[[r$task]] <- analyze(r,e,p,bed,ebed,out,settings,ld)
            }
        }
    }
    for(id in tasks[status!="pending",task]) res[[id]] <- analyze(tasks[task==id])
    y <- rbindlist(res,fill=TRUE)
    for(nm in c("smr_target_snp","task_dir","gwas_ma","eqtl_flist","cis_wind_kb","PP.H4.abf"))
        if(!nm %in% names(y)) y[,(nm):=NA]
    fwrite(y,file.path(out,"statistics.tsv"),sep="\t")
    fwrite(y[,.(gene_name=task,smr_status,task_dir,gwas_ma,eqtl_flist,smr_target_snp,cis_wind_kb)],
           file.path(out,"manifest.tsv"),sep="\t")
}
summarize_run <- function(out){
    read <- function(f) fread(file.path(out,f),sep="\t")
    x <- read("discovery.tsv")
    a <- read("statistics.tsv")
    s <- read("smr_heidi_run_status.tsv")
    stopifnot(!anyDuplicated(s$gene_name),setequal(s$gene_name,x$task))
    a[,smr_status:=NULL]
    a <- merge(a,s,by.x="task",by.y="gene_name")
    f <- file.path(out,"smr_heidi_results.tsv")
    if(file.size(f)>0){
        y <- fread(f)
        stopifnot(!anyDuplicated(y$gene_name),all(y$gene_name %in% a$task))
        a <- merge(a,y[,.(task=gene_name,b_SMR,se_SMR,p_SMR,p_HEIDI,nsnp_HEIDI)],by="task",all.x=TRUE)
    } else a[,`:=`(p_SMR=NA_real_,p_HEIDI=NA_real_)]
    a[smr_status=="COMPLETED" & !is.finite(p_SMR),smr_status:="no_smr_estimate"]
    a[smr_status=="COMPLETED" & !is.finite(p_HEIDI),smr_status:="no_heidi_estimate"]
    a[,`:=`(coloc_support=PP.H4.abf>=.8,smr_cutoff=.05/.N)]
    a[,smr_support:=ifelse(is.finite(p_SMR)&is.finite(p_HEIDI),p_SMR<smr_cutoff & p_HEIDI>.05,NA)]
    a[,either_support:=coloc_support | smr_support]
    a[,c("task_dir","gwas_ma","eqtl_flist"):=NULL]
    y <- merge(x[,!"status"],a,by="task",all.x=TRUE)
    stopifnot(nrow(y)==nrow(x))
    fwrite(y,file.path(out,"discovery_results.tsv"),sep="\t",na="NA")
    fwrite(unique(y[,!c("source","release","lead","lead_chr","lead_bp","Cis_Trans","discovery_p","input_id")],by="task"),
           file.path(out,"unique_tests.tsv"),sep="\t",na="NA")
    print(y[,.(records=.N,genes=uniqueN(gene_name),supported=uniqueN(gene_name[either_support %in% TRUE])),by=source])
    print(table(a$smr_status))
    if(any(a$coloc_status=="coloc_error"|a$smr_status %in% c("ld_extraction_failed","make_besd_failed","smr_failed")))
        stop("Partial results written. Review failed tasks and logs.")
}
if(sys.nframe()==0L){
    args <- commandArgs(TRUE)
    out <- args[2]
    if(args[1]=="summary") summarize_run(out) else {
        x <- discover()
        if(args[1]=="targets") fwrite(x,file.path(out,"targets.tsv"),sep="\t") else {
            y <- plan(x,read_gtf_genes(cfg$vumc$gene_annot_file,unique(x$gene_name)))
            fwrite(y,file.path(out,"discovery.tsv"),sep="\t")
            print(y[,.(records=.N,tests=uniqueN(task)),by=.(source,status)])
            preflight(y,out)
            if(args[1]=="run") compute(y,out)
        }
    }
}
