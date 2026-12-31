# Summary counts are unique genes, including each member of a multi-gene
# splice annotation once. Unknown IDs remain in the association denominator.
gene_count <- function(ids) {
    ids <- as.character(ids[!is.na(ids) & nzchar(ids)])
    if (!length(ids)) return(0L)
    uniqueN(unlist(strsplit(ids,",",fixed=TRUE)))
}

family_summary <- function(d,h,s,a,tag) {
    n <- nrow(d)
    flags <- h[method=="shared_ACAT",direction_consistent]
    yes <- sum(flags,na.rm=TRUE)
    no <- sum(!flags,na.rm=TRUE)
    percent <- function(k) if (length(flags)) 100*k/length(flags) else NA_real_
    data.table(Analysis=s$trait,GWAS_cohort=a,Cis_Trans=tag,
        cohort1_only=sum(d$method=="cohort1_only"),cohort2_only=sum(d$method=="cohort2_only"),
        shared_ACAT=sum(d$method=="shared_ACAT"),meta_n_tests=n,
        meta_BF_cutoff=if (n) s$conf$alpha/n else NA_real_,
        significant=nrow(h),significant_genes=gene_count(h$gene_id),
        unannotated_significant=sum(is.na(h$gene_id)),shared_significant=length(flags),
        concordant=yes,discordant=no,unknown_direction=sum(is.na(flags)),
        concordant_pct=percent(yes),discordant_pct=percent(no),unknown_pct=percent(sum(is.na(flags))),
        ambiguous=sum(d$ambiguous_cohort1 %in% TRUE | d$ambiguous_cohort2 %in% TRUE),
        unresolved=sum((!is.na(d$p_cohort1) & is.na(d$allele_flip_cohort1)) |
                       (!is.na(d$p_cohort2) & is.na(d$allele_flip_cohort2))))
}

# Reuse existing regional programs via per-run YAML files. The only native
# phenotype sent to TensorQTL is the selected cohort's own matrix ID.
prepare_followup <- function(s,hits) {
    plan <- character()
    for (label in s$labels) {
        name <- s$ids[[label]]
        cfg <- s$cfg[[label]]
        q <- s$q[[label]]
        out <- file.path(s$root,name)
        if (s$mode=="meta") {
            d <- hits[selected_cohort==name,.(CellType,GWAS_cohort,GWAS_rsID,GWAS_ID,
                GWAS_CHR,GWAS_BP,Cis_Trans,gene_id=selected_native_id,feature,selected_cohort)]
        } else {
            d <- rbindlist(lapply(c(q$lm_cis,q$lm_trans),fread),use.names=TRUE,fill=TRUE)
        }
        if (!nrow(d)) next
        dir.create(out,recursive=TRUE,showWarnings=FALSE)
        q$lm_outdir <- out
        q$lm_cis <- file.path(out,paste0(s$trait,"_cis_BFsig.csv"))
        q$lm_trans <- file.path(out,paste0(s$trait,"_trans_BFsig.csv"))
        q$lm_cis_trans_tensorqtl_pheno <- file.path(out,paste0(s$trait,".pheno.txt.gz"))
        q$tensorqtl_gwasloci_trans_parquet <- file.path(out,paste0(s$trait,".trans_qtl_pairs.parquet"))
        q$coloc$output_dir <- file.path(out,"coloc")
        q$smr$output_dir <- file.path(out,"SMR_HEIDI")
        q$coloc_res <- list(cis=file.path(out,"coloc",paste0(s$trait,"_cis_BFsig.coloc.csv")),
                            trans=file.path(out,"coloc",paste0(s$trait,"_trans_BFsig.coloc.csv")))
        q$SMR_res <- list(cis_trans=file.path(out,"SMR_HEIDI",
            paste0("SMR_HEIDI.",s$trait,".cis_and_trans.SMR_HEIDI.results.tsv")))
        q$lm_coloc_SMR_res <- file.path(out,paste0(s$trait,"_cis_trans_BFsig.coloc_smrheidi.csv"))
        for (cls in c("cis","trans"))
            fwrite(d[Cis_Trans==paste0("leadvar_",cls,s$trait)],q[[paste0("lm_",cls)]])
        cfg[[s$qname]] <- q
        path <- file.path(out,"followup.yaml")
        yaml::write_yaml(cfg,path,precision=17)
        plan <- c(plan,path)
    }
    writeLines(plan,file.path(s$root,"plan.txt"))
}

followup_key <- c("GWAS_cohort","GWAS_rsID","GWAS_ID","Cis_Trans","feature",
                  "selected_cohort","selected_native_id")
read_evidence <- function(path,s) {
    q <- yaml::read_yaml(path)[[s$qname]]
    col <- rbindlist(lapply(q$coloc_res,fread),use.names=TRUE,fill=TRUE)
    smr <- fread(q$SMR_res$cis_trans)
    setnames(col,"gene_id","selected_native_id")
    setnames(smr,"gene_id","selected_native_id")
    if (anyDuplicated(col,by=followup_key) || anyDuplicated(smr,by=followup_key) ||
        !fsetequal(col[,..followup_key],smr[,..followup_key])) stop("Inconsistent coloc/SMR keys: ",path)
    setnames(col,"coloc_PP.H4.abf","coloc_PP.H4")
    col <- col[,c(followup_key,"coloc_status","coloc_nsnps","coloc_PP.H4"),with=FALSE]
    smr <- smr[,c(followup_key,"target_SNP","run_status","message","p_SMR","p_HEIDI","nsnp_HEIDI"),with=FALSE]
    merge(col,smr,by=followup_key)
}

merge_evidence <- function(s) {
    if (s$mode=="cohort") return(invisible(NULL)) # 01d writes each native summary.
    x <- fread(file.path(s$root,"selected.csv"),na.strings="NA")
    plan <- readLines(file.path(s$root,"plan.txt"),warn=FALSE)
    if (nrow(x)) {
        tables <- lapply(plan,read_evidence,s=s)
        reused <- file.path(s$root,"reused_evidence.csv")
        if (file.exists(reused)) tables <- c(tables,list(fread(reused,na.strings="NA")))
        if (!length(tables)) stop("Missing regional results")
        e <- rbindlist(tables,use.names=TRUE)
        if (anyDuplicated(e,by=followup_key) || anyDuplicated(x,by=followup_key) ||
            !fsetequal(x[,..followup_key],e[,..followup_key])) stop("Missing, stale or duplicate follow-up rows")
        x <- merge(x,e,by=followup_key,sort=FALSE)
    } else {
        for (nm in c("coloc_status","coloc_nsnps","coloc_PP.H4","target_SNP","run_status",
                     "message","p_SMR","p_HEIDI","nsnp_HEIDI")) set(x,j=nm,value=logical())
    }
    # One SMR family per molecular analysis across both selected cohorts.
    x[!run_status %in% "COMPLETED", `:=`(p_SMR=NA_real_,p_HEIDI=NA_real_)]
    tested <- x$run_status %in% "COMPLETED" & is.finite(x$p_SMR)
    n <- sum(tested)
    cutoff <- if (n) s$conf$smr_alpha/n else NA_real_
    x[, `:=`(n_SMR=rep(n,.N),SMR_cutoff=rep(cutoff,.N),
        coloc_support=coloc_status %in% "coloc_completed" & is.finite(coloc_PP.H4) &
                      coloc_PP.H4>s$conf$pp4_min,
        SMR_HEIDI_support=tested & is.finite(p_HEIDI) & p_SMR<cutoff & p_HEIDI>s$conf$heidi_min)]
    x[, support_coloc_or_SMR:=coloc_support | SMR_HEIDI_support]
    qc <- fread(file.path(s$root,"discovery_summary.csv"))
    counts <- function(d) data.table(
        n_SMR=n, SMR_cutoff=cutoff, SMR_tests_in_group=sum(d$run_status %in% "COMPLETED" & is.finite(d$p_SMR)),
        genes_coloc=gene_count(d$gene_id[d$coloc_support]),
        genes_SMR_HEIDI=gene_count(d$gene_id[d$SMR_HEIDI_support]),
        genes_either=gene_count(d$gene_id[d$support_coloc_or_SMR]))
    groups <- rbindlist(lapply(seq_len(nrow(qc)),function(i) {
        d <- x[GWAS_cohort==qc$GWAS_cohort[i] & Cis_Trans==qc$Cis_Trans[i]]
        if (nrow(d)!=qc$significant[i]) stop("Significant test count changed")
        counts(d)
    }))
    flags <- x[method=="shared_ACAT",direction_consistent]
    overall <- qc[,lapply(.SD,sum),.SDcols=c("cohort1_only","cohort2_only","shared_ACAT",
        "meta_n_tests","significant","unannotated_significant","shared_significant","concordant",
        "discordant","unknown_direction","ambiguous","unresolved")]
    overall[, `:=`(Analysis=s$trait,GWAS_cohort="All lists",Cis_Trans="All classes",
       significant_genes=gene_count(x$gene_id),meta_BF_cutoff=NA_real_)]
    for (item in c("concordant","discordant","unknown")) {
        k <- if (item=="unknown") "unknown_direction" else item
        overall[,(paste0(item,"_pct")):=if (length(flags)) 100*overall[[k]]/length(flags) else NA_real_]
    }
    final <- rbindlist(list(cbind(qc,groups),cbind(overall,counts(x))),use.names=TRUE)
    setorder(x,GWAS_cohort,Cis_Trans,p_meta)
    stem <- file.path(s$root,paste0(s$trait,"_meta_BFsig.coloc_smrheidi"))
    fwrite(x,paste0(stem,".csv"),na="NA")
    fwrite(final,paste0(stem,".summary.csv"),na="NA")
    print(final)
    invisible(x)
}
