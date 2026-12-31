# Repartition an earlier unfiltered Protein run. Never use the old significant
# subset to calculate denominators or old support flags as new evidence.
check_previous_run <- function(s) {
    base <- dirname(s$root)
    old <- yaml::read_yaml(file.path(base,"settings","analysis.yaml"))
    for (k in c("cohorts","tie_cohort","allele_source","feature_map"))
        if (!identical(old[[k]],s$conf[[k]])) stop("Changed ACAT setting: ",k,". Use prepare.")
    for (label in s$labels) {
        cf <- yaml::read_yaml(file.path(base,"settings",paste0(label,".yaml")))
        if (!isTRUE(all.equal(cf,s$cfg[[label]]))) stop("Changed cohort YAML: ",label,". Use prepare.")
    }
    if (!setequal(names(old$lists),names(s$specs)) || length(unlist(old$lists)) ||
        !is.null(old$lead_partition)) stop("Expected the original unrestricted run")
    paths <- file.path(base,paste0("Protein_",rep(names(s$specs),each=2),"_",
                                    c("cis","trans"),"_meta.csv.gz"))
    s$reuse_tests <- all(file.exists(paths))
    if (!s$reuse_tests) {
        message("Incomplete ACAT cache. Recomputing discovery from full stage 01 tables.")
        for (a in names(s$specs)) for (label in s$labels)
            if (!file.exists(lm_path(s,label,a))) stop("Missing stage 01 table. Use --start lm.")
    } else message("Reusing four unfiltered ACAT tables in ",base)
    s
}

reuse_discovery <- function(s) {
    base <- dirname(s$root)
    qc <- fread(file.path(base,"discovery_summary.csv"))
    keys <- c("GWAS_rsID","GWAS_ID","GWAS_Source")
    stats <- hits <- list()
    for (a in names(s$specs)) for (cls in c("cis","trans")) {
        tag <- paste0("leadvar_",cls,"Protein")
        stem <- paste0("Protein_",a,"_",cls,"_meta")
        path <- file.path(base,paste0(stem,".csv.gz"))
        d <- if (file.size(path)<1e6 && !requireNamespace("R.utils",quietly=TRUE)) {
            # Small fixtures can be read with base R on machines without R.utils.
            con <- gzfile(path,"rt")
            lines <- tryCatch(readLines(con),finally=close(con))
            fread(text=paste0(paste(lines,collapse="\n"),"\n"),na.strings="NA")
        } else fread(path,na.strings="NA")
        n <- qc[GWAS_cohort==a & Cis_Trans==tag,meta_n_tests]
        if (length(n)!=1L || n!=nrow(d) ||
            !isTRUE(all(d$CellType=="Protein" & d$GWAS_cohort==a & d$Cis_Trans==tag &
                        d$meta_n_tests==n & is.finite(d$p_meta) & d$p_meta>=0 & d$p_meta<=1)) ||
            anyDuplicated(d,by=c("GWAS_rsID","feature")) ||
            (nrow(d)>0L && nrow(fsetdiff(unique(d[,..keys]),unique(s$catalogue[,..keys])))>0L))
            stop("Stale, incomplete or conflicting ACAT input: ",path)
        allowed <- s$catalogue[GWAS_cohort==a & reason=="retained",..keys]
        if (nrow(d)) d <- d[allowed,on=keys,nomatch=0L]
        if (nrow(d)) d[, `:=`(meta_n_tests=.N,meta_BF_cutoff=s$conf$alpha/.N,
            p_bonferroni=pmin(p_meta*.N,1),significant=p_meta<s$conf$alpha/.N)]
        h <- d[significant==TRUE][order(p_meta)]
        fwrite(d,file.path(s$root,paste0(stem,".csv.gz")),compress="gzip",na="NA")
        fwrite(h,file.path(s$root,paste0(stem,"_BFsig.csv")),na="NA")
        hits[[stem]] <- h
        stats[[stem]] <- family_summary(d,h,s,a,tag)
        message(stem,": ",n," previous tests, ",nrow(d)," retained, ",nrow(h)," significant")
        rm(d)
        gc()
    }
    fwrite(rbindlist(stats),file.path(s$root,"discovery_summary.csv"),na="NA")
    rbindlist(hits,use.names=TRUE)
}

reuse_evidence <- function(s,hits) {
    path <- file.path(dirname(s$root),"Protein_meta_BFsig.coloc_smrheidi.csv")
    if (!file.exists(path) || !nrow(hits)) return(hits)
    old <- fread(path,na.strings="NA")
    if (anyDuplicated(old,by=followup_key)) stop("Duplicate previous regional results")
    evidence <- c(followup_key,"coloc_status","coloc_nsnps","coloc_PP.H4","target_SNP",
                  "run_status","message","p_SMR","p_HEIDI","nsnp_HEIDI")
    old <- old[coloc_status=="coloc_completed" & is.finite(coloc_PP.H4) &
               run_status=="COMPLETED" & is.finite(p_SMR)]
    cached <- old[hits,on=followup_key,nomatch=0L,..evidence]
    pending <- hits[!cached,on=followup_key]
    if (nrow(cached)) fwrite(cached,file.path(s$root,"reused_evidence.csv"),na="NA")
    message("Reusing ",nrow(cached)," regional results. New or incomplete: ",nrow(pending))
    pending
}

validate_split <- function(s) {
    read <- function(name) fread(file.path(s$root,name),na.strings="NA")
    leads <- read("lead_assignment.csv")[reason=="retained"]
    x <- read("Protein_meta_BFsig.coloc_smrheidi.csv")
    qc <- read("Protein_meta_BFsig.coloc_smrheidi.summary.csv")
    groups <- qc[GWAS_cohort!="All lists"]
    total <- qc[GWAS_cohort=="All lists"]
    selected <- read("selected.csv")
    key <- c("GWAS_cohort","GWAS_rsID","GWAS_ID","GWAS_Source")
    expected <- crc_lead_partition(s$specs,s$conf$lists,s$conf$lead_partition)
    stopifnot(fsetequal(leads[,..key],expected[reason=="retained",..key]),
        !anyDuplicated(leads$GWAS_rsID),!anyDuplicated(x,by=c("GWAS_rsID","feature")),
        fsetequal(x[,..followup_key],selected[,..followup_key]),
        !nrow(x) || !nrow(x[!leads,on=key]),nrow(groups)==4L,nrow(total)==1L,
        !anyDuplicated(groups,by=c("GWAS_cohort","Cis_Trans")),
        total$meta_n_tests==sum(groups$meta_n_tests),
        all(groups$meta_n_tests==groups$cohort1_only+groups$cohort2_only+groups$shared_ACAT),
        sum(groups$significant)==nrow(x),total$significant==nrow(x),
        total$significant_genes==gene_count(x$gene_id))
    for (i in seq_len(nrow(groups))) {
        g <- groups[i]
        d <- x[GWAS_cohort==g$GWAS_cohort & Cis_Trans==g$Cis_Trans]
        stopifnot(nrow(d)==g$significant,all(d$meta_n_tests==g$meta_n_tests),
            if (g$meta_n_tests) abs(g$meta_BF_cutoff*g$meta_n_tests-s$conf$alpha)<1e-10 else is.na(g$meta_BF_cutoff),
            all(d$p_meta<s$conf$alpha/g$meta_n_tests),
            all(abs(d$p_bonferroni-pmin(d$p_meta*g$meta_n_tests,1))<1e-10))
    }
    ok <- x$run_status %in% "COMPLETED" & is.finite(x$p_SMR)
    n <- sum(ok)
    coloc <- x$coloc_status %in% "coloc_completed" & is.finite(x$coloc_PP.H4) &
        x$coloc_PP.H4>s$conf$pp4_min
    smr <- ok & x$p_SMR<s$conf$smr_alpha/max(1,n) & is.finite(x$p_HEIDI) &
        x$p_HEIDI>s$conf$heidi_min
    stopifnot(all(qc$n_SMR==n),all(x$n_SMR==n),
        if (n) all(abs(qc$SMR_cutoff*n-s$conf$smr_alpha)<1e-10) else all(is.na(qc$SMR_cutoff)),
        all(x$coloc_support==coloc),all(x$SMR_HEIDI_support==smr),
        total$genes_coloc==gene_count(x$gene_id[coloc]),
        total$genes_SMR_HEIDI==gene_count(x$gene_id[smr]),
        all(x$support_coloc_or_SMR==(coloc | smr)),
        total$genes_either==gene_count(x$gene_id[coloc | smr]))
    print(qc)
    message("Validated ",leads[GWAS_cohort=="EUR",.N]," EUR and ",
            leads[GWAS_cohort=="Multi",.N]," additional Multi leads, ",nrow(x)," discoveries and ",n," SMR tests.")
    invisible(TRUE)
}
