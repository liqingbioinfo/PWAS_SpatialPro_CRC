#!/usr/bin/env Rscript
# Run from src with complete regression or unfiltered ACAT tables.
suppressPackageStartupMessages(library(data.table))
dir_script <- "GWAS_leadvar_coloc_SMR"
source(file.path(dir_script,"coloc.R"))
source(file.path(dir_script,"meta_keys.R"))
source(file.path(dir_script,"meta_followup.R"))
source(file.path(dir_script,"meta_reuse.R"))

settings <- function(args) {
    opts <- list(config=file.path(dir_script,"acat.yaml"), analysis="Protein",
                 discovery="meta", step="prepare")
    if (length(args) %% 2L) stop("Expected --option value")
    while (length(args)) {
        if (!args[1] %in% paste0("--",names(opts))) stop("Unknown option ",args[1])
        opts[[substring(args[1],3L)]] <- args[2]
        args <- args[-c(1,2)]
    }
    trait <- opts$analysis
    stopifnot(trait %in% c("Expr","APA","Splice","Protein"), opts$discovery %in% c("cohort","meta"),
              opts$step %in% c("check","lm","prepare","reuse","merge","resume","validate"))
    conf <- yaml::read_yaml(opts$config)
    if (!trait %in% names(conf$analyses)) stop("Missing analysis configuration: ",trait)
    override <- conf$analyses[[trait]]
    for (key in names(override)) conf[[key]] <- override[[key]]
    if (opts$step %in% c("reuse","validate") &&
        (trait!="Protein" || opts$discovery!="meta" || is.null(conf$lead_partition)))
        stop("Reuse and validation require partitioned Protein meta discovery")
    labels <- c("cohort1","cohort2")
    stopifnot(setequal(names(conf$cohorts),labels),conf$tie_cohort %in% labels,
              conf$allele_source %in% c("GWAS_SS","embedded"),
              length(conf$lists)>0, !anyDuplicated(names(conf$lists)),
              all(grepl("^[A-Za-z0-9_]+$",names(conf$lists))))
    for (nm in c("alpha","smr_alpha","pp4_min","heidi_min"))
        stopifnot(is.numeric(conf[[nm]]),length(conf[[nm]])==1,conf[[nm]]>0,conf[[nm]]<1)
    cfg <- lapply(conf$cohorts[labels],yaml::read_yaml)
    ids <- vapply(cfg,function(cf) cf$leadvar_cohort %||% cf$COHORT,character(1))
    if (anyDuplicated(ids) || !all(grepl("^[A-Za-z0-9_-]+$",ids)) ||
        any(ids %in% c("settings","full_lm"))) stop("Invalid cohort identifiers")
    qname <- paste0(trait,"_QTLs")
    q <- lapply(cfg,function(cf) cf[[qname]])
    if (any(vapply(q,is.null,logical(1)))) stop("Supply both ",qname," YAML sections in ",opts$config)
    dirs <- vapply(q,function(section) sub("/+$","",section$lm_outdir),character(1))
    if (anyDuplicated(dirs) || length(unique(dirname(dirs)))!=1L ||
        !identical(q[[1]]$lm_flank_bp,q[[2]]$lm_flank_bp) ||
        !identical(cfg[[1]]$BUILD,cfg[[2]]$BUILD)) stop("Check cohort directories, builds and cis windows")
    root <- file.path(dirname(dirs[1]),if (opts$discovery=="meta") "Meta_ACAT" else "Cohort_followup")
    if (opts$discovery=="meta" && !is.null(conf$lead_partition))
        root <- file.path(root,"EUR_plus_additional_Multi")
    if (root %in% dirs) stop("Unsafe output directory")
    if (opts$discovery=="meta" && trait!="Splice" &&
        !identical(cfg[[1]]$gene_annot_file,cfg[[2]]$gene_annot_file))
        stop("Use the same reference GTF for both feature maps")
    specs <- lapply(cfg,function(cf) {
        s <- cf$GWAS_SS %||% cf$ASSOCIATION_DEFAULTS$gwas
        names(s) <- vapply(s,function(v) v$name,character(1))
        if (anyDuplicated(names(s)) || !all(names(conf$lists) %in% names(s))) stop("Check GWAS list names")
        s[names(conf$lists)]
    })
    for (a in names(conf$lists)) {
        keys <- c("dir","pattern","lead_variants","N_case","N_control","N_total")
        if (!identical(specs[[1]][[a]][keys],specs[[2]][[a]][keys]))
            stop("Different GWAS definitions for ",a)
    }
    list(trait=trait,mode=opts$discovery,step=opts$step,conf=conf,cfg=cfg,q=q,dirs=dirs,
         paths=conf$cohorts[labels],
         labels=labels,ids=ids,root=root,specs=specs[[1]],qname=qname)
}

lm_path <- function(s,label,a) file.path(s$dirs[[label]],paste0(
    s$trait,"_",a,"_leadvar_",tolower(s$trait),"_lm.csv"))

read_lm <- function(s,label,a) {
    path <- lm_path(s,label,a)
    hdr <- names(fread(path,nrows=0L,check.names=FALSE))
    required <- c("CellType","GWAS_cohort","gene_id","Cis_Trans","geno_POS","COUNTED","ALT","beta","se","p")
    if (s$conf$allele_source=="embedded") required <- c(required,"GWAS_EFFECT","GWAS_OTHER")
    if (!all(required %in% hdr) || any(c("bonferroni_cutoff","significant","p_meta") %in% hdr))
        stop("Expected unfiltered stage 01 regression output: ",path)
    log <- sub("[.]csv$",".log",path)
    if (isTRUE(s$conf$require_lm_logs) && !file.exists(log)) stop("Missing full-run log: ",log)
    if (!any(tolower(hdr)=="gwas_rsid") || !any(c("GWAS_ID","GWAS_SNP") %in% hdr))
        stop("Missing lead SNP identifiers in ",path)
    if (!is.null(s$catalogue) && !"GWAS_Source" %in% hdr) stop("Missing GWAS_Source in ",path)
    if (s$step=="check") return(invisible(NULL))
    cols <- unique(c(required,hdr[tolower(hdr) %in% c("gwas_rsid","gwas_id","gwas_snp",
                                                     "gwas_chr","gwas_bp","gwas_source")]))
    ids <- intersect(cols,c("gene_id","COUNTED","ALT","GWAS_EFFECT","GWAS_OTHER"))
    x <- fread(path,select=cols,check.names=FALSE,colClasses=list(character=ids))
    if (file.exists(log)) {
        lines <- readLines(log,warn=FALSE)
        getlog <- function(k) sub("^[^=]+=","",grep(paste0("^",k,"="),lines,value=TRUE))
        if (!isTRUE(as.numeric(getlog("n_rows_written"))==nrow(x)) ||
            !setequal(as.integer(strsplit(getlog("chromosomes"),",",fixed=TRUE)[[1]]),
                      s$cfg[[label]]$CHROMS %||% 1:22))
            stop("Partial run or inconsistent LM log: ",log)
    }
    if (!isTRUE(all(x$CellType==s$trait & x$GWAS_cohort==a &
        x$Cis_Trans %in% paste0("leadvar_",c("cis","trans"),s$trait)))) stop("Wrong LM labels: ",path)
    normalize_variants(x)
    sources <- unlist(s$conf$lists[[a]])
    if (!is.null(s$catalogue)) {
        x[, GWAS_Source:=trimws(GWAS_Source)]
        keys <- c("GWAS_rsID","GWAS_ID","GWAS_Source")
        if (nrow(fsetdiff(unique(x[,..keys]),unique(s$catalogue[,..keys]))))
            stop("Regression leads disagree with the CRC catalogue: ",path)
        allowed <- s$catalogue[GWAS_cohort==a & reason=="retained",..keys]
        x <- x[allowed,on=keys,nomatch=0L]
        message(label," ",a,": ",uniqueN(x$GWAS_rsID),"/",nrow(allowed)," selected leads in LM")
    } else if (length(sources)) {
        if (!"GWAS_Source" %in% names(x)) stop("Missing GWAS_Source")
        x <- x[GWAS_Source %chin% sources]
    }
    if (!"GWAS_Source" %in% names(x)) x[,GWAS_Source:=NA_character_]
    if (!is.numeric(x$p) && !all(is.na(x$p))) stop("Non-numeric P values: ",path)
    if (any(!is.na(x$p) & (!is.finite(x$p) | x$p<0 | x$p>1))) stop("Invalid P values: ",path)
    message(label," ",a,": ",nrow(x)," tests, excluding ",sum(is.na(x$p))," missing P values")
    if (anyDuplicated(x,by=c("GWAS_rsID","gene_id")))
        stop("Duplicate variant and native phenotype in ",path)
    x[, p := as.numeric(p)]
    x[is.finite(p)]
}

map_tests <- function(d,leads,features,label) {
    i <- match(d$GWAS_rsID,leads$GWAS_rsID)
    d[, `:=`(GWAS_EFFECT=leads$GWAS_EFFECT[i], GWAS_OTHER=leads$GWAS_OTHER[i])]
    align_effects(d)
    f <- features[cohort==label]
    d[,feature:=f$feature[match(gene_id,f$native_id)]]
    if (anyNA(d$feature) || anyDuplicated(d,by=c("GWAS_rsID","feature")))
        stop("Duplicate or missing association key in ",label)
    cols <- c("gene_id","Cis_Trans","COUNTED","ALT","beta","se","p","beta_harmonized",
              "effect_allele","allele_flip","allele_status","ambiguous","GWAS_Source")
    z <- d[,c("GWAS_rsID","feature",cols),with=FALSE]
    setnames(z,cols,paste0(c("native_id","class","counted_allele","other_allele", "beta_original",
             "se","p","beta_harmonized","effect_allele","allele_flip","allele_status","ambiguous",
             "GWAS_Source"),"_",label))
    z
}

combine_tests <- function(v,g,leads,features,s,a) {
    z <- merge(v,g,by=c("GWAS_rsID","feature"),all=TRUE,sort=FALSE,allow.cartesian=FALSE)
    if (any(z$class_cohort1!=z$class_cohort2,na.rm=TRUE)) stop("Shared test has conflicting cis/trans labels")
    if (any(z$GWAS_Source_cohort1!=z$GWAS_Source_cohort2,na.rm=TRUE)) stop("Conflicting lead sources")
    z <- merge(z,leads,by="GWAS_rsID",all.x=TRUE,sort=FALSE)
    z[, `:=`(gene_id=features$gene_id[match(feature,features$feature)],
            CellType=s$trait,GWAS_cohort=a,Cis_Trans=fcoalesce(class_cohort1,class_cohort2),
            GWAS_Source=fcoalesce(GWAS_Source_cohort1,GWAS_Source_cohort2),
            method=fcase(is.na(p_cohort2),"cohort1_only",is.na(p_cohort1),"cohort2_only",default="shared_ACAT"),
            p_meta=fcoalesce(as.numeric(p_cohort1),as.numeric(p_cohort2)))]
    z[,c("class_cohort1","class_cohort2","GWAS_Source_cohort1","GWAS_Source_cohort2"):=NULL]
    shared <- which(z$method=="shared_ACAT")
    stopifnot(nrow(z)==nrow(v)+nrow(g)-length(shared))
    if (length(shared)) for (start in seq.int(1L,length(shared),by=250000L)) {
        idx <- shared[start:min(start+249999L,length(shared))]
        mat <- rbind(z$p_cohort1[idx],z$p_cohort2[idx])
        # Bound endpoints only in the temporary matrix. NULL weights give equal weights.
        mat[mat==0] <- .Machine$double.xmin
        mat[mat==1] <- 1-.Machine$double.eps
        p <- as.numeric(ACAT::ACAT(Pvals=mat,weights=NULL))
        if (length(p)!=length(idx) || any(!is.finite(p) | p<0 | p>1)) stop("Invalid ACAT output")
        set(z,i=idx,j="p_meta",value=p)
    }
    z[,direction_consistent:=fifelse(is.finite(beta_harmonized_cohort1) & is.finite(beta_harmonized_cohort2) &
          beta_harmonized_cohort1!=0 & beta_harmonized_cohort2!=0 & !ambiguous_cohort1 & !ambiguous_cohort2,
          sign(beta_harmonized_cohort1)==sign(beta_harmonized_cohort2),NA)]
    z[,selected_cohort:=fcase(is.na(p_cohort2) | p_cohort1<p_cohort2,s$ids[[1]],
        is.na(p_cohort1) | p_cohort2<p_cohort1,s$ids[[2]],default=s$ids[[s$conf$tie_cohort]])]
    z[,selection_reason:=fcase(method!="shared_ACAT","only_available",p_cohort1==p_cohort2,
                                "exact_tie",default="smaller_original_p")]
    z[,selected_native_id:=fifelse(selected_cohort==s$ids[[1]],native_id_cohort1,native_id_cohort2)]
    z[, `:=`(meta_n_tests=.N,meta_BF_cutoff=s$conf$alpha/.N,
            p_bonferroni=pmin(p_meta*.N,1),significant=p_meta<s$conf$alpha/.N),
      by=.(CellType,GWAS_cohort,Cis_Trans)]
    setcolorder(z,c("CellType","GWAS_cohort","GWAS_rsID","GWAS_ID","GWAS_EFFECT","GWAS_OTHER",
                    "gene_id","feature","Cis_Trans","method"))
    z
}

discover <- function(s) {
    ref <- gene_reference(s$cfg[[1]]$gene_annot_file,s$trait)
    crosswalk <- if (!is.null(s$conf$feature_map)) fread(s$conf$feature_map)
    stats <- hits <- list()
    for (a in names(s$specs)) {
        inputs <- lapply(s$labels,function(label) read_lm(s,label,a))
        leads <- lead_reference(inputs,s$specs[[a]],s$conf$allele_source)
        features <- rbindlist(lapply(seq_along(inputs),function(i)
            feature_table(unique(inputs[[i]]$gene_id),s$trait,ref,s$labels[i],crosswalk)))
        prefix <- file.path(s$root,paste(s$trait,a,sep="_"))
        fwrite(features,paste0(prefix,"_feature_mapping.csv"),na="NA")
        if (anyDuplicated(unique(features[,.(feature,gene_id)])$feature))
            stop("Feature maps to multiple genes across cohorts")
        rows <- lapply(seq_along(inputs),function(i) map_tests(inputs[[i]],leads,features,s$labels[i]))
        allele_qc <- rbindlist(lapply(seq_along(inputs),function(i) {
            audit <- unique(inputs[[i]][,.(GWAS_rsID,GWAS_ID,GWAS_EFFECT,GWAS_OTHER,
                 geno_POS,counted_allele,other_allele,allele_flip,ambiguous,allele_status)])
            if (anyDuplicated(audit$GWAS_rsID)) stop("Inconsistent genotype coding within ",s$ids[i])
            audit[,cohort:=s$ids[[i]]]
        }))
        fwrite(allele_qc,paste0(prefix,"_allele_qc.csv"),na="NA")
        rm(inputs)
        z <- combine_tests(rows[[1]],rows[[2]],leads,features,s,a)
        rm(rows)
        for (cls in c("cis","trans")) {
            tag <- paste0("leadvar_",cls,s$trait)
            d <- z[Cis_Trans==tag]
            stem <- paste0(prefix,"_",cls,"_meta")
            fwrite(d,paste0(stem,".csv.gz"),compress="gzip",na="NA")
            h <- d[significant==TRUE][order(p_meta)]
            fwrite(h,paste0(stem,"_BFsig.csv"),na="NA")
            hits[[stem]] <- h
            stats[[stem]] <- family_summary(d,h,s,a,tag)
            rm(d)
        }
        rm(z)
        gc()
    }
    fwrite(rbindlist(stats),file.path(s$root,"discovery_summary.csv"),na="NA")
    rbindlist(hits,use.names=TRUE)
}

# Optional fresh regression. Stage 01 replaces existing files, so restrict it
# to a fresh subdirectory, including any optional 01b phenotype exports.
fresh_lm <- function(s) {
    for (label in s$labels) {
        folder <- file.path(s$root,"full_lm",s$ids[[label]])
        dir.create(folder,recursive=TRUE,showWarnings=FALSE)
        s$dirs[[label]] <- folder
        q <- s$q[[label]]
        q$lm_outdir <- q$bf_outdir <- q$bf_bed_outdir <- folder
        cf <- s$cfg[[label]]
        cf[[s$qname]] <- q
        path <- file.path(folder,"lm.yaml")
        yaml::write_yaml(cf,path,precision=17)
        stages <- "01_LeadVariants_Profile_lm_complete.R"
        if (s$mode=="cohort") {
            stages <- c(stages,"01b_LeadVariants_BF_significant.R")
            prefix <- paste(c(s$trait,names(s$specs)),collapse="_")
            q$lm_cis <- file.path(folder,paste0(prefix,"_cis_BFsig.csv"))
            q$lm_trans <- file.path(folder,paste0(prefix,"_trans_BFsig.csv"))
            s$q[[label]] <- q
        }
        for (stage in stages) {
            cmd <- c(file.path(dir_script,stage),"--config",path,"--analysis",s$trait,
                     "--cohort",paste(names(s$specs),collapse=","))
            if (system2(file.path(R.home("bin"),"Rscript"),shQuote(cmd))!=0)
                stop("Regression stage failed: ",stage)
        }
    }
    s
}

export_plan <- function(s) {
    plan <- readLines(file.path(s$root,"plan.txt"),warn=FALSE)
    if (!all(plan %in% file.path(s$root,s$ids,"followup.yaml")) ||
        anyDuplicated(plan) || !all(file.exists(plan))) stop("Invalid follow-up plan")
    target <- Sys.getenv("ACAT_PLAN_FILE")
    if (nzchar(target)) writeLines(plan,target)
}

main <- function(args) {
    s <- settings(args)
    if (s$step %in% c("resume","merge","validate")) {
        saved <- yaml::read_yaml(file.path(s$root,"settings","analysis.yaml"))
        if (!isTRUE(all.equal(saved,s$conf))) stop("Use the original analysis settings to resume")
    }
    if (s$step=="resume") return(export_plan(s))
    if (s$step=="validate") return(validate_split(s))
    if (s$step=="merge") return(merge_evidence(s))
    if (s$mode=="meta") {
        if (!is.null(s$conf$lead_partition))
            s$catalogue <- crc_lead_partition(s$specs,s$conf$lists,s$conf$lead_partition)
        if (!requireNamespace("ACAT",quietly=TRUE)) stop("Install yaowuliu/ACAT in the active R library")
        if (s$step=="check") {
            if (s$trait!="Splice") stopifnot(file.exists(s$cfg[[1]]$gene_annot_file))
            for (a in names(s$specs)) {
                if (s$conf$allele_source=="GWAS_SS" && !dir.exists(s$specs[[a]]$dir))
                    stop("Missing GWAS folder for ",a)
                for (label in s$labels) read_lm(s,label,a)
            }
        }
    }
    if (s$step=="check") {
        if (s$mode=="cohort") for (q in s$q) stopifnot(file.exists(q$lm_cis),file.exists(q$lm_trans))
        message("Input checks passed. Output: ",s$root)
        return(invisible(NULL))
    }
    if (s$step=="reuse") s <- check_previous_run(s)
    if (dir.exists(s$root) && length(list.files(s$root,all.files=TRUE,no..=TRUE)))
        stop("Existing output in ",s$root,". Resume a stage or archive the directory first.")
    dir.create(s$root,recursive=TRUE,showWarnings=FALSE)
    if (!dir.create(file.path(s$root,"settings"),showWarnings=FALSE)) stop("Cannot reserve run directory")
    for (label in s$labels)
        file.copy(s$paths[[label]],file.path(s$root,"settings",paste0(label,".yaml")))
    yaml::write_yaml(s$conf,file.path(s$root,"settings","analysis.yaml"),precision=17)
    if (!is.null(s$catalogue))
        fwrite(s$catalogue,file.path(s$root,"lead_assignment.csv"),na="NA")
    if (s$step=="lm") s <- fresh_lm(s)
    if (s$mode=="meta") {
        hits <- if (isTRUE(s$reuse_tests)) reuse_discovery(s) else discover(s)
        if (!is.null(s$catalogue) && anyDuplicated(hits,by=c("GWAS_rsID","feature")))
            stop("Repeated variant-feature discovery across lists")
        fwrite(hits,file.path(s$root,"selected.csv"),na="NA")
        if (s$step=="reuse") hits <- reuse_evidence(s,hits)
    } else hits <- NULL
    prepare_followup(s,hits)
    export_plan(s)
}
if (sys.nframe()==0L) main(commandArgs(TRUE))
