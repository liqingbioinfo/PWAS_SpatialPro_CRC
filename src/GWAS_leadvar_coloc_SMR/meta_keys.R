# Canonical feature and variant identities. Native phenotype IDs remain available
# for 01c and for auditing, even when two different strings map to one feature.
single_map <- function(k, v) {
    z <- unique(data.table(k=k, v=v)[!is.na(k) & !is.na(v)])
    z <- z[!duplicated(k) & !duplicated(k, fromLast=TRUE)]
    setNames(z$v, z$k)
}

gene_reference <- function(path, trait) {
    if (trait=="Splice") return(list())
    skip <- sum(cumprod(startsWith(readLines(path,n=100L,warn=FALSE),"#")))
    g <- fread(path, sep="\t", header=FALSE, skip=skip, quote="", select=c(3L,9L),
               col.names=c("kind","attrs"))
    g <- g[kind=="gene" | (kind=="transcript" & trait=="APA")]
    field <- function(name) {
        pattern <- paste0('^(?:.*;)?[[:space:]]*',name,' "([^"]+)".*')
        ifelse(grepl(pattern,g$attrs,perl=TRUE),sub(pattern,"\\1",g$attrs,perl=TRUE),NA_character_)
    }
    ids <- gene_key(field("gene_id"))
    symbols <- field("gene_name")
    tx <- if (trait=="APA") single_map(sub("[.][0-9]+$","",field("transcript_id")),ids)
    list(symbol=single_map(symbols,ids), transcript=tx, names=single_map(ids,symbols))
}

feature_table <- function(ids, trait, ref, label, crosswalk=NULL) {
    if (anyNA(ids) || any(!nzchar(ids))) stop("Missing molecular feature ID")
    gene <- feature <- rep(NA_character_,length(ids))
    source <- rep("unmapped",length(ids))
    if (trait %in% c("Expr","Protein")) {
        direct <- grepl("^ENSG[0-9]+([.][0-9]+)?$",ids)
        gene[direct] <- gene_key(ids[direct])
        source[direct] <- "ENSG"
        gene[!direct] <- unname(ref$symbol[ids[!direct]])
        source[!direct & !is.na(gene)] <- "unique_GTF_symbol"
        feature <- gene
    } else if (trait=="Splice") {
        # Sort complete multi-gene sets. Do not match unannotated introns by
        # position alone or expand one measured intron into multiple tests.
        norm <- sub(":clu_[^:]+:",":",sub("^chr","",ids))
        ok <- grepl("^[^:]+:[0-9]+:[0-9]+:ENSG",norm)
        gene[ok] <- vapply(strsplit(sub("^.*:","",norm[ok]),",",fixed=TRUE),function(g) {
            g <- gene_key(trimws(g))
            if (all(grepl("^ENSG[0-9]+$",g))) paste(sort(unique(g)),collapse=",") else NA_character_
        },character(1))
        ok <- !is.na(gene)
        feature[ok] <- paste0("chr",sub("[^:]+$","",norm[ok]),gene[ok])
        source[ok] <- "intron_ENSG"
    } else if (trait=="APA") {
        ok <- grepl("^ENST[0-9]+([.][0-9]+)?[:|].*_chr[^:]+:[0-9]+-[0-9]+$",ids)
        tx <- sub("[.|:].*$","",ids)
        site <- sub("^.*_chr","chr",ids)
        sym <- sub("[|:].*$","",sub("^.*?[:|]","",sub("_chr[^:]+:[0-9]+-[0-9]+$","",ids),perl=TRUE))
        a <- unname(ref$transcript[tx])
        b <- unname(ref$symbol[sym])
        if (any(ok & a!=b,na.rm=TRUE)) stop("Conflicting APA transcript and symbol mappings")
        gene[ok] <- fcoalesce(a,b)[ok]
        ok <- ok & !is.na(gene)
        feature[ok] <- paste(tx[ok],site[ok],sep="_")
        source[ok] <- "transcript_site_GTF"
    }
    if (!is.null(crosswalk)) {
        m <- crosswalk[Analysis==trait & cohort==label]
        if (anyDuplicated(m$native_id) || anyDuplicated(m$feature) ||
            anyNA(m[,.(native_id,feature,gene_id)]) || any(!nzchar(m$feature)) ||
            !all(grepl("^ENSG[0-9]+([.][0-9]+)?$",m$gene_id))) stop("Invalid feature crosswalk")
        j <- match(ids,m$native_id)
        found <- !is.na(j)
        mapped <- gene_key(m$gene_id[j])
        if (any(gene[found]!=mapped[found],na.rm=TRUE)) stop("Crosswalk disagrees with gene annotation")
        if (trait %in% c("Expr","Splice") && any(found)) stop("Crosswalk only for Protein or APA")
        gene[found] <- mapped[found]
        feature[found] <- m$feature[j[found]]
        source[found] <- "crosswalk"
    }
    unknown <- is.na(feature)
    # Preserve valid single-cohort tests without manufacturing cross-cohort links.
    feature[unknown] <- paste(label,ids[unknown],sep="|")
    if (anyDuplicated(feature)) stop("Non-unique feature mapping in ",label,": ",feature[anyDuplicated(feature)])
    data.table(native_id=ids,feature=feature,gene_id=gene,mapping=source,cohort=label)
}

variant_cols <- c("GWAS_rsID","GWAS_ID","GWAS_CHR","GWAS_BP")
normalize_variants <- function(x) {
    for (name in c("GWAS_rsID","GWAS_ID")) {
        choices <- if (name=="GWAS_ID" && !"GWAS_ID" %in% names(x)) "GWAS_SNP" else name
        idx <- which(tolower(names(x))==tolower(choices))
        if (length(idx)!=1L) stop("Expected a unique ",name," column")
        setnames(x,idx,name)
    }
    x[, GWAS_rsID := tolower(trimws(GWAS_rsID))]
    ids <- unique(x$GWAS_ID)
    if (!all(grepl("^(chr)?[0-9]+:[0-9]+:[a-zA-Z]+:[a-zA-Z]+$",ids)) ||
        !all(grepl("^rs[0-9]+$",x$GWAS_rsID))) stop("Invalid lead rsID or CHR:BP:alleles")
    parts <- tstrsplit(sub("^chr","",ids),":",fixed=TRUE)
    loc <- match(x$GWAS_ID,ids)
    chrom <- as.integer(parts[[1]][loc])
    bp <- as.numeric(parts[[2]][loc])
    if (("GWAS_CHR" %in% names(x) && !isTRUE(all(chr(x$GWAS_CHR)==chrom))) ||
        ("GWAS_BP" %in% names(x) && !isTRUE(all(x$GWAS_BP==bp)))) stop("Conflicting lead coordinates")
    x[, GWAS_CHR := chrom]
    x[, GWAS_BP := bp]
    x[, GWAS_ID := paste0("chr",sub("^chr","",GWAS_ID))]
    invisible(x)
}

lead_reference <- function(inputs, spec, source) {
    leads <- unique(rbindlist(lapply(inputs,function(d) unique(d[,..variant_cols]))))
    if (anyDuplicated(leads$GWAS_rsID) || anyDuplicated(leads$GWAS_ID))
        stop("Conflicting lead variant IDs across or within cohorts")
    leads[, GWAS_EFFECT := NA_character_]
    leads[, GWAS_OTHER := NA_character_]
    if (source=="embedded") {
        a <- unique(rbindlist(lapply(inputs,function(d) unique(d[,.(GWAS_rsID,
            GWAS_EFFECT=toupper(GWAS_EFFECT),GWAS_OTHER=toupper(GWAS_OTHER))]))))
        if (anyDuplicated(a$GWAS_rsID)) stop("Inconsistent embedded GWAS allele pairs")
        leads[a,on="GWAS_rsID", `:=`(GWAS_EFFECT=i.GWAS_EFFECT,GWAS_OTHER=i.GWAS_OTHER)]
    } else {
        # GWAS_SNP encodes coordinates and alleles, not the release's effect orientation.
        for (ch in unique(leads$GWAS_CHR)) {
            g <- read_gwas(spec,ch)
            g <- unique(g[SNP %chin% leads$GWAS_rsID,.(SNP,POS,A1,A2)])
            for (i in which(leads$GWAS_CHR==ch)) {
                alleles <- toupper(strsplit(leads$GWAS_ID[i],":",fixed=TRUE)[[1]][3:4])
                a <- g[SNP==leads$GWAS_rsID[i] & POS==leads$GWAS_BP[i] &
                       A1 %chin% alleles & A2 %chin% alleles]
                if (nrow(a)==1L) leads[i, `:=`(GWAS_EFFECT=a$A1,GWAS_OTHER=a$A2)]
            }
            rm(g)
        }
    }
    leads
}

align_effects <- function(x) {
    x[, counted_allele := toupper(trimws(COUNTED))]
    x[, other_allele := toupper(trimws(ALT))]
    x[, ambiguous := paste0(GWAS_EFFECT,GWAS_OTHER) %chin% c("AT","TA","CG","GC") |
        paste0(counted_allele,other_allele) %chin% c("AT","TA","CG","GC")]
    x[, allele_status := fcase(
        is.na(geno_POS) | geno_POS!=GWAS_BP, "position_mismatch",
        !grepl("^[ACGT]+$", GWAS_EFFECT) | !grepl("^[ACGT]+$", GWAS_OTHER) |
            GWAS_EFFECT==GWAS_OTHER, "unresolved_GWAS",
        counted_allele==GWAS_EFFECT & other_allele==GWAS_OTHER, "aligned",
        counted_allele==GWAS_OTHER & other_allele==GWAS_EFFECT, "flipped",
        default="allele_mismatch")]
    x[, allele_flip := fcase(allele_status=="aligned",FALSE,allele_status=="flipped",TRUE,default=NA)]
    x[, effect_allele := fifelse(is.na(allele_flip),NA_character_,GWAS_EFFECT)]
    x[, beta_harmonized := beta*(1-2*allele_flip)]
    invisible(x)
}
