#!/bin/bash
#SBATCH --job-name=pwas47
#SBATCH --account=l2_bioinfo1
#SBATCH --array=0-3
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=3-00:00:00
#SBATCH --output=%x-%A_%a.out
#SBATCH --error=%x-%A_%a.err
set -eo pipefail
ROOT=/data/l2_bioinfo1/liq17/PWAS_SpatialPro_CRC
cd "$ROOT/src"
module load python/3.12.4 arrow/25.0.0 r/4.5.0
export PYTHONNOUSERSITE=1
export TENSORQTL_PYTHON="$PWD/M2_BulkTranscriptomics/02_quantitative_trait_loci/.venv/bin/python"
export PLINK2_BIN="${PLINK2_BIN:-plink2}"
export SMR_BIN="${SMR_BIN:-/data/l2_bioinfo1/liq17/biosoft/smr-1.4.2-linux-x86_64/smr}"
source /data/l2_bioinfo1/liq17/LQ_frameworks/QTLS/coloc/activate_renv.sh
cd "$ROOT/src"
set -eo pipefail
COHORTS=(vumc vumc gtex gtex)
RELEASES=(EUR Multi EUR Multi)
i=${SLURM_ARRAY_TASK_ID:?Submit as an array}
C=${COHORTS[$i]}
GW=${RELEASES[$i]}
CFG="$PWD/config/config_crc_protein_$C.yaml"
O="$PWD/Omics_coloc_SMR"
META="$ROOT/data/pwas_cross_cohort_meta/final_15496202_15496189"
BASE="$META/followup/slurm_${SLURM_ARRAY_JOB_ID:?}/$C"
OUT="$BASE/$GW"
mkdir -p "$BASE"
mkdir "$OUT"
echo "$OUT"
cp "$CFG" "$OUT/"
module list > "$OUT/modules.txt" 2>&1
"$PLINK2_BIN" --version
test -x "$SMR_BIN" || { echo "Check SMR_BIN"; exit 1; }
Rscript - "$META" "$CFG" "$GW" "$OUT" "$C" <<'RS'
library(data.table)
args <- commandArgs(TRUE)
meta <- args[1]; cfg <- yaml::read_yaml(args[2]); gw <- args[3]; out <- args[4]
for (p in c("arrow","coloc","R.utils","yaml","data.table")) print(packageVersion(p))
readmeta <- function(g) {
 x <- fread(file.path(meta,paste0("PWAS_CauchyMeta.",g,".csv")))
 stopifnot(nrow(x)==2863, !anyDuplicated(x$gene), !anyNA(x$gene), all(is.finite(x$META_P)))
 x
}
cut <- .05/2863
e <- readmeta("EUR"); m <- readmeta("Multi")
stopifnot(setequal(e$gene,m$gene))
e <- e[META_P < cut]; m <- m[META_P < cut]
stopifnot(nrow(e)==39L, nrow(m)==40L, length(union(e$gene,m$gene))==47L)
x <- if(gw=="EUR") e else m
drivers <- c(vumc="VUMC_N323", gtex="GTEx_N107_observed")
expected <- if(gw=="EUR") c(vumc=32L,gtex=7L) else c(vumc=35L,gtex=5L)
cohort <- args[5]
stopifnot(cohort %in% names(drivers), all(x[["P driven"]] %in% drivers))
x[, cohort_P := fifelse(`P driven` == drivers[["vumc"]], pvalue_VUMC_N323, pvalue_GTEx_N107_observed)]
if (!all(is.finite(x$cohort_P) & x$cohort_P == pmin(x$pvalue_VUMC_N323,x$pvalue_GTEx_N107_observed,na.rm=TRUE)))
 stop("P driven does not match the smallest available cohort P value")
targets <- x[`P driven` == drivers[[cohort]],
             .(gene_name=gene,pvalue=META_P,META_SOURCE,P_driven=`P driven`,cohort_P,GWAS_release=gw)]
stopifnot(nrow(targets)==expected[[cohort]])
message(gw," / ",cohort,": ",nrow(targets)," significant targets")
fwrite(targets,file.path(out,"targets.csv"))
template <- cfg$PWAS$mol_coloc_smr$mol_cis_qtls
stopifnot(length(template)==1,grepl("{chrom}",template,fixed=TRUE))
paths <- vapply(1:22,function(i) sub("{chrom}",i,template,fixed=TRUE),"")
bad <- paths[!file.exists(paths) | file.size(paths)==0]
if(length(bad)) stop("Missing nominal pairs: ",paste(bad,collapse="\n"))
if(args[5]=="gtex"){
 bed <- file.path(dirname(dirname(paths[1])),"5_bed","GTEx_N107_knn10.residuals.bed.gz")
 b <- fread(bed)
 stopifnot(ncol(b)==111)
 z <- b[which(b[[4]] %in% targets$gene_name)]
 s <- data.table(gene_name=z[[4]],sd=apply(as.matrix(z[,5:111,with=FALSE]),1,stats::sd))
 fwrite(s,file.path(out,"GTEx_residual_SD.csv"))
 print(summary(s$sd))
 if(!nrow(s) || any(!is.finite(s$sd)) || any(abs(s$sd-1)>0.05))
   warning("Review GTEx residual SDs before interpreting coloc with qtl_sdY=1")
}
RS
common=(--config "$CFG" --gwas_cohort "$GW" --sig_genes "$OUT/targets.csv" --flank_bp 500000)
Rscript "$O/coloc.R" "${common[@]}" --outdir "$OUT/coloc" 2>&1 | tee "$OUT/coloc.log"
S="$OUT/smr"
Rscript "$O/smr_heidi_inputs.R" "${common[@]}" --plink2_bin "$PLINK2_BIN" --outdir "$S" 2>&1 | tee "$OUT/prep.log"
bash "$O/smr_heidi_run.sh" --manifest "$S/smr_heidi_manifest_$GW.tsv" --smr_bin "$SMR_BIN" 2>&1 | tee "$OUT/smr.log"
Rscript - "$OUT" "$GW" <<'RS'
library(data.table)
a <- commandArgs(TRUE)
setwd(a[1])
t <- fread("targets.csv")
x <- fread(paste0("coloc/omics_coloc_",a[2],"_cis.coloc.csv"))
y <- fread("smr/smr_heidi_run_status.tsv")
stopifnot(!anyDuplicated(x$gene_name),!anyDuplicated(y$gene_name))
stopifnot(setequal(t$gene_name,x$gene_name),setequal(t$gene_name,y$gene_name))
d <- merge(t,x[,.(gene_name,coloc_status,coloc_n_overlap,coloc_PP.H4.abf)],by="gene_name",all.x=TRUE)
d <- merge(d,y,by="gene_name",all.x=TRUE)
fwrite(d,"coverage.tsv",sep="\t")
print(table(d$coloc_status,useNA="always"))
print(table(d[[names(y)[2]]],useNA="always"))
RS
