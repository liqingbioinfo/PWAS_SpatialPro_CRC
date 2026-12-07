#!/usr/bin/env bash
# ==============================================================================
# extract_leadvar_flank500k_GTEx_N107.sh
#
# Genotypes in +/-500 kb windows around the 275 combined CRC GWAS lead variants,
# for GTEx_N107. Companion of extract_leadvar_flank500k_VUMC_N323.sh.
#
# Two source layouts are supported and chosen automatically:
#   merged  - the chr1-22 pfile named by qtl.genotype_22chrs, one plink2 call
#   perchr  - the per-chromosome pfiles named by GENOTYPE.plink_prefix, 22
#             extractions then --pmerge-list (the scTWAS STEP 14 route)
# Force one with SOURCE_LAYOUT=merged|perchr.
#
# Cohort facts confirmed from GTEx_v9_N107.snp.bi.hwe.maf005.rmdup.chr22.rs:
#   .pvar #CHROM is chr1-chr22 (WITH the chr prefix)
#   variant IDs are already rsID;chrN_pos_ref_alt  e.g.
#       rs1222512095;chr22_10557797_T_G
#   107 samples, IIDs of the form GTEX-111CU
# The ID format differs from VUMC_N323 (rsID;chr:pos:ref:alt) and from the
# scTWAS cohorts (rsID;N_pos_ref_alt). Nothing here rewrites an existing ID.
#
#   bash extract_leadvar_flank500k_GTEx_N107.sh
# ==============================================================================

set -euo pipefail

: "${PLINK2:=/data/l2_bioinfo1/liq17/biosoft/plink2}"
: "${THREADS:=8}"
: "${N_PARALLEL:=8}"

GTEX_ROOT="/data/l2_bioinfo1/liq17/CRC_proteins_2026/02_GTEx_colon_protein/processed/genotype/GTEx_v9_Colon_Protein_N107"
SRC_MERGED="${GTEX_ROOT}/chr1_22/GTEx_v9_N107.snp.bi.hwe.maf005.rmdup.chr1_22"
SRC_PERCHR_TEMPLATE="${GTEX_ROOT}/GTEx_v9_N107.snp.bi.hwe.maf005.rmdup.chr{chrom}.rs"

LEADVAR_CSV="/data/l2_bioinfo1/liq17/Cancer_GWAS_SS/CRC_GWAS_SS/Metal_202608/GC_Final/processed/CRC_GWAS_Clumping/EUR_plus_MULTI_loci_20261025/CRC_238signals_plus_additional_EUR_MULTI_loci.csv"
LEADVAR_FLANK=500000

OUT_DIR="${GTEX_ROOT}/geno_for_CRC_leadvar_flank500k"
QC_DIR="${OUT_DIR}/qc"
TMP_DIR="${OUT_DIR}/tmp_per_chr"
OUT_PREFIX="${OUT_DIR}/GTEx_v9_N107.chr1_22.leadvar_flank500k"

EXTRACT_METHOD="${EXTRACT_METHOD:-bed1}"   # bed1 | ids
KEEP_PERCHR="${KEEP_PERCHR:-0}"

mkdir -p "${OUT_DIR}" "${QC_DIR}" "${TMP_DIR}"
[[ -x "${PLINK2}"      ]] || { echo "ERROR: plink2 not executable: ${PLINK2}" >&2; exit 1; }
[[ -s "${LEADVAR_CSV}" ]] || { echo "ERROR: missing lead-variant table"      >&2; exit 1; }

# ------------------------------------------------------------------------------
# 0. Which source layout?
# ------------------------------------------------------------------------------
have_pfile() { local p="$1"; [[ -s "${p}.pgen" && -s "${p}.pvar" && -s "${p}.psam" ]]; }

if [[ -n "${SOURCE_LAYOUT:-}" ]]; then
    LAYOUT="${SOURCE_LAYOUT}"
elif have_pfile "${SRC_MERGED}"; then
    LAYOUT="merged"
else
    LAYOUT="perchr"
fi
echo "Source layout: ${LAYOUT}"

if [[ "${LAYOUT}" == "merged" ]]; then
    have_pfile "${SRC_MERGED}" || { echo "ERROR: incomplete pfile ${SRC_MERGED}" >&2; exit 1; }
    STYLE_PVAR="${SRC_MERGED}.pvar"
else
    for i in $(seq 1 22); do
        P="${SRC_PERCHR_TEMPLATE//\{chrom\}/${i}}"
        have_pfile "${P}" || { echo "ERROR: incomplete pfile ${P}" >&2; exit 1; }
    done
    STYLE_PVAR="${SRC_PERCHR_TEMPLATE//\{chrom\}/22}.pvar"
fi

# ------------------------------------------------------------------------------
# 1. Regions. START = max(1, BP - FLANK), END = BP + FLANK, 1-based inclusive.
#    The chromosome code is stamped to match the source .pvar, which for GTEx is
#    chr1-chr22; getting this wrong silently yields an empty extraction.
# ------------------------------------------------------------------------------
REGIONS="${QC_DIR}/CRC_leadvar_flank500k_regions.txt"
REGIONS_BED1="${QC_DIR}/CRC_leadvar_flank500k_regions.bed1"
LEADVAR_RSID="${QC_DIR}/CRC_leadvar_rsid.txt"

CHR_PREFIX="$(awk '!/^#/ {print ($1 ~ /^chr/) ? "chr" : ""; exit}' "${STYLE_PVAR}")"
echo "Source .pvar chromosome style : '${CHR_PREFIX}1'"

{
    printf "CHR\tSTART\tEND\tRSID\n"
    awk -v FLANK="${LEADVAR_FLANK}" -v PFX="${CHR_PREFIX}" '
        BEGIN {FS=","; OFS="\t"}
        NR==1 {
            for (j=1; j<=NF; j++) { gsub(/"/,"",$j); gsub(/\r/,"",$j); col[$j]=j }
            if (!("CHR" in col) || !("BP" in col) || !("RSID" in col)) {
                print "ERROR: table needs RSID, CHR and BP columns" > "/dev/stderr"; exit 1
            }
            next
        }
        NF > 0 {
            for (j=1; j<=NF; j++) { gsub(/"/,"",$j); gsub(/\r/,"",$j) }
            chr = $(col["CHR"]); sub(/^chr/, "", chr)
            bp  = $(col["BP"]) + 0
            start = bp - FLANK; if (start < 1) start = 1
            print PFX chr, start, bp + FLANK, $(col["RSID"])
        }
    ' "${LEADVAR_CSV}" | sort -k1,1 -k2,2n
} > "${REGIONS}"

tail -n +2 "${REGIONS}" | cut -f1-3 > "${REGIONS_BED1}"
tail -n +2 "${REGIONS}" | cut -f4   | sort -u > "${LEADVAR_RSID}"

N_REGIONS="$(( $(wc -l < "${REGIONS}") - 1 ))"
N_RS="$(wc -l < "${LEADVAR_RSID}")"
echo "Regions: ${N_REGIONS} (${N_RS} unique rsIDs), flank +/-${LEADVAR_FLANK} bp"
[[ "${N_REGIONS}" -gt 0 ]] || { echo "ERROR: no regions built" >&2; exit 1; }

# ------------------------------------------------------------------------------
# 2. Extraction helper. The 275 windows overlap, so both routes emit each
#    variant exactly once (--extract bed1 de-duplicates; the ID route sorts -u).
# ------------------------------------------------------------------------------
extract_one() {                 # extract_one <src_pfile> <out_pfile> [chrom]
    local src="$1" out="$2" chrom="${3:-}"
    local ids

    if [[ "${EXTRACT_METHOD}" == "bed1" ]]; then
        "${PLINK2}" --pfile "${src}" --extract bed1 "${REGIONS_BED1}" \
                    --make-pgen --threads "${THREADS}" --out "${out}"
    else
        ids="${QC_DIR}/$(basename "${out}").extract_IDs.txt"
        # Windows bucketed per chromosome: the inner loop tests that
        # chromosome's ~12 intervals, not all 275.
        awk '
            BEGIN {FS="\t"}
            FNR==NR {
                if (FNR==1) next
                c = $1; sub(/^chr/, "", c)
                k = ++n[c]; lo[c, k] = $2 + 0; hi[c, k] = $3 + 0; next
            }
            /^#/ {next}
            {
                c = $1; sub(/^chr/, "", c)
                if (!(c in n)) next
                pos = $2 + 0
                for (k = 1; k <= n[c]; k++)
                    if (pos >= lo[c, k] && pos <= hi[c, k]) { print $3; break }
            }
        ' "${REGIONS}" "${src}.pvar" | sort -u > "${ids}"

        if [[ ! -s "${ids}" ]]; then
            echo "  ${chrom:-all}: no variant inside a lead-variant window; skipped"
            return 0
        fi
        "${PLINK2}" --pfile "${src}" --extract "${ids}" \
                    --make-pgen --threads "${THREADS}" --out "${out}"
    fi
}

if [[ "${LAYOUT}" == "merged" ]]; then
    extract_one "${SRC_MERGED}" "${OUT_PREFIX}"
else
    MERGE_LIST="${OUT_DIR}/leadvar_flank500k.pmerge_list.txt"
    : > "${MERGE_LIST}"
    for i in $(seq 1 22); do
        SRC="${SRC_PERCHR_TEMPLATE//\{chrom\}/${i}}"
        OUT="${TMP_DIR}/GTEx_v9_N107.chr${i}.leadvar_flank500k"
        echo "chr${i}"
        extract_one "${SRC}" "${OUT}" "chr${i}"
        have_pfile "${OUT}" && echo "${OUT}" >> "${MERGE_LIST}"
    done

    [[ -s "${MERGE_LIST}" ]] || { echo "ERROR: nothing to merge" >&2; exit 1; }
    FIRST="$(head -1 "${MERGE_LIST}")"
    tail -n +2 "${MERGE_LIST}" > "${MERGE_LIST}.rest"

    if [[ -s "${MERGE_LIST}.rest" ]]; then
        "${PLINK2}" --pfile "${FIRST}" --pmerge-list "${MERGE_LIST}.rest" \
                    --make-pgen --threads "${N_PARALLEL}" --out "${OUT_PREFIX}"
    else
        "${PLINK2}" --pfile "${FIRST}" --make-pgen \
                    --threads "${N_PARALLEL}" --out "${OUT_PREFIX}"
    fi
fi

# ------------------------------------------------------------------------------
# 3. Variant IDs. GTEx already carries rsID;chrN_pos_ref_alt, so only bare "."
#    IDs are filled in; the ";" test leaves existing IDs alone and makes a
#    re-run idempotent.
# ------------------------------------------------------------------------------
cp "${OUT_PREFIX}.pvar" "${OUT_PREFIX}.pvar.orig"
awk '
    BEGIN {FS=OFS="\t"}
    /^#/ {print; next}
    {
        if ($3 == "." || $3 == "") $3 = ".;" $1 "_" $2 "_" $4 "_" $5
        print
    }
' "${OUT_PREFIX}.pvar.orig" > "${OUT_PREFIX}.pvar"

# ------------------------------------------------------------------------------
# 4. ALT-coded .traw, matching GTEx_v9_N107.chr{N}.ALT.traw.
# ------------------------------------------------------------------------------
ALT_FILE="${QC_DIR}/leadvar_flank500k.ALT_allele.txt"
awk 'BEGIN {FS=OFS="\t"} !/^#/ {print $3,$5}' "${OUT_PREFIX}.pvar" > "${ALT_FILE}"

"${PLINK2}" --pfile "${OUT_PREFIX}" --export Av --export-allele "${ALT_FILE}" \
            --threads "${THREADS}" --out "${OUT_PREFIX}"

# ------------------------------------------------------------------------------
# 5. QC. Lead variants are matched on the rsID part, i.e. before the first ";".
# ------------------------------------------------------------------------------
awk '!/^#/ {split($3, a, ";"); print a[1]}' "${OUT_PREFIX}.pvar" | sort -u \
    > "${QC_DIR}/leadvar_flank500k.extracted_rsIDs.txt"
comm -23 "${LEADVAR_RSID}" "${QC_DIR}/leadvar_flank500k.extracted_rsIDs.txt" \
    > "${QC_DIR}/CRC_leadvar_absent_after_QC.txt"

awk '
    BEGIN {FS=OFS="\t"; print "CHR","POS","ID","REF","ALT","variant_key"}
    !/^#/ {print $1,$2,$3,$4,$5,$1":"$2":"$4":"$5}
' "${OUT_PREFIX}.pvar" > "${QC_DIR}/leadvar_flank500k.variant_key.tsv"

N_VAR="$(awk '!/^#/ {n++} END{print n+0}' "${OUT_PREFIX}.pvar")"
N_SAMPLE="$(awk '!/^#/ {n++} END{print n+0}' "${OUT_PREFIX}.psam")"
N_MISSING="$(wc -l < "${QC_DIR}/CRC_leadvar_absent_after_QC.txt")"

{
    echo "leadvar_table=${LEADVAR_CSV}"
    echo "flank_bp=${LEADVAR_FLANK}"
    echo "n_regions=${N_REGIONS}"
    echo "n_lead_variants=${N_RS}"
    echo "n_lead_variants_absent_after_QC=${N_MISSING}"
    echo "source_layout=${LAYOUT}"
    echo "source_pfile=$([[ "${LAYOUT}" == "merged" ]] && echo "${SRC_MERGED}" || echo "${SRC_PERCHR_TEMPLATE}")"
    echo "extract_method=${EXTRACT_METHOD}"
    echo "n_variants_in_windows=${N_VAR}"
    echo "n_samples=${N_SAMPLE}"
    echo "pgen_prefix=${OUT_PREFIX}"
    echo "traw=${OUT_PREFIX}.traw"
    echo "variant_id_format=rsID;chrN_pos_ref_alt"
} > "${QC_DIR}/leadvar_flank500k.summary.txt"

if [[ "${LAYOUT}" == "perchr" && "${KEEP_PERCHR}" -eq 0 ]]; then
    rm -f "${TMP_DIR}"/GTEx_v9_N107.chr*.leadvar_flank500k.{pgen,pvar,psam,log}
    rmdir "${TMP_DIR}" 2>/dev/null || true
fi

echo
echo "variants in all windows       = ${N_VAR}"
echo "samples                       = ${N_SAMPLE}"
echo "lead variants absent after QC = ${N_MISSING}/${N_RS}"
echo "pgen prefix                   = ${OUT_PREFIX}"
echo "DONE"
