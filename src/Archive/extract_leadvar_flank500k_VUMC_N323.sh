#!/usr/bin/env bash
# ==============================================================================
# extract_leadvar_flank500k_VUMC_N323.sh
#
# Genotypes in +/-500 kb windows around the 275 combined CRC GWAS lead variants,
# for VUMC_N323, starting from the ALREADY MERGED chr1-22 pfile. Because the
# merged set exists, the per-chromosome extraction and --pmerge-list of the
# scTWAS STEP 14 collapse into a single plink2 --extract.
#
# Input  : CRC_238signals_plus_additional_EUR_MULTI_loci.csv (275 rows; quoted;
#          columns RSID,SNP,CHR,BP,P,...,Source)
#          ${SRC_PFILE}.{pgen,pvar,psam}
# Output : ${OUT_PREFIX}.{pgen,pvar,psam} + ALT-coded ${OUT_PREFIX}.traw
#
#   bash extract_leadvar_flank500k_VUMC_N323.sh
# ==============================================================================

set -euo pipefail

: "${PLINK2:=/data/l2_bioinfo1/liq17/biosoft/plink2}"
: "${THREADS:=8}"

SRC_PFILE="/data/l2_bioinfo1/liq17/CRC_proteins_2026/01_VUMC_colon_protein/processed/genotype/processed_merge_5vcfs_T339_E328/nodup/E323/dosage_pfile/chr1_22/CRC_Pro_v2_E323.chr1_22-merge"

LEADVAR_CSV="/data/l2_bioinfo1/liq17/Cancer_GWAS_SS/CRC_GWAS_SS/Metal_202608/GC_Final/processed/CRC_GWAS_Clumping/EUR_plus_MULTI_loci_20261025/CRC_238signals_plus_additional_EUR_MULTI_loci.csv"
LEADVAR_FLANK=500000

OUT_DIR="$(dirname "${SRC_PFILE}")/geno_for_CRC_leadvar_flank500k"
QC_DIR="${OUT_DIR}/qc"
OUT_PREFIX="${OUT_DIR}/CRC_Pro_v2_E323.chr1_22.leadvar_flank500k"

# bed1 = hand the intervals to plink2 (fast, preferred).
# ids  = pick variant IDs with awk, then --extract (the scTWAS STEP 14 route).
EXTRACT_METHOD="${EXTRACT_METHOD:-bed1}"

mkdir -p "${OUT_DIR}" "${QC_DIR}"
[[ -x "${PLINK2}"        ]] || { echo "ERROR: plink2 not executable: ${PLINK2}" >&2; exit 1; }
[[ -s "${LEADVAR_CSV}"   ]] || { echo "ERROR: missing lead-variant table"      >&2; exit 1; }
for ext in pgen pvar psam; do
    [[ -s "${SRC_PFILE}.${ext}" ]] || { echo "ERROR: missing ${SRC_PFILE}.${ext}" >&2; exit 1; }
done

# ------------------------------------------------------------------------------
# 1. Regions. START = max(1, BP - FLANK), END = BP + FLANK, 1-based inclusive.
#    Two files are written: an annotated one with a header for the record, and a
#    headerless 3-column copy for plink2 --extract bed1.
#    The chromosome code is matched to the source .pvar: this cohort's .pvar may
#    spell chromosomes 1-22 or chr1-chr22, so detect it rather than assume.
# ------------------------------------------------------------------------------
REGIONS="${QC_DIR}/CRC_leadvar_flank500k_regions.txt"
REGIONS_BED1="${QC_DIR}/CRC_leadvar_flank500k_regions.bed1"
LEADVAR_RSID="${QC_DIR}/CRC_leadvar_rsid.txt"

CHR_PREFIX="$(awk '!/^#/ {print ($1 ~ /^chr/) ? "chr" : ""; exit}' "${SRC_PFILE}.pvar")"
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
# 2. Extract. The 275 windows overlap, so a variant can sit in several of them;
#    both routes below emit each variant exactly once.
# ------------------------------------------------------------------------------
if [[ "${EXTRACT_METHOD}" == "bed1" ]]; then
    echo "Extracting with --extract bed1 (1-based, fully closed intervals)"
    "${PLINK2}" --pfile "${SRC_PFILE}" \
                --extract bed1 "${REGIONS_BED1}" \
                --make-pgen --threads "${THREADS}" --out "${OUT_PREFIX}"
else
    echo "Extracting by variant ID"
    EXTRACT_IDS="${QC_DIR}/leadvar_flank500k.extract_IDs.txt"
    # Windows are bucketed per chromosome, so the inner loop runs over that
    # chromosome's ~12 windows, not all 275.
    awk '
        BEGIN {FS="\t"}
        FNR==NR {
            if (FNR==1) next
            c = $1; sub(/^chr/, "", c)
            k = ++n[c]
            lo[c, k] = $2 + 0
            hi[c, k] = $3 + 0
            next
        }
        /^#/ {next}
        {
            c = $1; sub(/^chr/, "", c)
            if (!(c in n)) next
            pos = $2 + 0
            for (k = 1; k <= n[c]; k++)
                if (pos >= lo[c, k] && pos <= hi[c, k]) { print $3; break }
        }
    ' "${REGIONS}" "${SRC_PFILE}.pvar" | sort -u > "${EXTRACT_IDS}"

    echo "Variant IDs selected: $(wc -l < "${EXTRACT_IDS}")"
    "${PLINK2}" --pfile "${SRC_PFILE}" --extract "${EXTRACT_IDS}" \
                --make-pgen --threads "${THREADS}" --out "${OUT_PREFIX}"
fi

# ------------------------------------------------------------------------------
# 3. Variant IDs. This cohort already carries rsID;chr:pos:ref:alt, so the
#    rewrite only fills in bare "." IDs; the ";" test leaves existing IDs alone
#    and makes a re-run idempotent. Note the format differs from the scTWAS
#    cohorts (rsID;chr_pos_ref_alt, no "chr", underscores) -- anything joining
#    the two must split on ";" and normalise, not compare the strings.
# ------------------------------------------------------------------------------
cp "${OUT_PREFIX}.pvar" "${OUT_PREFIX}.pvar.orig"
awk '
    BEGIN {FS=OFS="\t"}
    /^#/ {print; next}
    {
        chr = $1; sub(/^chr/, "", chr)
        if ($3 == "." || $3 == "") $3 = "rs" "." ";chr" chr ":" $2 ":" $4 ":" $5
        print
    }
' "${OUT_PREFIX}.pvar.orig" > "${OUT_PREFIX}.pvar"

# ------------------------------------------------------------------------------
# 4. ALT-coded .traw, matching the per-chromosome CRC_Pro_v2_E323.chr{N}.GT.traw
#    the PWAS code already reads.
# ------------------------------------------------------------------------------
ALT_FILE="${QC_DIR}/leadvar_flank500k.ALT_allele.txt"
awk 'BEGIN {FS=OFS="\t"} !/^#/ {print $3,$5}' "${OUT_PREFIX}.pvar" > "${ALT_FILE}"

"${PLINK2}" --pfile "${OUT_PREFIX}" --export Av --export-allele "${ALT_FILE}" \
            --threads "${THREADS}" --out "${OUT_PREFIX}"

# ------------------------------------------------------------------------------
# 5. QC. Which of the 275 lead variants survived this cohort's genotype QC?
#    Compare the rsID part, i.e. everything before the first ";".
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
    echo "source_pfile=${SRC_PFILE}"
    echo "extract_method=${EXTRACT_METHOD}"
    echo "n_variants_in_windows=${N_VAR}"
    echo "n_samples=${N_SAMPLE}"
    echo "pgen_prefix=${OUT_PREFIX}"
    echo "traw=${OUT_PREFIX}.traw"
    echo "variant_id_format=rsID;chr:pos:ref:alt"
} > "${QC_DIR}/leadvar_flank500k.summary.txt"

echo
echo "variants in all windows       = ${N_VAR}"
echo "samples                       = ${N_SAMPLE}"
echo "lead variants absent after QC = ${N_MISSING}/${N_RS}"
echo "pgen prefix                   = ${OUT_PREFIX}"
echo "DONE"
