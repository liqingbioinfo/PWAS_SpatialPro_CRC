#!/usr/bin/env bash
# Runs smr --make-besd and smr --heidi for every task in a manifest written by smr_heidi_inputs.R.
# Mirrors GWAS_leadvar_run_SMR_HEIDI.sh. Only rows with smr_status = prepared are run.
#
# bash Omics_coloc_SMR/smr_heidi_run.sh --manifest <outdir>/smr_heidi_manifest_EUR.tsv [--smr_bin smr]
#
# Options (defaults match smr_heidi_inputs.R / the existing pipeline):
#   --smr_bin PATH (or env SMR_BIN; default: ACCRE smr 1.4.2 build, same as GWAS_leadvar_run_SMR_HEIDI.sh)
#   --thread_num 8  --peqtl_smr 5e-8  --peqtl_heidi 1.57e-3
#   --heidi_mtd 1  --heidi_min_m 3  --heidi_max_m 20  --ld_lower 0.05  --ld_upper 0.9
#   --maf 0.01  --diff_freq 0.20  --diff_freq_prop 0.05
#
# Outputs, written next to the manifest:
#   smr_heidi_run_status.tsv  one row per gene: gene_name, smr_status
#   smr_heidi_results.tsv     SMR/HEIDI rows for completed genes, with gene_name and smr_run_status

set -uo pipefail

declare -A opt=(
    [manifest]=""
    [smr_bin]="${SMR_BIN:-/data/l2_bioinfo1/liq17/biosoft/smr-1.4.2-linux-x86_64/smr}"
    [thread_num]=8
    [peqtl_smr]=5e-8
    [peqtl_heidi]=1.57e-3
    [heidi_mtd]=1
    [heidi_min_m]=3
    [heidi_max_m]=20
    [ld_lower]=0.05
    [ld_upper]=0.9
    [maf]=0.01
    [diff_freq]=0.20
    [diff_freq_prop]=0.05
)

while [[ $# -gt 0 ]]; do
    key="${1#--}"
    if [[ "$1" != --* || $# -lt 2 || -z "${opt[$key]+x}" ]]; then
        echo "Unknown or incomplete option: $1" >&2
        exit 2
    fi
    opt[$key]="$2"
    shift 2
done

manifest="${opt[manifest]}"
if [[ -z "$manifest" || ! -f "$manifest" ]]; then
    echo "Missing or unreadable --manifest" >&2
    exit 2
fi
outdir="$(dirname "$manifest")"
run_status="$outdir/smr_heidi_run_status.tsv"
results="$outdir/smr_heidi_results.tsv"
printf 'gene_name\tsmr_status\n' > "$run_status"
: > "$results"

# 1-based column index of a manifest column (empty if absent).
col_index() {
    awk -F'\t' -v name="$1" 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == name) { print i; exit } }' "$manifest"
}

i_gene=$(col_index gene_name)
i_status=$(col_index smr_status)
i_dir=$(col_index task_dir)
i_ma=$(col_index gwas_ma)
i_flist=$(col_index eqtl_flist)
i_target=$(col_index smr_target_snp)
i_wind=$(col_index cis_wind_kb)
for v in "$i_gene" "$i_status" "$i_dir" "$i_ma" "$i_flist" "$i_target" "$i_wind"; do
    if [[ -z "$v" ]]; then
        echo "Manifest is missing a required column (gene_name, smr_status, task_dir, gwas_ma, eqtl_flist, smr_target_snp, cis_wind_kb)" >&2
        exit 2
    fi
done

# Field n of the current manifest line (avoids tab-collapsing with IFS whitespace).
field() {
    awk -F'\t' -v c="$1" '{ print $c }' <<< "$line"
}

header_written=0
while IFS= read -r line; do
    gene=$(field "$i_gene")
    status=$(field "$i_status")
    if [[ "$status" != "prepared" ]]; then
        printf '%s\t%s\n' "$gene" "$status" >> "$run_status"
        continue
    fi

    task_dir=$(field "$i_dir")
    ma=$(field "$i_ma")
    flist=$(field "$i_flist")
    target=$(field "$i_target")
    wind=$(field "$i_wind")
    besd="$task_dir/beqtl"
    out="$task_dir/smr"
    smr_file="$out.smr"
    rm -f "$smr_file"

    echo "[make-besd] $gene" >&2
    if ! "${opt[smr_bin]}" --eqtl-flist "$flist" --make-besd --out "$besd" \
            > "$task_dir/smr_make_besd.log" 2>&1 < /dev/null; then
        printf '%s\tmake_besd_failed\n' "$gene" >> "$run_status"
        continue
    fi

    echo "[SMR] $gene target=$target" >&2
    if ! "${opt[smr_bin]}" \
            --bfile "$task_dir/LDref" \
            --gwas-summary "$ma" \
            --beqtl-summary "$besd" \
            --target-snp "$target" \
            --cis-wind "$wind" \
            --peqtl-smr "${opt[peqtl_smr]}" \
            --peqtl-heidi "${opt[peqtl_heidi]}" \
            --heidi-mtd "${opt[heidi_mtd]}" \
            --heidi-min-m "${opt[heidi_min_m]}" \
            --heidi-max-m "${opt[heidi_max_m]}" \
            --ld-lower-limit "${opt[ld_lower]}" \
            --ld-upper-limit "${opt[ld_upper]}" \
            --maf "${opt[maf]}" \
            --diff-freq "${opt[diff_freq]}" \
            --diff-freq-prop "${opt[diff_freq_prop]}" \
            --thread-num "${opt[thread_num]}" \
            --out "$out" \
            > "$task_dir/smr_heidi.log" 2>&1 < /dev/null; then
        printf '%s\tsmr_failed\n' "$gene" >> "$run_status"
        continue
    fi

    if [[ ! -s "$smr_file" ]]; then
        printf '%s\tno_smr_output\n' "$gene" >> "$run_status"
        continue
    fi

    printf '%s\tCOMPLETED\n' "$gene" >> "$run_status"
    if [[ $header_written -eq 0 ]]; then
        printf 'gene_name\tsmr_run_status\t%s\n' "$(head -1 "$smr_file")" >> "$results"
        header_written=1
    fi
    tail -n +2 "$smr_file" | awk -F'\t' -v g="$gene" 'BEGIN { OFS = "\t" } { print g, "COMPLETED", $0 }' >> "$results"
done < <(tail -n +2 "$manifest")

echo "Run status: $run_status" >&2
echo "Results:    $results" >&2
