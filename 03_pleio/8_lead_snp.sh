#!/bin/bash
set -uo pipefail

# ==============================================================================
# 1. Paths and pairs
# ==============================================================================
pleio_path="03_pleio/results/pleio"
ref_panel_base="03_pleio/reference/1000G.EUR.QC"
lead_dir="${pleio_path}/lead_snp"

# PLINK (set the PLINK variable if it is not on the PATH)
PLINK="${PLINK:-plink}"

# Four gout-disease pairs
targets=(
    "GOUT_no_UA_CAD"
    "GOUT_no_UA_CKD"
    "GOUT_with_UA_CAD"
    "GOUT_with_UA_CKD"
)

mkdir -p "$lead_dir"

# ==============================================================================
# 2. Checks
# ==============================================================================
if ! command -v "$PLINK" >/dev/null 2>&1; then
    echo "[ERROR] PLINK not found: $PLINK"
    exit 1
fi

for chr in {1..22}; do
    for ext in bed bim fam; do
        if [ ! -f "${ref_panel_base}.${chr}.${ext}" ]; then
            echo "[ERROR] Reference file not found: ${ref_panel_base}.${chr}.${ext}"
            exit 1
        fi
    done
done

echo "=== PLINK clumping of 4 gout-disease pairs ==="

# ==============================================================================
# 3. Clumping for each pair
# ==============================================================================
count=0

for folder_name in "${targets[@]}"; do

    folder_path="${pleio_path}/${folder_name}"
    target_input="${folder_path}/${folder_name}.txt.gz"

    if [ ! -f "$target_input" ]; then
        echo "[SKIP] Input file not found: $target_input"
        continue
    fi

    count=$((count + 1))
    echo "=================================================="
    echo "[$count] ${folder_name}"
    echo "INPUT: ${target_input}"

    merged_file="${folder_path}/${folder_name}.clumped"
    lead_file="${lead_dir}/lead_snp_${folder_name}.txt"

    # Remove earlier results
    rm -f "$merged_file" "$lead_file"

    # Temporary directory
    tmp_dir=$(mktemp -d "${folder_path}/.clump_tmp.XXXXXX") || exit 1
    clumped_files=()
    failed=0

    # --------------------------------------------------------------------------
    # 3-1. PLINK clumping by chromosome
    # --------------------------------------------------------------------------
    for chr in {1..22}; do
        echo "  Processing CHR ${chr}..."

        out_prefix="${tmp_dir}/temp_chr${chr}"

        if "$PLINK" \
            --bfile "${ref_panel_base}.${chr}" \
            --clump "$target_input" \
            --clump-snp-field SNP \
            --clump-field pleio_p \
            --clump-p1 5e-08 \
            --clump-p2 0.01 \
            --clump-r2 0.001 \
            --clump-kb 10000 \
            --threads 10 \
            --out "$out_prefix" \
            > "${out_prefix}.console.log" 2>&1; then

            if [ -s "${out_prefix}.clumped" ]; then
                clumped_files+=("${out_prefix}.clumped")
            fi
        else
            echo "[ERROR] ${folder_name}: CHR ${chr} failed"
            echo "LOG: ${out_prefix}.console.log"
            failed=1
            break
        fi
    done

    if [ "$failed" -eq 1 ]; then
        echo "[SKIP] Analysis failed. Logs kept in: $tmp_dir"
        continue
    fi

    # --------------------------------------------------------------------------
    # 3-2. Merge the chromosomes
    # --------------------------------------------------------------------------
    if [ "${#clumped_files[@]}" -eq 0 ]; then
        echo "[INFO] No significant clumps: ${folder_name}"
        rm -rf "$tmp_dir"
        continue
    fi

    awk '
        FNR==1 && $1=="CHR" {
            if (!header_printed++) print
            next
        }
        NF>=5 && $1~/^[0-9]+$/ && $4~/^[0-9]+$/ {
            print
        }
    ' "${clumped_files[@]}" > "$merged_file"

    # --------------------------------------------------------------------------
    # 3-3. Write the lead SNPs
    # --------------------------------------------------------------------------
    awk 'BEGIN {
        OFS="\t"
        print "CHR", "BP", "SNP"
    }
    NR>1 && NF>=5 && $1~/^[0-9]+$/ && $4~/^[0-9]+$/ {
        print $1, $4, $3
    }' "$merged_file" > "$lead_file"

    snp_count=$(awk 'END {print (NR>0 ? NR-1 : 0)}' "$lead_file")

    echo "[DONE] ${folder_name}"
    echo "Lead SNPs: ${snp_count}"
    echo "OUTPUT: ${lead_file}"

    rm -rf "$tmp_dir"
done

echo "=================================================="
echo "Clumping completed"
echo "Pairs processed: ${count}"
echo "Results: ${lead_dir}"
