#!/bin/bash
# ==============================================================================
# 1. Paths
# ==============================================================================
input_data="03_pleio/work/processed"
output_dir="03_pleio/work/manifests"

# Create the manifest directory
mkdir -p "$output_dir"

echo " Writing one manifest for each gout-disease pair..."

# ==============================================================================
# 2. File, type and prevalences of each trait
# ==============================================================================
# Sample prevalences (cases/total): GWAS 2, GWAS 1, CKD, CAD 141465/417274. Population prevalences: 3%, 9%, 5%.
get_trait_info() {
    local key="$1"
    case "$key" in
        "GOUT_no_UA")    echo -e "${input_data}/GOUT_no_UA_processed.txt\tbinary\t0.0331\t0.03\tGOUT" ;;
        "GOUT_with_UA")  echo -e "${input_data}/GOUT_with_UA_processed.txt\tbinary\t0.0279\t0.03\tGOUT" ;;
        "CKD")           echo -e "${input_data}/CKD_processed.txt\tbinary\t0.1472\t0.09\tCKD" ;;
        "CAD")           echo -e "${input_data}/CAD_processed.txt\tbinary\t0.3390218417634456\t0.05\tCAD" ;;
        *)               echo -e "${input_data}/${key}_processed.txt\tbinary\t.\t.\t${key}" ;;
    esac
}

# ==============================================================================
# 3. Pairs to analyze
# ==============================================================================
targets=("GOUT_no_UA" "GOUT_with_UA")

traits=("CAD" "CKD")

# ==============================================================================
# 4. Write the manifests
# ==============================================================================
for target in "${targets[@]}"; do

    target_file="${input_data}/${target}_processed.txt"
    if [ ! -f "$target_file" ]; then
        echo "  Gout file not found, skipped: ${target}_processed.txt"
        continue
    fi

    target_line=$(get_trait_info "$target")

    for trait in "${traits[@]}"; do

		trait_file="${input_data}/${trait}_processed.txt"
        if [ -f "$trait_file" ]; then

            trait_line=$(get_trait_info "$trait")
            manifest_file="${output_dir}/${target}_${trait}.txt"

            # Header and two data rows
            printf "FILE\tTYPE\tSPREV\tPPREV\tNAME\n" > "$manifest_file"
            echo "$target_line" >> "$manifest_file"
            echo "$trait_line" >> "$manifest_file"

            echo "    Saved: ${target}_${trait}.txt"
			((count++))
		else
			echo " File not found: ${trait}_processed.txt"
        fi
    done
done
