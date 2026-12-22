#!/bin/bash
# ==============================================================================
# 1. Paths
# ==============================================================================
# Input directory with the manifests
manifest_dir="03_pleio/work/manifests"

# Output directory
output_dir="03_pleio/work/covariance"

# Reference LD scores and weights
ref_ld="03_pleio/reference/eur_w_ld_chr/"
w_ld="03_pleio/reference/eur_w_ld_chr/"

# Create the output directory
mkdir -p "$output_dir"

# ==============================================================================
# 2. Process each manifest that starts with GOUT_
# ==============================================================================
count=0
for input_file in "${manifest_dir}"/GOUT_*.txt; do

    # Skip if no file matches
    [ -e "$input_file" ] || continue

    # 1) File name (e.g. GOUT_with_UA_CAD.txt)
    filename=$(basename "$input_file")

    # 2) Pair name without the .txt suffix (e.g. GOUT_with_UA_CAD)
    file_key="${filename%.txt}"

    # 3) Output prefix (e.g. 03_pleio/work/covariance/GOUT_with_UA_CAD)
    # Each pair has its own prefix, so files are not overwritten
    current_out="${output_dir}/${file_key}"

    ((count++))
    echo "----------------------------------------------------------------------"
    echo " [$count] Processing file: $filename"
    echo " INPUT  : $input_file"
    echo " OUTPUT : $current_out"
    echo "----------------------------------------------------------------------"

    # ==============================================================================
    # 3. Run the PLEIO preprocessing script
    # ==============================================================================
    python 03_pleio/tools/pleio/ldsc_preprocess.py \
      --input "$input_file" \
      --ref-ld-chr "$ref_ld" \
      --w-ld-chr "$w_ld" \
      --out "$current_out"

    # Print a warning on errors and continue with the next file
    if [ $? -ne 0 ]; then
        echo " [WARN] An error occurred for $filename. Continuing with the next file."
    fi

done
