#!/bin/bash

# ==============================================================================
# 1. Paths
# ==============================================================================
# Input directory with the preprocessed files (metain, sg, ce)
ldsc_out_dir="03_pleio/work/covariance"

# Output directory for the PLEIO results
pleio_out_dir="03_pleio/results/pleio"

# PLEIO program
pleio_script="03_pleio/tools/pleio/pleio.py"

# Create the output directory
mkdir -p "$pleio_out_dir"

# ==============================================================================
# 2. Process each GOUT_* directory
# ==============================================================================
count=0

# The trailing / matches directories only
for folder_path in "${ldsc_out_dir}"/GOUT_*/; do

    # Skip if no directory matches
    [ -d "$folder_path" ] || continue

    # 1) Pair name (e.g. GOUT_with_UA_CAD)
    folder_name=$(basename "$folder_path")

    # 2) Check that the three required files exist
    # (metain.txt.gz, sg.txt.gz and ce.txt.gz)
    if [ ! -f "${folder_path}metain.txt.gz" ] || \
       [ ! -f "${folder_path}sg.txt.gz" ] || \
       [ ! -f "${folder_path}ce.txt.gz" ]; then
        echo "  [SKIP] Required files (metain, sg, ce) are missing in ${folder_name}."
        continue
    fi

    # 3) Output prefix (e.g. 03_pleio/results/pleio/GOUT_with_UA_CAD)
    current_out="${pleio_out_dir}/${folder_name}/${folder_name}"
    mkdir -p "${pleio_out_dir}/${folder_name}"

    ((count++))
    echo "----------------------------------------------------------------------"
    echo " [$count] Analyzing pair: $folder_name"
    echo " INPUT FOLDER : $folder_path"
    echo " OUTPUT PATH  : $current_out"
    echo "----------------------------------------------------------------------"

    # ==============================================================================
    # 3. Run PLEIO in parallel
    # ==============================================================================
    python "$pleio_script" \
      --metain "${folder_path}metain.txt.gz" \
      --sg "${folder_path}sg.txt.gz" \
      --ce "${folder_path}ce.txt.gz" \
      --nis 1000000 \
      --parallel \
      --ncores 20 \
      --create \
      --out "$current_out"

    # Report errors
    if [ $? -ne 0 ]; then
        echo " [ERROR] PLEIO failed for ${folder_name}. Continuing with the next pair."
    fi

done
