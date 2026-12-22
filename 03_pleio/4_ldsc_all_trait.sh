#!/bin/bash

# ==============================================================================
# 1. Paths
# ==============================================================================
ldsc_path="03_pleio/work/munge"
rg_path="03_pleio/results/ldsc"
ldsc_script_dir="03_pleio/tools/pleio/ldsc"
ref_ld_dir="03_pleio/reference/eur_w_ld_chr"

summary_file="${rg_path}/ldsc_all_to_all_rg_summary.txt"
mkdir -p "${rg_path}"

# ==============================================================================
# 2. Pairwise genetic correlations
# ==============================================================================
echo "----------------------------------------------------------------------"
echo " [LDSC] Estimating pairwise genetic correlations (rg)..."
echo "----------------------------------------------------------------------"

# Header of the summary file
printf "TRAIT1\tTRAIT2\tRG\tSE\tP\n" > "$summary_file"

munged_files=($(ls "${ldsc_path}"/*_munge.sumstats.gz 2>/dev/null))
num_files=${#munged_files[@]}

if [ "$num_files" -lt 2 ]; then
    echo " [ERROR] At least 2 sumstats.gz files are needed in ${ldsc_path}."
    exit 1
fi

echo " Analyzing all pairs of ${num_files} files."

count=0
for ((i=0; i<num_files; i++)); do
    file1="${munged_files[i]}"
    name1=$(basename "$file1" | sed 's/_munge.sumstats.gz//')

    for ((j=i+1; j<num_files; j++)); do
        file2="${munged_files[j]}"
        name2=$(basename "$file2" | sed 's/_munge.sumstats.gz//')

        pair_name="${name1}_vs_${name2}"
        output_prefix="${rg_path}/${pair_name}_rg"
        log_file="${output_prefix}.log"

        ((count++))
        echo "   [$count] Running: ${name1} vs ${name2}..."

        # Run LDSC rg
        python "${ldsc_script_dir}/ldsc.py" \
          --rg "${file1},${file2}" \
          --ref-ld-chr "${ref_ld_dir}/" \
          --w-ld-chr "${ref_ld_dir}/" \
          --out "$output_prefix" > /dev/null 2>&1

        # ==============================================================================
        # 3. Parse the log and add the result to the summary file
        # ==============================================================================
        if [ -f "$log_file" ]; then
            # 1) rg and SE from the Genetic Correlation line
            rg_line=$(grep "Genetic Correlation:" "$log_file")
            # 2) P value from the P line
            p_line=$(grep "^P:" "$log_file")

            if [ ! -z "$rg_line" ]; then
                rg_val=$(echo "$rg_line" | awk '{print $3}')
                se_val=$(echo "$rg_line" | awk '{print $4}' | tr -d '()')

                p_val=$(echo "$p_line" | awk '{print $2}')
                if [ -z "$p_val" ]; then
                    p_val=$(grep -A 2 "Genetic Correlation:" "$log_file" | tail -n 1 | awk '{print $NF}')
                fi

                # Write to the summary file
                printf "%s\t%s\t%s\t%s\t%s\n" "$name1" "$name2" "$rg_val" "$se_val" "$p_val" >> "$summary_file"
                echo "     Extracted -> rg: $rg_val, se: $se_val, p: $p_val"
            else
                printf "%s\t%s\tNA\tNA\tNA\n" "$name1" "$name2" >> "$summary_file"
                echo "     [WARN] No rg value found in the log."
            fi
        else
            printf "%s\t%s\tNA\tNA\tNA\n" "$name1" "$name2" >> "$summary_file"
            echo "     [ERROR] Log file not found."
        fi

    done
done

echo "----------------------------------------------------------------------"
echo " All pairwise rg analyses completed."
echo " Summary: $summary_file"
echo "----------------------------------------------------------------------"
