#!/bin/bash

input_data_dir="03_pleio/work/processed"
ldsc_path="03_pleio/work/munge"

ldsc_script_dir="03_pleio/tools/pleio/ldsc"
hm3_snplist="03_pleio/reference/eur_w_ld_chr/w_hm3.snplist"

mkdir -p "${ldsc_path}"

echo " Running munge_sumstats with HapMap3 SNPs..."

for file_path in "${input_data_dir}"/*_processed.txt; do
    [ -f "$file_path" ] || continue
    filename=$(basename "$file_path")
    [ "$filename" == "manifest.txt" ] && continue

    disease_key="${filename%.txt}"

    echo "   Munging: ${disease_key}..."

    # --merge-alleles drops variants that do not match the HapMap3 alleles
    python "${ldsc_script_dir}/munge_sumstats.py" \
      --sumstats "$file_path" \
      --N-col N \
      --signed-sumstats BETA,0 \
      --merge-alleles "$hm3_snplist" \
      --out "${ldsc_path}/${disease_key}_munge" > "${ldsc_path}/${disease_key}_munge.console.log" 2>&1

done

echo " munge_sumstats completed."
