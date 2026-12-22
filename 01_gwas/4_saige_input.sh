#!/bin/bash
# Combine the phenotype and covariate files from 3_data_preprocess.R into the SAIGE input file of each GWAS.
#   GOUT_with_UA (GWAS 1): controls with asymptomatic hyperuricemia included
#   GOUT_no_UA   (GWAS 2): controls with asymptomatic hyperuricemia or without a urate measurement excluded
# Run from the repository root: bash 01_gwas/4_saige_input.sh
set -e
mkdir -p 01_gwas/data/saige_input
DISEASES=("GOUT_with_UA" "GOUT_no_UA")

for DIS in "${DISEASES[@]}"; do
    PHENO="01_gwas/data/pheno/${DIS}.txt"
    COVAR="01_gwas/data/covar/${DIS}.txt"
    OUTPUT="01_gwas/data/saige_input/SAIGE_${DIS}.txt"

    for FILE in "$PHENO" "$COVAR"; do
        if [ ! -s "$FILE" ]; then
            echo "[${DIS}] File not found: ${FILE} (run 3_data_preprocess.R first)" >&2
            exit 1
        fi
    done

    echo "Processing ${DIS}..."

    # awk steps:
    # - Store the covariates (Age to the last column) from COVAR without $1 (FID) and $2 (IID)
    # - For each IID of PHENO found in COVAR, print IID, FID, status and the stored covariates
    awk -v OFS="\t" '
    FNR==NR {
        # First file (covariates)
        # Clear $1 and $2, then store the rest of the line
        id=$2; $1=""; $2="";
        # Remove the leading blanks left by the cleared columns
        sub(/^[ \t]+/, "", $0);
        line[id]=$0;
        next
    }
    {
        # Second file (phenotype)
        # Print participants whose IID ($2) is in the covariate file
        if ($2 in line) {
            # Output order: IID, FID, status, covariates
            print $2, $1, $3, line[$2]
        }
    }' "$COVAR" "$PHENO" > "$OUTPUT"

    # Check that every participant in the phenotype file was matched to covariates
    if [ "$(wc -l < "$PHENO")" -ne "$(wc -l < "$OUTPUT")" ]; then
        echo "[${DIS}] The phenotype and SAIGE input files have different numbers of participants." >&2
        exit 1
    fi

    awk -v d="$DIS" 'NR > 1 {n[$3]++} END {printf "[%s] %d cases, %d controls\n", d, n[1], n[0]}' "$OUTPUT"
    echo "Finished: ${OUTPUT}"
done
