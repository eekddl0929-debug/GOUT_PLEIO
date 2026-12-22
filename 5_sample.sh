#!/bin/bash
# Write the FID and IID lists for PLINK --keep from the SAIGE input files of both GWASs.
#   GOUT_with_UA (GWAS 1): controls with asymptomatic hyperuricemia included
#   GOUT_no_UA   (GWAS 2): controls with asymptomatic hyperuricemia or without a urate measurement excluded
# Run from the repository root: bash 01_gwas/5_sample.sh
set -e
mkdir -p 01_gwas/data/sample
DISEASES=("GOUT_with_UA" "GOUT_no_UA")

INPUT="01_gwas/data/saige_input"
OUTPUT="01_gwas/data/sample"

for DIS in "${DISEASES[@]}"; do
    FILE="${INPUT}/SAIGE_${DIS}.txt"

    if [ ! -s "$FILE" ]; then
        echo "[${DIS}] File not found: ${FILE} (run 4_saige_input.sh first)" >&2
        exit 1
    fi

    # Skip the header and print FID and IID in PLINK order
    awk 'NR > 1 {print $2, $1}' "$FILE" > "${OUTPUT}/${DIS}_samples.txt"
    echo "[${DIS}] Saved: $(wc -l < "${OUTPUT}/${DIS}_samples.txt") participants"
done

# GWAS 2 is GWAS 1 without some controls, so all of its participants must be in GWAS 1
EXTRA=$(awk 'FNR==NR {id[$2]; next} !($2 in id)' \
    "${OUTPUT}/GOUT_with_UA_samples.txt" "${OUTPUT}/GOUT_no_UA_samples.txt" | wc -l)
if [ "$EXTRA" -ne 0 ]; then
    echo "${EXTRA} participants of GOUT_no_UA are not in GOUT_with_UA." >&2
    exit 1
fi
