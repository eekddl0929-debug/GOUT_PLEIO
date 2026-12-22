#!/bin/bash
# Figure 3B. Run from the repository root in an environment with PLINK 1.9 and Python 3.
set -euo pipefail

LD_REF="06_figures/reference/1000G.EUR.QC.{chr}"
PLINK_BIN=$(command -v plink || command -v plink1.9 || true)
if [ -z "$PLINK_BIN" ]; then
    echo "PLINK 1.9 was not found on PATH." >&2
    exit 1
fi

for chrom in 7 11; do
    prefix="${LD_REF//\{chr\}/$chrom}"
    for ext in bed bim fam; do
        if [ ! -f "$prefix.$ext" ]; then
            echo "Missing LD reference file: $prefix.$ext" >&2
            exit 1
        fi
    done
done

python3 -c 'import numpy, pandas, matplotlib'
python3 06_figures/9_fig3b_regional.py \
    --ld-ref "$LD_REF" \
    --plink "$PLINK_BIN" \
    "$@"
