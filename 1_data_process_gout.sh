#!/bin/bash

# ============================================================
# 1. Input and output paths
# ============================================================
input_path="01_gwas/results"
output_path="03_pleio/work/processed"
mkdir -p "$output_path"

# ============================================================
# 2. Input and output files
# ============================================================
file_mappings=(
    "${input_path}/GOUT_no_UA.txt|${output_path}/GOUT_no_UA_processed.txt"
    "${input_path}/GOUT_with_UA.txt|${output_path}/GOUT_with_UA_processed.txt"
)

echo "=== Processing the SAIGE GWAS files ==="

# ============================================================
# 3. Convert the GWAS files
# ============================================================
for mapping in "${file_mappings[@]}"; do
    IFS='|' read -r infile outfile <<< "$mapping"

    if [ ! -f "$infile" ]; then
        echo "[SKIP] File not found: $infile"
        continue
    fi

    echo "[PROCESS] $(basename "$infile") -> $outfile"

    awk -F'\t' '
    BEGIN {
        OFS = "\t"
        OFMT = "%.17g"
        number = "^[+-]?([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][+-]?[0-9]+)?$"
    }
    { sub(/\r$/, "") }
    NR == 1 {
        for (i = 1; i <= NF; i++) {
            gsub(/\r/, "", $i)
            c[$i] = i
        }

        required = "CHR POS MarkerID Allele1 Allele2 N_case N_ctrl p.value BETA SE"
        n_required = split(required, req, " ")

        for (i = 1; i <= n_required; i++) {
            if (!(req[i] in c)) {
                print "[ERROR] Missing column: " req[i] > "/dev/stderr"
                exit 1
            }
        }

        print "CHR", "BP", "SNP", "N", "A1", "A2", "P", "BETA", "SE", "Z"
        next
    }
    {
        chr  = $(c["CHR"])
        bp   = $(c["POS"])
        snp  = $(c["MarkerID"])
        n    = $(c["N_case"]) + $(c["N_ctrl"])
        a1   = $(c["Allele2"])
        a2   = $(c["Allele1"])
        p    = $(c["p.value"])
        beta = $(c["BETA"])
        se   = $(c["SE"])
        if (beta !~ number || se !~ number || se + 0 <= 0) next

        if (bp != "" && bp != "NA" && bp != "#NA" &&
            snp != "" && snp != "NA" &&
            p != "" && p != "NA" && p != "#NA") {
            z = beta / se
            print chr, bp, snp, n, a1, a2, p, beta, se, z
        }
    }' "$infile" > "$outfile"

    if [ $? -ne 0 ]; then
        echo "[ERROR] Conversion failed: $infile"
        rm -f "$outfile"
        continue
    fi

    echo "[DONE] $(basename "$outfile")"
    echo "       SNP count: $(($(wc -l < "$outfile") - 1))"
done

echo "=== All GWAS files processed ==="
