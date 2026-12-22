#!/bin/bash

hg19_path="02_mr/data/mvp"
output_path="03_pleio/work/processed"
mkdir -p "$output_path"

# Files to process: "input path | output path"
file_mappings=(
    "${hg19_path}/hg19_CKD.tsv|${output_path}/CKD_processed.txt"
    "${hg19_path}/hg19_CAD.tsv|${output_path}/CAD_processed.txt"
)

echo " Processing the MVP .tsv files..."

for mapping in "${file_mappings[@]}"; do
    # Split the mapping into input and output paths
    infile=$(echo "$mapping" | cut -d'|' -f1)
    outfile=$(echo "$mapping" | cut -d'|' -f2)

    if [ ! -f "$infile" ]; then
        echo " File not found, skipped: $infile"
        continue
    fi

    echo " Processing: $(basename "$infile") -> $outfile"

    # Read "$infile" and write the common format
    awk -F'\t' 'BEGIN {
        OFS="\t";
        OFMT = "%.17g"
        number = "^[+-]?([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][+-]?[0-9]+)?$"
    }
    { sub(/\r$/, "") }
    NR == 1 {
        # 1. Print the output header
        print "CHR", "BP", "SNP", "N", "A1", "A2", "P", "BETA", "SE", "Z"

        # 2. Store the column index of each name in c
        for (i = 1; i <= NF; i++) {
            c[$i] = i
        }
        if (!("se" in c) && ("standard_error" in c)) c["se"] = c["standard_error"]
        nreq = split("chromosome base_pair_location rsid other_allele effect_allele p_value beta se",req," ")
        for (j=1; j<=nreq; j++) if (!(req[j] in c)) {
            print "Missing column: " req[j] > "/dev/stderr"
            exit 1
        }
        if (!("n" in c) && FILENAME !~ /hg19_CAD\.tsv$/) {
            print "Missing column: n" > "/dev/stderr"
            exit 1
        }
        next # header done
    }
    {
        # 3. Extract the columns by name
        chr  = $c["chromosome"]
        bp   = $c["base_pair_location"]
        snp  = $c["rsid"]
        n    = $c["n"]
        if (FILENAME ~ /hg19_CAD\.tsv$/) n = 417274
        a1   = $c["other_allele"]
        a2   = $c["effect_allele"]
        p    = $c["p_value"]
        beta = $(c["beta"])
        se   = $(c["se"])
        if (beta !~ number || se !~ number || se + 0 <= 0) next
        beta = -1 * beta  # A1 is the MVP other allele.

        # Skip rows without a position or P value
        if (bp != "#NA" && bp != "" && p != "#NA" && p != "") {
            z = beta / se
            print chr, bp, snp, n, a1, a2, p, beta, se, z
        }
    }' "$infile" > "$outfile" || exit 1

done

echo " All files processed."
