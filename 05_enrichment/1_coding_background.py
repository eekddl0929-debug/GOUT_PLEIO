#!/usr/bin/env python3
"""Protein-coding background for the enrichment sensitivity analysis.

Reads the gene reference used by FUMA (GRCh37, Ensembl v110, protein-coding genes only) and writes the
unique symbols of autosomal genes to 05_enrichment/coding_background_genes.txt, which is part of this repository.
The step is needed only to rebuild that list.

Input: 05_enrichment/reference/ENSGv110.coding.genes.txt
       from https://fuma.ctglab.nl/downloadPage, "MAGMA gene boundaries Ensembl v110"
       columns without header: Ensembl ID, chromosome, start, end, strand, symbol

Run from the repository root:
  python3 05_enrichment/1_coding_background.py
"""
import argparse


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genes", default="05_enrichment/reference/ENSGv110.coding.genes.txt")
    ap.add_argument("--out", default="05_enrichment/coding_background_genes.txt")
    args = ap.parse_args()
    autosomes = {str(i) for i in range(1, 23)}
    with open(args.genes, encoding="utf-8") as f:
        rows = [line.split() for line in f if line.strip()]
    genes = sorted({r[5].upper() for r in rows if r[1] in autosomes})
    with open(args.out, "w", encoding="utf-8") as f:
        f.write("\n".join(genes) + "\n")
    print(f"{len(rows)} protein-coding genes, {len(genes)} unique autosomal symbols: {args.out}")


if __name__ == "__main__":
    main()
