# 05_enrichment · Cross-trait association and pathway enrichment

Run all commands from the top directory of the repository.

## Inputs

| Path | Content |
|---|---|
| `01_gwas/results/GOUT_*.txt` | Output of 01_gwas |
| `03_pleio/results/pleio/` | PLEIO results, annotated lead SNPs and the lead SNP table |
| `05_enrichment/reference/` | Enrichr library files, downloaded by step 3 if absent. For step 1 only: `ENSGv110.coding.genes.txt` from the [FUMA download page](https://fuma.ctglab.nl/downloadPage) (MAGMA gene boundaries, Ensembl v110) |
| `05_enrichment/coding_background_genes.txt` | 19,344 autosomal protein-coding genes, included in this repository |

## Steps

| Script | Purpose | Figures |
|---|---|---|
| `1_coding_background.py` | Rebuilds `coding_background_genes.txt`, the background of the sensitivity analysis (optional) | |
| `2_fig2B_2E_cross_trait.py` | Cross-trait association by filter group, and KEGG for cross-trait and single-trait genes | 2B, 2E |
| `3_all_lead_enrichment.py` | KEGG and GO for genes of all lead SNPs, with filter-group composition (Tables S21, S23) | |
| `4_stratified_comparison.R` | Mantel–Haenszel comparison of O-dominant lead SNPs between gout-CKD and gout-CAD (Table S20) | |

~~~bash
python3 05_enrichment/1_coding_background.py                   # optional, the list is included
python3 05_enrichment/2_fig2B_2E_cross_trait.py --no-enrichr   # local part only
python3 05_enrichment/2_fig2B_2E_cross_trait.py                # also submits gene lists to Enrichr
python3 05_enrichment/3_all_lead_enrichment.py
python3 05_enrichment/3_all_lead_enrichment.py --coding-background
Rscript 05_enrichment/4_stratified_comparison.R                # after step 2
~~~

Results are written to `05_enrichment/results/`.

## Notes

- **Online access:** step 2 uploads gene lists to [Enrichr](https://maayanlab.cloud/Enrichr/) unless `--no-enrichr` is given. Step 3 only downloads the public library files.
- **Cross-trait:** P < 0.05 in both the gout and the disease GWAS. All other lead SNPs are single-trait. The Bonferroni threshold is 0.05 divided by the number of lead SNPs of the pair.
- **Test:** one-sided Fisher's exact test with BH adjustment, KEGG_2026 and GO_Biological_Process_2026. The default background is 20,000 genes. The sensitivity analysis uses the 19,344 unique symbols of autosomal protein-coding genes in the FUMA gene reference (Ensembl v110, GRCh37). Lead-SNP genes and gene sets are restricted to that background.
- **Stratified comparison:** O-dominant lead SNPs are stratified by disease −log10 P (< 15, 15 to < 30, ≥ 30). The common odds ratio is the Mantel–Haenszel estimate, and P is from the exact conditional test.
- **Step 3** was written from the Methods and computes the Enrichr statistics locally.
