# 05_enrichment · Cross-trait association and pathway enrichment

Run all commands from the top directory of the repository.

## Inputs

| Path | Content |
|---|---|
| `01_gwas/results/GOUT_*.txt` | Output of 01_gwas |
| `03_pleio/results/pleio/` | PLEIO results, annotated lead SNPs and the lead SNP table |
| `05_enrichment/reference/` | Enrichr library files, downloaded by step 3 if absent |

## Steps

| Script | Purpose | Figures |
|---|---|---|
| `1_go_preprocess.R` | Protein-coding genes covered by PLEIO input SNPs (background for the sensitivity analysis) | |
| `2_fig2B_2E_cross_trait.py` | Cross-trait association by filter group, and KEGG for cross-trait and single-trait genes | 2B, 2E |
| `3_all_lead_enrichment.py` | KEGG and GO for genes of all lead SNPs, with filter-group composition | |

~~~bash
Rscript 05_enrichment/1_go_preprocess.R
python3 05_enrichment/2_fig2B_2E_cross_trait.py --no-enrichr   # local part only
python3 05_enrichment/2_fig2B_2E_cross_trait.py                # also submits gene lists to Enrichr
python3 05_enrichment/3_all_lead_enrichment.py
python3 05_enrichment/3_all_lead_enrichment.py --coding-background
~~~

Results are written to `05_enrichment/results/`.

## Notes

- **Online access:** step 1 queries the Ensembl GRCh37 REST service and caches the replies in `05_enrichment/work/`. Step 2 uploads gene lists to [Enrichr](https://maayanlab.cloud/Enrichr/) unless `--no-enrichr` is given. Step 3 only downloads the public library files.
- **Cross-trait:** P < 0.05 in both the gout and the disease GWAS. All other lead SNPs are single-trait. The Bonferroni threshold is 0.05 divided by the number of lead SNPs of the pair.
- **Test:** one-sided Fisher's exact test with BH adjustment, KEGG_2026 and GO_Biological_Process_2026. The default background is 20,000 genes. The published sensitivity analysis uses 18,580 protein-coding genes, and step 1 warns if the number differs.
- **Step 3** was written from the Methods and computes the Enrichr statistics locally.
