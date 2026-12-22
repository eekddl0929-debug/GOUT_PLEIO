# 06_figures · Figure panels

Run all commands from the top directory of the repository. The scripts draw individual panels. Figure 1A–B and the final page layout were assembled separately.

## Inputs

| Path | Content |
|---|---|
| `02_mr/results/` | Forward and reverse MR results |
| `03_pleio/results/ldsc/` | Genetic correlations (2A, S4A) |
| `04_coloc/results/` | Colocalization results and instrument overlap (3A, 3B, S6, S7) |
| `05_enrichment/results/cross_trait/KEGG_cross_vs_single.csv` | Written when step 2 of 05_enrichment runs with Enrichr access (2E) |
| `01_gwas/results/GOUT_*.txt` | Gout GWAS (1C, S5) |
| `03_pleio/work/processed/` | Processed summary statistics (3B) |
| `03_pleio/results/pleio/` | PLEIO results and the lead SNP table from `03_pleio/leads.py` (2B–D, S4B–D, S5) |
| `06_figures/reference/1000G.EUR.QC.{7,11}.{bed,bim,fam}` | 1000 Genomes European panel (3B) |
| `06_figures/reference/gencode.v19.annotation.gtf.gz` | GENCODE v19 (3B) |

## Scripts

| Script | Panel | Source |
|---|---|---|
| `1_fig1c_qq.R` | 1C | Gout GWAS |
| `2_fig1d_forward_forest.R` | 1D, S2A | Forward MR |
| `3_fig1e_reverse_forest.R` | 1E, S3B | Reverse MR |
| `4_fig2a_ldsc.R` | 2A, S4A | LDSC |
| `5_fig2b_lead_table.R` | 2B, S4B | Lead SNP table |
| `6_fig2cd_concordance.R` | 2C–D, S4C–D | Lead SNP table |
| `7_fig2e_kegg.R` | 2E | KEGG enrichment |
| `8_fig3a_coloc.R` | 3A, S6, S7 | Colocalization, instrument overlap |
| `9_fig3b_regional.py`, started by `10_run_fig3b.sh` | 3B | Colocalization, summary statistics |
| `11_figs1a_forward_scatter.R` | S1A, S2B | Forward MR |
| `12_figs1b_leave_one_out.R` | S1B, S2C | Leave-one-out |
| `13_figs1c_exclusions.R` | S1C, S2D | Instrument exclusions |
| `14_figs3a_reverse_scatter.R` | S3A, S3C | Reverse MR |
| `15_figs5_manhattan.R` | S5 | GWAS and PLEIO results |

~~~bash
# Panels drawn from the analysis results
for s in 2_fig1d_forward_forest 3_fig1e_reverse_forest 4_fig2a_ldsc 5_fig2b_lead_table 6_fig2cd_concordance \
         7_fig2e_kegg 8_fig3a_coloc 11_figs1a_forward_scatter 12_figs1b_leave_one_out 13_figs1c_exclusions \
         14_figs3a_reverse_scatter; do
  Rscript 06_figures/$s.R
done
# Panels that need genome-wide data
Rscript 06_figures/1_fig1c_qq.R
Rscript 06_figures/15_figs5_manhattan.R
bash 06_figures/10_run_fig3b.sh --gtf 06_figures/reference/gencode.v19.annotation.gtf.gz
~~~

Panels are written to `06_figures/results/`, and the plotted values to `06_figures/results/plot_data/`. The scripts use the Arial font and Cairo graphics. Figure 3B needs PLINK 1.9 on the PATH.
