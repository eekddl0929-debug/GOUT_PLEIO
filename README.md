# Shared genetic architecture of gout with kidney and cardiovascular diseases

Analysis code for "Shared genetic architecture linking gout with kidney and cardiovascular diseases revealed by Mendelian randomization and pleiotropy analysis".

Two UK Biobank gout GWASs are analyzed with Million Veteran Program (MVP) summary statistics for chronic kidney disease (CKD), coronary artery disease (CAD), valvular heart disease (VHD), heart failure (HF) and cardiac arrhythmia (CA).

| Gout GWAS | Name in the code | Controls with asymptomatic hyperuricemia | Cases | Controls | Total |
|---|---|---|---:|---:|---:|
| GWAS 1 (main) | `GOUT_with_UA` | Included | 11,245 | 391,603 | 402,848 |
| GWAS 2 (sensitivity) | `GOUT_no_UA` | Excluded, as are controls without a urate measurement | 11,245 | 327,987 | 339,232 |

## Directories

Each directory has one README with its inputs, commands and outputs.

| Directory | Analysis | Paper |
|---|---|---|
| [01_gwas](01_gwas/README.md) | UK Biobank phenotypes, quality control, SAIGE, clumping | Figure 1B |
| [02_mr](02_mr/README.md) | Bidirectional Mendelian randomization and sensitivity analyses | Figures 1D–E, S1–S3 |
| [03_pleio](03_pleio/README.md) | LDSC, PLEIO and lead SNPs | Figures 2A–D, S4, S5 |
| [04_coloc](04_coloc/README.md) | Colocalization and overlap with MR instruments | Figures 3A–B, S6, S7 |
| [05_enrichment](05_enrichment/README.md) | Cross-trait association, KEGG and GO enrichment | Figures 2B, 2E |
| [06_figures](06_figures/README.md) | Figure panels | Figures 1–3, S1–S7 |

## Paths

**Run every command from the top directory of this repository.** Every path in the code starts with the name of a directory above. For example, `01_gwas/results/GOUT_with_UA.txt` is written by `01_gwas` and read by the later steps. Files that are not produced by this code go into the directory of the script that reads them:

| Folder | Content |
|---|---|
| `<directory>/data/` | Input data |
| `<directory>/reference/` | Reference panels and annotation |
| `<directory>/tools/` | External programs |
| `<directory>/work/` | Intermediate files |
| `<directory>/results/` | Results |

These five folders are excluded from version control. The 1000 Genomes panel is read by four directories, so symbolic links can be used instead of copies.

## Order of the analysis

~~~bash
# 1. Gout GWAS (see 01_gwas/README.md)
# 2. MR
Rscript 02_mr/1_lift_over.R
for g in GOUT_with_UA GOUT_no_UA; do
  GOUT=$g Rscript 02_mr/2_forward_mr.R
  GOUT=$g Rscript 02_mr/3_steiger_sensitivity.R
done
python3 03_pleio/annotate.py iv --reference "$REF"
for g in GOUT_with_UA GOUT_no_UA; do GOUT=$g Rscript 02_mr/4_mr_raps_vs_ivw.R; done
Rscript 02_mr/5_forward_results.R
for s in 6_reverse_mr_iv_selection 7_reverse_mr 8_reverse_mr_presso 9_reverse_mr_raps 10_reverse_sensitivity 11_reverse_results; do
  Rscript 02_mr/$s.R
done
# 3. LDSC and PLEIO: 03_pleio steps 1-8, then
python3 03_pleio/annotate.py pleio --reference "$REF"
python3 03_pleio/leads.py
# 4. Colocalization
python3 04_coloc/regions.py
# 04_coloc steps 1-2 for both window sizes, then steps 3-4
# 5. Enrichment: 05_enrichment steps 2-4 (step 1 is optional)
# 6. Figures: 06_figures
~~~

`REF` is a GRCh37 gene table (Ensembl release 116) described in [03_pleio](03_pleio/README.md).

## Software

| Software | Version | Used for |
|---|---|---|
| R | 4.4.3 (GWAS), 4.2.0 (MR, colocalization, figures) | |
| Python | 2.7.18 (LDSC), 3.8.10 (PLEIO and other scripts) | |
| SAIGE | 1.5.0 | GWAS |
| PLINK | 1.90b6.21, 2.00a5LM | Quality control, clumping, LD |
| TwoSampleMR, MR-PRESSO, mr.raps | 0.6.15, 1.0, 0.4.3 | MR |
| LDSC, PLEIO | 1.0.1, 2.0 | Genetic correlation, pleiotropy |
| coloc | 5.2.3 | Colocalization |
| FUMA | 1.8.2 | Urate gene sets (online), protein-coding gene reference |
| Enrichr | KEGG_2026, GO_Biological_Process_2026 | Enrichment |

Other R packages: data.table, tidyverse, ieugwasr, rtracklayer, GenomicRanges, IRanges, httr, jsonlite, ggplot2 (4.0 or newer), ggrepel, scales, png, R.utils. Python packages: pandas, numpy, scipy, matplotlib, requests.

## Data availability

No individual-level data or summary statistics are included. UK Biobank data require an approved application (this study: No. 170857). MVP summary statistics are available from dbGaP (phs002453) and the GWAS Catalog: GCST90476123 (CKD), GCST90475929 (CAD), GCST90475913 (VHD), GCST90477959 (HF) and GCST90475963 (CA).

## License

The code is released under the MIT License (see [LICENSE](LICENSE)). The license does not cover the data sources listed above.
