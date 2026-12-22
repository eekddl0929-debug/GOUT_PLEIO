# 04_coloc · Colocalization

Run all commands from the top directory of the repository. All coordinates are GRCh37.

## Inputs

| Path | Content |
|---|---|
| `03_pleio/results/pleio/lead_snp/final/PLEIO_Lead_LeadSNPs.csv` | PLEIO lead SNPs, written by `03_pleio/leads.py` |
| `01_gwas/results/GOUT_*.txt`, `02_mr/data/mvp/hg19_{CKD,CAD}.tsv` | Summary statistics, read by `regions.py` |
| `04_coloc/data/input_regions_v2/` | Written by `04_coloc/regions.py` |
| `02_mr/results/GOUT_*/iv_annotation/`, `02_mr/results/reverse_IV_selection/` | MR instruments |
| `04_coloc/reference/1000G.EUR.QC.{1..22}.{bed,bim,fam}` | 1000 Genomes European panel |
| `04_coloc/tools/plink` | PLINK 1.9, or `plink` on the PATH |

## Steps

| Script | Purpose | Output in `04_coloc/results/` |
|---|---|---|
| `regions.py` | Summary statistics around the PLEIO lead SNPs. Run before step 1 | `04_coloc/data/input_regions_v2/` |
| `1_prepare.py` | Windows, allele harmonization, LD between windows | `04_coloc/work/<width>kb/` |
| `2_coloc_abf.R` | coloc.abf, locus grouping, prior sensitivity | `<width>kb/coloc/main/` |
| `3_iv_mapping.R` | Overlap of windows with forward and reverse instruments | `500kb/iv_mapping/` |
| `4_locus_fisher.R` | Fisher's exact tests between gout–CKD and gout–CAD | `locus_frequency_tests.csv` |

~~~bash
python3 04_coloc/regions.py
for kb in 500 250; do
  export COLOC_KB=$kb
  python3 04_coloc/1_prepare.py
  Rscript 04_coloc/2_coloc_abf.R
done
export COLOC_KB=500
Rscript 04_coloc/3_iv_mapping.R
Rscript 04_coloc/4_locus_fisher.R
~~~

`COLOC_KB` is the half-width of the windows: 500 for the main analysis and 250 for the sensitivity analysis. Existing results are not overwritten. Step 4 needs the results of both widths.

## Definitions

- **Windows:** centered on the PLEIO lead SNPs. Lead SNPs within 10 kb share one window, centered on the one with the largest PLEIO statistic.
- **Harmonization:** SNPs are matched by rsID and position. Palindromic SNPs are excluded if an allele frequency is missing, MAF is ≥ 0.42 in either GWAS or aligned frequencies differ by more than 0.20. Windows with fewer than 10 SNPs are excluded.
- **Priors:** p1 = p2 = 1 × 10⁻⁴ and p12 = 5 × 10⁻⁶. Sensitivity values of p12 are 1 × 10⁻⁶, 1 × 10⁻⁵, 2 × 10⁻⁵ and 5 × 10⁻⁵. `Min_p12_H4_ge_0.8` is the smallest p12 in this range, in steps of 1 × 10⁻⁷, with PP.H4 ≥ 0.80.
- **Loci:** windows whose lowest-gout-P SNPs are identical or have r² ≥ 0.80 form one locus. The window with the highest PP.H4 represents it.
- **Classification:** PP.H4 ≥ 0.80 is `Shared (strong)`, 0.50 ≤ PP.H4 < 0.80 is `Shared (moderate)`, PP.H3 ≥ 0.80 is `Distinct`, and all others are `Inconclusive`. The same rule applies to both window sizes.
- **Instrument overlap:** `Exact SNP` means that an instrument is itself a PLEIO lead SNP of the window, and `Region overlap` that it lies elsewhere in the window.
