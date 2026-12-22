# 02_mr · Bidirectional Mendelian randomization

Run all commands from the top directory of the repository. The MVP file name for valvular heart disease is HVD. Results use VHD.

## Inputs

| Path | Content |
|---|---|
| `01_gwas/results/GOUT_*.txt`, `01_gwas/results/lead_snp/` | Output of 01_gwas |
| `02_mr/data/mvp_hg38/CKD/CKD_beta.tsv.gz` | MVP CKD, GRCh38 |
| `02_mr/data/mvp_hg38/CVD/{CAD,CA,HVD,Heart_failure}_beta.tsv.gz` | MVP cardiovascular diseases, GRCh38 |
| `02_mr/reference/hg38ToHg19.over.chain` | UCSC chain file |
| `02_mr/reference/1000G.EUR.QC.{bed,bim,fam}` | 1000 Genomes European panel, all chromosomes in one file |
| `02_mr/tools/plink` | PLINK 1.9 |

MVP columns: `rsid chromosome base_pair_location effect_allele other_allele effect_allele_frequency beta p_value` and `se` or `standard_error`. The CKD file also needs the sample size column `n`, which is read by 03_pleio.

## Steps

| Script | Purpose | Main output in `02_mr/results/` |
|---|---|---|
| `1_lift_over.R` | GRCh38 to GRCh37 | `02_mr/data/mvp/hg19_*.tsv` |
| `2_forward_mr.R` | Harmonization, Steiger filtering, forward MR | `GOUT_*/2.steiger/`, `GOUT_*/3.mr/result/` |
| `3_steiger_sensitivity.R` | Heterogeneity, Egger intercept, I²GX, residuals, MR-PRESSO, leave-one-out | `GOUT_*/2.steiger/result/` |
| `4_mr_raps_vs_ivw.R` | IVW and MR-RAPS after instrument exclusions | `GOUT_*/3.mr/steiger_manual_exclusion/` |
| `5_forward_results.R` | Forward results of all methods with FDR | `forward_mr_results.csv` |
| `6_reverse_mr_iv_selection.R` | Disease instruments, harmonization, Steiger test | `reverse_IV_selection/` |
| `7_reverse_mr.R` | Reverse MR, heterogeneity, leave-one-out | `2.reverse_steiger/` |
| `8_reverse_mr_presso.R` | Reverse MR-PRESSO | `2.reverse_steiger/MR_PRESSO/` |
| `9_reverse_mr_raps.R` | Reverse MR-RAPS | `2.reverse_steiger/MR_RAPS/` |
| `10_reverse_sensitivity.R` | I², I²GX and residuals of the reverse instruments | `2.reverse_steiger/Reverse_Steiger_I2.csv`, `Reverse_Steiger_Qj.csv` |
| `11_reverse_results.R` | Reverse results of all methods with FDR | `reverse_mr_results.csv` |

`00_common.R` holds shared functions. Run steps 2–4 once with `GOUT=GOUT_with_UA` and once with `GOUT=GOUT_no_UA`. The other steps process both gout GWASs. `REF` is the gene table described in [03_pleio](../03_pleio/README.md).

~~~bash
Rscript 02_mr/1_lift_over.R
for g in GOUT_with_UA GOUT_no_UA; do
  GOUT=$g Rscript 02_mr/2_forward_mr.R
  GOUT=$g Rscript 02_mr/3_steiger_sensitivity.R
done
python3 03_pleio/annotate.py iv --reference "$REF"
for g in GOUT_with_UA GOUT_no_UA; do GOUT=$g Rscript 02_mr/4_mr_raps_vs_ivw.R; done
Rscript 02_mr/5_forward_results.R
Rscript 02_mr/6_reverse_mr_iv_selection.R
Rscript 02_mr/7_reverse_mr.R
Rscript 02_mr/8_reverse_mr_presso.R
Rscript 02_mr/9_reverse_mr_raps.R
Rscript 02_mr/10_reverse_sensitivity.R
Rscript 02_mr/11_reverse_results.R
~~~

## Settings

| Trait | Cases | Total | Population prevalence | Instrument threshold |
|---|---:|---:|---:|---|
| Gout | 11,245 | 402,848 / 339,232 | 3% | P < 5 × 10⁻⁸ |
| CKD | 63,705 | 432,642 | 9% | P < 5 × 10⁻⁸ |
| CAD | 141,465 | 417,274 | 5% | P < 5 × 10⁻⁸ |
| VHD | 32,458 | 427,039 | 2.5% | P < 5 × 10⁻⁸ |
| HF | 4,705 | 443,760 | 2% | P < 5 × 10⁻⁶ |
| CA | 147,555 | 394,665 | 3% | P < 5 × 10⁻⁸ |

- Clumping uses r² < 0.001 within 10 Mb. Palindromic SNPs with an effect allele frequency of 0.42–0.58 are excluded.
- The primary estimator is multiplicative random-effects IVW. MR-PRESSO uses 10,000 simulations.
- BH adjustment is applied across the five diseases within each gout GWAS, direction and method. Outlier-corrected MR-PRESSO includes only diseases with outliers.
- Standardized residuals are `z = (βoutcome − βIVW × βexposure) / SEoutcome` and `Qj = z²`. SNPs with |z| ≥ 3 are flagged.

## Urate-related gene exclusions

The gene sets for urate transport and urate metabolic process come from MSigDB and were evaluated with FUMA v1.8.2, an online tool that is run separately. Its input was the gout GWAS (`01_gwas/results/GOUT_*.txt`) and the lead SNPs (`01_gwas/results/lead_snp/`).

The core set is ABCG2, SLC2A9, SLC17A1 and SLC22A12. Further analyses add GCKR, SLC16A9 or SLC22A11, each separately and then together. The excluded instruments are listed with their genes in `4_mr_raps_vs_ivw.R`. In `GOUT_*/iv_annotation/forward_iv_annotation.tsv`, written by `03_pleio/annotate.py iv`, the columns `Core` and `Additional` mark the same instruments.
