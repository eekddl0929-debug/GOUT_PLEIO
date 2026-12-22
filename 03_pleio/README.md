# 03_pleio · LDSC and PLEIO

Run all commands from the top directory of the repository. The analysis covers gout–CKD and gout–CAD for both gout GWASs.

## Inputs

| Path | Content |
|---|---|
| `01_gwas/results/GOUT_*.txt` | Output of 01_gwas |
| `02_mr/data/mvp/hg19_{CKD,CAD}.tsv` | Output of 02_mr step 1 |
| `03_pleio/reference/eur_w_ld_chr/` | LD scores, weights and `w_hm3.snplist` |
| `03_pleio/reference/1000G.EUR.QC.{1..22}.{bed,bim,fam}` | 1000 Genomes European panel |
| `03_pleio/tools/pleio/` | [PLEIO](https://github.com/cuelee/pleio), with LDSC in `03_pleio/tools/pleio/ldsc/` |

## Steps

| Script | Purpose | Output |
|---|---|---|
| `1_data_process_gout.sh`, `2_data_process_mvp.sh` | Common format for summary statistics | `03_pleio/work/processed/` |
| `3_munge.sh` | HapMap3 SNPs for LDSC | `03_pleio/work/munge/` |
| `4_ldsc_all_trait.sh` | Pairwise genetic correlations | `03_pleio/results/ldsc/` |
| `5_ldsc_preprocess.sh` | PLEIO manifests with sample and population prevalences | `03_pleio/work/manifests/` |
| `6_ldsc.sh` | Genetic and error covariance matrices | `03_pleio/work/covariance/` |
| `7_pleio.sh` | PLEIO, 1,000,000 importance-sampling iterations | `03_pleio/results/pleio/<pair>/` |
| `8_lead_snp.sh` | Lead SNPs by PLEIO P | `03_pleio/results/pleio/lead_snp/` |
| `annotate.py pleio` | Genes of the PLEIO lead SNPs | `03_pleio/results/pleio/lead_snp/annotation/` |
| `leads.py` | Lead SNP table with effects, filter groups and effect directions. Read by 04_coloc, 05_enrichment and 06_figures | `03_pleio/results/pleio/lead_snp/final/PLEIO_Lead_LeadSNPs.csv` |
| `annotate.py iv` | Genes of the forward MR instruments, used by 02_mr and 04_coloc | `02_mr/results/GOUT_*/iv_annotation/` |
| `study.py` | Shared functions, also used by `04_coloc/regions.py`. Not run directly | |

~~~bash
# LDSC (steps 3, 4, 6) needs Python 2.7, PLEIO (step 7) needs Python 3.8. Activate each environment first.
for s in 1_data_process_gout 2_data_process_mvp 3_munge 4_ldsc_all_trait 5_ldsc_preprocess 6_ldsc 7_pleio 8_lead_snp; do
  bash 03_pleio/$s.sh
done
python3 03_pleio/annotate.py pleio --reference "$REF"
python3 03_pleio/leads.py
~~~

## Gene assignment

`annotate.py` assigns each SNP to the nearest protein-coding gene within ±500 kb of the gene body. If several overlap the SNP, the shortest is chosen. If none lies in the window, the nearest gene of any biotype is used (Supplementary Methods 4).

`--reference` takes a tab-delimited GRCh37 gene table (Ensembl release 116) with the columns `CHR START END Ensembl_ID Gene Biotype`. `--cache` reads saved Ensembl JSON replies. `--live` queries the Ensembl GRCh37 service, whose release can change.

## Notes

- **Alleles:** A1 is the allele to which BETA refers. For gout this is SAIGE Allele2. For MVP, A1 is the other allele and the sign of beta is reversed.
- **Clumping:** PLEIO P < 5 × 10⁻⁸, r² < 0.001 within 10 Mb.
- **Filter groups:** single-trait GWAS P < 5 × 10⁻⁸ in gout only (E-dominant), the disease only (O-dominant), both (E-O-shared) or neither (PLEIO-only).
