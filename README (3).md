# 01_gwas · UK Biobank gout GWAS

Run all commands from the top directory of the repository.

## Inputs

| Path | Content |
|---|---|
| `01_gwas/data/bgen/ukb22828_c{1..22}_b0_v3.{bgen,sample}` | UK Biobank imputed genotypes |
| `01_gwas/data/ukb/` | Tab-delimited UK Biobank exports. File names are listed in `2_master_table.py` |
| `01_gwas/reference/1000G.EUR.QC.{1..22}.{bed,bim,fam}` | 1000 Genomes Phase 3 European panel, rsIDs, GRCh37 |
| `01_gwas/tools/saige_1.5.0.sif` | SAIGE container for Apptainer |

## Steps

| Script | Purpose | Main output |
|---|---|---|
| `1_ukb_genotypes.py` | BGEN to PGEN conversion and merge | `01_gwas/data/genotype/UK_all` |
| `2_master_table.py` | Phenotype table | `01_gwas/data/UKB_Master_Table.tsv` |
| `3_data_preprocess.R` | One case group, two control groups and covariates for both GWASs | `01_gwas/data/pheno/`, `01_gwas/data/covar/` |
| `4_saige_input.sh` | SAIGE phenotype file | `01_gwas/data/saige_input/` |
| `5_sample.sh` | Sample lists for PLINK | `01_gwas/data/sample/` |
| `6_gwas_process.sh` | Variant QC, SAIGE, clumping | `01_gwas/results/GOUT_*.txt`, `01_gwas/results/lead_snp/lead_snp_GOUT_*.txt` |

~~~bash
python3 01_gwas/1_ukb_genotypes.py            # prints the PLINK commands
python3 01_gwas/1_ukb_genotypes.py --execute  # runs them
python3 01_gwas/2_master_table.py
Rscript 01_gwas/3_data_preprocess.R
bash 01_gwas/4_saige_input.sh
bash 01_gwas/5_sample.sh
GOUT=GOUT_with_UA bash 01_gwas/6_gwas_process.sh
GOUT=GOUT_no_UA   bash 01_gwas/6_gwas_process.sh
~~~

## Definitions

- **Participants:** White participants (UK Biobank codes 1, 1001 and 1002) alive at data extraction with genotype and genetic principal component data.
- **Cases:** ICD-10 M10.0 or M10.9, or self-reported gout (code 1466).
- **Controls:** neither criterion, and no report of allopurinol, sulfinpyrazone, probenecid or colchicine.
- **GWAS 1 (`GOUT_with_UA`):** all eligible controls, regardless of serum urate. Controls with asymptomatic hyperuricemia or without a urate measurement are included.
- **GWAS 2 (`GOUT_no_UA`):** the same cases, and the GWAS 1 controls with a urate measurement of ≤ 416 μmol/L (men) or ≤ 357 μmol/L (women). Controls above these values or without a measurement are excluded.
- **Variant QC:** MAF ≥ 0.01, Hardy–Weinberg P ≥ 1 × 10⁻⁶, missingness ≤ 0.02. No imputation-quality filter.
- **Model:** SAIGE logistic mixed model adjusted for age, sex and ten principal components.
- **Lead SNPs:** P < 5 × 10⁻⁸, r² < 0.001 within 10 Mb.

`3_data_preprocess.R` creates both GWASs in one run. It compares the final counts with the sample sizes of the paper and stops without writing files if they differ.
