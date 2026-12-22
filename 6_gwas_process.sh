#!/bin/bash
set -e
DIS="${GOUT:-GOUT_with_UA}"
mkdir -p 01_gwas/work/qc 01_gwas/work/ld_pruning 01_gwas/work/bed "01_gwas/work/step1/${DIS}" "01_gwas/work/step2/${DIS}" "01_gwas/results/lead_snp/${DIS}"
# QC
plink2 \
  --geno 0.02 \
  --hwe 1e-06 \
  --keep "01_gwas/data/sample/${DIS}_samples.txt" \
  --maf 0.01 \
  --make-pgen \
  --memory 200000 \
  --out "01_gwas/work/qc/${DIS}" \
  --pfile 01_gwas/data/genotype/UK_all \
  --threads 20


# LD pruning
plink2 \
  --indep-pairwise 200 50 0.1 \
  --memory 200000 \
  --out "01_gwas/work/ld_pruning/${DIS}" \
  --pfile "01_gwas/work/qc/${DIS}" \
  --threads 20


# Make BED
plink2 \
  --extract "01_gwas/work/ld_pruning/${DIS}.prune.in" \
  --make-bed \
  --memory 200000 \
  --out "01_gwas/work/bed/${DIS}.input" \
  --pfile "01_gwas/work/qc/${DIS}" \
  --threads 20

# SAIGE 1.5.0, Apptainer


apptainer exec 01_gwas/tools/saige_1.5.0.sif step1_fitNULLGLMM.R \
  --plinkFile="01_gwas/work/bed/${DIS}.input" \
  --phenoFile="01_gwas/data/saige_input/SAIGE_${DIS}.txt" \
  --phenoCol=GOUT \
  --covarColList=Age,Sex,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10 \
  --sampleIDColinphenoFile=IID \
  --traitType=binary \
  --outputPrefix="01_gwas/work/step1/${DIS}/${DIS}_step_1" \
  --nThreads=20 \
  --IsOverwriteVarianceRatioFile=TRUE

PGEN_PREFIX="01_gwas/work/qc/${DIS}"

STEP1_DIR="01_gwas/work/step1/${DIS}"
STEP2_DIR="01_gwas/work/step2/${DIS}"

for chr in {1..22}; do
  echo "===== Running SAIGE Step 2: chromosome ${chr} ====="

  apptainer exec 01_gwas/tools/saige_1.5.0.sif step2_SPAtests.R \
    --pgenPrefix=${PGEN_PREFIX} \
    --AlleleOrder=ref-first \
    --chrom="${chr}" \
    --is_imputed_data=FALSE \
    --minMAF=0.01 \
    --minMAC=20 \
    --minInfo=0 \
    --maxMissing=0.15 \
    --impute_method=best_guess \
    --LOCO=TRUE \
    --GMMATmodelFile="${STEP1_DIR}/${DIS}_step_1.rda" \
    --varianceRatioFile="${STEP1_DIR}/${DIS}_step_1.varianceRatio.txt" \
    --SAIGEOutputFile="${STEP2_DIR}/GOUT_chr${chr}_result.txt" \
    --markers_per_chunk=10000 \
    --is_output_moreDetails=FALSE \
    --is_overwrite_output=TRUE \
    --is_noadjCov=TRUE \
    --SPAcutoff=2 \
    --is_Firth_beta=FALSE \
    --pCutoffforFirth=0.01 \
    --nThreads=1

done

# 1. Write the header from the first file (chr1)
head -n 1 "${STEP2_DIR}/GOUT_chr1_result.txt" > "01_gwas/results/${DIS}.txt"

# 2. Append the data of chr1 to chr22 without headers
for chr in {1..22}; do
    tail -n +2 "${STEP2_DIR}/GOUT_chr${chr}_result.txt" >> "01_gwas/results/${DIS}.txt"
done


# ==============================================================================
#  1. Paths and file names
# ==============================================================================
# 1) Results directory (with a trailing /)
folder_path="01_gwas/results/"
output_path="01_gwas/results/lead_snp/${DIS}/"

# 2) GWAS summary statistics
target_input="${folder_path}${DIS}.txt"

# 3) Name used for the final result files
disease_name="${DIS}"

# 4) 1000 Genomes reference panel
ref_panel_base="01_gwas/reference/1000G.EUR.QC"


# ==============================================================================
# 2. Checks and clumping
# ==============================================================================
echo " [PLINK Clumping] Starting ${disease_name}."

# Check the directory
if [ ! -d "$folder_path" ]; then
    echo " [ERROR] Directory not found: ${folder_path}"
    exit 1
fi

# Check the input file
if [ ! -f "$target_input" ]; then
    echo " [ERROR] Input file not found: ${target_input}"
    exit 1
fi

echo "======================================================================"
echo " INPUT: ${target_input}"
echo "======================================================================"

# --------------------------------------------------------------------------
# 2-1. PLINK for chromosomes 1 to 22
# --------------------------------------------------------------------------
for chr in {1..22}; do
    echo "   Processing chromosome ${chr}..."

    plink \
      --bfile "${ref_panel_base}.${chr}" \
      --clump "$target_input" \
      --clump-snp-field MarkerID \
      --clump-field p.value \
      --clump-p1 5e-08 \
      --clump-p2 0.01 \
      --clump-r2 0.001 \
      --clump-kb 10000 \
      --threads 10 \
      --out "${output_path}temp_chr${chr}" > /dev/null 2>&1
done

# --------------------------------------------------------------------------
# 2-2. Merge the results
# --------------------------------------------------------------------------
echo "   Merging the results..."

# Merge the .clumped files of all chromosomes if any exist
if ls "${output_path}"temp_chr*.clumped >/dev/null 2>&1; then

    # 1) Merge the .clumped files (keep the header of the first file)
    awk 'NR==1 || FNR>1' "${output_path}"temp_chr*.clumped > "${output_path}${disease_name}.clumped"


    # 2) Write the lead SNPs (tab-delimited CHR, BP, SNP)
    awk 'BEGIN{
        OFS="\t";
        print "CHR", "BP", "SNP"
    }
    NR>1 && NF>=5 && $1~/^[0-9]+$/ {
        print $1, $4, $3
    }' "${output_path}${disease_name}.clumped" > "${folder_path}lead_snp/lead_snp_${disease_name}.txt"

    echo "   [DONE] lead_snp_${disease_name}.txt was written."
else
    echo "   No significant SNPs were found, so no .clumped file was written."

fi
