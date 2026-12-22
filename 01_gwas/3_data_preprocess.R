# Define one gout case group and two control groups, and write the phenotype and covariate files of both GWASs.
#   GOUT_with_UA (GWAS 1): controls with asymptomatic hyperuricemia included
#   GOUT_no_UA   (GWAS 2): controls with asymptomatic hyperuricemia excluded (men > 416, women > 357 umol/L).
#                          Controls without a urate measurement are also excluded because their status is unknown.
# Run from the repository root: Rscript 01_gwas/3_data_preprocess.R
library(data.table)

dir.create("01_gwas/data/pheno", recursive = TRUE, showWarnings = FALSE)
dir.create("01_gwas/data/covar", recursive = TRUE, showWarnings = FALSE)

# Data
raw <- fread("01_gwas/data/UKB_Master_Table.tsv")

# Basic information
## Ethnicity
table(raw$Ethnicity) # 1 : 568 | 1001 : 442295 | 1002 : 13194 | 1003 : 16307 => 472364
## Sex
table(raw$Sex) # female [0]: 273157 | male [1]: 228975
## Death
sum(is.na(raw$Death_Status)) # alive: 457632

# Study population (White participants who are alive)
ethnic <- c(1, 1001, 1002)   # White, British, Irish
no_death <- raw[Ethnicity %in% ethnic & is.na(Death_Status)]
message("White participants alive: ", nrow(no_death), " | without urate measurement: ", no_death[, sum(is.na(uricaicd))])   # 414483

# Columns of self-reported diagnoses and medication
p20002_cols <- grep("^p20002", colnames(raw), value = TRUE)
p20003_cols <- grep("^p20003", colnames(raw), value = TRUE)

#-------------------------------------------------------------------------------#
# 1. Cases (shared by both GWASs)
#-------------------------------------------------------------------------------#
gout_icd10_pattern <- "M100|M109"   # ICD-10 M10.0, M10.9
gout_cases <- no_death[
  rowSums(no_death[, ..p20002_cols] == 1466, na.rm = TRUE) > 0 |
    grepl(gout_icd10_pattern, ICD10, ignore.case = TRUE)
]
gout_list <- gout_cases$eid
message("Cases: ", length(gout_list))

#-------------------------------------------------------------------------------#
# 2. Two control groups
#-------------------------------------------------------------------------------#
gout_treat_code <- c(1140875408, 1140875490, 1140909890, 1140875496, 1140875486)

# GWAS 1 (GOUT_with_UA): no gout diagnosis and no gout medication (serum urate is not used)
gout_control_with_UA <- no_death[
  !(eid %in% gout_list) &
    !(grepl(gout_icd10_pattern, ICD10, ignore.case = TRUE)) &
    !Reduce(`|`, lapply(no_death[, ..p20003_cols], function(x) x %in% gout_treat_code))
]

# GWAS 2 (GOUT_no_UA): GWAS 1 controls without asymptomatic hyperuricemia and with a urate measurement
gout_control_no_UA <- gout_control_with_UA[
  !is.na(uricaicd) &
    !((Sex == 1 & uricaicd > 416) | (Sex == 0 & uricaicd > 357))
]
message("Controls excluded from GWAS 2: hyperuricemia ",
        gout_control_with_UA[, sum((Sex == 1 & uricaicd > 416) | (Sex == 0 & uricaicd > 357), na.rm = TRUE)],
        " | missing urate ", gout_control_with_UA[, sum(is.na(uricaicd))])
message("Controls: GOUT_with_UA ", nrow(gout_control_with_UA),
        " | GOUT_no_UA ", nrow(gout_control_no_UA))

control_list <- list(
  GOUT_with_UA = gout_control_with_UA$eid,
  GOUT_no_UA   = gout_control_no_UA$eid
)

#-------------------------------------------------------------------------------#
# 3. Phenotype and covariate files
#-------------------------------------------------------------------------------#
pc_cols <- paste0("p22009_a", 1:10)
target_cols <- c("eid", "Age", "Sex", pc_cols)

make_files <- function(study) {
  eids <- c(gout_list, control_list[[study]])
  pheno <- data.table(FID = eids, IID = eids)
  pheno[, GOUT := ifelse(FID %in% gout_list, 1, 0)]

  covar <- no_death[eid %in% eids, ..target_cols]
  setnames(covar, pc_cols, paste0("PC", 1:10))
  covar[, `:=`(FID = eid, IID = eid)]
  covar[, eid := NULL]
  setcolorder(covar, c("FID", "IID", "Age", "Sex", paste0("PC", 1:10)))

  # Remove participants with missing covariates and keep the same participants in the phenotype file
  covar <- na.omit(covar)
  pheno <- pheno[FID %in% covar$FID]
  message(study, ": ", length(eids), " participants, ", nrow(pheno), " after removing missing covariates")
  list(pheno = pheno, covar = covar)
}
files <- lapply(setNames(names(control_list), names(control_list)), make_files)

# Compare the sample sizes with those of the paper. If any differs, stop without writing files for either GWAS.
expected <- data.table(study   = c("GOUT_with_UA", "GOUT_no_UA"),
                       case    = c(11245L, 11245L),
                       control = c(391603L, 327987L))
observed <- rbindlist(lapply(expected$study, function(s) data.table(
  study = s, case = files[[s]]$pheno[, sum(GOUT == 1)], control = files[[s]]$pheno[, sum(GOUT == 0)])))
print(observed)
if (!isTRUE(all.equal(observed, expected, check.attributes = FALSE))) {
  message("Sample sizes in the paper:")
  print(expected)
  stop("Sample sizes differ from the paper. Check the input table and the control definitions.")
}

for (study in names(files)) {
  write.table(files[[study]]$pheno, file.path("01_gwas/data/pheno", paste0(study, ".txt")),
              row.names = FALSE, col.names = TRUE, quote = FALSE, sep = "\t")
  write.table(files[[study]]$covar, file.path("01_gwas/data/covar", paste0(study, ".txt")),
              row.names = FALSE, col.names = TRUE, quote = FALSE, sep = "\t")
  message("Saved: ", study)
}
