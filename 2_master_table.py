import pandas as pd

# 1. File paths (relative to the repository root)
path = "01_gwas/data/ukb/"

# 2. Read only the required columns from each file
# Basic information: eid, Ethnicity, Age, Sex
df_base = pd.read_csv(path + "Basic_Info_ethnic_age_sex_participant.tsv", sep='\t').iloc[:, [0, 1, 2, 3]]
df_base.columns = ['eid', 'Ethnicity', 'Age', 'Sex']

# Principal components: eid, PC1-PC10
df_pc = pd.read_csv(path + "Gout_PC_components_participant.tsv", sep='\t').iloc[:, 0:11]

# Death record: eid, Death_Date
df_death = pd.read_csv(path + "Death_record_participant.tsv", sep='\t').iloc[:, [0, 1]]
df_death.columns = ['eid', 'Death_Status']

# Self-reported diagnoses: eid and the diagnosis code columns
df_self1_1 = pd.read_csv(path + "Gout_self_reported_I0_A0to9_participant.tsv", sep='\t')
df_self1_2 = pd.read_csv(path + "Gout_self_reported_I0_A10to19_participant.tsv", sep='\t')
df_self1_3 = pd.read_csv(path + "Gout_self_reported_I0_A20to29_participant.tsv", sep='\t')
df_self1_4 = pd.read_csv(path + "Gout_self_reported_I0_A30to33_participant.tsv", sep='\t')
df_self2_1 = pd.read_csv(path + "Gout_self_reported_I1_A0to9_participant.tsv", sep='\t')
df_self2_2 = pd.read_csv(path + "Gout_self_reported_I1_A10to19_participant.tsv", sep='\t')
df_self2_3 = pd.read_csv(path + "Gout_self_reported_I1_A20to33_participant.tsv", sep='\t')
df_self3_1 = pd.read_csv(path + "Gout_self_reported_I2_A0to9_participant.tsv", sep='\t')
df_self3_2 = pd.read_csv(path + "Gout_self_reported_I2_A10to19_participant.tsv", sep='\t')
df_self3_3 = pd.read_csv(path + "Gout_self_reported_I2_A20to33_participant.tsv", sep='\t')
df_self4_1 = pd.read_csv(path + "Gout_self_reported_I3_A0to9_participant.tsv", sep='\t')
df_self4_2 = pd.read_csv(path + "Gout_self_reported_I3_A10to19_participant.tsv", sep='\t')
df_self4_3 = pd.read_csv(path + "Gout_self_reported_I3_A20to33_participant.tsv", sep='\t')

# Combine the self-reported diagnoses into one table
df_self = pd.concat([df_self1_1, df_self1_2.iloc[:, 1:], df_self1_3.iloc[:, 1:], df_self1_4.iloc[:, 1:], df_self2_1.iloc[:, 1:], df_self2_2.iloc[:, 1:], df_self2_3.iloc[:, 1:], df_self3_1.iloc[:, 1:], df_self3_2.iloc[:, 1:], df_self3_3.iloc[:, 1:], df_self4_1.iloc[:, 1:], df_self4_2.iloc[:, 1:], df_self4_3.iloc[:, 1:]], axis=1)

# ICD diagnoses: eid, ICD10, ICD9
df_icd = pd.read_csv(path + "Gout_related_field_participant.tsv", sep='\t').iloc[:, [0, 6, 7]]
df_icd.columns = ['eid', 'ICD10', 'ICD9']

# Serum urate: eid, uricaicd
df_urate = pd.read_csv(path + "Urate_measurement_participant.tsv", sep='\t').iloc[:, [0, 1]]
df_urate.columns = ['eid', 'uricaicd']

# Medication
df_treat1_1 = pd.read_csv(path + "Treat_I0_A0to9_participant.tsv", sep='\t')
df_treat1_2 = pd.read_csv(path + "Treat_I0_A10to19_participant.tsv", sep='\t')
df_treat1_3 = pd.read_csv(path + "Treat_I0_A20to30_participant.tsv", sep='\t')
df_treat1_4 = pd.read_csv(path + "Treat_I0_A31to39_participant.tsv", sep='\t')
df_treat1_5 = pd.read_csv(path + "Treat_I0_A40to47_participant.tsv", sep='\t')
df_treat2_1 = pd.read_csv(path + "Treat_I1_A0to9_participant.tsv", sep='\t')
df_treat2_2 = pd.read_csv(path + "Treat_I1_A10to19_participant.tsv", sep='\t')

# Combine the medication columns into one table
df_treat = pd.concat([df_treat1_1, df_treat1_2.iloc[:, 1:], df_treat1_3.iloc[:, 1:], df_treat1_4.iloc[:, 1:], df_treat1_5.iloc[:, 1:], df_treat2_1.iloc[:, 1:], df_treat2_2.iloc[:, 1:]], axis=1)

# 3. Merge by eid (left join on the basic information)
master_table = df_base.merge(df_pc, on='eid', how='left') \
                      .merge(df_death, on='eid', how='left') \
                      .merge(df_self, on='eid', how='left') \
                      .merge(df_icd, on='eid', how='left') \
                      .merge(df_urate, on='eid', how='left') \
                      .merge(df_treat, on = 'eid', how='left')

master_table.to_csv("01_gwas/data/UKB_Master_Table.tsv", sep='\t', index=False)
