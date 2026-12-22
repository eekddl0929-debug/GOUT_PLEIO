# Install and load packages
# if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install(c("rtracklayer", "GenomicRanges"))

library(GenomicRanges)
library(rtracklayer)
library(dplyr)
library(data.table)

# 1. Settings and chain file
chain <- import.chain("02_mr/reference/hg38ToHg19.over.chain")
output_path <- "02_mr/data/mvp/"
if(!dir.exists(output_path)) dir.create(output_path, recursive = TRUE)

# -----------------------------------------------------------------------------
# 2. Input files
# -----------------------------------------------------------------------------
va_path   <- "02_mr/data/mvp_hg38"

# Files to convert
input_files <- c(
  # MVP summary statistics by disease group
  file.path(va_path, "CKD/CKD_beta.tsv.gz"),
  file.path(va_path, "CVD/CAD_beta.tsv.gz"),
  file.path(va_path, "CVD/CA_beta.tsv.gz"),
  file.path(va_path, "CVD/HVD_beta.tsv.gz"),
  file.path(va_path, "CVD/Heart_failure_beta.tsv.gz")
)
# Optional MVP gout input from the source. Leave disabled for the five MR diseases.
# input_files <- file.path(va_path, "gout_beta.tsv.gz")

# -----------------------------------------------------------------------------
# 3. liftOver for each file
# -----------------------------------------------------------------------------
for (f in input_files) {
  bname <- basename(f)

  # Remove the _beta.tsv.gz or .tsv.gz suffix to obtain the trait name
  # Example: CKD_beta.tsv.gz -> hg19_CKD.tsv
  clean_name <- gsub("_beta\\.tsv\\.gz$", "", bname)
  clean_name <- gsub("\\.tsv\\.gz$", "", clean_name)
  clean_name <- gsub("^Heart_failure$", "HF", clean_name)
  output_filename <- paste0("hg19_", clean_name, ".tsv")

  cat(" Processing:", bname, "->", output_filename, "\n")

  # Check that the file exists
  if (!file.exists(f)) {
    cat(" File not found. Check the path:", f, "\n\n")
    next
  }

  # Read the data
  dat <- fread(f)

  # Convert base_pair_location to numeric in case it was read as text
  dat$base_pair_location <- as.numeric(dat$base_pair_location)
  dat$chromosome <- as.character(dat$chromosome)

  # Remove rows without a position or chromosome
  dat <- dat[!is.na(dat$base_pair_location) & !is.na(dat$chromosome), ]

  # Skip the file if no rows remain
  if (nrow(dat) == 0) {
    cat(" Warning: ", bname, " has no valid coordinates.\n\n")
    next
  }

  # Add the chr prefix
  dat$chromosome <- paste0("chr", dat$chromosome)

  # Convert to GRanges
  dat_gr <- makeGRangesFromDataFrame(dat,
                                     keep.extra.columns = TRUE,
                                     ignore.strand = TRUE,
                                     seqnames.field = "chromosome",
                                     start.field = "base_pair_location",
                                     end.field = "base_pair_location")

  # liftOver (hg38 -> hg19)
  dat_hg19_gr <- rtracklayer::liftOver(dat_gr, chain)

  # Check that the result is not empty
  if (length(unlist(dat_hg19_gr)) == 0) {
    cat(" Warning: no SNPs were converted in ", bname, ". Check the chain file and coordinates.\n\n")
    next
  }

  dat_hg19 <- as.data.frame(unlist(dat_hg19_gr))

  # Restore the column names
  final_hg19 <- dat_hg19 %>%
    dplyr::rename("chromosome" = seqnames, "base_pair_location" = start) %>%
    # Remove the chr prefix
    dplyr::mutate(chromosome = gsub("chr", "", chromosome)) %>%
    dplyr::select(-end, -width, -strand)

  # Save as .tsv
  output_file_full <- file.path(output_path, output_filename)
  fwrite(final_hg19, output_file_full, sep = "\t", quote = FALSE)

  cat(" Done:", output_file_full, "\n\n")
}
