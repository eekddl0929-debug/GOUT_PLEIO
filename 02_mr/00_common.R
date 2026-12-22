# Shared functions of the MR result scripts.
suppressPackageStartupMessages(library(data.table))
ROOT <- "02_mr/results"
REV_DIR <- file.path(ROOT, "2.reverse_steiger")
DEFS <- c("no_UA", "with_UA")
OUTCOMES <- c("CKD", "CAD", "HF", "VHD", "CA")

norm_trait <- function(x) { z <- toupper(trimws(as.character(x))); z[z=="HVD"] <- "VHD"; z }
raw_trait <- function(x) ifelse(norm_trait(x)=="VHD", "HVD", norm_trait(x))
gwas_label <- function(x) {
 z <- tolower(trimws(as.character(x)))
 a <- c(no_ua=2, gout_no_ua=2, with_ua=1, gout_with_ua=1, "gout gwas 1"=1, "gout gwas 2"=2)
 if (any(!z %in% names(a))) stop("Unknown gout definition: ", paste(setdiff(z,names(a)),collapse=","))
 paste("Gout GWAS", unname(a[z]))
}
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
flag <- function(x) { if (is.logical(x)) return(x); z <- tolower(trimws(as.character(x))); a <- rep(NA, length(z)); a[z %in% c("true","t","1","yes")] <- TRUE; a[z %in% c("false","f","0","no")] <- FALSE; a }
clean <- function(x) { z <- trimws(as.character(x)); z[is.na(z) | z %in% c("", "NA", "<NA>", ".", "NULL")] <- NA_character_; z }
getv <- function(d, aliases, required=FALSE, default=NA) {
  hits <- which(tolower(names(d)) %in% tolower(aliases))
  if (!length(hits)) { if (required) stop("Required source column not found: ",paste(aliases,collapse=" / ")," | available: ",paste(names(d),collapse=", ")); return(rep(default,nrow(d))) }
  d[[hits[1]]]
}
check <- function(d, required, src="source") { miss <- setdiff(required, names(d)); if(length(miss)) stop(src, ": missing ",paste(miss,collapse=", ")) }
read_data <- function(path) { if (!file.exists(path)) stop("Missing input: ",path); message("Reading ",path); if (grepl("\\.rds$",path,ignore.case=TRUE)) return(as.data.table(readRDS(path))); fread(path,showProgress=FALSE) }
find_pattern <- function(dir, pattern) { if(!dir.exists(dir)) return(character()); list.files(dir,pattern=pattern,recursive=TRUE,full.names=TRUE,ignore.case=TRUE) }
first_file <- function(explicit=NULL, candidates=character(), dir=NULL, pattern=NULL, label="source", optional=FALSE) {
  if (!is.null(explicit) && nzchar(explicit)) { if(!file.exists(explicit)) stop("Configured input missing: ",explicit); return(explicit) }
  x <- candidates
  if (!is.null(dir) && !is.null(pattern)) x <- c(x,find_pattern(dir,pattern))
  existing <- unique(x[file.exists(x) & !dir.exists(x)])
  if(length(existing)>1) message(label, ": multiple candidates; using first: ",existing[1],"; set SOURCE_FILE to override")
  if(length(existing)) return(existing[1]); if(optional) { warning(label," source not found; skipping"); return(NULL) }
  stop(label," source not found. Set SOURCE_FILE explicitly. Searched: ",paste(x,collapse="; "))
}
method_name <- function(x) {
 z <- tolower(trimws(as.character(x))); a <- rep(NA_character_,length(z))
 a[grepl("ivw|inverse[- ]variance weighted",z)] <- "Inverse-variance weighted"
 a[grepl("weighted median",z)] <- "Weighted median"
 a[grepl("egger",z)] <- "MR-Egger"
 a[grepl("raps|robust adjusted profile",z)] <- "MR-RAPS"
 a[grepl("weighted mode",z)] <- "Weighted mode"
 a[grepl("simple mode",z)] <- "Simple mode"
 a[grepl("presso",z) & grepl("raw",z)] <- "MR-PRESSO (Raw)"
 a[grepl("presso",z) & grepl("correct|outlier",z)] <- "MR-PRESSO (Outlier-corrected)"
 a
}
add_or <- function(d) { if (!"OR" %in% names(d)) d[, OR := exp(Beta)]; if (!"OR_lower" %in% names(d)) d[, OR_lower := exp(Beta - 1.96*SE)]; if (!"OR_upper" %in% names(d)) d[, OR_upper := exp(Beta + 1.96*SE)]; d }
choose_trait_file <- function(base, tr, type, optional=FALSE) {
  forms <- unique(c(tr,raw_trait(tr)))
  v <- unlist(lapply(forms, function(t) switch(type,
    harmonized = file.path(base,"1.harmonize","use",paste0(t,"_harmonized_mr_keep.rds")),
    allsteiger = file.path(base,"2.steiger",paste0(t,"_steiger_all_snps.csv")),
    filtered = file.path(base,"2.steiger",paste0(t,"_steiger_filtered_data.rds")),
    steiger_mr = file.path(base,"3.mr","result",paste0(t,"_steiger_mr_results.csv")),
    character())),use.names=FALSE)
  first_file(candidates=v,label=paste(type,base,tr),optional=optional)
}
