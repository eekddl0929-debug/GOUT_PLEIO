# ============================================================================
# PLEIO background and lead-gene lists: Ensembl GRCh37 REST gene reference
# If several protein-coding genes overlap a SNP, the shortest is chosen (Supplementary Methods 4).
# Within +/-500 kb, prefer protein_coding, then minimum distance to the gene body.
# If no protein_coding gene is present, choose the nearest gene of any biotype.
# ============================================================================
library(data.table)
library(httr)
library(jsonlite)
library(GenomicRanges)
library(IRanges)

# 1. Directories and parameters ----------------------------------------------
pleio_dir <- "03_pleio/results/pleio"
anno_dir <- file.path(pleio_dir, "lead_snp", "annotation")
gwas_dir <- "01_gwas/results"
out_dir <- "05_enrichment/results/GO_background"
cache_dir <- "05_enrichment/work/ensembl_GRCh37_REST_cache"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

gout_types <- c("GOUT_no_UA", "GOUT_with_UA")
traits <- c("CKD", "CAD")
API_HOST <- "https://grch37.rest.ensembl.org"
WINDOW_BP <- 500000L
CHUNK_BP <- 4000000L    # less than Ensembl REST 5-Mb limit
SNP_BATCH <- 50000L    # bound memory used by interval overlaps

# GRCh37/hg19 autosome lengths
chr_length <- setNames(c(
  249250621,243199373,198022430,191154276,180915260,171115067,
  159138663,146364022,141213431,135534747,135006516,133851895,
  115169878,107349540,102531392,90354753,81195210,78077248,
  59128983,63025520,48129895,51304566
), as.character(1:22))

norm_chr <- function(x) sub("^chr", "", trimws(as.character(x)), ignore.case=TRUE)
valid_gene <- function(x) {
  x <- trimws(as.character(x))
  !is.na(x) & nzchar(x) & !(toupper(x) %in% c("NA", "NONE", "NULL", "-", "."))
}
write_genes <- function(x, path) {
  x <- sort(unique(trimws(as.character(x[valid_gene(x)]))))
  fwrite(data.table(Gene=x), path, sep="\t", col.names=FALSE, quote=FALSE)
  invisible(x)
}

# 2. Read all 4 pairs and join tested PLEIO SNPs to hg19 positions -----------
pair_data <- list()
for (gout in gout_types) {
  gwas_file <- file.path(gwas_dir, paste0(gout, ".txt"))
  if (!file.exists(gwas_file)) stop("GWAS file missing: ", gwas_file)
  gwas <- fread(gwas_file, select=c("MarkerID","CHR","POS"))
  setnames(gwas, c("MarkerID","POS"), c("SNP","BP"))
  gwas[, `:=`(SNP=trimws(as.character(SNP)), CHR=norm_chr(CHR),
              BP=suppressWarnings(as.numeric(BP)))]
  gwas <- gwas[!is.na(SNP) & nzchar(SNP) & CHR %in% names(chr_length) &
                 is.finite(BP) & BP>=1 & BP<=chr_length[CHR]]
  dupl <- gwas[duplicated(SNP) | duplicated(SNP, fromLast=TRUE)]
  if (nrow(dupl) && nrow(dupl[, .(nloc=uniqueN(paste(CHR,BP))), by=SNP][nloc>1])) {
    stop("Same rsID with conflicting positions in: ", gwas_file)
  }
  gwas <- unique(gwas, by="SNP")
  setkey(gwas, SNP)

  for (tr in traits) {
    pair <- paste(gout, tr, sep="_")
    pleio_file <- file.path(pleio_dir, pair, paste0(pair, ".txt.gz"))
    lead_file <- file.path(anno_dir, paste0(pair, ".txt"))
    if (!file.exists(pleio_file) || !file.exists(lead_file)) {
      stop("Missing PLEIO or annotated lead file for ", pair)
    }

    pleio <- fread(pleio_file, select=c("SNP", "pleio_p"))
    pleio[, `:=`(SNP=trimws(as.character(SNP)),
                 pleio_p=suppressWarnings(as.numeric(pleio_p)))]
    pleio <- unique(pleio[!is.na(SNP) & nzchar(SNP) &
                            is.finite(pleio_p) & pleio_p>=0 & pleio_p<=1, .(SNP)],
                    by="SNP")
    tested <- merge(pleio, gwas, by="SNP", all=FALSE, sort=FALSE)
    if (!nrow(tested)) stop("No tested SNPs matched to GWAS: ", pair)

    lead <- fread(lead_file)
    # The input gene is retained only for the original-versus-remapped QC column.
    req <- c("SNP", "CHR", "BP", "Gene")
    if (!all(req %in% names(lead))) stop("Missing lead columns in ", lead_file)
    lead <- lead[, .(SNP=trimws(as.character(SNP)),
                     CHR=norm_chr(CHR), BP=suppressWarnings(as.numeric(BP)),
                     Original_Gene=as.character(Gene))]
    lead <- unique(lead[!is.na(SNP) & nzchar(SNP)], by="SNP")
    if (!nrow(lead)) stop("No lead SNPs: ", lead_file)

    # Lead SNPs should be tested in the same PLEIO pair and at the same locus.
    cmp <- merge(lead[, .(SNP, CHR, BP)],
                 tested[, .(SNP, GWAS_CHR=CHR, GWAS_BP=BP)],
                 by="SNP", all.x=TRUE, sort=FALSE)
    # Check for discrepancies in lead SNP positions
    bad <- cmp[
      is.na(GWAS_CHR) | CHR != GWAS_CHR |
        is.na(BP) | BP != GWAS_BP
    ]

    if (nrow(bad)) {

      # Record the discrepancies
      fwrite(
        bad,
        file.path(out_dir, paste0(pair, "_lead_position_check.txt")),
        sep = "\t"
      )

      # Accept only the known 1 bp difference of rs76527351
      allowed <- bad[
        SNP == "rs76527351" &
          !is.na(GWAS_CHR) & !is.na(GWAS_BP) &
          CHR == GWAS_CHR &
          abs(BP - GWAS_BP) == 1
      ]

      # Stop on any other discrepancy
      unresolved <- bad[!SNP %chin% allowed$SNP]

      if (nrow(unresolved)) {
        print(unresolved)
        stop(pair, ": unresolved lead SNP position mismatches")
      }

      # Use the GWAS coordinates
      if (nrow(allowed)) {
        lead[allowed, on = "SNP",
             `:=`(CHR = i.GWAS_CHR, BP = i.GWAS_BP)]

        message(pair, ": corrected ", nrow(allowed),
                " SNP position(s) using GWAS coordinates")
      }
    }

    pair_data[[pair]] <- list(
      tested=tested[, .(SNP,CHR,BP)], lead=lead,
      n_tested=nrow(pleio), n_unmatched=nrow(pleio)-nrow(tested)
    )
    message(pair, ": PLEIO tested=", nrow(pleio), ", positioned=", nrow(tested),
            ", lead=", nrow(lead))
    rm(pleio, tested, lead)
  }
  rm(gwas)
  gc(verbose=FALSE)
}

# 3. Fetch GRCh37 genes from Ensembl REST in 4-Mb tiles, cached per tile ----
empty_ref <- function() data.table(
  Ensembl_ID=character(), CHR=character(), START=numeric(), END=numeric(),
  Gene=character(), Biotype=character()
)

field <- function(x, k, default=NA_character_) {
  val <- x[[k]]
  if (is.null(val) || !length(val) || is.na(val[[1]])) default else as.character(val[[1]])
}

fetch_tile <- function(chr, st, en) {
  cache_file <- file.path(cache_dir, sprintf("GRCh37_chr%s_%d_%d.rds",chr,st,en))
  if (file.exists(cache_file)) {
    old <- tryCatch(readRDS(cache_file), error=function(e) NULL)
    if (is.data.table(old) && all(names(empty_ref()) %in% names(old))) return(old)
  }
  url <- sprintf("%s/overlap/region/human/%s:%d-%d?feature=gene;content-type=application/json",
                 API_HOST, chr, st, en)
  for (attempt in seq_len(5)) {
    res <- tryCatch(GET(url, accept_json(), timeout(90)), error=function(e) NULL)
    if (!is.null(res) && status_code(res)==200L) {
      raw <- content(res, as="text", encoding="UTF-8")
      obj <- tryCatch(fromJSON(raw, simplifyVector=FALSE), error=function(e) NULL)
      if (!is.null(obj)) {
        rows <- lapply(obj, function(g) {
          eid <- field(g, "id")
          if (is.na(eid) || !nzchar(eid)) return(NULL)
          sym <- field(g,"external_name")
          if (is.na(sym) || !nzchar(sym)) sym <- eid
          data.table(Ensembl_ID=eid, CHR=chr,
                     START=as.numeric(field(g,"start")), END=as.numeric(field(g,"end")),
                     Gene=sym, Biotype=field(g,"biotype"))
        })
        ans <- rbindlist(rows, fill=TRUE)
        if (!nrow(ans)) ans <- empty_ref()
        saveRDS(ans, cache_file)
        return(ans)
      }
    }
    status <- if (is.null(res)) "connection error" else as.character(status_code(res))
    message("Ensembl retry ",attempt,"/5, chr",chr,":",st,"-",en," (",status,")")
    Sys.sleep(min(30, 2^attempt))
  }
  stop("Could not fetch annotation tile: chr",chr,":",st,"-",en,
       ". Not saving an incomplete background.")
}

all_positions <- unique(rbindlist(lapply(pair_data, function(x)
  rbindlist(list(x$tested[,.(CHR,BP)],x$lead[,.(CHR,BP)])))))

all_positions <- all_positions[CHR %in% names(chr_length) & is.finite(BP)]

ref_parts <- list()

for (chr in as.character(1:22)) {
  x <- all_positions[CHR==chr]
  if (!nrow(x)) next
  left <- max(1, min(x$BP)-WINDOW_BP)
  right <- min(chr_length[[chr]], max(x$BP)+WINDOW_BP)
  block_first <- floor((left-1)/CHUNK_BP)
  block_last <- floor((right-1)/CHUNK_BP)
  message("Ensembl gene reference: chr", chr, " (tiles ",
          block_first, "-", block_last, ")")
  for (block in seq.int(block_first, block_last)) {
    st <- as.numeric(block*CHUNK_BP+1)
    en <- min(as.numeric((block+1)*CHUNK_BP), chr_length[[chr]])
    tile <- fetch_tile(chr,st,en)
    ref_parts[[length(ref_parts)+1L]] <- tile
    Sys.sleep(0.12)  # reduce request rate; cached tiles are reused
  }
}

ref <- unique(rbindlist(ref_parts, fill=TRUE), by="Ensembl_ID")

ref <- ref[CHR %in% names(chr_length) & is.finite(START) & is.finite(END) &
             START>=1 & END>=START & valid_gene(Gene)]
if (!nrow(ref)) stop("Ensembl reference is empty")
setorder(ref, CHR, START, END, Ensembl_ID)
fwrite(ref, file.path(out_dir,"Ensembl_GRCh37_reference_used.txt"),sep="\t")
message("Reference genes: ",nrow(ref))

# 4. Map genomic positions to genes --------------------------
# findOverlaps returns genes intersecting [BP-500kb, BP+500kb].
# Prefer any protein_coding gene, even if another biotype is closer.
map_positions <- function(positions, ref, batch_size=SNP_BATCH) {
  parts <- list()
  for (chr in as.character(1:22)) {
    pos <- unique(positions[CHR==chr, .(CHR,BP)])
    if (!nrow(pos)) next
    g <- ref[CHR==chr]
    if (!nrow(g)) stop("No reference genes for chr",chr)
    gene_gr <- GRanges(seqnames=rep(chr,nrow(g)),
                       ranges=IRanges(start=as.integer(g$START),end=as.integer(g$END)))
    for (first in seq.int(1L,nrow(pos),by=batch_size)) {
      last <- min(first+batch_size-1L,nrow(pos))
      x <- pos[first:last]
      query <- GRanges(seqnames=rep(chr,nrow(x)),
                       ranges=IRanges(start=as.integer(pmax(1,x$BP-WINDOW_BP)),
                                      end=as.integer(pmin(chr_length[[chr]],x$BP+WINDOW_BP))))
      hits <- findOverlaps(query,gene_gr,ignore.strand=TRUE)
      out <- data.table(CHR=x$CHR,BP=x$BP,
                        Mapped_Gene=NA_character_,Biotype=NA_character_,
                        Distance_bp=NA_real_)
      if (length(hits)) {
        candidate <- data.table(i=queryHits(hits),j=subjectHits(hits))
        candidate[, `:=`(
          pc_rank=as.integer(!( !is.na(g$Biotype[j]) & g$Biotype[j]=="protein_coding" )),
          dist=pmax(g$START[j]-x$BP[i],x$BP[i]-g$END[j],0),
          symbol=g$Gene[j], ensid=g$Ensembl_ID[j]
        )]
        candidate[, overlap_len := fifelse(pc_rank==0L & dist==0,
            as.numeric(g$END[j]-g$START[j]+1),0)]
        setorder(candidate,i,pc_rank,dist,overlap_len,ensid)
        best <- unique(candidate,by="i")
        out$Mapped_Gene[best$i] <- g$Gene[best$j]
        out$Biotype[best$i] <- g$Biotype[best$j]
        out$Distance_bp[best$i] <- best$dist
      }
      parts[[length(parts)+1L]] <- out
    }
    message("Mapped chr",chr,": ",nrow(pos)," positions")
  }
  rbindlist(parts)
}

position_map <- map_positions(all_positions,ref)
if (nrow(position_map)!=nrow(all_positions)) stop("Not all positions were mapped")
setkey(position_map,CHR,BP)

# 5. Create 4 matched background & lead lists and audit old genes -----------
qc <- list()
for (pair in names(pair_data)) {
  x <- pair_data[[pair]]
  tested_map <- merge(x$tested,position_map,by=c("CHR","BP"),all.x=TRUE,sort=FALSE)
  lead_map <- merge(x$lead,position_map,by=c("CHR","BP"),all.x=TRUE,sort=FALSE)
  # Retain both the original all-biotype list and the coding-only sensitivity candidate.
  coding_genes <- write_genes(tested_map[Biotype=="protein_coding", Mapped_Gene],
      file.path(out_dir,paste0(pair,"_coding_background.txt")))
  if (length(coding_genes)!=18580L) warning(pair,": coding background differs from 18,580")
  bg_genes <- write_genes(tested_map$Mapped_Gene,
                          file.path(out_dir,paste0(pair,"_background.txt")))
  lead_genes <- write_genes(lead_map$Mapped_Gene,
                            file.path(out_dir,paste0(pair,"_lead_genes_same_rule.txt")))
  if (!length(bg_genes) || !length(lead_genes)) stop("Empty gene list: ",pair)
  absent <- setdiff(lead_genes,bg_genes)
  if (length(absent)) stop("Input genes are missing from background for ",pair,
                           ": ",paste(absent,collapse=","))

  lead_map[, Changed_From_Original :=
             valid_gene(Original_Gene) & (Original_Gene != Mapped_Gene)]
  fwrite(lead_map[,.(SNP,CHR,BP,Original_Gene,Mapped_Gene,Biotype,
                     Distance_bp,Changed_From_Original)],
         file.path(out_dir,paste0(pair,"_lead_mapping_QC.txt")),sep="\t")
  qc[[pair]] <- data.table(
    Pair=pair, PLEIO_Tested_SNPs=x$n_tested,
    SNPs_With_Position=nrow(x$tested), Unmatched_Position=x$n_unmatched,
    Mapped_Tested_SNPs=sum(valid_gene(tested_map$Mapped_Gene)),
    Coding_background_N=length(coding_genes), Coding_leads_outside=length(setdiff(lead_genes,coding_genes)),
    Background_Genes=length(bg_genes), Lead_SNPs=nrow(x$lead),
    Lead_Genes=length(lead_genes),
    Lead_Not_In_Background=length(absent),
    Original_Lead_Genes_Differ=sum(lead_map$Changed_From_Original,na.rm=TRUE)
  )
  message(pair,": background=",length(bg_genes),", lead=",length(lead_genes),
          ", old/new mapping differences=",qc[[pair]]$Original_Lead_Genes_Differ)
}

summary_dt <- rbindlist(qc)

fwrite(summary_dt,file.path(out_dir,"GO_background_summary.txt"),sep="\t")

print(summary_dt)

message("\nFinished: ",out_dir)
