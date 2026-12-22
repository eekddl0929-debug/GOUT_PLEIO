# Forward MR results of all methods with FDR. Run after steps 2 and 3 for both gout GWAS.
source("02_mr/00_common.R")

# BH family: the five diseases within each gout GWAS and method.
FDR_BY <- c("Exposure","Instrument_set","Method")

rows <- list()
for(def in DEFS) for(tr in OUTCOMES) {
 base <- file.path(ROOT,paste0("GOUT_",def))
 {
  inst <- "Steiger-filtered"

  f <- choose_trait_file(base,tr,"steiger_mr",optional=FALSE)
  x <- read_data(f); z <- data.table(Exposure=gwas_label(def),Outcome=norm_trait(tr),Instrument_set=inst,
      Method=method_name(getv(x,c("method","Method"),TRUE)),
      N_SNPs=as.integer(num(getv(x,c("nsnp","n_iv","N_SNPs")))),Beta=num(getv(x,c("b","Beta"),TRUE)),
      SE=num(getv(x,c("se","SE"),TRUE)),P=num(getv(x,c("pval","P","p.value"),TRUE)))
  z <- z[!is.na(Method)]; z <- add_or(z); rows[[paste(def,tr,inst)]] <- z
 }
 # PRESSO summary is for Steiger-filtered input; no corrected row when no outlier was detected.
 pf <- file.path(base,"2.steiger","result","mr_presso_summary.csv")
 if(!file.exists(pf)) stop("Missing PRESSO summary: ",pf)
 {
  p <- read_data(pf); ov <- norm_trait(getv(p,c("Outcome","outcome")))
  pp <- p[ov==norm_trait(tr)]
  if(nrow(pp)!=1L || !is.finite(num(pp$n_outliers))) stop("Missing/duplicate PRESSO row: ",def," ",tr)
  if(any(tolower(pp$Exposure)!=tolower(gwas_label(def)))) stop("Mismatched PRESSO GWAS label")
  if(nrow(pp)) {
   pz <- list()
   for(kind in c("Raw","Corrected")) {
     v <- num(getv(pp,paste0(kind,"_OR"))); lo <- num(getv(pp,paste0(kind,"_OR_lower"))); hi <- num(getv(pp,paste0(kind,"_OR_upper")))
     pv <- num(getv(pp,paste0(kind,"_P")))
     ok <- is.finite(v)&v>0&is.finite(lo)&lo>0&is.finite(hi)&hi>0&is.finite(pv)
     if(kind=="Corrected") ok <- ok & num(getv(pp,"n_outliers")) > 0
     if(!any(ok) && (kind=="Raw" || num(pp$n_outliers)>0)) stop("Incomplete PRESSO estimates: ",def," ",tr)
     if(any(ok)) { q <- pp[ok]; zz <- data.table(Exposure=gwas_label(def),Outcome=norm_trait(tr),Instrument_set="Steiger-filtered",
          Method=paste0("MR-PRESSO (",if(kind=="Raw") "Raw" else "Outlier-corrected",")"),
          N_SNPs=as.integer(num(getv(q,if(kind=="Raw") "nsnp" else "Corrected_nsnp"))),Beta=log(v[ok]),
          SE=(log(hi[ok])-log(lo[ok]))/(2*1.96),OR=v[ok],OR_lower=lo[ok],OR_upper=hi[ok],P=pv[ok]); pz[[kind]]<-zz }
   }
   rows[[paste(def,tr,"PRESSO")]] <- rbindlist(pz,fill=TRUE)
  }
 }
}
if(!length(rows)) stop("No MR results found")
d <- rbindlist(rows,fill=TRUE); d <- d[is.finite(Beta)&is.finite(SE)&SE>0&is.finite(P)];
if(anyDuplicated(d,by=c("Exposure","Outcome","Instrument_set","Method"))) stop("Duplicate MR row keys")
methods <- c("Inverse-variance weighted","Weighted median","MR-Egger","MR-RAPS","MR-PRESSO (Raw)","MR-PRESSO (Outlier-corrected)")
d <- d[Method %in% methods]
if (any(d$P < 0 | d$P > 1) || anyNA(d$N_SNPs) || any(d$N_SNPs<1L)) stop("Bad MR fields")
for(g in gwas_label(DEFS)) for(tr in OUTCOMES) {
  a <- d[Exposure==g & Outcome==tr]
  b <- a[Method!=methods[6]]
  if(!setequal(b$Method,methods[1:5]) || uniqueN(b$N_SNPs)!=1L) stop("Incomplete/discordant MR inputs: ",g," ",tr)
  if(nrow(a)==6L && a[Method==methods[6],N_SNPs]>=b$N_SNPs[1]) stop("Check corrected SNP count")
}
d[,FDR:=p.adjust(P,method="BH"),by=FDR_BY]
d <- d[order(Exposure,match(Outcome,OUTCOMES),match(Method,methods))]
# The SE of MR-PRESSO is reconstructed from the confidence interval.
d <- d[, .(Exposure,Outcome,Method,N_SNPs,Beta,SE,OR,OR_lower,OR_upper,P,FDR)]
fwrite(d, file.path(ROOT,"forward_mr_results.csv"), na="NA")
message("Saved ", nrow(d), " rows: ", file.path(ROOT,"forward_mr_results.csv"))
