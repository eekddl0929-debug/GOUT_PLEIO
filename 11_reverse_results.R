# Reverse MR results of all methods with FDR. Run after steps 7-9.
source("02_mr/00_common.R")
FDR_BY <- c("Outcome","Method")  # BH within gout GWAS and each MR method, over available diseases.
x<-read_data(file.path(REV_DIR,"Reverse_Steiger_MR_results.csv"))
z<-data.table(Exposure=norm_trait(x[["Exposure"]]),Outcome=gwas_label(getv(x,c("Gout_definition","gout_definition"),TRUE)),
 Method=method_name(getv(x,c("method","Method"),TRUE)),N_SNPs=as.integer(num(getv(x,c("nsnp","n_iv","N_SNPs")))),
 Beta=num(getv(x,c("b","Beta"),TRUE)),SE=num(getv(x,c("se","SE"),TRUE)),P=num(getv(x,c("pval","P"),TRUE)))
z<-z[Exposure %chin% OUTCOMES & Method %chin% c("Inverse-variance weighted","Weighted median","MR-Egger")]
z <- add_or(z)
rr <- read_data(file.path(REV_DIR,"MR_RAPS","Reverse_Steiger_RAPS_Main_MR.csv"))[Spec=="Main_huber_OD"]
rh <- rr[,.(Exposure=norm_trait(Exposure),Outcome=gwas_label(Gout_definition),Method="MR-RAPS",N_SNPs=nsnp,Beta=b,SE=se,P=P_value)]
z <- rbindlist(list(z,add_or(rh)),use.names=TRUE)
prfile<-file.path(REV_DIR,"MR_PRESSO","Reverse_Steiger_PRESSO_Main_MR.csv")
if(!file.exists(prfile)) stop(prfile)
{
 p<-read_data(prfile)
 p<-p[!grepl("correct",Analysis,ignore.case=TRUE) | nsnp_used<nsnp_input]
 if (any(!is.finite(p$P_value) | p$P_value<0 | p$P_value>1 | !is.finite(p$b) | !is.finite(p$se) | p$se<=0)) stop("Incomplete reverse MR-PRESSO estimates")
 pz<-data.table(Exposure=norm_trait(getv(p,"Exposure",TRUE)),Outcome=gwas_label(getv(p,c("Gout_definition","gout_definition"),TRUE)),
 Method=fifelse(grepl("correct",getv(p,"Analysis",TRUE),ignore.case=TRUE),"MR-PRESSO (Outlier-corrected)","MR-PRESSO (Raw)"),
 N_SNPs=as.integer(num(p$nsnp_used)),Beta=num(getv(p,c("b","Beta"))),SE=num(getv(p,c("se","SE"))),P=num(getv(p,c("P_value","pval","P"))))
 if("OR"%in%names(p)) pz[,OR:=num(p$OR)]
 if("OR_LCI"%in%names(p))pz[,OR_lower:=num(p$OR_LCI)]
 if("OR_UCI"%in%names(p))pz[,OR_upper:=num(p$OR_UCI)]
 pz<-add_or(pz); pz<-pz[Exposure%chin%OUTCOMES & is.finite(Beta)&is.finite(SE)&SE>0&is.finite(P)]
 z<-rbindlist(list(z,pz),use.names=TRUE,fill=TRUE)
}
z<-z[is.finite(Beta)&is.finite(SE)&SE>0&is.finite(P)]
if(anyDuplicated(z,by=c("Exposure","Outcome","Method")))stop("Duplicate reverse MR method per trait")
# BH adjustment within each gout GWAS and method across the five diseases.
for (d in DEFS) for(t in OUTCOMES) {
 a <- z[Exposure==t & Outcome==gwas_label(d) & Method!="MR-PRESSO (Outlier-corrected)"]
 if(nrow(a)!=5 || uniqueN(a$N_SNPs)!=1L || anyNA(a$N_SNPs)) stop("Incomplete reverse inputs: ",d," / ",t)
}
z[,FDR:=p.adjust(P,method="BH"),by=FDR_BY]
z <- z[, .(Exposure,Outcome,Method,N_SNPs,Beta,SE,OR,OR_lower,OR_upper,P,FDR)]
fwrite(z, file.path(ROOT,"reverse_mr_results.csv"), na="NA")
message("Saved ", nrow(z), " rows: ", file.path(ROOT,"reverse_mr_results.csv"))
