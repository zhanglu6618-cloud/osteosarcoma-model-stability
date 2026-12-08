# Adapted from 02_GSE21257_VALIDATION.R (original final external assessment).
suppressPackageStartupMessages({
  library(survival)
  library(timeROC)
})
source('R/00_config.R',local=TRUE); require_pkgs(c('survival','ggplot2','timeROC'))
local({
  geo_dir <- Sys.getenv('OS_GEO_DIR','GSE21257')
  CFG <- list(project=getwd(),expr_file=file.path(geo_dir,'GSE21257_expr_gene.rds'),
   pheno_file=file.path(geo_dir,'GSE21257_pheno_raw.rds'),model_file='results/final_locked_model.rds',
   out_dir='results/GSE21257',times_months=c(12,36,60),expression_comparable_to_TARGET=FALSE,target_training_cutoff=NA_real_)
req <- c("survival", "ggplot2")
missing <- req[!vapply(req, requireNamespace, logical(1), quietly=TRUE)]
if(length(missing)) stop("Install required R packages: ", paste(missing,collapse=", "))
P <- function(path) file.path(CFG$project,path)
out <- P(CFG$out_dir)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
if(!dir.exists(out)) stop("Cannot create output directory: ",out)
savecsv <- function(x,name) utils::write.csv(x,file.path(out,name),row.names=FALSE,fileEncoding="UTF-8")
msg <- function(...) message(paste0(...,collapse=""))

# 1. Locked model
model <- readRDS(P(CFG$model_file))
genes <- c("ACTA2","GBP1","UHRF2","COL13A1")
if(!is.list(model) || isTRUE(model$empty) || !setequal(as.character(model$selected),genes))
  stop("Locked model is missing, empty, or is not the intended four-gene model")
if(!all(genes %in% names(model$coef))) stop("Missing model coefficients")
beta <- as.numeric(model$coef[genes]); names(beta) <- genes
mu_target <- model$scale$mu[genes]
sd_target <- model$scale$sd[genes]
if(any(!is.finite(beta)) || any(!is.finite(mu_target)) || any(!is.finite(sd_target)) || any(sd_target<=0))
  stop("Invalid coefficients or TARGET scaling parameters")
savecsv(data.frame(gene=genes,coefficient=beta,target_mean=mu_target,target_sd=sd_target),"01_locked_signature.csv")

# 2. Data read, gene/sample identity checks
expr <- readRDS(P(CFG$expr_file))
pheno <- as.data.frame(readRDS(P(CFG$pheno_file)))
if(is.data.frame(expr)) expr <- as.matrix(expr)
if(!is.matrix(expr) || !is.numeric(expr) || is.null(rownames(expr)) || is.null(colnames(expr)))
  stop("Expression must be numeric matrix with gene and sample dimnames")
if(!all(genes %in% rownames(expr)) && all(genes %in% colnames(expr))) expr <- t(expr)
if(!all(genes %in% rownames(expr))) stop("Missing signature genes: ",paste(setdiff(genes,rownames(expr)),collapse=", "))
if(anyDuplicated(rownames(expr)) || anyDuplicated(colnames(expr))) stop("Duplicate gene or sample IDs in expression matrix")
if(!all(c("geo_accession","status:ch1") %in% names(pheno))) stop("Expected GEO phenotype columns absent")
ids <- trimws(as.character(pheno$geo_accession))
if(anyNA(ids) || anyDuplicated(ids) || any(!nzchar(ids))) stop("Invalid phenotype sample IDs")

# 3. Parse textual survival outcome: e.g. "Deceased after 27 months." or
# "Alive at 46 months after diagnosis of the primary tumor".
raw_status <- trimws(as.character(pheno[["status:ch1"]]))
status <- ifelse(grepl("^Deceased\\b",raw_status,ignore.case=TRUE),1L,
                 ifelse(grepl("^Alive\\b",raw_status,ignore.case=TRUE),0L,NA_integer_))
# Extract FIRST duration after deceased/alive, not any later durations.
rx <- "^(?:Deceased|Alive)\\s+(?:at|after)\\s+([0-9]+(?:\\.[0-9]+)?)\\s+months?\\b"
matched <- regexec(rx,raw_status,ignore.case=TRUE,perl=TRUE)
parts <- regmatches(raw_status,matched)
time <- vapply(parts,function(x) if(length(x)>=2) as.numeric(x[2]) else NA_real_,numeric(1))
clinical_all <- data.frame(sample_id=ids,os_months=time,event=status,status_original=raw_status)
invalid <- is.na(time) | !is.finite(time) | time<=0 | is.na(status)
savecsv(clinical_all,"02_all_phenotype_parsed.csv")
if(any(invalid)) {
  savecsv(clinical_all[invalid,,drop=FALSE],"02_UNPARSED_STOP.csv")
  stop("Unparsed/invalid survival outcomes: ",sum(invalid),"; inspect 02_UNPARSED_STOP.csv. No silent exclusions.")
}
common <- intersect(colnames(expr),clinical_all$sample_id)
if(length(common)<15) stop("Fewer than 15 matched samples; inspect GSM IDs")
clinical <- clinical_all[match(common,clinical_all$sample_id),,drop=FALSE]
mat <- expr[genes,common,drop=FALSE]
if(!identical(colnames(mat),clinical$sample_id)) stop("Sample order mismatch")
if(any(!is.finite(mat))) stop("Missing/nonfinite signature gene expression; inspect data before analysis")
if(any(apply(mat,1,sd)<=0)) stop("A gene has zero external standard deviation")
msg("Matched GSE21257: n=",nrow(clinical)," deaths=",sum(clinical$event)," censored=",sum(clinical$event==0))
savecsv(clinical,"03_matched_clinical.csv")
savecsv(data.frame(gene=genes,external_mean=rowMeans(mat),external_sd=apply(mat,1,sd),target_mean=mu_target,target_sd=sd_target),"04_expression_scale_diagnostics.csv")

# 4. External within-cohort Z normalization: EXPLORATORY, not strictly transported model.
mu_external <- rowMeans(mat);sd_external <- apply(mat,1,sd)
z_external <- sweep(sweep(mat,1,mu_external,"-"),1,sd_external,"/")
clinical$risk_external_z <- as.numeric(crossprod(beta,z_external))
score_cols <- "risk_external_z"
if(isTRUE(CFG$expression_comparable_to_TARGET)) {
  z_target <- sweep(sweep(mat,1,mu_target,"-"),1,sd_target,"/")
  clinical$risk_TARGET_frozen <- as.numeric(crossprod(beta,z_target))
  score_cols <- c(score_cols,"risk_TARGET_frozen")
}
savecsv(clinical,"05_patient_risk_scores.csv")

# 5. Continuous Cox HR, C-index (higher risk = shorter OS), and PH diagnostics
analyze_score <- function(score_col) {
  d <- data.frame(time=clinical$os_months,event=clinical$event,risk=clinical[[score_col]])
  fit <- survival::coxph(survival::Surv(time,event)~risk,data=d,x=TRUE)
  cidx <- survival::concordance(survival::Surv(time,event)~risk,data=d,reverse=TRUE)
  ci <- stats::confint(fit)[1,]
  zph <- survival::cox.zph(fit)
  tab <- data.frame(method=score_col,n=nrow(d),deaths=sum(d$event),
    C_index=unname(cidx$concordance),C_index_SE=sqrt(unname(cidx$var)),
    HR_per_one_score_unit=unname(exp(coef(fit)[1])),HR_CI_low=exp(ci[1]),HR_CI_high=exp(ci[2]),
    Cox_p=unname(summary(fit)$coefficients[1,"Pr(>|z|)"]),PH_p=unname(zph$table[1,"p"]))
  list(table=tab,fit=fit)
}
continuous <- lapply(score_cols,analyze_score)
names(continuous) <- score_cols
savecsv(do.call(rbind,lapply(continuous,`[[`,"table")),"06_continuous_cox_Cindex.csv")

# 6. KM using external median, exploratory only; not frozen TARGET classification
for(s in score_cols) {
  d <- clinical
  cutoff <- if(s=="risk_TARGET_frozen" && is.finite(CFG$target_training_cutoff))
    CFG$target_training_cutoff else stats::median(d[[s]])
  label <- if(s=="risk_TARGET_frozen" && is.finite(CFG$target_training_cutoff))
    "predefined TARGET training cutoff" else "external median (exploratory)"
  d$group <- factor(ifelse(d[[s]]>cutoff,"High","Low"),levels=c("Low","High"))
  if(length(unique(d$group))<2) stop("KM groups empty for ",s)
  sf <- survival::survfit(survival::Surv(os_months,event)~group,data=d)
  sdif <- survival::survdiff(survival::Surv(os_months,event)~group,data=d)
  pval <- stats::pchisq(sdif$chisq,df=1,lower.tail=FALSE)
  savecsv(data.frame(method=s,cutoff=cutoff,cutoff_type=label,low_n=sum(d$group=="Low"),high_n=sum(d$group=="High"),logrank_p=pval),paste0("07_KM_statistics_",s,".csv"))
  ss <- summary(sf)
  # Construct proper step curves separately, including time zero.
  plotdat <- do.call(rbind,lapply(levels(d$group),function(g) {
    sel <- sub("^group=","",ss$strata)==g
    data.frame(time=c(0,ss$time[sel]),surv=c(1,ss$surv[sel]),group=g)
  }))
  plotdat$group <- factor(plotdat$group,levels=c("Low","High"))
  gp <- ggplot2::ggplot(plotdat,ggplot2::aes(x=time,y=surv,color=group))+
    ggplot2::geom_step(linewidth=0.9)+ggplot2::coord_cartesian(ylim=c(0,1))+
    ggplot2::theme_bw(base_size=12)+
    ggplot2::labs(x="Overall survival (months)",y="Survival probability",color="Risk group",
      title=paste("GSE21257",s),subtitle=paste0(label,"; log-rank P=",signif(pval,3)))
  ggplot2::ggsave(file.path(out,paste0("07_KM_",s,".pdf")),gp,width=7,height=5)
}

# 7. Time-dependent AUC. Check available cases/events at each requested time.
if(requireNamespace("timeROC",quietly=TRUE)) {
  allauc <- list()
  for(s in score_cols) for(tt in CFG$times_months) {
    cases <- sum(clinical$event==1 & clinical$os_months<=tt)
    at_risk_beyond <- sum(clinical$os_months>tt)
    if(cases<2 || at_risk_beyond<2) {
      msg("Skip AUC ",s," at ",tt," months: too few cases/controls")
      next
    }
    # Request two times to prevent timeROC from replacing a single time with zero.
    ro <- tryCatch(timeROC::timeROC(T=clinical$os_months,delta=clinical$event,
      marker=clinical[[s]],cause=1,times=c(tt,tt+1e-4),weighting="marginal",iid=FALSE),
      error=function(e){msg("timeROC failed: ",conditionMessage(e));NULL})
    if(!is.null(ro)) allauc[[length(allauc)+1L]] <- data.frame(method=s,month=tt,
      AUC=as.numeric(ro$AUC[which.min(abs(ro$times-tt))]),cases=cases,controls_beyond=at_risk_beyond)
  }
  if(length(allauc)) savecsv(do.call(rbind,allauc),"08_time_dependent_AUC.csv")
} else msg("Optional package timeROC not installed: AUC calculation skipped. install.packages('timeROC')")


if(nrow(clinical)!=53L||sum(clinical$event)!=23L) stop('Expected GSE21257 53 patients / 23 deaths; inspect inputs.')
# Plot-source ROC coordinates at the exact requested time, not 1-FP.
roc_list <- lapply(CFG$times_months,function(tt){
  r <- timeROC::timeROC(T=clinical$os_months,delta=clinical$event,marker=clinical$risk_external_z,
                         cause=1,times=c(tt,tt+1e-4),weighting='marginal',iid=FALSE)
  j <- which.min(abs(r$times-tt)); data.frame(month=tt,FP=r$FP[,j],TP=r$TP[,j],AUC=r$AUC[j])
})
roc <- do.call(rbind,roc_list); savecsv(roc,'ROC_coordinates.csv')
cc <- continuous[['risk_external_z']]$table
cc$CI_low <- cc$C_index-qnorm(.975)*cc$C_index_SE; cc$CI_high <- cc$C_index+qnorm(.975)*cc$C_index_SE
savecsv(cc,'Cindex_with_95CI.csv')
saveRDS(list(clinical=clinical,z=z_external,roc=roc,cindex=cc,auc=unique(roc[,c('month','AUC')])), 'results/GSE21257_analysis.rds')
writeLines(capture.output(sessionInfo()),'results/diagnostics/GSE21257_sessionInfo.txt')
})
