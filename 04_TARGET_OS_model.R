source('R/00_config.R',local=TRUE)
require_pkgs(c('survival','glmnet','AnnotationDbi','org.Hs.eg.db'))
source('R/01_model_functions.R',local=TRUE)
set.seed(CFG$seed)
input <- Sys.getenv('OS_TARGET_DIR','data_TARGET_OS')
exfile <- file.path(input,'TARGET_OS_expr_logCPM_filtered.rds')
clfile <- file.path(input,'TARGET_OS_pheno_surv.rds')
need(c(exfile,clfile))
raw_expr <- readRDS(exfile)
expr <- collapse_gene(raw_expr)
cl <- clinical_clean(as.data.frame(readRDS(clfile)),unit=CFG$target_time_unit)
common <- intersect(colnames(expr),cl$sample_id)
cl <- cl[match(common,cl$sample_id),,drop=FALSE]; expr <- expr[,common,drop=FALSE]
stopifnot(identical(colnames(expr),cl$sample_id),!anyDuplicated(colnames(expr)))
logmsg('TARGET: n=',nrow(cl),' deaths=',sum(cl$event),' genes=',nrow(expr))
if(nrow(cl)!=85L||sum(cl$event)!=29L) stop('Historical cohort expected 85 patients / 29 deaths. Inspect phenotype and sample match.')
# Exactly the original candidate selection and seed for both lambda rules.
models <- lapply(c('lambda.min','lambda.1se'),function(rule) fit_signature(expr,cl,lambda_rule=rule))
names(models) <- c('lambda.min','lambda.1se')
comparison <- do.call(rbind,lapply(names(models),function(rule){
 m <- models[[rule]]
 data.frame(rule=rule,n_genes=if(isTRUE(m$empty)) 0L else m$n_genes,
  apparent_C=if(isTRUE(m$empty)) NA_real_ else cindex(cl$time_months,cl$event,score_signature(m,expr)))
}))
save_tab(comparison,'LASSO_rule_comparison')
print(comparison)
# Historical workflow: lambda.1se returned zero, then continued with lambda.min.
# Never select a penalty using GSE outcomes or force a four-gene fit.
if(!isTRUE(models[['lambda.1se']]$empty)) stop('lambda.1se is nonempty in this environment; historical result not reproduced. Inspect LASSO_rule_comparison.csv.')
CFG$lambda_rule <- 'lambda.min'; model <- models[['lambda.min']]
if(isTRUE(model$empty)) stop('lambda.min returned an empty model.')
counts <- data.frame(stage=c('saved_preprocessed_Ensembl','annotation_and_collapse','variability_retained','univariable_Cox_P_lt_0.05','LASSO_lambda.1se','LASSO_lambda.min'),
 genes=c(nrow(raw_expr),nrow(expr),length(model$scale$mu),model$screen_n,comparison$n_genes[comparison$rule=='lambda.1se'],model$n_genes))
save_tab(counts,'Gene_screening_flow'); print(counts)
coef_tab <- data.frame(gene=names(model$coef),coefficient=as.numeric(model$coef))
save_tab(coef_tab,'FINAL_signature_coefficients')
saveRDS(model,'results/diagnostics/refitted_model_candidate.rds')
need('reference/final_locked_model.rds'); reference <- readRDS('reference/final_locked_model.rds')
if(setequal(names(reference$coef),names(model$coef))) {
 delta <- data.frame(gene=names(model$coef),refit=as.numeric(model$coef),archived=as.numeric(reference$coef[names(model$coef)]))
 delta$difference <- delta$refit-delta$archived; save_tab(delta,'Coefficient_reproduction_check')
} else stop('Selected genes differ from archived model; inspect candidate RDS and coefficient CSV. No substitution made.')
if(!identical(as.integer(counts$genes),c(17093L,15067L,10547L,1447L,0L,4L)) || max(abs(delta$difference))>1e-6)
 stop('Refit differs from archived result. Check package versions and data provenance; do not overwrite manuscript results.')
# Save only after checks; archived model is never overwritten.
saveRDS(model,'results/final_locked_model.rds')
risk <- as.numeric(score_signature(model,expr)); cut <- median(risk)
train <- data.frame(sample_id=cl$sample_id,time_months=cl$time_months,event=cl$event,risk=risk,
 group=ifelse(risk>cut,'High','Low'),age_years=cl$age_years,sex=cl$sex,metastasis=cl$metastasis)
save_tab(train,'TARGET_patient_risk_scores')
saveRDS(list(expr=expr,cl=cl,train=train,model=model,comparison=comparison),'results/TARGET_analysis.rds')
reverse_fit <- survival::survfit(survival::Surv(time_months,1-event)~1,data=cl)
save_tab(data.frame(n=nrow(cl),deaths=sum(cl$event),median_observed_months=median(cl$time_months),
 min_observed_months=min(cl$time_months),max_observed_months=max(cl$time_months),
 median_followup_reverseKM_months=as.numeric(summary(reverse_fit)$table['median'])), 'TARGET_cohort_summary')
writeLines(capture.output(sessionInfo()),'results/diagnostics/TARGET_sessionInfo.txt')

# Table 1 source values: retain missing categories and show both follow-up definitions.
cat_table <- function(x, label) {
 x <- as.character(x); x[is.na(x)|!nzchar(x)] <- 'Missing'
 z <- table(x); data.frame(characteristic=label,category=names(z),n=as.integer(z),percent=100*as.integer(z)/length(x))
}
save_tab(rbind(cat_table(cl$sex,'Sex'),cat_table(cl$metastasis,'Metastasis'),cat_table(ifelse(cl$event==1,'Death','Censored/alive'),'Survival status')),'Table1_categorical')
save_tab(data.frame(characteristic=c('Age years','Observed survival months','Reverse-KM follow-up months'),median=c(median(cl$age_years,na.rm=TRUE),median(cl$time_months),as.numeric(summary(reverse_fit)$table['median'])),minimum=c(min(cl$age_years,na.rm=TRUE),min(cl$time_months),NA_real_),maximum=c(max(cl$age_years,na.rm=TRUE),max(cl$time_months),NA_real_)),'Table1_continuous')
