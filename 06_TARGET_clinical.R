source('R/00_config.R',local=TRUE); require_pkgs('survival')
need('results/TARGET_analysis.rds'); a <- readRDS('results/TARGET_analysis.rds'); d <- a$train
# Missing metastasis stays missing; no imputation as non-metastatic.
d <- d[complete.cases(d[,c('time_months','event','risk','age_years','sex','metastasis')]),,drop=FALSE]
if(nrow(d)!=84L||sum(d$event)!=29L) stop('Expected 84 complete cases and 29 deaths. Inspect clinical variables.')
# Standardize risk in the complete-case analysis cohort. A sensitivity calculation
# using development-cohort SD is exported to resolve any historical scaling ambiguity.
d$risk_z <- as.numeric(scale(d$risk)); d$risk_z_all85 <- (d$risk-mean(a$train$risk))/sd(a$train$risk)
d$sex <- factor(d$sex); d$metastasis <- factor(d$metastasis)
if(all(c('Female','Male')%in%levels(d$sex))) d$sex <- relevel(d$sex,ref='Female')
if('Metastasis'%in%levels(d$metastasis)) d$metastasis <- relevel(d$metastasis,ref='Metastasis')
# Verify reference levels and units against original forest plot, not by choosing significance.
print(levels(d$sex)); print(levels(d$metastasis))
if(nlevels(d$sex)!=2||nlevels(d$metastasis)!=2) stop('Unexpected clinical factor levels; inspect original coding.')
fit <- survival::coxph(survival::Surv(time_months,event)~risk_z+age_years+sex+metastasis,data=d,x=TRUE)
fit_all <- survival::coxph(survival::Surv(time_months,event)~risk_z_all85+age_years+sex+metastasis,data=d,x=TRUE)
export <- function(f){s<-summary(f);data.frame(variable=rownames(s$coefficients),HR=s$conf.int[,'exp(coef)'],CI_low=s$conf.int[,'lower .95'],CI_high=s$conf.int[,'upper .95'],P=s$coefficients[,'Pr(>|z|)'])}
tab <- export(fit); save_tab(tab,'TARGET_multivariable_Cox_perSD'); save_tab(export(fit_all),'TARGET_multivariable_Cox_full_cohort_SD_audit')
save_tab(as.data.frame(survival::cox.zph(fit)$table) |> transform(variable=rownames(survival::cox.zph(fit)$table)),'TARGET_PH_assumption_test')
saveRDS(list(table=tab,n=nrow(d),events=sum(d$event),sex_levels=levels(d$sex),metastasis_levels=levels(d$metastasis)),'results/clinical_cox.rds')
print(tab)
