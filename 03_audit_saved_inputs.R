# Quick audit: no model fitting, uses supplied historical files. Works in base R.
source('R/00_config.R',local=TRUE)
need(c('data_TARGET_OS/TARGET_OS_expr_logCPM_filtered.rds','reference/final_locked_model.rds'))
x <- readRDS('data_TARGET_OS/TARGET_OS_expr_logCPM_filtered.rds')
m <- readRDS('reference/final_locked_model.rds')
stopifnot(is.matrix(x)||is.data.frame(x),!isTRUE(m$empty))
audit <- data.frame(stage=c('saved_preprocessed_expression','variability_retained','univariable_Cox_candidates','LASSO_nonzero'),
 genes=c(nrow(x),length(m$scale$mu),m$screen_n,length(m$coef)))
save_tab(audit,'Archived_input_audit')
print(audit); print(m$coef); print(dim(x))
stopifnot(nrow(x)==17093L,length(m$scale$mu)==10547L,m$screen_n==1447L,setequal(names(m$coef),expected_genes))
message('Archived inputs agree with the manuscript screening counts. Raw filterByExpr count is directly checked only by script 02.')
