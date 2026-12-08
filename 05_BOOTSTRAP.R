source('R/00_config.R',local=TRUE); require_pkgs(c('survival','glmnet')); source('R/01_model_functions.R',local=TRUE)
need('results/TARGET_analysis.rds'); a <- readRDS('results/TARGET_analysis.rds')
CFG$lambda_rule <- 'lambda.min'
# The original implementation repeats SD filtering, scaling, univariate Cox and CV-LASSO.
# 500 draws, same seed schedule; only the fixed lambda.min procedure is assessed.
boot <- bootstrap_validate(a$expr,a$cl,a$model,B=CFG$bootstrap_B)
saveRDS(boot,'results/bootstrap_results.rds')
print(boot$summary)
print(summary(boot$iterations$n_genes))
writeLines(capture.output(sessionInfo()),'results/diagnostics/bootstrap_sessionInfo.txt')
