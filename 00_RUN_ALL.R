# Run in a fresh R session from this project's root.
# This does not install packages, download data, overwrite archived inputs or run deleted analyses.
source('R/00_config.R',local=TRUE)
required <- c(file.path(Sys.getenv('OS_TARGET_DIR','data_TARGET_OS'),c('TARGET_OS_expr_logCPM_filtered.rds','TARGET_OS_pheno_surv.rds')),
 file.path(Sys.getenv('OS_GEO_DIR','GSE21257'),c('GSE21257_expr_gene.rds','GSE21257_pheno_raw.rds')),'reference/final_locked_model.rds')
need(required)
require_pkgs(c('survival','glmnet','AnnotationDbi','org.Hs.eg.db','ggplot2','survminer','timeROC','pheatmap','patchwork'))
writeLines(c(paste('Started',Sys.time()),paste('R',getRversion())), 'results/analysis_log.txt')
# No network or raw downloads by default; historical saved inputs preferred.
for (f in c('03_audit_saved_inputs.R','04_TARGET_OS_model.R','05_BOOTSTRAP.R','06_TARGET_clinical.R','08_GSE21257_assessment.R','10_check_manuscript.R','09_FIGURES.R')) {
  message('Running ',f); sys.source(f,envir=new.env(parent=globalenv()))
}
message('Done. Check results/tables/Manuscript_reproduction_check.csv before submission.')
