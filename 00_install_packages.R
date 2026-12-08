cran <- c('survival','glmnet','ggplot2','survminer','timeROC','pheatmap','patchwork')
bioc <- c('edgeR','SummarizedExperiment','AnnotationDbi','org.Hs.eg.db','GEOquery','Biobase')
for (pkg in cran) if (!requireNamespace(pkg,quietly=TRUE)) install.packages(pkg,repos='https://cloud.r-project.org')
if (!requireNamespace('BiocManager',quietly=TRUE)) install.packages('BiocManager',repos='https://cloud.r-project.org')
for (pkg in bioc) if (!requireNamespace(pkg,quietly=TRUE)) BiocManager::install(pkg,ask=FALSE,update=FALSE)
# TCGAbiolinks is only required to download original GDC inputs, not to run from saved matrices.
if (identical(Sys.getenv('OS_INSTALL_GDC'),'1') && !requireNamespace('TCGAbiolinks',quietly=TRUE))
  BiocManager::install('TCGAbiolinks',ask=FALSE,update=FALSE)
