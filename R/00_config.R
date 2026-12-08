options(stringsAsFactors=FALSE)
CFG <- list(seed=20261017L, min_events=10L, nfolds=5L, lambda_rule='lambda.1se',
            filter_sd_quantile=.30, screen_p=.05, bootstrap_B=500L, target_time_unit='days')
# Default is a fresh model fit, not reuse of the archived fitted model.
# Do not run from an old project root; paths are relative to this package.
if (!file.exists('R/01_model_functions.R')) stop('Set working directory to the extracted project root.')
for (d in c('results','results/tables','results/figures','results/diagnostics')) dir.create(d,recursive=TRUE,showWarnings=FALSE)
require_pkgs <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing)) stop('Missing R packages: ',paste(missing,collapse=', '),'. Run 00_install_packages.R.')
}
need <- function(paths) { miss <- paths[!file.exists(paths)]; if(length(miss)) stop('Missing input: ',paste(miss,collapse='; ')) }
save_tab <- function(x,n) utils::write.csv(as.data.frame(x),file.path('results/tables',paste0(n,'.csv')),row.names=FALSE,na='')
logmsg <- function(...) { s<-paste0(...,collapse=''); message(s); cat(s,'\n',file='results/analysis_log.txt',append=TRUE) }
expected_genes <- c('ACTA2','GBP1','UHRF2','COL13A1')
