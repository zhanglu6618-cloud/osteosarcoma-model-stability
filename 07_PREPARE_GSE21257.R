source('R/00_config.R',local=TRUE); require_pkgs(c('GEOquery','Biobase'))
# Optional: use original archived GSE RDS files whenever available.
# A current GEO download is not guaranteed identical to the historical input.
out <- 'GSE21257/rebuilt'; dir.create(out,recursive=TRUE,showWarnings=FALSE)
local <- 'GSE21257/GSE21257_series_matrix.txt.gz'
if(file.exists(local)) gse <- GEOquery::getGEO(filename=local) else gse <- GEOquery::getGEO('GSE21257',GSEMatrix=TRUE)
if(is.list(gse)) {if(length(gse)!=1L) stop('Multiple series matrices; verify original platform.');gse<-gse[[1]]}
x <- Biobase::exprs(gse); pheno <- Biobase::pData(gse); fdata <- Biobase::fData(gse)
sym_col <- grep('symbol',colnames(fdata),ignore.case=TRUE,value=TRUE)[1]
if(is.na(sym_col)) stop('No gene-symbol annotation column; provide archived gene RDS.')
sym <- fdata[[sym_col]]; names(sym)<-rownames(fdata); sym<-as.character(sym[rownames(x)])
keep <- !is.na(sym)&sym!=''; x<-x[keep,,drop=FALSE]; sym<-sym[keep]
# Historical preprocessing: mean across probes with identical symbol, no added normalization.
expr_gene <- rowsum(x,group=sym)/as.vector(table(sym))
saveRDS(expr_gene,file.path(out,'GSE21257_expr_gene.rds')); saveRDS(pheno,file.path(out,'GSE21257_pheno_raw.rds'))
writeLines(c(paste('symbol column:',sym_col),capture.output(sessionInfo())),file.path(out,'sessionInfo.txt'))
message('Review rebuilt files; set OS_GEO_DIR=GSE21257/rebuilt only after checking data provenance.')
