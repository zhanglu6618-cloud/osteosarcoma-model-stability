# Based on 骨肉瘤文章R包.R, lines 73–158. Optional raw-data route.
# Keep the uploaded historical matrix intact; save regenerated files under rebuilt/.
source('R/00_config.R',local=TRUE)
require_pkgs(c('SummarizedExperiment','edgeR'))
raw <- 'data_TARGET_OS/raw'; out <- 'data_TARGET_OS/rebuilt'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
need(file.path(raw,c('TARGET_OS_STAR_Counts_SE.rds','TARGET_OS_clinical.rds')))
se <- readRDS(file.path(raw,'TARGET_OS_STAR_Counts_SE.rds'))
clin <- as.data.frame(readRDS(file.path(raw,'TARGET_OS_clinical.rds')))
assays <- SummarizedExperiment::assayNames(se)
if (!'unstranded' %in% assays) stop('Cannot identify unstranded STAR counts. Inspect assayNames(se).')
if (assays[1] != 'unstranded') warning('Historical script used assay(se) (first assay); explicit unstranded used here as stated in manuscript.')
expr_counts <- SummarizedExperiment::assay(se,'unstranded')
raw_dim <- dim(expr_counts)
rownames(expr_counts) <- sub('\\.[0-9]+$','',rownames(expr_counts))
dge <- edgeR::DGEList(counts=expr_counts)
keep <- edgeR::filterByExpr(dge)
dge <- dge[keep,,keep.lib.sizes=FALSE]
dge <- edgeR::calcNormFactors(dge,method='TMM')
expr_logCPM <- edgeR::cpm(dge,log=TRUE,prior.count=1)
stopifnot(sum(keep)==nrow(expr_logCPM))
saveRDS(expr_logCPM,file.path(out,'TARGET_OS_logCPM_TMM.rds'))
# Reproduce historical clinical mapping, but stop on unresolved or duplicated matches.
colnames(clin) <- make.unique(colnames(clin))
pick <- function(x,pattern,override='') {
  if(nzchar(override)){if(!override %in% x) stop('Column missing: ',override); return(override)}
  hits <- grep(pattern,x,ignore.case=TRUE,value=TRUE)
  if(!length(hits)) stop('No matching column: ',pattern)
  if(length(hits)>1L) message('Historical first match for ',pattern,': ',hits[1],'; alternatives: ',paste(hits[-1],collapse=', '))
  hits[1]
}
death_col <- pick(names(clin),'days_to_death')
follow_col <- pick(names(clin),'days_to_last')
status_col <- pick(names(clin),'vital_status')
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
death <- num(clin[[death_col]]); follow <- num(clin[[follow_col]])
status <- tolower(trimws(as.character(clin[[status_col]])))
clin$OS_time <- ifelse(!is.na(death),death,follow)
# Do not silently treat unknown vital status as alive.
clin$OS_event <- ifelse(status %in% c('dead','deceased'),1L,ifelse(status=='alive',0L,NA_integer_))
sample_info <- as.data.frame(SummarizedExperiment::colData(se))
sample_info$barcode <- colnames(se)
id_se <- pick(names(sample_info),'case_id|submitter_id|patient',Sys.getenv('OS_SAMPLE_ID_COLUMN'))
id_cl <- pick(names(clin),'case_id|submitter_id|patient',Sys.getenv('OS_CLINICAL_ID_COLUMN'))
key <- as.character(clin[[id_cl]])
if(anyNA(key)||anyDuplicated(key)) stop('Clinical keys missing or duplicated; use original curated phenotype RDS instead.')
idx <- match(as.character(sample_info[[id_se]]),key)
# The historical left join preserves unmatched expression samples, with NA survival data.
pheno_bulk <- clin[idx,,drop=FALSE]
pheno_bulk$barcode <- sample_info$barcode
pheno_bulk$case_id <- as.character(sample_info[[id_se]])
common_samples <- intersect(colnames(expr_logCPM),pheno_bulk$barcode)
expr_bulk <- expr_logCPM[,common_samples,drop=FALSE]
pheno_bulk <- pheno_bulk[match(common_samples,pheno_bulk$barcode),,drop=FALSE]
stopifnot(nrow(expr_bulk)==sum(keep),identical(colnames(expr_bulk),pheno_bulk$barcode))
saveRDS(expr_bulk,file.path(out,'TARGET_OS_expr_logCPM_filtered.rds'))
saveRDS(pheno_bulk,file.path(out,'TARGET_OS_pheno_surv.rds'))
counts <- data.frame(stage=c('raw_STAR_counts','filterByExpr','TMM_logCPM','clinical_sample_matching'),
 genes=c(raw_dim[1],sum(keep),nrow(expr_logCPM),nrow(expr_bulk)),samples=c(raw_dim[2],ncol(dge),ncol(expr_logCPM),ncol(expr_bulk)))
write.csv(counts,file.path(out,'preprocessing_counts.csv'),row.names=FALSE)
writeLines(c(paste('assay:', 'unstranded'),paste('clinical columns:',death_col,follow_col,status_col,id_se,id_cl),capture.output(sessionInfo())),file.path(out,'preprocessing_session.txt'))
print(counts)
ref <- 'data_TARGET_OS/TARGET_OS_expr_logCPM_filtered.rds'
if(file.exists(ref)) {
  old <- readRDS(ref)
  print(all.equal(old,expr_bulk,tolerance=1e-10))
  writeLines(capture.output(all.equal(old,expr_bulk,tolerance=1e-10)),file.path(out,'compare_historical_matrix.txt'))
}
message('Rebuilt files saved separately. Review counts and identity before using OS_TARGET_DIR=data_TARGET_OS/rebuilt.')
