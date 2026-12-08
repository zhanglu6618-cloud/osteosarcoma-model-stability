# Optional: original GDC retrieval. New GDC releases can differ from the historical dataset.
# Do not overwrite the original data files; downloaded results are saved in a separate folder.
if (!requireNamespace('TCGAbiolinks',quietly=TRUE)) stop('Install TCGAbiolinks first (OS_INSTALL_GDC=1).')
out <- 'data_TARGET_OS/raw'; dir.create(out,recursive=TRUE,showWarnings=FALSE)
q <- TCGAbiolinks::GDCquery(project='TARGET-OS',data.category='Transcriptome Profiling',
                            data.type='Gene Expression Quantification',workflow.type='STAR - Counts')
TCGAbiolinks::GDCdownload(q,directory=file.path(out,'GDCdata'))
se <- TCGAbiolinks::GDCprepare(q,directory=file.path(out,'GDCdata'))
saveRDS(se,file.path(out,'TARGET_OS_STAR_Counts_SE.rds'))
clin <- TCGAbiolinks::GDCquery_clinic(project='TARGET-OS',type='clinical')
saveRDS(clin,file.path(out,'TARGET_OS_clinical.rds'))
saveRDS(q,file.path(out,'GDC_query.rds'))
writeLines(c(as.character(Sys.time()),capture.output(sessionInfo())),file.path(out,'download_session.txt'))
