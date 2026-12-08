source('R/00_config.R',local=TRUE); require_pkgs(c('ggplot2','patchwork','pheatmap','survminer','survival'))
need(c('results/TARGET_analysis.rds','results/bootstrap_results.rds','results/clinical_cox.rds','results/GSE21257_analysis.rds'))
local({
  library(ggplot2); library(patchwork)
  a <- readRDS('results/TARGET_analysis.rds'); b <- readRDS('results/bootstrap_results.rds')
  g <- readRDS('results/GSE21257_analysis.rds'); cox <- readRDS('results/clinical_cox.rds')
  cols <- c(Low='#2878B5',High='#C93535')
  theme_set(theme_bw(base_size=12))
  save <- function(p,name,w,h) {
    ggsave(file.path('results/figures',paste0(name,'.pdf')),p,width=w,height=h,units='in',limitsize=FALSE)
    ggsave(file.path('results/figures',paste0(name,'.tiff')),p,width=w,height=h,units='in',dpi=600,compression='lzw',limitsize=FALSE)
  }
  # Keep panels identifiable even when used independently.
  grouped <- function(d) {d <- d[order(d$risk),,drop=FALSE]; d$rank<-seq_len(nrow(d)); d$group<-factor(ifelse(d$risk>median(d$risk),'High','Low'),levels=c('Low','High')); d}
  risk_plot <- function(d) ggplot(d,aes(rank,risk,color=group))+geom_point(size=1.7)+geom_hline(yintercept=median(d$risk),linetype=2)+scale_color_manual(values=cols)+labs(x='Patients ordered by risk score',y='Risk score',color='Risk group')
  status_plot <- function(d) ggplot(d,aes(rank,time_months,color=factor(event,levels=c(0,1),labels=c('Censored','Death'))))+geom_point(size=1.7)+labs(x='Patients ordered by risk score',y='Overall survival (months)',color='Status')
  heat <- function(z,d){
    z<-z[,d$sample_id,drop=FALSE]; ann<-data.frame(Risk=d$group,row.names=d$sample_id)
    p<-pheatmap::pheatmap(z,annotation_col=ann,annotation_colors=list(Risk=cols),cluster_cols=FALSE,cluster_rows=FALSE,show_colnames=FALSE,silent=TRUE)
    patchwork::wrap_elements(full=p$gtable)
  }
  km <- function(d,table=FALSE){
    f<-survival::survfit(survival::Surv(time_months,event)~group,data=d)
    k<-survminer::ggsurvplot(f,data=d,risk.table=table,pval=TRUE,conf.int=FALSE,palette=unname(cols),legend.title='Risk group',legend.labs=c('Low','High'),xlab='Overall survival (months)',ylab='Overall survival probability')
    if(table) patchwork::wrap_elements(full=patchwork::wrap_plots(k$plot,k$table,ncol=1,heights=c(3,1))) else k$plot
  }
  # Figure 1: LASSO rule and coefficients.
  p1a<-ggplot(a$comparison,aes(factor(rule,levels=c('lambda.min','lambda.1se')),n_genes))+geom_col(width=.55,fill='#457B9D')+geom_text(aes(label=n_genes),vjust=-.4)+scale_y_continuous(expand=expansion(mult=c(0,.18)))+labs(x='Penalty rule',y='Number of retained genes')
  cf<-data.frame(gene=names(a$model$coef),coefficient=as.numeric(a$model$coef))
  p1b<-ggplot(cf,aes(reorder(gene,coefficient),coefficient,fill=coefficient>0))+geom_col(width=.65)+coord_flip()+scale_fill_manual(values=c('FALSE'='#2878B5','TRUE'='#C93535'),guide='none')+labs(x=NULL,y='LASSO coefficient')
  save(wrap_plots(p1a,p1b,ncol=2)+plot_annotation(tag_levels='A'), 'Figure1_LASSO',10,4.5)
  # Figure 2: expression, risk, status and KM. Z-scoring only for display.
  d<-grouped(a$train); z<-t(scale(t(a$expr[a$model$selected,,drop=FALSE])))
  p2a<-heat(z,d);p2b<-risk_plot(d);p2c<-status_plot(d);p2d<-km(d,TRUE)
  save(wrap_plots(p2a,p2b,p2c,p2d,ncol=2)+plot_annotation(tag_levels='A'),'Figure2_TARGET',13,10)
  # Figure 3: optimism, model size and selected gene frequency.
  cs<-data.frame(method=factor(c('Apparent','Optimism-corrected'),levels=c('Apparent','Optimism-corrected')),C=c(b$summary$apparent_C,b$summary$optimism_corrected_C))
  p3a<-ggplot(cs,aes(method,C))+geom_col(fill='#457B9D',width=.6)+geom_text(aes(label=sprintf('%.3f',C)),vjust=-.3)+scale_y_continuous(limits=c(0,1))+labs(x=NULL,y="Harrell's C-index")
  p3b<-ggplot(b$iterations,aes(n_genes))+geom_histogram(binwidth=1,boundary=.5,fill='#457B9D',color='white')+geom_vline(xintercept=a$model$n_genes,linetype=2,color='#C93535')+labs(x='Genes retained in bootstrap refits',y='Number of refits',caption='Dashed line: original model size')
  freq<-data.frame(gene=a$model$selected,frequency=b$frequency$selection_frequency[match(a$model$selected,b$frequency$gene)])
  freq$frequency[is.na(freq$frequency)]<-0
  p3c<-ggplot(freq,aes(reorder(gene,frequency),frequency*100))+geom_col(fill='#457B9D',width=.6)+coord_flip()+geom_text(aes(label=sprintf('%.2f%%',frequency*100)),hjust=-.1)+scale_y_continuous(expand=expansion(mult=c(0,.30)))+labs(x=NULL,y='Selection frequency (%)')
  save(wrap_plots(p3a,p3b,p3c,ncol=3)+plot_annotation(tag_levels='A'),'Figure3_Bootstrap',15,5)
  # Figure 4: cross-platform assessment; no refit and no transported clinical cutoff.
  e<-g$clinical; e$risk<-e$risk_external_z; e$time_months<-e$os_months; e<-grouped(e)
  r<-g$roc; r$label<-factor(paste0(r$month,' months (AUC ',sprintf('%.3f',r$AUC),')'),levels=unique(paste0(r$month,' months (AUC ',sprintf('%.3f',r$AUC),')')))
  p4a<-ggplot(r,aes(FP,TP,color=label))+geom_path(linewidth=.8)+geom_abline(linetype=2,color='grey55')+coord_equal(xlim=c(0,1),ylim=c(0,1))+labs(x='1 - Specificity',y='Sensitivity',color=NULL)+theme(legend.position='bottom',legend.text=element_text(size=8))
  p4b<-ggplot(g$cindex,aes(x=1,y=C_index))+geom_hline(yintercept=.5,linetype=2,color='grey50')+geom_errorbar(aes(ymin=CI_low,ymax=CI_high),width=.1)+geom_point(size=3)+scale_x_continuous(breaks=1,labels='GSE21257')+coord_cartesian(ylim=c(0,1))+labs(x=NULL,y="Harrell's C-index (95% CI)")
  p4c<-km(e);p4d<-heat(g$z,e)
  save(wrap_plots(p4a,p4b,p4c,p4d,ncol=2)+plot_annotation(tag_levels='A'),'Figure4_GSE21257',12,10)
  # Figure 5: adjusted Cox, per SD score. Factor labels shown as fitted; reference levels in CSV/README.
  t<-cox$table;t$variable<-factor(t$variable,levels=rev(t$variable))
  p5<-ggplot(t,aes(x=HR,y=variable))+geom_vline(xintercept=1,linetype=2,color='grey50')+geom_segment(aes(x=CI_low,xend=CI_high,yend=variable))+geom_point(size=2.8)+scale_x_log10()+labs(x='Adjusted hazard ratio (95% CI)',y=NULL,subtitle=paste0('Descriptive analysis: ',cox$n,' patients; ',cox$events,' deaths'))
  save(p5,'Figure5_Descriptive_Cox',8,4.5)
  save(wrap_plots(risk_plot(e),status_plot(e),ncol=2)+plot_annotation(tag_levels='A'),'FigureS1_GSE21257_risk_status',11,4.5)
  message('Six figure sets generated. Inspect their numerical source tables and layout before submission.')
})
