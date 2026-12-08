# Model functions from original 01_FULL_PIPELINE.R (initial lambda.1se version).
clean_id <- function(x) sub('\\..*$','',as.character(x))
collapse_gene <- function(m){
  m<-as.matrix(m);storage.mode(m)<-'double'
  ids<-rownames(m); if(is.null(ids))stop('Expression matrix needs gene row names')
  ids<-trimws(ids); ids<-sub('\\.[0-9]+$','',ids)
  if(mean(grepl('^ENSG',ids))>.5){
    sym<-AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db,keys=unique(ids),
                               column='SYMBOL',keytype='ENSEMBL',multiVals='first')
    ids<-unname(sym[ids])
  }
  keep<-!is.na(ids)&nzchar(ids)&rowSums(is.finite(m))==ncol(m)
  m<-m[keep,,drop=FALSE];ids<-ids[keep]
  sums<-rowsum(m,group=ids,reorder=FALSE)
  sums / as.numeric(table(factor(ids,levels=rownames(sums))))
}
first_col <- function(d,pattern){k<-grep(pattern,names(d),ignore.case=TRUE,value=TRUE);if(length(k))k[1] else NA_character_}
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
event <- function(x){
  if(is.numeric(x)||is.integer(x))return(as.integer(x))
  z<-tolower(trimws(as.character(x)))
  ifelse(z %in% c('1','dead','deceased','death','died','yes','event'),1L,
         ifelse(z %in% c('0','alive','living','censored','no'),0L,NA_integer_))
}
clinical_clean <- function(d,id_col='barcode',time_col='OS_time',event_col='OS_event',unit='days'){
  if(!all(c(id_col,time_col,event_col)%in%names(d)))
    stop('Missing required clinical columns: ',paste(setdiff(c(id_col,time_col,event_col),names(d)),collapse=','))
  d$sample_id<-as.character(d[[id_col]])
  d$time_months<-num(d[[time_col]])*if(unit=='days')12/365.25 else if(unit=='years')12 else 1
  d$event<-event(d[[event_col]])
  d<-d[!is.na(d$sample_id)&nzchar(d$sample_id)&is.finite(d$time_months)&d$time_months>0&d$event%in%c(0,1),,drop=FALSE]
  if(anyDuplicated(d$sample_id))stop('Duplicate patient/sample IDs in clinical data; resolve explicitly.')
  ac<-first_col(d,'^age(_years)?$|age.at.diagnosis|age_at_diagnosis')
  if(!is.na(ac)){d$age_years<-num(d[[ac]]);if(any(d$age_years>200,na.rm=TRUE))d$age_years<-d$age_years/365.25}else d$age_years<-NA_real_
  sc<-first_col(d,'^sex$|^gender$')
  d$sex<-if(!is.na(sc))as.character(d[[sc]]) else NA_character_
  mc<-first_col(d,'metastasis|metastatic')
  d$metastasis<-if(!is.na(mc))as.character(d[[mc]]) else NA_character_
  d$metastasis[tolower(trimws(d$metastasis))%in%c('','na','unknown','not reported')]<-NA_character_
  d
}
scale_train <- function(expr,train_ids){
  mu<-rowMeans(expr[,train_ids,drop=FALSE]);sdv<-apply(expr[,train_ids,drop=FALSE],1,stats::sd)
  sdv[!is.finite(sdv)|sdv<1e-8]<-1
  list(mu=mu,sd=sdv)
}
apply_scale <- function(expr,pars){
  g<-intersect(names(pars$mu),rownames(expr))
  z<-sweep(sweep(expr[g,,drop=FALSE],1,pars$mu[g],'-'),1,pars$sd[g],'/')
  z[!is.finite(z)]<-0;z
}
# Entire model fit. Filtering and Cox screen use training patients ONLY.
fit_signature <- function(expr,cl,lambda_rule=CFG$lambda_rule,seed=CFG$seed){
  stopifnot(identical(colnames(expr),cl$sample_id))
  if(sum(cl$event)<CFG$min_events)stop('Too few events for stable penalized Cox fit.')
  sdv<-apply(expr,1,stats::sd)
  keep<-is.finite(sdv)&sdv>stats::quantile(sdv[is.finite(sdv)],CFG$filter_sd_quantile)
  xraw<-expr[keep,,drop=FALSE]
  pp<-scale_train(xraw,cl$sample_id)
  x<-t(apply_scale(xraw,pp));y<-survival::Surv(cl$time_months,cl$event)
  p<-vapply(seq_len(ncol(x)),function(j){
    tryCatch(summary(survival::coxph(y~x[,j]))$coefficients[1,'Pr(>|z|)'],error=function(e)NA_real_)
  },numeric(1))
  candidates<-which(is.finite(p)&p<CFG$screen_p)
  if(length(candidates)<2L)stop('Fewer than two screened genes; no valid model. Do not force an arbitrary signature.')
  x<-x[,candidates,drop=FALSE]
  set.seed(seed)
  nfold<-min(CFG$nfolds,sum(cl$event),nrow(x))
  if(nfold<3L)stop('Insufficient data for cross-validation.')
  cv<-glmnet::cv.glmnet(x,y,family='cox',alpha=1,standardize=FALSE,nfolds=nfold)
  lambda<-if(lambda_rule=='lambda.min')cv$lambda.min else cv$lambda.1se
  co<-as.matrix(stats::coef(cv,s=lambda));coef<-setNames(as.numeric(co[,1]),rownames(co))
  coef<-coef[abs(coef)>1e-10]
  if(!length(coef))return(list(empty=TRUE,cv=cv,screen_n=length(candidates)))
  list(empty=FALSE,coef=coef,scale=pp,cv=cv,lambda=lambda,screen_n=length(candidates),
       n_genes=length(coef),selected=names(coef),lambda_rule=lambda_rule)
}
score_signature <- function(model,expr,missing_mode=c('fail','partial')){
  missing_mode<-match.arg(missing_mode)
  missing<-setdiff(names(model$coef),rownames(expr))
  if(length(missing)&&missing_mode=='fail')stop('Missing signature genes: ',paste(missing,collapse=', '))
  genes<-intersect(names(model$coef),rownames(expr))
  if(!length(genes))stop('No signature genes measured.')
  z<-apply_scale(expr[genes,,drop=FALSE],model$scale)
  as.numeric(crossprod(model$coef[genes],z)) |>
    stats::setNames(colnames(expr))
}
# Discrimination: survival::concordance uses reverse=TRUE for higher risk => shorter OS.
cindex <- function(time,event,risk){
  d<-data.frame(time=time,event=event,risk=risk)
  d<-d[stats::complete.cases(d),,drop=FALSE]
  if(nrow(d)<10||sum(d$event)<3)return(NA_real_)
  tryCatch(as.numeric(survival::concordance(survival::Surv(time,event)~risk,data=d,reverse=TRUE)$concordance),error=function(e)NA_real_)
}
# Bootstrapped optimism correction with all model-selection steps rerun.
bootstrap_validate <- function(expr,cl,original_model,B=CFG$bootstrap_B){
  original_risk<-score_signature(original_model,expr)
  apparent<-cindex(cl$time_months,cl$event,original_risk)
  n<-nrow(cl);out<-vector('list',B);freq<-integer(0)
  for(b in seq_len(B)){
    set.seed(CFG$seed+b);idx<-sample.int(n,n,replace=TRUE)
    if(sum(cl$event[idx])<CFG$min_events)next
    # Bootstrap draws are assigned unique IDs, retaining the original expression values.
    xb<-expr[,idx,drop=FALSE];cb<-cl[idx,,drop=FALSE]
    cb$sample_id<-paste0('boot_',seq_len(n));colnames(xb)<-cb$sample_id
    m<-tryCatch(fit_signature(xb,cb,seed=CFG$seed+b),error=function(e)NULL)
    if(is.null(m)||isTRUE(m$empty))next
    for(g in m$selected)freq[g]<-if(is.na(freq[g]))1L else freq[g]+1L
    rtrain<-score_signature(m,xb)
    # Apply bootstrap-fitted preprocessing/coefficients to original observations.
    rorig<-score_signature(m,expr)
    ct<-cindex(cb$time_months,cb$event,rtrain)
    co<-cindex(cl$time_months,cl$event,rorig)
    out[[b]]<-data.frame(iter=b,n_genes=m$n_genes,train_C=ct,test_C=co,optimism=ct-co)
    if(b%%50==0)logmsg('Bootstrap ',b,'/',B)
  }
  res<-do.call(rbind,Filter(Negate(is.null),out))
  if(is.null(res)||!nrow(res))stop('All bootstrap refits failed; inspect data and screening threshold.')
  save_tab(res,'Bootstrap_full_pipeline_iterations')
  freq_tab<-data.frame(gene=names(freq),selected_n=as.integer(freq),
                       selection_frequency=as.integer(freq)/nrow(res))
  freq_tab<-freq_tab[order(-freq_tab$selection_frequency),,drop=FALSE]
  save_tab(freq_tab,'Bootstrap_gene_selection_frequency')
  summary<-data.frame(apparent_C=apparent,mean_optimism=mean(res$optimism,na.rm=TRUE),
                      optimism_corrected_C=apparent-mean(res$optimism,na.rm=TRUE),
                      successful_resamples=nrow(res),requested_resamples=B)
  save_tab(summary,'Bootstrap_optimism_summary');list(summary=summary,iterations=res,frequency=freq_tab)
}
