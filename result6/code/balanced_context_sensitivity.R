a<-commandArgs(TRUE);root<-if(length(a))a[1] else '.';NP<-if(length(a)>1)as.integer(a[2]) else 9999L
for(k in c('bacteria','fungi')){
 z<-readRDS(file.path(root,'analysis_results',paste0(k,'_independent_unit_inputs.rds')));m<-read.csv(file.path(root,'data',paste0(k,'_metadata.csv')));ad<-list();YY<-list()
 for(e in names(z$aggregated_metadata)){d<-z$aggregated_metadata[[e]];for(v in c('weather','time_period'))d[[v]]<-vapply(d$task_id,function(t){s<-unique(na.omit(as.character(m[[v]][m$env==e&m$task_id==t])));if(length(s)==1)s else NA_character_},character(1));ad[[e]]<-d[,c('task_id','env','temp_c','rh_pct','pressure_hpa','day','sample_hour','prop_B2','prop_B3','prop_B4','weather','time_period')];YY[[e]]<-z$aggregated_genus[[e]]}
 d<-do.call(rbind,ad);Y<-vegan::decostand(do.call(rbind,YY),'hellinger');d$task_id<-factor(d$task_id);d$env<-factor(d$env,c('Home','Office','Vehicle'));out<-skip<-list()
 for(v in c('env','day','sample_hour','temp_c','rh_pct','pressure_hpa','weather','time_period')){
  cc<-!is.na(d[[v]]);dd<-d[cc,];tt<-table(dd$task_id,dd$env);ok<-rownames(tt)[rowSums(tt>0)==3];cc<-cc&as.character(d$task_id)%in%ok;dd<-droplevels(d[cc,]);y<-Y[cc,,drop=FALSE];if(is.character(dd[[v]]))dd[[v]]<-factor(dd[[v]])
  info<-sum(tapply(as.character(dd[[v]]),dd$task_id,function(x)length(unique(x))>1));cov<-c('task_id','prop_B2','prop_B3','prop_B4',if(v!='env')'env');N<-model.matrix(reformulate(cov),dd);q<-qr(N);N<-N[,sort(q$pivot[seq_len(q$rank)]),drop=FALSE];E<-model.matrix(reformulate(v),dd)[,-1,drop=FALSE]
  reason<-if(info<5)'Fewer than 5 informative Task IDs' else if(qr(cbind(N,E))$rank<ncol(N)+ncol(E))'Target not identifiable after nuisance adjustment' else ''
  if(nzchar(reason)){skip[[length(skip)+1]]<-data.frame(variable=v,reason=reason,n_contexts=nrow(dd),tasks=nlevels(dd$task_id),informative_tasks=info);next}
  K<-tcrossprod(scale(y,center=TRUE,scale=FALSE));eg<-eigen(K,symmetric=TRUE);ii<-eg$values>max(eg$values)*1e-12;y<-sweep(eg$vectors[,ii,drop=FALSE],2,sqrt(eg$values[ii]),'*');fit<-vegan::rda(y,E,N[,-1,drop=FALSE]);set.seed(20261027);pm<-permute::shuffleSet(nrow(dd),nset=NP,control=permute::how(blocks=dd$task_id));at<-as.data.frame(anova(fit,permutations=pm,model='reduced'))
  out[[length(out)+1]]<-data.frame(variable=v,n_contexts=nrow(dd),tasks=nlevels(dd$task_id),informative_tasks=info,df=ncol(E),residual_df=nrow(dd)-ncol(N)-ncol(E),R2=fit$CCA$tot.chi/fit$tot.chi,F=at[1,'F'],p=at[1,'Pr(>F)'],permutations=nrow(pm))
 }
 o<-do.call(rbind,out);o$q<-p.adjust(o$p,'BH');write.csv(o,file.path(root,'tables',paste0(k,'_balanced_context_within_Task_sensitivity.csv')),row.names=FALSE);if(length(skip))write.csv(do.call(rbind,skip),file.path(root,'tables',paste0(k,'_balanced_context_exclusions.csv')),row.names=FALSE)
}
