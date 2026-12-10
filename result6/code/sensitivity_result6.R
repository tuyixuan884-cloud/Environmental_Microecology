# Additional declared sensitivity checks; no significance-based model selection.
a<-commandArgs(TRUE);root<-if(length(a))a[1] else '.';NP<-if(length(a)>1)as.integer(a[2]) else 9999L
put<-function(x,n)write.csv(x,file.path(root,'tables',paste0(n,'.csv')),row.names=FALSE,na='')
for(k in c('bacteria','fungi')){
 z<-readRDS(file.path(root,'analysis_results',paste0(k,'_partition_models.rds')));inp<-readRDS(file.path(root,'analysis_results',paste0(k,'_independent_unit_inputs.rds')))
 loo<-list();noBatch<-list()
 for(e in names(z)){
  o<-z[[e]];bl<-o$blocks;Y<-vegan::decostand(inp$aggregated_genus[[e]][as.character(o$metadata$task_id),,drop=FALSE],'hellinger')
  for(i in seq_len(nrow(Y))){bb<-lapply(bl,function(x)x[-i,,drop=FALSE]);X<-do.call(cbind,bb);full<-cbind(1,X);rk<-qr(full)$rank
   if(rk<ncol(full)||nrow(full)-rk<5){loo[[length(loo)+1]]<-data.frame(env=e,omitted_task=o$metadata$task_id[i],component='not_estimable',Adj_R2=NA_real_,rank=rk,residual_df=nrow(full)-rk);next}
   v<-vegan::varpart(Y[-i,,drop=FALSE],bb[[1]],bb[[2]],bb[[3]]);f<-as.data.frame(v$part$indfract);loo[[length(loo)+1]]<-data.frame(env=e,omitted_task=o$metadata$task_id[i],component=rownames(f),Adj_R2=f$Adj.R.square,rank=rk,residual_df=nrow(full)-rk)
  }
  T<-o$blocks$Calendar_batch[,'day',drop=FALSE];vv<-vegan::varpart(Y,bl$Attributes,bl$Meteorology,T);f<-as.data.frame(vv$part$indfract);f$component<-rownames(f);f$env<-e;noBatch[[e]]<-f
 }
 put(do.call(rbind,loo),paste0(k,'_leave_one_Task_partition_sensitivity'));put(do.call(rbind,noBatch),paste0(k,'_without_batch_partition_sensitivity'))
 # Additional site-type association CONDITIONAL ON environment: explicitly estimate only the incremental 5-df region block.
 m<-read.csv(file.path(root,'data',paste0(k,'_metadata.csv')));m$task_id<-factor(m$task_id);m$batch<-factor(m$batch);m$env<-factor(m$env);m$site_type<-factor(m$site_type)
 x<-read.csv(file.path(root,'data',paste0(k,'_Genus_relative.csv')),check.names=FALSE);G<-as.matrix(x[,-1]);colnames(G)<-names(x)[-1];G<-G[,m$sample_id,drop=FALSE];Y<-vegan::decostand(t(G),'hellinger');K<-tcrossprod(scale(Y,center=TRUE,scale=FALSE));ee<-eigen(K,symmetric=TRUE);keep<-ee$values>max(ee$values)*1e-12;Y<-sweep(ee$vectors[,keep,drop=FALSE],2,sqrt(ee$values[keep]),'*')
 N<-model.matrix(~task_id+batch+env,m);q<-qr(N);N<-N[,sort(q$pivot[seq_len(q$rank)]),drop=FALSE];E<-qr.resid(qr(N),model.matrix(~site_type,m)[,-1,drop=FALSE]);q<-qr(E);E<-E[,q$pivot[seq_len(q$rank)],drop=FALSE];Z<-N[,-1,drop=FALSE];fit<-vegan::rda(Y,E,Z)
 set.seed(20261027);pm<-permute::shuffleSet(nrow(m),nset=NP,control=permute::how(blocks=m$task_id));at<-as.data.frame(anova(fit,permutations=pm,model='reduced'))
 out<-data.frame(variable='site_type_within_environment',n=158,tasks=20,informative_tasks=20,condition='task_id+batch+env',df=ncol(E),residual_df=nrow(m)-ncol(N)-ncol(E),R2=fit$CCA$tot.chi/fit$tot.chi,adjusted_R2=vegan::RsquareAdj(fit)$adj.r.squared,F=at[1,'F'],p=at[1,'Pr(>F)'],permutations=nrow(pm))
 w<-read.csv(file.path(root,'tables',paste0(k,'_within_Task_tests.csv')));w<-w[,setdiff(names(w),'q')];w<-rbind(w,out);w$q<-p.adjust(w$p,'BH');put(w,paste0(k,'_within_Task_tests_with_region_increment'))
}
