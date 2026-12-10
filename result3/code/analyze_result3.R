# Rscript code/analyze_result3.R /result3_publication [resamples=1000]
a<-commandArgs(TRUE);root<-if(length(a))a[1] else '.';B<-if(length(a)>1)as.integer(a[2]) else 1000L
stopifnot(B>=100L);for(n in c('tables','data'))dir.create(file.path(root,n),recursive=TRUE,showWarnings=FALSE)
put<-function(d,n)write.csv(d,file.path(root,'tables',n),row.names=FALSE,na='')
envs<-c('Home','Office','Vehicle');selected<-list(bacteria=c('Staphylococcus','Pseudomonas','Acinetobacter','Streptococcus','Escherichia-Shigella','Haemophilus','Neisseria','Fusobacterium','Porphyromonas','Rickettsia'),fungi=c('Aspergillus','Candida','Fusarium','Curvularia','Acremonium','Malassezia','Naganishia','Trichosporon','Rhodotorula','Talaromyces'))
for(k in names(selected)){
 d<-read.csv(file.path(root,'data',paste0(k,'_Genus_relative.csv')),check.names=FALSE);m<-read.csv(file.path(root,'data',paste0(k,'_metadata.csv')),check.names=FALSE)
 R<-as.matrix(d[,-1]);storage.mode(R)<-'double';rownames(R)<-d$feature;R<-R[,m$sample_id,drop=FALSE]
 stopifnot(ncol(R)==158,length(unique(m$task_id))==20,!anyDuplicated(rownames(R)),!anyNA(R),max(abs(colSums(R)-1))<1e-8)
 tasks<-sort(unique(m$task_id));valid<-!grepl('Others|Unclassified|Incertae|incertae|uncultured|unclassified',rownames(R))
 rows<-list();sets<-list();balanced<-list();boot<-list();counts<-list();thr<-list();regional<-list();set.seed(20261027)
 for(e in envs){ix<-which(m$env==e);X<-R[,ix,drop=FALSE];prev<-rowMeans(X>0);mu<-rowMeans(X);core<-prev>=.5 & mu>=.001
  rows[[e]]<-data.frame(feature=rownames(R),env=e,n=length(ix),prevalence=prev,mean_relative=mu,is_core=core,interpretable_label=valid,selected=rownames(R)%in%selected[[k]])
  sets[[e]]<-rownames(R)[core & valid]
  # Household-cluster bootstrap: repeated draws of 20 complete household-linked groups.
  bytask<-split(ix,factor(m$task_id[ix],levels=tasks));N<-vapply(bytask,length,integer(1));P<-sapply(bytask,function(ii)rowSums(R[,ii,drop=FALSE]>0));S<-sapply(bytask,function(ii)rowSums(R[,ii,drop=FALSE]))
  W<-rmultinom(B,length(tasks),rep(1/length(tasks),length(tasks)));den<-as.vector(N%*%W)
  bp<-sweep(P%*%W,2,den,'/');bm<-sweep(S%*%W,2,den,'/');ciP<-t(apply(bp,1,quantile,c(.025,.975)));ciM<-t(apply(bm,1,quantile,c(.025,.975)))
  boot[[e]]<-data.frame(feature=rownames(R),env=e,prevalence_low=ciP[,1],prevalence_high=ciP[,2],mean_relative_low=ciM[,1],mean_relative_high=ciM[,2],bootstrap_core_frequency=rowMeans(bp>=.5 & bm>=.001),cluster_bootstrap_resamples=B)
  # Region-selection sensitivity: exactly one observed region per task per environment.
  hits<-numeric(nrow(R));corecounts<-numeric(B)
  for(b in seq_len(B)){jj<-vapply(bytask,function(ii)ii[sample.int(length(ii),1)],integer(1));z<-R[,jj,drop=FALSE];cc<-rowMeans(z>0)>=.5 & rowMeans(z)>=.001;hits<-hits+cc;corecounts[b]<-sum(cc & valid)}
  balanced[[e]]<-data.frame(feature=rownames(R),env=e,balanced_region_core_frequency=hits/B,balanced_region_resamples=B,n_per_environment=20)
  counts[[e]]<-data.frame(env=e,iteration=seq_len(B),core_count=corecounts)
  for(p in c(.3,.5,.7))for(u in c(.0005,.001,.002))thr[[length(thr)+1]]<-data.frame(env=e,prevalence_threshold=p,mean_relative_threshold=u,core_count=sum(prev>=p & mu>=u & valid))
 }
 all<-do.call(rbind,rows);bs<-do.call(rbind,balanced);bb<-do.call(rbind,boot);all<-merge(all,bs,by=c('feature','env'),sort=FALSE);all<-merge(all,bb,by=c('feature','env'),sort=FALSE)
 put(all,paste0(k,'_core_all_features.csv'));put(do.call(rbind,counts),paste0(k,'_balanced_core_count_resamples.csv'));put(do.call(rbind,thr),paste0(k,'_threshold_sensitivity.csv'))
 for(e in envs)put(all[all$env==e,],paste0(k,'_core_',e,'.csv'))
 unionnames<-sort(unique(unlist(sets)));membership<-data.frame(feature=unionnames,Home=unionnames%in%sets$Home,Office=unionnames%in%sets$Office,Vehicle=unionnames%in%sets$Vehicle)
 membership$pattern<-apply(membership[,envs],1,function(z)paste(envs[as.logical(z)],collapse=' + '));put(membership,paste0(k,'_core_membership.csv'))
 patterns<-c('Home','Office','Vehicle','Home + Office','Home + Vehicle','Office + Vehicle','Home + Office + Vehicle');pat<-data.frame(pattern=patterns,count=as.integer(table(factor(membership$pattern,levels=patterns))));put(pat,paste0(k,'_core_intersections.csv'))
 sums<-do.call(rbind,lapply(envs,function(e){z<-all[all$env==e,];data.frame(env=e,core_count_interpretable=sum(z$is_core&z$interpretable_label),core_count_all_features=sum(z$is_core),shared_all_three=sum(membership$Home&membership$Office&membership$Vehicle),baseline_core_with_balanced_frequency_ge_80pct=sum(z$is_core&z$interpretable_label&z$balanced_region_core_frequency>=.8))}));put(sums,paste0(k,'_core_summary.csv'))
 for(s in c('all_regions','exclude_F4','exclude_C2','exclude_F4_C2'))for(e in envs){ix<-which(m$env==e & !(m$spot_code%in%switch(s,all_regions=character(),exclude_F4='F4',exclude_C2='C2',exclude_F4_C2=c('F4','C2'))));z<-R[,ix,drop=FALSE];cc<-rowMeans(z>0)>=.5&rowMeans(z)>=.001;regional[[length(regional)+1]]<-data.frame(feature=rownames(R),env=e,scenario=s,n=length(ix),is_core=cc,interpretable_label=valid)}
 put(do.call(rbind,regional),paste0(k,'_regional_core_sensitivity.csv'))
 # Selection for display does not overwrite real non-core abundance values.
 unioncore<-all[all$is_core&all$interpretable_label,];scores<-tapply(unioncore$mean_relative,unioncore$feature,mean);other<-setdiff(names(sort(scores,decreasing=TRUE)),selected[[k]])
 display<-unique(c(selected[[k]],head(other,15)));display<-display[display%in%rownames(R)];hm<-all[all$feature%in%display,];hm$display_order<-match(hm$feature,display);put(hm,paste0(k,'_main_heatmap.csv'))
 # Original source selection (all selected + top45 other core) retained in supplementary table.
 fullnames<-unique(c(selected[[k]],head(other,45)));put(all[all$feature%in%fullnames,],paste0(k,'_source_top45_heatmap.csv'))
 da<-read.csv(file.path(root,'tables',paste0(k,'_DA_primary.csv')),check.names=FALSE)
 target<-unique(c(selected[[k]],if(k=='fungi')c('Cladosporium','Alternaria','Penicillium','Wallemia') else character()))
 put(da[da$feature%in%target,],paste0(k,'_selected_genera_DA.csv'))
 write.csv(data.frame(feature=target,detected=target%in%rownames(R),in_DA=target%in%da$feature),file.path(root,'tables',paste0(k,'_selected_taxa_audit.csv')),row.names=FALSE)
}
capture.output(sessionInfo(),file=file.path(root,'code','analysis_sessionInfo.txt'));cat('Core reanalysis completed with',B,'real-data resamples\n')
