# Real-data reanalysis, source-preserving descriptive summaries and clustered genus models.
# Rscript code/analyze_result2.R /input_dir /result2_publication_dir [primary|all]
args<-commandArgs(TRUE);if(length(args)<2)stop('Provide input and output directories')
INPUT<-normalizePath(args[1]);OUT<-normalizePath(args[2],mustWork=FALSE);MODE<-if(length(args)>2)args[3] else 'all'
HERE<-dirname(normalizePath(sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1])))
for(n in c('data','tables','analysis_results'))dir.create(file.path(OUT,n),recursive=TRUE,showWarnings=FALSE)
if(requireNamespace('Maaslin2',quietly=TRUE)){maas<-Maaslin2::Maaslin2}else{
 for(p in c('lmerTest','lme4','logging','dplyr','hash','optparse','data.table','pbapply','pheatmap'))if(!requireNamespace(p,quietly=TRUE))stop('Missing package: ',p)
 E<-new.env(parent=.GlobalEnv);for(n in c('fit.R','utility_scripts.R','viz.R','Maaslin2.R'))sys.source(file.path(HERE,'vendor','Maaslin2_1.16.0','R',n),envir=E);maas<-E$Maaslin2
}
put<-function(d,f)write.csv(d,f,row.names=FALSE,na='')
resolve<-function(p){f<-list.files(INPUT,pattern=p,full.names=TRUE);if(length(f)!=1)stop('Missing/ambiguous file: ',p);f}
parse_rank<-function(tx,rank){pat<-switch(rank,Phylum=c('p__','Phylum[:_]','D_1__'),Genus=c('g__','Genus[:_]','D_5__'));out<-rep(NA_character_,length(tx));for(pr in pat){hit<-regexpr(paste0(pr,'[^;|,]*'),tx,perl=TRUE);v<-rep(NA_character_,length(tx));ok<-hit>0;v[ok]<-sub(paste0('^',pr),'',regmatches(tx,hit));ii<-is.na(out);out[ii]<-v[ii]};out<-trimws(out);out[is.na(out)|out==''|tolower(out)%in%c('unclassified','uncultured','ambiguous_taxa')]<-'Others';out}
for(k in c('bacteria','fungi')){
 tag<-if(k=='bacteria')'16s' else 'ITS';m<-read.csv(resolve(if(k=='bacteria')'^meta_full.*013707.*csv$' else '^meta_full.*015641.*csv$'),check.names=FALSE)
 m<-m[,nzchar(names(m)),drop=FALSE];m<-m[,c('sample_id','task_id','spot_code','env','batch'),drop=FALSE]
 m$env<-factor(m$env,levels=c('Home','Office','Vehicle'));m$batch<-factor(m$batch);m$task_id<-factor(m$task_id);ids<-m$sample_id
 stopifnot(!anyDuplicated(ids),nrow(m)==158,nlevels(m$task_id)==20,!anyNA(m));rownames(m)<-ids
 cnt<-read.delim(resolve(paste0('^taxonomy_',tag,'[.]xls$')),check.names=FALSE);rel<-read.delim(resolve(paste0('^Relative_taxonomy_',tag,'.*[.]xls$')),check.names=FALSE)
 stopifnot(identical(cnt$OTU_ID,rel$OTU_ID),identical(cnt$taxonomy,rel$taxonomy));X<-as.matrix(cnt[,ids]);R<-as.matrix(rel[,ids]);rownames(X)<-rownames(R)<-cnt$OTU_ID
 stopifnot(max(abs(R-sweep(X,2,colSums(X),'/')))<1e-8)
 put(m,file.path(OUT,'data',paste0(k,'_metadata.csv')))
 annot<-data.frame(OTU_ID=cnt$OTU_ID,taxonomy=cnt$taxonomy,Phylum=parse_rank(cnt$taxonomy,'Phylum'),Genus=parse_rank(cnt$taxonomy,'Genus'),mean_relative=rowMeans(R))
 put(annot,file.path(OUT,'data',paste0(k,'_taxonomy_audit.csv')))
 # Top100 OTUs as original source; taxonomy hierarchy only, never sequence phylogeny.
 top<-annot[order(annot$mean_relative,decreasing=TRUE)[1:100],];put(top,file.path(OUT,'data',paste0(k,'_top100_OTUs.csv')))
 for(rank in c('Phylum','Genus')){
  G<-rowsum(R,annot[[rank]],reorder=TRUE);stopifnot(max(abs(colSums(G)-1))<1e-8)
  put(data.frame(feature=rownames(G),G,check.names=FALSE),file.path(OUT,'data',paste0(k,'_',rank,'_relative.csv')))
  means<-sapply(levels(m$env),function(e)rowMeans(G[,m$env==e,drop=FALSE]));bal<-sapply(levels(m$env),function(e){T<-sapply(levels(m$task_id),function(t)rowMeans(G[,m$env==e&m$task_id==t,drop=FALSE]));rowMeans(T)})
  dat<-data.frame(feature=rownames(G),overall_sample_mean=rowMeans(G),means,check.names=FALSE);dat<-dat[order(dat$overall_sample_mean,decreasing=TRUE),];put(dat,file.path(OUT,'tables',paste0(k,'_',rank,'_all_means.csv')))
  b<-data.frame(feature=rownames(G),bal,check.names=FALSE);put(b,file.path(OUT,'tables',paste0(k,'_',rank,'_task_balanced_means.csv')))
  n<-if(rank=='Phylum')10 else 20;topnames<-head(dat$feature[dat$feature!='Others'],n)
  plotrows<-list();for(e in levels(m$env)){z<-means[,e];names(z)<-rownames(G);vec<-c(z[topnames],Others=sum(z[!names(z)%in%topnames]));plotrows[[e]]<-data.frame(env=e,feature=names(vec),relative=unname(vec),display_order=seq_along(vec))}
  put(do.call(rbind,plotrows),file.path(OUT,'data',paste0(k,'_',rank,'_stack.csv')))
 }
 # Identical filtering and TSS/LOG settings to source MaAsLin workflow.
 C<-rowsum(X,annot$Genus,reorder=TRUE);C<-C[rowMeans(C>0)>=.1 & rowSums(C)>0,,drop=FALSE]
 put(data.frame(feature=rownames(C),prevalence=rowMeans(C>0),mean_relative_full_library=rowMeans(rowsum(R,annot$Genus,reorder=TRUE)[rownames(C),,drop=FALSE])),file.path(OUT,'tables',paste0(k,'_feature_filter_audit.csv')))
 kd<-file.path(OUT,'analysis_results',k,'DA');dir.create(kd,recursive=TRUE,showWarnings=FALSE)
 choices<-if(MODE=='primary')data.frame(model='with_sampling_batch',task='with_task') else expand.grid(model=c('without_sampling_batch','with_sampling_batch'),task=c('without_task','with_task'),stringsAsFactors=FALSE)
 for(j in seq_len(nrow(choices))){model<-choices$model[j];task<-choices$task[j];key<-paste(model,task,sep='__');runs<-list()
  for(ref in c('Home','Office')){
   cat(k,key,ref,'\n');flush.console();md<-m[,c('env','batch','task_id'),drop=FALSE];md$env<-factor(md$env,levels=c(ref,setdiff(levels(m$env),ref)));fixed<-c('env',if(model=='with_sampling_batch')'batch');stopifnot(qr(model.matrix(reformulate(fixed),md))$rank==ncol(model.matrix(reformulate(fixed),md)))
   dest<-file.path(kd,paste(key,ref,sep='__'));set.seed(123)
   invisible(maas(input_data=as.data.frame(t(C),check.names=FALSE),input_metadata=md,output=dest,fixed_effects=fixed,random_effects=if(task=='with_task')'task_id' else NULL,reference=paste0('env,',ref),normalization='TSS',transform='LOG',min_prevalence=0,analysis_method='LM',correction='BH',standardize=FALSE,plot_heatmap=FALSE,plot_scatter=FALSE))
   rr<-read.delim(file.path(dest,'all_results.tsv'),check.names=FALSE);rr<-rr[rr$metadata=='env',,drop=FALSE];rr$contrast<-paste(rr$value,'vs',ref);runs[[ref]]<-rr
  }
  h<-runs$Home;o<-runs$Office;ck<-merge(h[h$value=='Office',c('feature','coef')],o[o$value=='Home',c('feature','coef')],by='feature');stopifnot(nrow(ck)==nrow(C),all(abs(ck$coef.x+ck$coef.y)<1e-4))
  rr<-rbind(h,o[o$value=='Vehicle',,drop=FALSE]);rr$model<-model;rr$task_model<-task;rr$q_all_three_BH<-p.adjust(rr$pval,'BH');rr$supported<-rr$q_all_three_BH<.05;stopifnot(all(table(rr$feature)==3))
  put(rr,file.path(kd,paste0(key,'__all_three.csv')))
 }
}
capture.output(sessionInfo(),file=file.path(OUT,'code','analysis_sessionInfo.txt'));cat('Complete\n')
