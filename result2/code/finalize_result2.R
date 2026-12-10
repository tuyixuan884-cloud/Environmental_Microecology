# Rscript code/finalize_result2.R /result2_publication_dir
args<-commandArgs(TRUE);root<-args[1];put<-function(d,f)write.csv(d,f,row.names=FALSE,na='')
summary<-list();warnings<-list();filtering<-list()
for(k in c('bacteria','fungi')){
 base<-file.path(root,'analysis_results',k,'DA');V<-list()
 for(f in list.files(base,pattern='__all_three[.]csv$',full.names=TRUE)){
  key<-sub('__all_three[.]csv$','',basename(f));bad<-character()
  for(ref in c('Home','Office')){log<-readLines(file.path(base,paste0(key,'__',ref),'maaslin2.log'),warn=FALSE);current<-NA_character_
   for(line in log){if(grepl('Fitting model to feature number [0-9]+, ',line))current<-sub('.*Fitting model to feature number [0-9]+, ','',line)
    if(grepl('a warning was issued|returning NA',line)&&!is.na(current)){bad<-c(bad,current);warnings[[length(warnings)+1]]<-data.frame(kingdom=k,model=key,reference=ref,feature=current,message=line)}}
  }
  d<-read.csv(f,check.names=FALSE);d$fit_review_required<-d$feature%in%bad|!is.finite(d$pval)|!is.finite(d$coef)
  d$q_validated_all_three_BH<-p.adjust(ifelse(d$fit_review_required,1,d$pval),'BH');d$supported_validated<-d$q_validated_all_three_BH<.05 & !d$fit_review_required
  put(d,file.path(base,paste0(key,'__validated.csv')));V[[key]]<-d
 }
 primary<-V[['with_sampling_batch__with_task']];stopifnot(!is.null(primary),all(table(primary$feature)==3),all(is.finite(primary$q_validated_all_three_BH)))
 put(primary,file.path(root,'tables',paste0(k,'_DA_primary.csv')))
 put(primary[primary$feature%in%c('Staphylococcus','Pseudomonas','Malassezia'),],file.path(root,'tables',paste0(k,'_focus_genera.csv')))
 for(what in c('without_task','without_sampling_batch')){
  control<-V[[if(what=='without_task')'with_sampling_batch__without_task' else 'without_sampling_batch__with_task']];stopifnot(!is.null(control))
  d<-merge(primary,control,by=c('feature','contrast'),suffixes=c('_primary','_control'));d$same_direction<-sign(d$coef_primary)==sign(d$coef_control)
  put(d,file.path(root,'tables',paste0(k,'_sensitivity_',what,'.csv')))
  for(cn in unique(d$contrast)){g<-d[d$contrast==cn,];a<-g$supported_validated_control;b<-g$supported_validated_primary;summary[[length(summary)+1]]<-data.frame(kingdom=k,control=what,contrast=cn,tests=nrow(g),significant_control=sum(a),significant_primary=sum(b),retained=sum(a&b),retained_same_direction=sum(g$same_direction[a&b]),lost=sum(a&!b),gained=sum(!a&b))}
 }
 for(rank in c('Phylum','Genus')){a<-read.csv(file.path(root,'tables',paste0(k,'_',rank,'_all_means.csv')));b<-read.csv(file.path(root,'tables',paste0(k,'_',rank,'_task_balanced_means.csv')));d<-merge(a,b,by='feature',suffixes=c('_sample','_task'));for(e in c('Home','Office','Vehicle')){filtering[[length(filtering)+1]]<-data.frame(kingdom=k,rank=rank,env=e,max_absolute_percentage_point_difference=max(abs(d[[paste0(e,'_sample')]]-d[[paste0(e,'_task')]]))*100,spearman=cor(d[[paste0(e,'_sample')]],d[[paste0(e,'_task')]],method='spearman'))}}
}
put(do.call(rbind,summary),file.path(root,'tables','model_sensitivity_summary.csv'))
put(if(length(warnings))do.call(rbind,warnings) else data.frame(kingdom=character(),model=character(),reference=character(),feature=character(),message=character()),file.path(root,'tables','fit_warning_audit.csv'))
put(do.call(rbind,filtering),file.path(root,'tables','descriptive_task_weighting_sensitivity.csv'))
cat('Validated tables generated\n')
