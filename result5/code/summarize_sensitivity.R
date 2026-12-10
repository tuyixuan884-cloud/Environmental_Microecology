a<-commandArgs(TRUE);root<-if(length(a))a[1] else '.'
for(n in c('KEGG_primary','FUNGuild_assigned')){
 x<-read.csv(file.path(root,'tables',paste0(n,'_feature_tests.csv')),check.names=FALSE)
 y<-merge(x[x$model=='log_TSS',c('feature','contrast','estimate','q')],x[x$model=='CLR_sensitivity',c('feature','contrast','estimate','q')],by=c('feature','contrast'),suffixes=c('_primary','_CLR'))
 y$primary_significant<-y$q_primary<.05;y$CLR_significant<-y$q_CLR<.05;y$same_direction<-sign(y$estimate_primary)==sign(y$estimate_CLR)
 write.csv(y,file.path(root,'tables',paste0(n,'_CLR_concordance.csv')),row.names=FALSE)
}
