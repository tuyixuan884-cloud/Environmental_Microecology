args<-commandArgs(TRUE)
if(length(args)!=2)stop('Usage: Rscript prepare_plot_data.R verified_diversity_dir result1_publication_dir')
src<-args[1];root<-args[2]
for(n in c('data','tables'))dir.create(file.path(root,n),recursive=TRUE,showWarnings=FALSE)
for(k in c('bacteria','fungi')){
 z<-readRDS(file.path(src,k,'analysis_inputs.rds'));m<-z$meta
 write.csv(m[,c('sample_id','task_id','spot_code','env','batch','Shannon','Richness','Chao1','Simpson','Pielou')],file.path(root,'data',paste0(k,'_alpha.csv')),row.names=FALSE)
 for(n in c('alpha_overall_primary','alpha_pairwise_primary','beta_PERMANOVA_primary','beta_dispersion_primary','alpha_overall','alpha_pairwise','beta_PERMANOVA','beta_dispersion','audit_alpha_input'))file.copy(file.path(src,k,paste0(n,'.csv')),file.path(root,'tables',paste0(k,'_',n,'.csv')),overwrite=TRUE)
 for(method in c('bray','jaccard')){
 pc<-ape::pcoa(z$distances[[method]]);d<-read.csv(file.path(src,k,paste0('PCoA_',method,'_coordinates.csv')))
 d$variance1<-100*pc$values$Relative_eig[1];d$variance2<-100*pc$values$Relative_eig[2]
 write.csv(d,file.path(root,'data',paste0(k,'_PCoA_',method,'.csv')),row.names=FALSE)
 bd<-vegan::betadisper(z$distances[[method]],m$env)
 write.csv(data.frame(sample_id=m$sample_id,task_id=m$task_id,env=m$env,distance=bd$distances),file.path(root,'data',paste0(k,'_dispersion_',method,'.csv')),row.names=FALSE)
 }
}
