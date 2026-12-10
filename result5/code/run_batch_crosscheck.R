# Optional: rerun fungal analyses using the bacterial-file batch labels for the two discrepant records.
# Does not decide which source metadata is correct. Keeps the primary outputs unchanged.
a<-commandArgs(TRUE);root<-normalizePath(if(length(a))a[1] else '.');out<-file.path(root,'analysis_results','batch_alternative_recomputed')
for(d in c('data','tables','analysis_results','figures/single'))dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)
file.copy(list.files(file.path(root,'data'),full.names=TRUE),file.path(out,'data'),overwrite=TRUE)
file.copy(file.path(root,'tables/community_tests.csv'),file.path(out,'tables/community_tests.csv'),overwrite=TRUE)
file.copy(file.path(out,'data/metadata_bacteria.csv'),file.path(out,'data/metadata_fungi.csv'),overwrite=TRUE)
rs<-file.path(R.home('bin'),'Rscript');status<-system2(rs,c(shQuote(file.path(root,'code/analyze_result5.R')),shQuote(out),'9999','fungi'));if(status!=0)stop('Crosscheck failed')
