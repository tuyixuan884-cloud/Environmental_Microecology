a<-commandArgs(TRUE);root<-normalizePath(if(length(a))a[1] else '.');rs<-file.path(R.home('bin'),'Rscript')
for(s in c('analyze_result6.R','sensitivity_result6.R','balanced_context_sensitivity.R','audit_inputs_and_outputs.R','plot_result6.R')){status<-system2(rs,c(shQuote(file.path(root,'code',s)),shQuote(root)));if(status!=0)stop('Failed: ',s)}
