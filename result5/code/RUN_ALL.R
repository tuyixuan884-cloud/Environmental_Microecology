a<-commandArgs(TRUE);root<-if(length(a))normalizePath(a[1]) else normalizePath('.')
# Run using Rscript code/RUN_ALL.R /path/result5_publication
rs<-file.path(R.home('bin'),'Rscript');for(s in c('analyze_result5.R','summarize_sensitivity.R','plot_result5.R')){status<-system2(rs,c(shQuote(file.path(root,'code',s)),shQuote(root)));if(status!=0)stop('Failed: ',s)}
