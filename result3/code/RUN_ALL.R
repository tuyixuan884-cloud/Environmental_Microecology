# Rscript code/RUN_ALL.R /result3_publication [resamples=1000]
a<-commandArgs(TRUE);root<-normalizePath(if(length(a))a[1] else '.');B<-if(length(a)>1)a[2] else '1000'
here<-dirname(normalizePath(sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1])));rscript<-file.path(R.home('bin'),'Rscript')
for(n in c('analyze_result3.R','plot_result3.R')){s<-system2(rscript,c(shQuote(file.path(here,n)),shQuote(root),if(n=='analyze_result3.R')B));if(s!=0)stop('Failed: ',n)}
