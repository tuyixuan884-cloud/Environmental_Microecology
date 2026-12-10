# Rscript code/RUN_ALL.R /actual_input_dir /result2_publication_dir
args<-commandArgs(TRUE);if(length(args)!=2)stop('Provide input_dir and result2_publication_dir')
input<-normalizePath(args[1]);out<-normalizePath(args[2],mustWork=TRUE)
here<-dirname(normalizePath(sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1])))
rscript<-file.path(R.home('bin'),'Rscript')
run<-function(script,a){s<-system2(rscript,c(shQuote(file.path(here,script)),shQuote(a)));if(s!=0)stop('Failed: ',script)}
run('analyze_result2.R',c(input,out,'all'));run('finalize_result2.R',out);run('plot_result2.R',out)
