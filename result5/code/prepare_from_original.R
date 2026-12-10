# Rscript code/prepare_from_original.R "F:/环境微生物" /path/result5_publication
# Locates actual original files recursively; no simulated data. Stops on ambiguous paths.
a<-commandArgs(TRUE);src<-if(length(a))a[1] else 'F:/环境微生物';out<-if(length(a)>1)a[2] else '.'
find<-function(pattern){f<-list.files(src,pattern,recursive=TRUE,full.names=TRUE);if(length(f)!=1)stop('Missing/ambiguous input: ',pattern,'; specify one original source folder.');f}
dir.create(file.path(out,'data'),showWarnings=FALSE,recursive=TRUE)
file.copy(find('^KEGG_pathway.*[.]csv$'),file.path(out,'data/KEGG_pathway.csv'),overwrite=TRUE)
file.copy(find('^funguild_count_ITS.*[.]csv$'),file.path(out,'data/FUNGuild_counts.csv'),overwrite=TRUE)
# Use the bacterial original full metadata. If generic duplicates exist, provide its direct path as third argument.
f<-if(length(a)>2)a[3] else find('^meta_full.*013707.*[.]csv$');m<-read.csv(f,check.names=FALSE);cols<-c('sample_id','task_id','spot_code','env','batch','sample_date','temp_c','rh_pct','pressure_hpa','sample_hour','smoking','cig_per_day');stopifnot(all(cols%in%names(m)));write.csv(m[,cols],file.path(out,'data/metadata.csv'),row.names=FALSE)
x<-read.delim(find('^taxonomy_ITS[.]xls$'),check.names=FALSE);write.csv(data.frame(sample_id=m$sample_id,ITS_total=colSums(x[,m$sample_id])),file.path(out,'data/ITS_totals.csv'),row.names=FALSE)

file.copy(file.path(out,'data/metadata.csv'),file.path(out,'data/metadata_bacteria.csv'),overwrite=TRUE)
ff<-if(length(a)>3)a[4] else find('^meta_full.*015641.*[.]csv$');fm<-read.csv(ff,check.names=FALSE);write.csv(fm[,cols],file.path(out,'data/metadata_fungi.csv'),row.names=FALSE)
