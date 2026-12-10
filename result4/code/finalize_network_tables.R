# Add complete centrality summaries and a descriptive Top10-degree selection frequency.
a<-commandArgs(TRUE);root<-if(length(a))a[1] else '.';library(igraph);envs<-c('Home','Office','Vehicle')
for(k in c('bacteria','fungi')){
 getfile<-function(n)file.path(root,'tables',paste0(k,'_',n,'.csv'))
 for(e in envs){n<-read.csv(getfile(paste0('reference_nodes_',e)));ed<-read.csv(getfile(paste0('reference_edges_',e)));g<-graph_from_data_frame(ed[,c('from','to')],directed=FALSE,vertices=data.frame(name=n$feature));D<-distances(g,weights=NA);diag(D)<-Inf;inv<-ifelse(is.finite(D)&D>0,1/D,0);n$harmonic_centrality<-rowSums(inv)[n$feature]/max(1,nrow(n)-1);n$closeness_reachable<-suppressWarnings(as.numeric(closeness(g,weights=NA,normalized=TRUE)[n$feature]));write.csv(n,getfile(paste0('reference_nodes_',e)),row.names=FALSE,na='')}
 d<-read.csv(getfile('node_degree_resamples'));groups<-split(seq_len(nrow(d)),interaction(d$iteration,d$env,drop=TRUE));d$top10_positive_degree<-FALSE
 for(ix in groups){ix<-ix[d$degree[ix]>0];ix<-ix[order(-d$degree[ix],d$feature[ix])];d$top10_positive_degree[head(ix,10)]<-TRUE}
 f<-aggregate(top10_positive_degree~feature+env,d,mean);names(f)[3]<-'top10_degree_selection_frequency';s<-read.csv(getfile('node_degree_stability'));s$top10_degree_selection_frequency<-NULL;s<-merge(s,f,by=c('feature','env'));write.csv(s,getfile('node_degree_stability'),row.names=FALSE)
 h<-do.call(rbind,lapply(envs,function(e){z<-s[s$env==e,];head(z[order(-z$top10_degree_selection_frequency,-z$mean_degree,z$feature),],10)}));write.csv(h,getfile('top10_degree_stability'),row.names=FALSE)
 for(n in c('fixed_candidates','candidate_audit')){old<-file.path(root,'tables',paste0(k,n,'.csv'));if(file.exists(old))file.rename(old,getfile(n))}
}

# Candidate-filter sensitivity on the same prespecified 20 samples per environment.
filearg<-grep('^--file=',commandArgs(FALSE),value=TRUE);here<-dirname(normalizePath(sub('^--file=','',filearg[1])));source(file.path(here,'network_functions.R'))
for(k in c('bacteria','fungi')){
 readtab<-function(n)read.csv(file.path(root,'tables',paste0(k,'_',n,'.csv')),check.names=FALSE)
 d<-read.csv(file.path(root,'data',paste0(k,'_Genus_relative.csv')),check.names=FALSE);m<-read.csv(file.path(root,'data',paste0(k,'_metadata.csv')));R<-as.matrix(d[,-1]);rownames(R)<-d$feature;R<-R[,m$sample_id,drop=FALSE];ref<-readtab('reference_membership');rows<-list();cleanrows<-list()
 for(prev in c(.1,.2,.3))for(mu in c(.0005,.001,.002)){
  cs<-Reduce(intersect,lapply(envs,function(e){ii<-m$env==e;rownames(R)[rowMeans(R[,ii,drop=FALSE]>0)>=prev&rowMeans(R[,ii,drop=FALSE])>=mu]}))
  for(e in envs){ix<-match(ref$sample_id[ref$env==e],m$sample_id);A<-associations(R[cs,ix,drop=FALSE],m[ix,]);g<-network(A,cs);rows[[length(rows)+1]]<-cbind(data.frame(env=e,prevalence_threshold=prev,mean_relative_threshold=mu,n_samples=20),g$metrics)
   if(prev==.2&&mu==.001){clean<-cs[!grepl('Others|Incertae|incertae|Unclassified|uncultured',cs)];A<-associations(R[clean,ix,drop=FALSE],m[ix,]);g<-network(A,clean);cleanrows[[length(cleanrows)+1]]<-cbind(data.frame(env=e,n_samples=20),g$metrics)}
  }
 }
 write.csv(do.call(rbind,rows),file.path(root,'tables',paste0(k,'_candidate_filter_sensitivity.csv')),row.names=FALSE,na='');write.csv(do.call(rbind,cleanrows),file.path(root,'tables',paste0(k,'_unresolved_label_exclusion_sensitivity.csv')),row.names=FALSE,na='')
}
