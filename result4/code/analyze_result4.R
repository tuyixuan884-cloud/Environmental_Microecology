# Rscript code/analyze_result4.R /result4_publication [resamples=500]
a<-commandArgs(TRUE);root<-if(length(a))a[1] else '.';B<-if(length(a)>1)as.integer(a[2]) else 500L
stopifnot(B>=100L,requireNamespace('igraph',quietly=TRUE));library(igraph)
for(n in c('tables','graphs','data'))dir.create(file.path(root,n),recursive=TRUE,showWarnings=FALSE)
envs<-c('Home','Office','Vehicle');put<-function(d,n)write.csv(d,file.path(root,'tables',n),row.names=FALSE,na='')
# Source framework: CLR + Spearman; pairwise t-approximation, not exact permutation P.
associations<-function(X,md,pseudo=1e-6,adjust=FALSE){L<-log(X+pseudo);L<-sweep(L,2,colMeans(L),'-');Y<-t(L)
 if(adjust){Z<-apply(Y,2,rank,ties.method='average');N<-model.matrix(~batch,droplevels(md));Q<-qr(N);Z<-qr.resid(Q,Z);rho<-suppressWarnings(cor(Z));df<-nrow(Y)-Q$rank-1L
 }else{rho<-suppressWarnings(cor(Y,method='spearman'));df<-nrow(Y)-2L}
 stopifnot(df>2L);ij<-which(upper.tri(rho),arr.ind=TRUE);r<-rho[ij];pv<-2*pt(-abs(r)*sqrt(df/pmax(1-r*r,.Machine$double.eps)),df=df);pv[!is.finite(pv)]<-1
 data.frame(from=rownames(X)[ij[,1]],to=rownames(X)[ij[,2]],rho=r,p=pv,q=p.adjust(pv,'BH'),df=df)
}
network<-function(A,nodes,cut=.6,isolates=TRUE){ed<-A[is.finite(A$rho)&abs(A$rho)>=cut&A$q<.05,,drop=FALSE];ed$weight<-abs(ed$rho);ed$sign<-ifelse(ed$rho>0,'positive','negative')
 g<-graph_from_data_frame(ed[,c('from','to','weight','rho','p','q','sign'),drop=FALSE],directed=FALSE,vertices=data.frame(name=nodes));if(!isolates)g<-delete_vertices(g,V(g)[degree(g)==0])
 ne<-ecount(g);nn<-vcount(g);mod<-if(ne>0)modularity(cluster_fast_greedy(g,weights=E(g)$weight)) else NA_real_
 tr<-if(ne>0)transitivity(g,type='global') else NA_real_;if(!is.finite(tr))tr<-NA_real_
 met<-data.frame(nodes=nn,edges=ne,positive_edges=sum(ed$rho>0),negative_edges=sum(ed$rho<0),density=if(nn>1)edge_density(g) else NA_real_,mean_degree=if(nn)mean(degree(g)) else NA_real_,isolates=if(nn)sum(degree(g)==0) else 0,modularity=mod,transitivity=tr,components=if(nn)components(g)$no else 0)
 list(graph=g,edges=ed,metrics=met)
}
summary_metrics<-function(d,keys){metrics<-c('nodes','edges','density','mean_degree','isolates','modularity','transitivity','components');groups<-split(seq_len(nrow(d)),interaction(d[,keys,drop=FALSE],drop=TRUE));out<-list()
 for(ix in groups)for(v in metrics){z<-d[[v]][ix];z<-z[is.finite(z)];qs<-if(length(z))quantile(z,c(.025,.5,.975)) else rep(NA_real_,3);out[[length(out)+1]]<-cbind(d[ix[1],keys,drop=FALSE],data.frame(metric=v,lower=qs[1],median=qs[2],upper=qs[3],valid_iterations=length(z)))};do.call(rbind,out)}
for(k in c('bacteria','fungi')){
 d<-read.csv(file.path(root,'data',paste0(k,'_Genus_relative.csv')),check.names=FALSE);m<-read.csv(file.path(root,'data',paste0(k,'_metadata.csv')),check.names=FALSE);R<-as.matrix(d[,-1]);storage.mode(R)<-'double';rownames(R)<-d$feature;R<-R[,m$sample_id,drop=FALSE];m$batch<-factor(m$batch);tasks<-sort(unique(m$task_id))
 stopifnot(ncol(R)==158,length(tasks)==20,max(abs(colSums(R)-1))<1e-8)
 sets<-lapply(envs,function(e){ix<-m$env==e;rownames(R)[rowMeans(R[,ix,drop=FALSE]>0)>=.2 & rowMeans(R[,ix,drop=FALSE])>=.001]});names(sets)<-envs;cand<-sort(Reduce(intersect,sets));stopifnot(length(cand)>2)
 put(data.frame(feature=cand,unresolved_label=grepl('Others|Incertae|incertae|Unclassified|uncultured',cand)),paste0(k,'_fixed_candidates.csv'))
 audit<-do.call(rbind,lapply(envs,function(e){ii<-m$env==e;data.frame(env=e,full_sample_count=sum(ii),tasks=length(unique(m$task_id[ii])),source_filter_candidates=length(sets[[e]]),common_candidates=length(cand))}));put(audit,paste0(k,'_candidate_audit.csv'))
 # Prespecified representative draw: all 20 groups, one observed region in each environment.
 set.seed(20261027);refs<-list();refmetrics<-base<-adjmetrics<-list();members<-list()
 for(e in envs){ix<-vapply(tasks,function(t){ii<-which(m$task_id==t&m$env==e);ii[sample.int(length(ii),1)]},integer(1));members[[e]]<-m[ix,];A<-associations(R[cand,ix,drop=FALSE],m[ix,]);g<-network(A,cand);refs[[e]]<-g
  put(A,paste0(k,'_reference_all_pairs_',e,'.csv'));put(g$edges,paste0(k,'_reference_edges_',e,'.csv'));refmetrics[[e]]<-cbind(env=e,n_samples=length(ix),g$metrics)
  nd<-data.frame(feature=cand,env=e,degree=degree(g$graph)[cand],mean_relative=rowMeans(R[cand,ix,drop=FALSE]),betweenness=betweenness(g$graph,directed=FALSE,weights=NA,normalized=TRUE)[cand]);put(nd,paste0(k,'_reference_nodes_',e,'.csv'));write_graph(g$graph,file.path(root,'graphs',paste0(k,'_',e,'.graphml')),format='graphml')
  aa<-associations(R[cand,ix,drop=FALSE],m[ix,],adjust=TRUE);ag<-network(aa,cand);put(aa,paste0(k,'_batch_partial_all_pairs_',e,'.csv'));put(ag$edges,paste0(k,'_batch_partial_edges_',e,'.csv'));adjmetrics[[e]]<-cbind(env=e,n_samples=length(ix),ag$metrics)
  # Original unequal full-sample design, separately filtered nodes and dropped isolates.
  ii<-which(m$env==e);ba<-associations(R[sets[[e]],ii,drop=FALSE],m[ii,]);bg<-network(ba,sets[[e]],isolates=FALSE);put(bg$edges,paste0(k,'_legacy_edges_',e,'.csv'));base[[e]]<-cbind(env=e,n_samples=length(ii),bg$metrics)
 }
 put(do.call(rbind,members),paste0(k,'_reference_membership.csv'));put(do.call(rbind,refmetrics),paste0(k,'_reference_metrics.csv'));put(do.call(rbind,adjmetrics),paste0(k,'_batch_partial_reference_metrics.csv'));put(do.call(rbind,base),paste0(k,'_legacy_unequal_metrics.csv'))
 # One common circular layout avoids environment-specific layout-driven visual comparisons.
 layout<-data.frame(feature=cand,x=cos(seq(0,2*pi,length.out=length(cand)+1)[-1]),y=sin(seq(0,2*pi,length.out=length(cand)+1)[-1]));put(layout,paste0(k,'_layout.csv'))
 # Same 16 household groups per iteration in all environments; independent regions within groups.
 set.seed(20261028);rows<-list();draws<-list();degree_rows<-list()
 ij_template<-which(upper.tri(matrix(0,length(cand),length(cand))),arr.ind=TRUE);template<-data.frame(from=cand[ij_template[,1]],to=cand[ij_template[,2]]);pairkey<-paste(template$from,template$to,sep='|||');hit<-pos<-neg<-matrix(0,nrow(template),3,dimnames=list(NULL,envs))
 for(b in seq_len(B)){
  ts<-sample(tasks,16,replace=FALSE)
  for(e in envs){ix<-vapply(ts,function(t){ii<-which(m$task_id==t&m$env==e);ii[sample.int(length(ii),1)]},integer(1));draws[[length(draws)+1]]<-data.frame(iteration=b,env=e,task_id=m$task_id[ix],sample_id=m$sample_id[ix],batch=m$batch[ix])
   for(ps in c(1e-6,1e-5))for(ad in c(FALSE,TRUE)){
    A<-associations(R[cand,ix,drop=FALSE],m[ix,],pseudo=ps,adjust=ad)
    for(cut in c(.5,.6,.7)){g<-network(A,cand,cut);rows[[length(rows)+1]]<-cbind(data.frame(iteration=b,env=e,n_tasks=16,n_samples=16,pseudocount=ps,rho_cut=cut,adjustment=if(ad)'sampling_batch_partial_rank' else 'unadjusted'),g$metrics)
     if(ps==1e-6&&!ad&&cut==.6){degree_rows[[length(degree_rows)+1]]<-data.frame(iteration=b,env=e,feature=cand,degree=as.numeric(degree(g$graph)[cand]));sel<-match(paste(g$edges$from,g$edges$to,sep='|||'),pairkey);stopifnot(!anyNA(sel));hit[sel,e]<-hit[sel,e]+1;pos[sel,e]<-pos[sel,e]+as.integer(g$edges$rho>0);neg[sel,e]<-neg[sel,e]+as.integer(g$edges$rho<0)}
    }
   }
  }
  if(b%%50==0){cat(k,b,'/',B,'\n');flush.console()}
 }
 M<-do.call(rbind,rows);put(M,paste0(k,'_resampled_metrics.csv'));put(summary_metrics(M,c('env','pseudocount','rho_cut','adjustment')),paste0(k,'_metric_stability_summary.csv'));put(do.call(rbind,draws),paste0(k,'_resample_membership.csv'))
 ef<-do.call(rbind,lapply(envs,function(e)data.frame(from=template$from,to=template$to,env=e,selection_frequency=hit[,e]/B,positive_frequency=pos[,e]/B,negative_frequency=neg[,e]/B,resamples=B)));put(ef,paste0(k,'_edge_selection_frequency.csv'))
 deg<-do.call(rbind,degree_rows);put(deg,paste0(k,'_node_degree_resamples.csv'));ds<-lapply(split(deg,interaction(deg$feature,deg$env,drop=TRUE)),function(z){qq<-quantile(z$degree,c(.025,.5,.975));data.frame(feature=z$feature[1],env=z$env[1],degree_lower=qq[1],degree_median=qq[2],degree_upper=qq[3],mean_degree=mean(z$degree),nonisolated_frequency=mean(z$degree>0))});put(do.call(rbind,ds),paste0(k,'_node_degree_stability.csv'))
}
capture.output(sessionInfo(),file=file.path(root,'code','analysis_sessionInfo.txt'));cat('Network reanalysis complete\n')
