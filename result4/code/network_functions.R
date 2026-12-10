# Shared numerical routines, identical to analyze_result4.R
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
