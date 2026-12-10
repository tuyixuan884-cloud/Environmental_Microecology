# Rscript code/analyze_result5.R /path/result5_publication [9999]
a<-commandArgs(TRUE);root<-if(length(a))a[1] else '.';NP<-if(length(a)>1)as.integer(a[2]) else 9999L
for(p in c('vegan','permute','ape','lmerTest','emmeans'))if(!requireNamespace(p,quietly=TRUE))stop(p)
ONLY<-if(length(a)>2)a[3] else 'all'
loadmeta<-function(n){k<-if(grepl('KEGG',n))'bacteria' else 'fungi';d<-read.csv(file.path(root,'data',paste0('metadata_',k,'.csv')));d<-d[match(ids,d$sample_id),];d$env<-factor(d$env,c('Home','Office','Vehicle'));d$batch<-factor(d$batch);d$task_id<-factor(d$task_id);d}
put<-function(x,n)write.csv(x,file.path(root,'tables',paste0(n,'.csv')),row.names=FALSE,na='')
m<-read.csv(file.path(root,'data/metadata.csv'));m$env<-factor(m$env,c('Home','Office','Vehicle'));m$batch<-factor(m$batch);m$task_id<-factor(m$task_id)
K<-read.csv(file.path(root,'data/KEGG_pathway.csv'),check.names=FALSE);G<-read.csv(file.path(root,'data/FUNGuild_counts.csv'),check.names=FALSE)
stopifnot(!anyDuplicated(m$sample_id),!anyDuplicated(K$ko),!anyDuplicated(G$Guild))
ids<-m$sample_id;stopifnot(all(ids%in%names(K)),all(ids%in%names(G)))
KX<-as.matrix(K[,ids]);GX<-as.matrix(G[,ids]);stopifnot(all(is.finite(KX)),all(KX>=0),all(is.finite(GX)),all(GX>=0))
rownames(KX)<-K$ko;rownames(GX)<-G$Guild
# Conservative prokaryote-focused annotation subset; manual mapping audit retained.
safe_nonmetabolic<-c('ko00970','ko02010','ko02020','ko02030','ko02040','ko02060','ko03010','ko03018','ko03020','ko03030','ko03060','ko03070','ko03410','ko03420','ko03430','ko03440','ko03450','ko04112','ko04122')
K$primary_include<-K$class1=='Metabolism' | K$ko%in%safe_nonmetabolic
K$reason<-ifelse(K$primary_include,'Retained for exploratory prokaryote-focused analysis','Excluded from primary; retained in all-pathway sensitivity')
put(K[,c('ko','class3','class2','class1','primary_include','reason')],'KEGG_annotation_audit')
unknown<-is.na(G$Guild)|G$Guild%in%c('-','','Unassigned','Unclassified','Unknown');gn<-data.frame(feature=G$Guild,assigned=!unknown,mixed_label=grepl('-',G$Guild,fixed=TRUE)&!unknown)
put(gn,'FUNGuild_annotation_audit')
tot<-read.csv(file.path(root,'data/ITS_totals.csv'));tt<-tot$ITS_total[match(ids,tot$sample_id)]
put(data.frame(sample_id=ids,env=m$env,table_total=colSums(GX),ITS_total=tt,table_to_ITS_ratio=colSums(GX)/tt,unknown_label=colSums(GX[unknown,,drop=FALSE]),assigned_label_total=colSums(GX[!unknown,,drop=FALSE])),'FUNGuild_mass_audit')
normalize<-function(X)sweep(X,2,colSums(X),'/')
sets<-list(KEGG_primary=normalize(KX[K$primary_include,,drop=FALSE]),KEGG_all=normalize(KX),FUNGuild_assigned=normalize(GX[!unknown,,drop=FALSE]),FUNGuild_all=normalize(GX))
B<-D<-list();scens<-list(all_regions=rep(TRUE,nrow(m)),exclude_F4=m$spot_code!='F4',exclude_C2=m$spot_code!='C2',exclude_both=!m$spot_code%in%c('F4','C2'))
for(n in names(sets)){
 if((ONLY=='fungi'&&grepl('KEGG',n))||(ONLY=='bacteria'&&!grepl('KEGG',n)))next
 m<-loadmeta(n)
 X<-sets[[n]];write.csv(data.frame(feature=rownames(X),X,check.names=FALSE),file.path(root,'data',paste0(n,'_relative.csv')),row.names=FALSE)
 for(s in names(scens)){
 if(s!='all_regions'&&!n%in%c('KEGG_primary','FUNGuild_assigned'))next
 for(pair in c(list(levels(m$env)),combn(levels(m$env),2,simplify=FALSE))){
 if(s!='all_regions'&&length(pair)!=3)next
 d<-droplevels(m[scens[[s]]&m$env%in%pair,]);tab<-table(d$task_id,d$env);ok<-rownames(tab)[rowSums(tab>0)==length(pair)];d<-droplevels(d[d$task_id%in%ok,]);
 N<-model.matrix(~task_id+batch,d);q<-qr(N);N<-N[,q$pivot[seq_len(q$rank)],drop=FALSE];nuisance<-N[,-1,drop=FALSE]
 E<-model.matrix(~env,d)[,-1,drop=FALSE];stopifnot(qr(cbind(N,E))$rank==ncol(N)+ncol(E))
 dist<-vegan::vegdist(t(X[,d$sample_id,drop=FALSE]),'bray');set.seed(20261027);pm<-permute::shuffleSet(nrow(d),nset=NP,control=permute::how(blocks=d$task_id))
 fit<-as.data.frame(vegan::adonis2(dist~nuisance+env,data=d,by='margin',permutations=pm));bd<-vegan::betadisper(dist,d$env);bt<-vegan::permutest(bd,permutations=pm)$tab
 lab<-if(length(pair)==3)'overall' else paste(pair,collapse='_')
 B[[length(B)+1]]<-data.frame(profile=n,scenario=s,comparison=lab,n=nrow(d),tasks=nlevels(d$task_id),R2=fit['env','R2'],F=fit['env','F'],p=fit['env','Pr(>F)'],dispersion_F=bt[1,'F'],dispersion_p=bt[1,'Pr(>F)'],permutations=nrow(pm))
 if(s=='all_regions'&&length(pair)==3){pc<-ape::pcoa(dist);pd<-data.frame(sample_id=d$sample_id,env=d$env,Axis1=pc$vectors[,1],Axis2=pc$vectors[,2]);put(pd,paste0(n,'_PCoA'));put(data.frame(axis=1:2,percent=100*pc$values$Relative_eig[1:2]),paste0(n,'_axes'));put(data.frame(sample_id=d$sample_id,env=d$env,distance=bd$distances),paste0(n,'_dispersion'))}
 }
 }
 cat(n,' beta complete\n');flush.console()
}
b<-do.call(rbind,B);if(ONLY!='all'){old<-read.csv(file.path(root,'tables/community_tests.csv'));retain<-if(ONLY=='fungi')grepl('KEGG',old$profile) else !grepl('KEGG',old$profile);b<-rbind(old[retain,setdiff(names(old),c('q','dispersion_q'))],b)};b$q<-ave(b$p,b$profile,b$scenario,FUN=function(x)p.adjust(x,'BH'));b$dispersion_q<-ave(b$dispersion_p,b$profile,b$scenario,FUN=function(x)p.adjust(x,'BH'));put(b,'community_tests')
# Primary feature universe is fixed before testing. Unified BH per profile/model across ALL features x 3 contrasts.
for(n in c('KEGG_primary','FUNGuild_assigned')){
 if((ONLY=='fungi'&&grepl('KEGG',n))||(ONLY=='bacteria'&&!grepl('KEGG',n)))next
 m<-loadmeta(n)
 X<-sets[[n]];keep<-rowMeans(X>0)>=.1;X<-X[keep,,drop=FALSE];out<-diag<-list()
 for(trans in c('log_TSS','CLR_sensitivity')){
 Y<-log2(X+1e-6);if(trans=='CLR_sensitivity')Y<-sweep(Y,2,colMeans(Y),'-')
 for(i in seq_len(nrow(Y))){
 d<-m;d$y<-as.numeric(Y[i,]);ww<-character();err<-NULL
 f<-tryCatch(withCallingHandlers(lmerTest::lmer(y~env+batch+(1|task_id),d,REML=FALSE),warning=function(w){ww<<-c(ww,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e){err<<-conditionMessage(e);NULL})
 if(is.null(f)){diag[[length(diag)+1]]<-data.frame(feature=rownames(Y)[i],model=trans,singular=NA,converged=FALSE,message=err);next}
 msg<-f@optinfo$conv$lme4$messages;conv<-all(f@optinfo$conv$opt==0)&&!any(!grepl('singular',msg,ignore.case=TRUE));sing<-lme4::isSingular(f)
 z<-as.data.frame(summary(emmeans::contrast(emmeans::emmeans(f,~env,lmer.df='satterthwaite'),'revpairwise'),infer=TRUE,adjust='none'))
 z$feature<-rownames(Y)[i];z$model<-trans;z$singular<-sing;z$converged<-conv;z$p_for_BH<-if(conv)z$p.value else 1
 out[[length(out)+1]]<-z;diag[[length(diag)+1]]<-data.frame(feature=rownames(Y)[i],model=trans,singular=sing,converged=conv,message=paste(c(ww,msg),collapse=';'))
 }
 }
 o<-do.call(rbind,out);o$q<-ave(o$p_for_BH,o$model,FUN=function(x)p.adjust(x,'BH'));put(o,paste0(n,'_feature_tests'));put(do.call(rbind,diag),paste0(n,'_model_diagnostics'))
 desc<-data.frame(feature=rownames(X),prevalence=rowMeans(X>0));for(e in levels(m$env))desc[[e]]<-rowMeans(X[,m$env==e,drop=FALSE])*100
 if(n=='KEGG_primary')desc<-merge(desc,K[,c('ko','class3','class2','class1')],by.x='feature',by.y='ko',sort=FALSE)
 put(desc,paste0(n,'_feature_summary'));cat(n,' feature models complete\n');flush.console()
}
saveRDS(list(metadata_bacteria=loadmeta('KEGG'),metadata_fungi=loadmeta('FUNGuild'),profiles=sets),file.path(root,'analysis_results/inputs.rds'));capture.output(sessionInfo(),file=file.path(root,'analysis_results/sessionInfo.txt'))
