# Rscript code/analyze_result6.R /path/result6_publication [9999]
# Real supplied genus profiles only. All units, exclusions and signed fractions are exported.
a<-commandArgs(TRUE);root<-if(length(a))a[1] else '.';NP<-if(length(a)>1)as.integer(a[2]) else 9999L
for(p in c('vegan','permute'))if(!requireNamespace(p,quietly=TRUE))stop('Missing package: ',p)
put<-function(x,n)write.csv(x,file.path(root,'tables',paste0(n,'.csv')),row.names=FALSE,na='')
BIND<-function(x)if(length(x))do.call(rbind,x) else data.frame()
indep<-function(X){q<-qr(X);X[,sort(q$pivot[seq_len(q$rank)]),drop=FALSE]}
zscale<-function(X){X<-as.matrix(X);if(!ncol(X))return(X);keep<-apply(X,2,function(x)all(is.finite(x))&&sd(x)>1e-10);X<-X[,keep,drop=FALSE];if(ncol(X))X<-scale(X);X}
mm<-function(d,vars){if(!length(vars))return(matrix(1,nrow(d),1,dimnames=list(NULL,'Intercept')));model.matrix(reformulate(vars),d)}
perms<-function(n,blocks=NULL){set.seed(20261027);permute::shuffleSet(n,nset=NP,control=permute::how(blocks=blocks))}
compress_response<-function(Y){if(ncol(Y)<=nrow(Y))return(Y);Y<-scale(Y,center=TRUE,scale=FALSE);K<-tcrossprod(Y);ee<-eigen(K,symmetric=TRUE);keep<-ee$values>max(ee$values)*1e-12;R<-sweep(ee$vectors[,keep,drop=FALSE],2,sqrt(ee$values[keep]),'*');stopifnot(max(abs(tcrossprod(R)-K))<1e-8);R}
rdatest<-function(Y,E,N,PM){Y<-compress_response(Y);N<-indep(N);R<-qr.resid(qr(N),E);de<-qr(R,tol=1e-8)$rank;if(de<ncol(E))stop('Target is not fully identifiable after adjustment');if(nrow(Y)-ncol(N)-ncol(E)<5)stop('Residual df < 5');Z<-N[,-1,drop=FALSE];fit<-if(ncol(Z))vegan::rda(Y,E,Z) else vegan::rda(Y,E);at<-as.data.frame(anova(fit,permutations=PM,model='reduced'));list(fit=fit,df=de,residual_df=nrow(Y)-ncol(N)-ncol(E),F=at[1,'F'],p=at[1,'Pr(>F)'],R2=fit$CCA$tot.chi/fit$tot.chi,adjusted_R2=vegan::RsquareAdj(fit)$adj.r.squared)}
attrs<-list(Home=c('home_floor','home_area_m2','home_years'),Office='office_area_m2',Vehicle=c('car_years','car_filter_months'))
factors<-list(Home=c('home_purifier','home_ventilation','home_clean_today','home_pet','home_plant','smoking'),Office=c('office_independent','office_ventilation','office_clean_today','office_ac_use','office_plant','smoking'),Vehicle=c('car_ac_use','car_ventilation','car_clean_today','smoking'))
common<-c('temp_c','rh_pct','pressure_hpa','day','sample_hour');ids_all<-NULL
for(k in c('bacteria','fungi')){
 cat('START ',k,'\n');flush.console()
 m<-read.csv(file.path(root,'data',paste0(k,'_metadata.csv')),check.names=FALSE,stringsAsFactors=FALSE);m$day<-as.numeric(as.Date(m$sample_date)-as.Date('2025-10-03'));m$env<-factor(m$env,c('Home','Office','Vehicle'));m$task_id<-factor(m$task_id);m$batch<-factor(m$batch)
 for(v in names(m))if(is.character(m[[v]])){m[[v]][tolower(m[[v]])%in%c('unknown','unavailable','na','')]<-NA_character_}
 m$office_ventilation[m$office_ventilation=='是']<-NA_character_
 x<-read.csv(file.path(root,'data',paste0(k,'_Genus_relative.csv')),check.names=FALSE);G<-as.matrix(x[,-1]);rownames(G)<-x$feature;G<-G[,m$sample_id,drop=FALSE];stopifnot(!anyDuplicated(m$sample_id),nrow(m)==158,all(is.finite(G)),all(G>=0),max(abs(colSums(G)-1))<1e-8)
 if(!is.null(ids_all))stopifnot(setequal(ids_all,m$sample_id));ids_all<-m$sample_id
 unresolved<-grepl('Others|unclassified|incertae|uncultured|Ambiguous',rownames(G),ignore.case=TRUE)
 focus<-if(k=='bacteria')c('Staphylococcus','Pseudomonas','Acinetobacter','Streptococcus','Escherichia-Shigella','Haemophilus','Neisseria','Fusobacterium','Porphyromonas','Rickettsia') else c('Aspergillus','Candida','Fusarium','Curvularia','Alternaria','Cladosporium','Malassezia','Naganishia','Trichosporon','Rhodotorula')
 top<-head(rownames(G)[order(rowMeans(G),decreasing=TRUE)][!unresolved[order(rowMeans(G),decreasing=TRUE)]],20)
 genera<-unique(c(top,intersect(focus,rownames(G))));genera<-genera[rowMeans(G[genera,,drop=FALSE]>0)>=.1]
 put(data.frame(genus=genera,pooled_top20=genera%in%top,selected_reference_list=genera%in%focus,pooled_mean=rowMeans(G[genera,,drop=FALSE]),prevalence=rowMeans(G[genera,,drop=FALSE]>0)),paste0(k,'_genus_universe'))
 # Original Hellinger preparation retained. Main inference uses Hellinger RDA.
 Y<-vegan::decostand(t(G),'hellinger');PM<-perms(nrow(m),m$task_id);within<-list();within_skip<-list();within_fits<-list()
 wvars<-c('env','site_type','day','sample_hour','temp_c','rh_pct','pressure_hpa','weather','time_period')
 for(v in wvars){
   dd<-m;if(is.character(dd[[v]]))dd[[v]]<-factor(dd[[v]]);cc<-complete.cases(dd[,c('task_id','batch','env',v)]);dd<-droplevels(dd[cc,]);yv<-Y[cc,,drop=FALSE]
   informative<-sum(tapply(as.character(dd[[v]]),dd$task_id,function(z)length(unique(z))>1))
   cond<-if(v%in%c('env','site_type'))c('task_id','batch') else c('task_id','batch','env')
   N<-indep(mm(dd,cond));E<-mm(dd,v)[,-1,drop=FALSE]
   reason<-if(informative<5)'Fewer than 5 Task IDs vary in this predictor' else if(qr(cbind(N,E))$rank<ncol(N)+ncol(E))'Target aliased with Task ID/batch/environment' else ''
   if(nzchar(reason)){within_skip[[length(within_skip)+1]]<-data.frame(variable=v,reason=reason,n=nrow(dd),tasks=nlevels(dd$task_id),informative_tasks=informative);next}
   z<-rdatest(yv,E,N,PM);within[[length(within)+1]]<-data.frame(variable=v,n=nrow(dd),tasks=nlevels(dd$task_id),informative_tasks=informative,condition=paste(cond,collapse='+'),df=z$df,residual_df=z$residual_df,R2=z$R2,adjusted_R2=z$adjusted_R2,F=z$F,p=z$p,permutations=nrow(PM));within_fits[[v]]<-z$fit;cat(k,' within ',v,' complete\n');flush.console()
 }
 w<-BIND(within);w$q<-p.adjust(w$p,'BH');put(w,paste0(k,'_within_Task_tests'));put(BIND(within_skip),paste0(k,'_within_Task_exclusions'))
 # Conditional RDA joint display. Site type is nested in environment, never fitted jointly as independent predictors.
 N<-indep(mm(m,c('task_id','batch')));E<-mm(m,c('env','day','sample_hour','temp_c','rh_pct'))[,-1,drop=FALSE]
 joint<-rdatest(Y,E,N,PM);vv<-vegan::vif.cca(joint$fit);put(data.frame(term=names(vv),VIF=as.numeric(vv)),paste0(k,'_within_Task_joint_VIF'))
 sc<-vegan::scores(joint$fit,display='sites',choices=1:2,scaling=2);put(data.frame(sample_id=m$sample_id,env=m$env,Axis1=sc[,1],Axis2=sc[,2]),paste0(k,'_within_Task_joint_scores'))
 put(data.frame(R2=joint$R2,adjusted_R2=joint$adjusted_R2,F=joint$F,p=joint$p,n=158,tasks=20,residual_df=joint$residual_df,permutations=nrow(PM)),paste0(k,'_within_Task_joint_test'))
 # Source-distance sensitivity only: Bray-Curtis AFTER Hellinger, with Task/batch conditioning.
 Z<-N[,-1,drop=FALSE];legacy<-vegan::capscale(Y~E+Condition(Z),distance='bray');lt<-as.data.frame(anova(legacy,permutations=PM,model='reduced'));put(data.frame(method='Source-distance sensitivity: Bray after Hellinger',R2=legacy$CCA$tot.chi/legacy$tot.chi,F=lt[1,'F'],p=lt[1,'Pr(>F)'],permutations=nrow(PM)),paste0(k,'_source_dbRDA_sensitivity'))
 saveRDS(list(univariate=within_fits,joint=joint$fit,source_distance=legacy),file.path(root,'analysis_results',paste0(k,'_within_Task_fits.rds')))
 cat(k,' within-Task complete\n');flush.console()
 # Aggregate to ONE independent record per Task ID x environment, with equal weights for observed regions.
 agg<-list();YG<-list();agconf<-list()
 for(e in levels(m$env)){
 d<-m[m$env==e,];tasks<-sort(unique(as.character(d$task_id)));ad<-data.frame(task_id=tasks,env=e,n_regions=as.integer(table(factor(d$task_id,levels=tasks))))
 for(v in unique(c(attrs[[e]],common))){ad[[v]]<-vapply(tasks,function(t){z<-d[[v]][as.character(d$task_id)==t];if(all(is.na(z)))NA_real_ else mean(as.numeric(z),na.rm=TRUE)},numeric(1))}
 for(b in paste0('B',1:4))ad[[paste0('prop_',b)]]<-vapply(tasks,function(t)mean(as.character(d$batch[as.character(d$task_id)==t])==b),numeric(1))
 for(v in factors[[e]])ad[[v]]<-vapply(tasks,function(t){z<-unique(na.omit(as.character(d[[v]][as.character(d$task_id)==t])));if(length(z)==1)z else NA_character_},character(1))
 for(v in factors[[e]])for(t in tasks){zz<-unique(na.omit(as.character(d[[v]][as.character(d$task_id)==t])));if(length(zz)>1)agconf[[length(agconf)+1]]<-data.frame(env=e,task_id=t,variable=v,values=paste(zz,collapse=';'),action='Conflicting labels -> missing')}
 rg<-t(vapply(tasks,function(t)rowMeans(G[,d$sample_id[as.character(d$task_id)==t],drop=FALSE]),numeric(nrow(G))));colnames(rg)<-rownames(G);rownames(rg)<-tasks
 agg[[e]]<-ad;YG[[e]]<-rg;put(ad,paste0(k,'_',e,'_effective_units'));put(data.frame(task_id=tasks,rg,check.names=FALSE),paste0(k,'_',e,'_task_genus_relative'))
 }
 if(length(agconf))put(BIND(agconf),paste0(k,'_aggregation_conflicts'))
 # Every predictor is screened for coverage/rank/rare levels, without using outcome P values.
 drivers<-list();screen<-list();eligible<-list();models<-list();vpall<-list();blocktests<-list();fulltests<-list();vifs<-list()
 for(e in names(agg)){
  ad<-agg[[e]];rg<-YG[[e]];eligible[[e]]<-list()
  for(v in c(attrs[[e]],common,factors[[e]])){
   isnum<-v%in%c(attrs[[e]],common);cc<-!is.na(ad[[v]]);dd<-ad[cc,,drop=FALSE];if(!isnum)dd[[v]]<-factor(dd[[v]])
   lvmin<-if(isnum)NA_integer_ else if(nrow(dd))min(table(dd[[v]])) else 0L
   cov<-c(paste0('prop_B',2:4),if(v!='day')'day');N<-indep(mm(dd,cov));E<-if(isnum)matrix(as.numeric(scale(dd[[v]])),ncol=1,dimnames=list(NULL,v)) else if(nlevels(dd[[v]])>=2)mm(dd,v)[,-1,drop=FALSE] else matrix(numeric(0),nrow(dd),0)
   reason<-if(nrow(dd)<15)'Fewer than 15 independent Task IDs with nonmissing predictor' else if(!isnum&&(nlevels(dd[[v]])<2||lvmin<3))'Fewer than 2 levels or fewer than 3 Task IDs in a level' else if(isnum&&(!all(is.finite(E))||sd(dd[[v]])==0))'No numeric variation' else if(qr(cbind(N,E))$rank<ncol(N)+ncol(E))'Aliased with batch-proportion/calendar covariates' else if(nrow(dd)-ncol(N)-ncol(E)<5)'Residual df < 5' else ''
   screen[[length(screen)+1]]<-data.frame(env=e,variable=v,type=if(isnum)'numeric' else 'factor',n_available=nrow(dd),missing=20-nrow(dd),min_level_tasks=lvmin,eligible=!nzchar(reason),reason=reason)
   if(nzchar(reason))next
   yy<-vegan::decostand(rg[cc,,drop=FALSE],'hellinger');pm<-perms(nrow(dd));z<-rdatest(yy,E,N,pm)
   drivers[[length(drivers)+1]]<-data.frame(env=e,variable=v,type=if(isnum)'numeric' else 'factor',n_tasks=nrow(dd),n_regions=sum(dd$n_regions),nuisance=paste(cov,collapse='+'),df=z$df,residual_df=z$residual_df,R2=z$R2,adjusted_R2=z$adjusted_R2,F=z$F,p=z$p,permutations=nrow(pm))
   eligible[[e]][[v]]<-list(cc=cc,data=dd,N=N,E=E,type=if(isnum)'numeric' else 'factor',levels=if(isnum)character() else levels(dd[[v]]))
  }
  # Complete 3-block partition: physical attributes / weather metrics / calendar + sampling-batch proportions.
  vars<-c(attrs[[e]],'temp_c','rh_pct','pressure_hpa','day',paste0('prop_B',2:4));cc<-complete.cases(ad[,vars]);dd<-ad[cc,];yy<-vegan::decostand(rg[cc,,drop=FALSE],'hellinger')
  A<-zscale(dd[,attrs[[e]],drop=FALSE]);C<-zscale(dd[,c('temp_c','rh_pct','pressure_hpa')]);T<-zscale(dd[,c('day',paste0('prop_B',2:4))]);ALL<-cbind(A,C,T);stopifnot(nrow(dd)>=15,qr(cbind(1,ALL))$rank==ncol(ALL)+1,nrow(dd)-ncol(ALL)-1>=5)
  fit<-vegan::rda(compress_response(yy),ALL);pm<-perms(nrow(dd));ft<-as.data.frame(anova(fit,permutations=pm,model='reduced'));v<-vegan::vif.cca(fit)
  vifs[[e]]<-data.frame(env=e,term=names(v),VIF=as.numeric(v));fulltests[[e]]<-data.frame(env=e,n_tasks=nrow(dd),n_regions=sum(dd$n_regions),rank=ncol(ALL)+1,residual_df=nrow(dd)-ncol(ALL)-1,R2=vegan::RsquareAdj(fit)$r.squared,adjusted_R2=vegan::RsquareAdj(fit)$adj.r.squared,F=ft[1,'F'],p=ft[1,'Pr(>F)'],max_VIF=max(v),variables=paste(colnames(ALL),collapse=';'),permutations=nrow(pm))
  vp<-vegan::varpart(yy,A,C,T)
  for(part in c('fract','indfract','contr1','contr2'))if(!is.null(vp$part[[part]])){xx<-as.data.frame(vp$part[[part]]);xx$fraction<-rownames(xx);put(xx,paste0(k,'_',e,'_varpart_',part))}
  xx<-as.data.frame(vp$part$indfract);xx$fraction<-rownames(xx);xx$env<-e;vpall[[e]]<-xx
  for(j in 1:3){BB<-list(A,C,T);ee<-BB[[j]];nn<-cbind(1,do.call(cbind,BB[-j]));z<-rdatest(yy,ee,nn,pm);blocktests[[length(blocktests)+1]]<-data.frame(env=e,block=c('Attributes','Meteorology','Calendar_batch')[j],n_tasks=nrow(dd),df=z$df,residual_df=z$residual_df,R2=z$R2,adjusted_R2=z$adjusted_R2,F=z$F,p=z$p,permutations=nrow(pm))}
  models[[e]]<-list(fit=fit,varpart=vp,metadata=dd,blocks=list(Attributes=A,Meteorology=C,Calendar_batch=T));cat(k,e,' drivers/partition complete\n');flush.console()
 }
 dr<-BIND(drivers);dr$q<-p.adjust(dr$p,'BH');put(dr,paste0(k,'_between_Task_driver_tests'));put(BIND(screen),paste0(k,'_predictor_eligibility'));put(BIND(vifs),paste0(k,'_partition_VIF'));ff<-BIND(fulltests);ff$q<-p.adjust(ff$p,'BH');put(ff,paste0(k,'_partition_model_summary'));bt<-BIND(blocktests);bt$q<-p.adjust(bt$p,'BH');put(bt,paste0(k,'_partition_block_tests'));put(BIND(vpall),paste0(k,'_partition_all_signed_fractions'));saveRDS(models,file.path(root,'analysis_results',paste0(k,'_partition_models.rds')))
 # Genus-level adjusted associations at the SAME independent Task x environment units.
 associations<-contrasts<-list()
 for(e in names(agg))for(v in names(eligible[[e]])){
  ob<-eligible[[e]][[v]];R<-YG[[e]][ob$cc,,drop=FALSE];N<-ob$N;E<-ob$E;X<-cbind(N,E);inv<-solve(crossprod(X));H<-rowSums((X%*%inv)*X);df<-nrow(X)-ncol(X);dfe<-ncol(E)
  for(trans in c('log_TSS','CLR_sensitivity')){
  YY<-log2(R+1e-6);if(trans=='CLR_sensitivity')YY<-YY-rowMeans(YY)
  for(g in genera){
   y<-YY[,g];red<-lm.fit(N,y);fit<-lm.fit(X,y);sse0<-sum(red$residuals^2);sse<-sum(fit$residuals^2);estimable<-is.finite(sse0)&&sse0>1e-18&&sse>1e-18
   b<-fit$coefficients;V<-inv*(sse/df);r2<-if(estimable)max(0,(sse0-sse)/sse0) else NA_real_;Fv<-if(estimable)((sse0-sse)/dfe)/(sse/df) else NA_real_;pv<-if(estimable)pf(Fv,dfe,df,lower.tail=FALSE) else 1
   Vh<-inv%*%crossprod(X*(fit$residuals/(1-H)))%*%inv;ix<-(ncol(N)+1):ncol(X);rob<-if(estimable)tryCatch(as.numeric(t(b[ix])%*%solve(Vh[ix,ix,drop=FALSE],b[ix]))/dfe,error=function(e)NA_real_) else NA_real_;pHC<-if(is.finite(rob))pf(rob,dfe,df,lower.tail=FALSE) else 1
   est<-if(ob$type=='numeric'&&estimable)b[ncol(X)] else NA_real_;SE<-if(ob$type=='numeric'&&estimable)sqrt(V[ncol(X),ncol(X)]) else NA_real_
   sigma<-sqrt(sse/df);res<-fit$residuals;std<-if(sigma>0)res/(sigma*sqrt(1-H)) else rep(NA_real_,length(res));cook<-if(sigma>0)(res^2/(ncol(X)*sigma^2))*H/(1-H)^2 else NA_real_
   associations[[length(associations)+1]]<-data.frame(env=e,variable=v,type=ob$type,genus=g,transform=trans,n_tasks=nrow(X),n_regions=sum(ob$data$n_regions),df1=dfe,residual_df=df,estimable=estimable,estimate_per_SD=est,SE=SE,CI_low=est-qt(.975,df)*SE,CI_high=est+qt(.975,df)*SE,partial_r=if(ob$type=='numeric'&&estimable)sign(est)*sqrt(r2) else NA_real_,partial_R2=r2,F=Fv,p=pv,p_HC3=pHC,max_Cook=if(all(is.na(cook)))NA_real_ else max(cook,na.rm=TRUE),max_leverage=max(H),max_abs_std_residual=if(all(is.na(std)))NA_real_ else max(abs(std),na.rm=TRUE))
   if(ob$type=='factor'&&estimable){levels<-ob$levels;M<-matrix(0,length(levels),ncol(X));M[-1,ix]<-diag(length(ix));for(pr in combn(seq_along(levels),2,simplify=FALSE)){L<-M[pr[2],]-M[pr[1],];ee<-sum(L*b);se<-sqrt(as.numeric(t(L)%*%V%*%L));pp<-2*pt(abs(ee/se),df,lower.tail=FALSE);contrasts[[length(contrasts)+1]]<-data.frame(env=e,variable=v,genus=g,transform=trans,contrast=paste(levels[pr[2]],levels[pr[1]],sep=' - '),estimate=ee,SE=se,CI_low=ee-qt(.975,df)*se,CI_high=ee+qt(.975,df)*se,df=df,p=pp)}}
  }
  }
 }
 as<-BIND(associations);as$q<-ave(as$p,as$transform,FUN=function(p)p.adjust(p,'BH'));as$q_HC3<-ave(as$p_HC3,as$transform,FUN=function(p)p.adjust(p,'BH'));put(as,paste0(k,'_genus_associations'));co<-BIND(contrasts);if(nrow(co)){co$q<-ave(co$p,co$transform,FUN=function(p)p.adjust(p,'BH'));put(co,paste0(k,'_factor_all_pairwise_contrasts'))}
 saveRDS(list(aggregated_metadata=agg,aggregated_genus=YG,eligible=eligible,genera=genera),file.path(root,'analysis_results',paste0(k,'_independent_unit_inputs.rds')))
 cat(k,' ALL COMPLETE\n');flush.console()
}
capture.output(sessionInfo(),file=file.path(root,'analysis_results/sessionInfo.txt'))
