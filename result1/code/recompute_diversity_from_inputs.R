# 原始指标/相对丰度保持不变；B1-B4是采样批次而非测序批次。
# Rscript run_diversity.R /输入文件夹 /结果文件夹 [置换次数，默认9999]
args <- commandArgs(TRUE)
INPUT <- if(length(args)) args[1] else 'F:/环境微生物/reanalysis_inputs'
OUT <- if(length(args)>1) args[2] else file.path(INPUT,'review_reanalysis')
NPERM <- if(length(args)>2) as.integer(args[3]) else 9999L
for(p in c('lmerTest','emmeans','vegan','permute','ggplot2','ape')) if(!requireNamespace(p,quietly=TRUE)) stop('缺少包：',p)
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
pal <- c(Home='#769BCC',Office='#E3B171',Vehicle='#AE8CBA')
resolve <- function(pattern) {f<-list.files(INPUT,pattern,full.names=TRUE);if(length(f)!=1)stop('输入不唯一或缺失：',pattern);f}
csv <- function(f) read.csv(f,check.names=FALSE,stringsAsFactors=FALSE,fileEncoding='UTF-8-BOM')
errors<-warns<-list()
safe <- function(label,expr) tryCatch(withCallingHandlers(force(expr),warning=function(w){
  warns[[length(warns)+1L]]<<-data.frame(module=label,message=conditionMessage(w));invokeRestart('muffleWarning')
}),error=function(e){errors[[length(errors)+1L]]<<-data.frame(module=label,message=conditionMessage(e));NULL})
put <- function(d,f) {dir.create(dirname(f),recursive=TRUE,showWarnings=FALSE);write.csv(d,f,row.names=FALSE,na='')}
bind <- function(x) if(length(x))do.call(rbind,x) else data.frame()
sets <- list(all_regions=c('F1','F2','F3','F4','O1','O2','C1','C2'))
sets$exclude_F4<-setdiff(sets$all_regions,'F4');sets$exclude_C2<-setdiff(sets$all_regions,'C2')
sets$exclude_F4_C2<-setdiff(sets$all_regions,c('F4','C2'))
g<-expand.grid(F=paste0('F',1:4),O=paste0('O',1:2),C=paste0('C',1:2),stringsAsFactors=FALSE)
for(i in seq_len(nrow(g)))sets[[paste0('balanced_',paste(g[i,],collapse='_'))]]<-unname(unlist(g[i,]))
for(kingdom in c('bacteria','fungi')) {
  cat('START ',kingdom,'\n');flush.console()
  kd<-file.path(OUT,kingdom);dir.create(kd,recursive=TRUE,showWarnings=FALSE)
  tag<-if(kingdom=='bacteria')'16s' else 'ITS'
  m<-csv(resolve(if(kingdom=='bacteria')'^meta_full.*013707.*csv$' else '^meta_full.*015641.*csv$'))
  # CSV导出的空列名是旧行号，不是模型变量。R model.frame不能处理空变量名。
  m<-m[,nzchar(names(m)),drop=FALSE]
  if(anyDuplicated(names(m)))stop('元数据存在重复的非空列名')
  a<-csv(resolve(paste0('^alpha_',tag,'_new.*csv$')))
  cnt<-read.delim(resolve(paste0('^taxonomy_',tag,'[.]xls$')),check.names=FALSE)
  rel<-read.delim(resolve(paste0('^Relative_taxonomy_',tag,'.*[.]xls$')),check.names=FALSE)
  ids<-as.character(m$sample_id)
  if(anyDuplicated(ids)||anyDuplicated(a$sample_id)||anyDuplicated(cnt$OTU_ID))stop('重复ID')
  if(!setequal(ids,colnames(cnt)[!colnames(cnt)%in%c('OTU_ID','taxonomy')]))stop('样本集合不一致')
  if(!identical(cnt$OTU_ID,rel$OTU_ID)||!identical(cnt$taxonomy,rel$taxonomy))stop('OTU/分类次序不一致')
  for(v in c('task_id','batch'))m[[v]]<-factor(m[[v]])
  m$env<-factor(m$env,levels=names(pal));m$sample_date<-as.Date(m$sample_date)
  m$day<-as.numeric(m$sample_date-min(m$sample_date));m$temp_c<-as.numeric(m$temp_c);m$rh_pct<-as.numeric(m$rh_pct)
  if(anyNA(m[,c('task_id','batch','env')]))stop('关键元数据缺失')
  xx<-as.matrix(cnt[,ids]);rr<-as.matrix(rel[,ids]);rownames(xx)<-rownames(rr)<-cnt$OTU_ID
  if(any(!is.finite(xx))||any(xx<0)||any(xx!=floor(xx)))stop('计数异常')
  if(max(abs(rr-sweep(xx,2,colSums(xx),'/')))>1e-8)stop('相对丰度不一致')
  ai<-match(ids,a$sample_id);if(anyNA(ai))stop('alpha匹配失败')
  metrics<-c('Shannon','Richness','Chao1','Simpson','Pielou')
  for(v in metrics)m[[v]]<-a[[v]][ai]
  # 不重算/覆盖公司alpha；差异明确记录。
  audit<-data.frame(sample_id=ids,provided_richness=m$Richness,table_richness=colSums(xx>0),depth=colSums(xx))
  audit$difference<-audit$table_richness-audit$provided_richness
  put(audit,file.path(kd,'audit_alpha_input.csv'));put(m,file.path(kd,'metadata_internal.csv'))
  put(as.data.frame(table(m$batch,m$env)),file.path(kd,'sampling_batch_environment_counts.csv'))
  # 发布版元数据不含详细地址和个人健康/身份字段。
  pubcols<-c('sample_id','task_id','spot_code','env','batch','sample_date','sample_hour','temp_c','rh_pct','pressure_hpa','home_district','office_district','car_district')
  put(m[,intersect(pubcols,names(m)),drop=FALSE],file.path(kd,'metadata_public.csv'))
  Ds<-list(bray=vegan::vegdist(t(rr),method='bray'),jaccard=vegan::vegdist(ifelse(t(rr)>0,1,0),method='jaccard'))
  saveRDS(list(meta=m,alpha=a,counts=xx,relative=rr,distances=Ds,taxonomy=cnt[,c('OTU_ID','taxonomy')]),file.path(kd,'analysis_inputs.rds'))
  aa<-ap<-bb<-dd<-list();fits<-list()
  for(s in names(sets)) {
    z<-m[m$spot_code%in%sets[[s]],,drop=FALSE]
    tt<-table(z$task_id,z$env);tasks<-rownames(tt)[rowSums(tt>0)==3L]
    z<-droplevels(z[z$task_id%in%tasks,,drop=FALSE])
    put(z[,c('sample_id','task_id','spot_code','env','batch')],file.path(kd,'memberships',paste0(s,'.csv')))
    models<-if(s=='all_regions')c('task_only','sampling_batch','calendar','climate') else 'sampling_batch'
    for(model in models) {
      covs<-switch(model,task_only=character(),sampling_batch='batch',calendar='day',climate=c('batch','temp_c','rh_pct'))
      for(v in metrics)safe(paste(kingdom,'alpha',s,model,v),{
        d<-z[complete.cases(z[,c(v,'env','task_id',covs),drop=FALSE]),,drop=FALSE];d<-droplevels(d)
        rhs<-paste(c('env',covs),collapse='+');X<-model.matrix(as.formula(paste('~',rhs)),d)
        if(qr(X)$rank<ncol(X))stop('固定效应秩亏')
        fit<-lmerTest::lmer(as.formula(paste(v,'~',rhs,'+(1|task_id)')),data=d,REML=FALSE)
        messages<-fit@optinfo$conv$lme4$messages
        conv<-!length(messages[!grepl('singular',messages,ignore.case=TRUE)]) && all(fit@optinfo$conv$opt==0)
        tab<-as.data.frame(anova(fit));r<-tab['env',,drop=FALSE]
        aa[[length(aa)+1L]]<-data.frame(scenario=s,model=model,metric=v,n=nrow(d),tasks=nlevels(d$task_id),F=r[['F value']],df1=r$NumDF,df2=r$DenDF,p=if(conv)r[['Pr(>F)']] else NA_real_,singular=lme4::isSingular(fit),converged=conv)
        if(!conv)stop('不收敛，不输出有效P值')
        pw<-as.data.frame(summary(emmeans::contrast(emmeans::emmeans(fit,~env,lmer.df='satterthwaite'),'pairwise'),infer=TRUE,adjust='none'))
        pw$scenario<-s;pw$model<-model;pw$metric<-v;pw$singular<-lme4::isSingular(fit)
        ap[[length(ap)+1L]]<-pw
        if(s=='all_regions'&&model=='sampling_batch')fits[[v]]<-list(fit=fit,data=d)
      })
      for(method in names(Ds))for(pair in c(list(names(pal)),combn(names(pal),2,simplify=FALSE)))safe(paste(kingdom,'beta',s,model,method,paste(pair,collapse='_')),{
        d<-z[z$env%in%pair,,drop=FALSE];d<-droplevels(d[complete.cases(d[,c('env','task_id',covs),drop=FALSE]),,drop=FALSE])
        tab<-table(d$task_id,d$env);valid<-rownames(tab)[rowSums(tab>0)==length(pair)]
        d<-droplevels(d[d$task_id%in%valid,,drop=FALSE]);if(nlevels(d$task_id)<3)stop('关联组不足')
        # 完全由task解释的batch/日期自动不重复纳入；部分别名时保留等价的独立干扰列。
        N<-model.matrix(~task_id,d);nuisance<-c('task_id',covs)
        B<-model.matrix(reformulate(nuisance),d);q<-qr(B);B<-B[,q$pivot[seq_len(q$rank)],drop=FALSE]
        nuisance_matrix<-B[,-1,drop=FALSE]
        E<-model.matrix(~env,d)[,-1,drop=FALSE]
        if(qr(cbind(B,E))$rank!=ncol(B)+ncol(E))stop('环境效应不可识别')
        if(nrow(d)-ncol(B)-ncol(E)<3)stop('残差自由度不足')
        D<-as.dist(as.matrix(Ds[[method]])[d$sample_id,d$sample_id])
        # 主分析9999次；辅助/敏感性分析999次，输出实际次数，不混用P值精度。
        P_this<-if(s=='all_regions'&&model=='sampling_batch')NPERM else min(NPERM,999L)
        ctrl<-permute::how(nperm=P_this,blocks=d$task_id)
        set.seed(20261026)
        pm<-permute::shuffleSet(nrow(d),nset=P_this,control=ctrl)
        ft<-vegan::adonis2(D~nuisance_matrix+env,data=d,by='margin',permutations=pm)
        r<-as.data.frame(ft)['env',,drop=FALSE]
        label<-if(length(pair)==3)'overall' else paste(pair,collapse='_')
        bb[[length(bb)+1L]]<-data.frame(scenario=s,model=model,method=method,comparison=label,n=nrow(d),tasks=nlevels(d$task_id),nuisance_rank=ncol(B),F=r$F,R2=r$R2,p=r[['Pr(>F)']],permutations=nrow(pm))
        bd<-vegan::betadisper(D,d$env)
        bt<-vegan::permutest(bd,permutations=pm)$tab
        dd[[length(dd)+1L]]<-data.frame(scenario=s,model=model,method=method,comparison=label,F=bt[1,'F'],p=bt[1,'Pr(>F)'])
      })
    }
    cat(kingdom,' ',s,' completed\n');flush.console()
  }
  adjust<-function(d,pcol) {if(!nrow(d))return(d);d$q_BH<-ave(d[[pcol]],d$model,FUN=function(p)p.adjust(p,'BH'));d}
  aa<-adjust(bind(aa),'p');ap<-adjust(bind(ap),'p.value');bb<-adjust(bind(bb),'p');dd<-adjust(bind(dd),'p')
  put(aa,file.path(kd,'alpha_overall.csv'));put(ap,file.path(kd,'alpha_pairwise.csv'))
  put(bb,file.path(kd,'beta_PERMANOVA.csv'));put(dd,file.path(kd,'beta_dispersion.csv'))
  # 另列主分析校正：只针对全部样本、sampling_batch模型，避免与敏感性检验族混淆。
  for(n in c('alpha_overall','alpha_pairwise','beta_PERMANOVA','beta_dispersion')){
    d<-get(c(alpha_overall='aa',alpha_pairwise='ap',beta_PERMANOVA='bb',beta_dispersion='dd')[[n]])
    d<-d[d$scenario=='all_regions'&d$model=='sampling_batch',,drop=FALSE]
    pc<-if(n=='alpha_pairwise')'p.value' else 'p';d$q_primary_BH<-p.adjust(d[[pc]],'BH')
    put(d,file.path(kd,paste0(n,'_primary.csv')))
  }
  for(v in names(fits))safe(paste(kingdom,'plot',v),{
    d<-fits[[v]]$data;pw<-ap[ap$scenario=='all_regions'&ap$model=='sampling_batch'&ap$metric==v,,drop=FALSE]
    allprimary<-ap[ap$scenario=='all_regions'&ap$model=='sampling_batch',,drop=FALSE]
    allprimary$q<-p.adjust(allprimary$p.value,'BH');pw<-allprimary[allprimary$metric==v,,drop=FALSE]
    h<-diff(range(d[[v]]));if(h==0)h<-1
    p<-ggplot2::ggplot(d,ggplot2::aes(env,.data[[v]],fill=env))+ggplot2::geom_boxplot(outlier.shape=NA,width=.6)+
      ggplot2::geom_point(position=ggplot2::position_jitter(width=.12,seed=123),alpha=.55,size=1)+
      ggplot2::scale_fill_manual(values=pal)+ggplot2::theme_classic(base_size=11)+
      ggplot2::theme(legend.position='none',axis.text.x=ggplot2::element_text(angle=45,hjust=1))+
      ggplot2::labs(x=NULL,y=v,subtitle='Raw observations; sampling-batch-adjusted mixed-model tests')
    for(i in seq_len(nrow(pw))){g<-strsplit(as.character(pw$contrast[i]),' - ',fixed=TRUE)[[1]];xs<-match(g,names(pal));y<-max(d[[v]])+h*(.12*i)
      p<-p+ggplot2::annotate('segment',x=xs[1],xend=xs[2],y=y,yend=y)+ggplot2::annotate('text',x=mean(xs),y=y+.035*h,label=paste0('q=',format.pval(pw$q[i],digits=2)),size=3)}
    ggplot2::ggsave(file.path(kd,paste0('alpha_',v,'.pdf')),p,width=6,height=5)
  })
  for(method in names(Ds))safe(paste(kingdom,'PCoA',method),{
    pc<-ape::pcoa(Ds[[method]]);pd<-data.frame(sample_id=rownames(pc$vectors),Axis1=pc$vectors[,1],Axis2=pc$vectors[,2])
    pd$env<-m$env[match(pd$sample_id,m$sample_id)];put(pd,file.path(kd,paste0('PCoA_',method,'_coordinates.csv')))
    p<-ggplot2::ggplot(pd,ggplot2::aes(Axis1,Axis2,color=env))+ggplot2::geom_point(size=2,alpha=.8)+ggplot2::stat_ellipse(type='norm')+
      ggplot2::scale_color_manual(values=pal)+ggplot2::theme_classic()+ggplot2::labs(color=NULL,x=paste0('PCoA1 (',round(100*pc$values$Relative_eig[1],1),'%)'),y=paste0('PCoA2 (',round(100*pc$values$Relative_eig[2],1),'%)'))
    ggplot2::ggsave(file.path(kd,paste0('PCoA_',method,'.pdf')),p,width=6,height=5)
  })
  saveRDS(fits,file.path(kd,'primary_alpha_models.rds'))
}
if(length(errors))put(bind(errors),file.path(OUT,'module_errors.csv'))
if(length(warns))put(bind(warns),file.path(OUT,'model_warnings.csv'))
capture.output(sessionInfo(),file=file.path(OUT,'sessionInfo.txt'))
cat('Finished. Inspect errors and diagnostics before interpretation.\n')
