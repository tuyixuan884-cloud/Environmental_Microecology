# Reproduce all figures directly from included real-data plotting tables.
# Rscript code/plot_result1.R /path/to/result1_publication
args<-commandArgs(TRUE);root<-if(length(args))args[1] else '.'
stopifnot(requireNamespace('ggplot2',quietly=TRUE));library(ggplot2);library(grid)
pal<-c(Home='#769BCC',Office='#E3B171',Vehicle='#AE8CBA');set.seed(20261026)
dir.create(file.path(root,'figures','single'),recursive=TRUE,showWarnings=FALSE)
safe_save<-function(filename,plot,width,height,device){
 tmp<-tempfile(fileext='.pdf');ggplot2::ggsave(tmp,plot,width=width,height=height,device=device);stopifnot(file.info(tmp)$size>1000);file.copy(tmp,filename,overwrite=TRUE);stopifnot(file.info(filename)$size==file.info(tmp)$size);unlink(tmp)
}
readtab<-function(k,n)read.csv(file.path(root,'tables',paste0(k,'_',n,'.csv')))
readdat<-function(k,n)read.csv(file.path(root,'data',paste0(k,'_',n,'.csv')))
qfmt<-function(q)if(q<.001)formatC(q,format='e',digits=1) else formatC(q,format='f',digits=3)
th<-theme_classic(base_size=9,base_family='sans')+theme(axis.text=element_text(color='black'),axis.text.x=element_text(angle=45,hjust=1),plot.title=element_text(size=10,face='bold'),plot.subtitle=element_text(size=8),legend.position='none',plot.margin=margin(5,8,4,5))
alpha<-function(k,v){
 d<-readdat(k,'alpha');d$env<-factor(d$env,levels=names(pal));pw<-readtab(k,'alpha_pairwise_primary');pw<-pw[pw$metric==v,];ov<-readtab(k,'alpha_overall_primary');q<-ov$q_primary_BH[ov$metric==v]
 rg<-range(d[[v]]);h<-diff(rg);if(h==0)h<-1
 p<-ggplot(d,aes(env,.data[[v]],fill=env))+geom_boxplot(width=.58,outlier.shape=NA,linewidth=.4)+geom_point(position=position_jitter(width=.13,seed=123),size=.85,alpha=.65)+scale_fill_manual(values=pal)+th+labs(x=NULL,y=v,title=v,subtitle=paste0('Overall q = ',qfmt(q)))
 for(i in seq_len(nrow(pw))){xx<-match(strsplit(pw$contrast[i],' - ',fixed=TRUE)[[1]],names(pal));yy<-rg[2]+h*(.12+.17*(i-1));p<-p+annotate('segment',x=xx[1],xend=xx[2],y=yy,yend=yy,linewidth=.3)+annotate('segment',x=xx,xend=xx,y=yy,yend=yy-h*.025,linewidth=.3)+annotate('text',x=mean(xx),y=yy+h*.06,label=paste0('q = ',qfmt(pw$q_primary_BH[i])),size=2.5)}
 p+scale_y_continuous(expand=expansion(mult=c(.04,.08)))
}
pcoa<-function(k,method){d<-readdat(k,paste0('PCoA_',method));d$env<-factor(d$env,levels=names(pal));b<-readtab(k,'beta_PERMANOVA_primary');b<-b[b$method==method&b$comparison=='overall',]
 ggplot(d,aes(Axis1,Axis2,color=env))+geom_point(size=1.35,alpha=.8)+stat_ellipse(type='norm',level=.95,linewidth=.6)+scale_color_manual(values=pal)+th+theme(axis.text.x=element_text(angle=0,hjust=.5))+labs(title=if(method=='bray')'Bray-Curtis PCoA' else 'Jaccard PCoA',subtitle=paste0('Environment R² = ',sprintf('%.4f',b$R2),'; q = ',qfmt(b$q_primary_BH)),x=sprintf('PCoA1 (%.1f%%)',d$variance1[1]),y=sprintf('PCoA2 (%.1f%%)',d$variance2[1]))
}
disp<-function(k,method){d<-readdat(k,paste0('dispersion_',method));d$env<-factor(d$env,levels=names(pal));b<-readtab(k,'beta_dispersion_primary');b<-b[b$method==method&b$comparison=='overall',]
 ggplot(d,aes(env,distance,fill=env))+geom_boxplot(width=.58,outlier.shape=NA,linewidth=.4)+geom_point(position=position_jitter(width=.13,seed=123),size=.85,alpha=.65)+scale_fill_manual(values=pal)+th+labs(x=NULL,y='Distance to spatial median',title=if(method=='bray')'Bray-Curtis dispersion' else 'Jaccard dispersion',subtitle=paste0('Overall PERMDISP q = ',qfmt(b$q_primary_BH)))
}
plots<-list();for(k in c('bacteria','fungi')){plots[[k]]<-list(Chao1=alpha(k,'Chao1'),Richness=alpha(k,'Richness'),PCoA=pcoa(k,'bray'),Shannon=alpha(k,'Shannon'),Simpson=alpha(k,'Simpson'),dispersion=disp(k,'bray'));for(n in names(plots[[k]]))safe_save(file.path(root,'figures','single',paste0(k,'_',n,'.pdf')),plots[[k]][[n]],width=3.3,height=3,device=cairo_pdf)}
# Grid compositor keeps every panel vector-editable; no screenshot/image embedding.
compose<-function(pp,nr,nc,labels,headers,pdf,png,width,height){draw<-function(){grid.newpage();pushViewport(viewport(layout=grid.layout(nr+2,nc,heights=unit(c(.28,rep(1,nr/2),.28,rep(1,nr/2)),'null'))));ii<-1;for(r in seq_len(nr+2)){if(r%in%c(1,nr/2+2)){j<-if(r==1)1 else 2;grid.text(headers[j],x=unit(.01,'npc'),just='left',gp=gpar(fontsize=12,fontface='bold'),vp=viewport(layout.pos.row=r,layout.pos.col=1:nc))}else for(c in 1:nc){pushViewport(viewport(layout.pos.row=r,layout.pos.col=c));print(pp[[ii]],newpage=FALSE);grid.text(labels[ii],x=unit(.006,'npc'),y=unit(.995,'npc'),just=c('left','top'),gp=gpar(fontsize=11,fontface='bold'));popViewport();ii<-ii+1}};popViewport();grid.text('Home',x=.37,y=.989,gp=gpar(col=pal[1],fontsize=10,fontface='bold'));grid.text('Office',x=.50,y=.989,gp=gpar(col=pal[2],fontsize=10,fontface='bold'));grid.text('Vehicle',x=.64,y=.989,gp=gpar(col=pal[3],fontsize=10,fontface='bold'))}
 cairo_pdf(pdf,width=width,height=height);draw();dev.off();png(png,width=width,height=height,units='in',res=300,type='cairo');draw();dev.off()}
pp<-c(unname(plots$bacteria),unname(plots$fungi));compose(pp,4,3,LETTERS[1:12],c('Bacteria','Fungi'),file.path(root,'figures','Figure1_composite.pdf'),file.path(root,'figures','Figure1_composite.png'),10,11.8)
sp<-list();for(k in c('bacteria','fungi')){sp<-c(sp,list(alpha(k,'Pielou'),pcoa(k,'jaccard'),disp(k,'jaccard')))}
compose(sp,2,3,LETTERS[1:6],c('Bacteria','Fungi'),file.path(root,'figures','FigureS1_composite.pdf'),file.path(root,'figures','FigureS1_composite.png'),10,6.2)
for(i in seq_along(sp))safe_save(file.path(root,'figures','single',paste0('supplement_',LETTERS[i],'.pdf')),sp[[i]],width=3.3,height=3,device=cairo_pdf)
capture.output(sessionInfo(),file=file.path(root,'code','plot_sessionInfo.txt'))
