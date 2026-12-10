# Alternative Figure4 layout modeled on the author's original figure.
# Rscript code/plot_result3_original_layout.R /result3_publication
args<-commandArgs(TRUE);root<-if(length(args))args[1] else '.'
library(ggplot2);library(grid)
pal<-c(Home='#769BCC',Office='#E3B171',Vehicle='#AE8CBA');envs<-names(pal);selcol<-'#B2182B'
qfmt<-function(q)if(q<.001)formatC(q,format='e',digits=1) else sprintf('%.3f',q)
prepare<-function(k){d<-read.csv(file.path(root,'tables',paste0(k,'_source_top45_heatmap.csv')));d$selected<-as.logical(d$selected);d$is_core<-as.logical(d$is_core);features<-unique(d$feature);M<-matrix(0,length(features),3,dimnames=list(features,envs));P<-C<-M
 for(e in envs){z<-d[d$env==e,];ii<-match(features,z$feature);stopifnot(!anyNA(ii));M[,e]<-100*z$mean_relative[ii];P[,e]<-z$prevalence[ii];C[,e]<-as.integer(z$is_core[ii])}
 selected<-features%in%d$feature[d$selected];meanall<-as.vector(M%*%c(78,40,40)/158);prevall<-as.vector(P%*%c(78,40,40)/158)
 high<-apply(M,1,function(z){if(sum(z==max(z))>1)'Tied' else envs[which.max(z)]});o<-order(!selected,match(high,c(envs,'Tied')),-meanall,features)
 M<-M[o,,drop=FALSE];P<-P[o,,drop=FALSE];C<-C[o,,drop=FALSE];selected<-selected[o];meanall<-meanall[o];prevall<-prevall[o];high<-high[o];sdv<-apply(M,1,sd);Z<-sweep(sweep(M,1,rowMeans(M),'-'),1,ifelse(sdv==0,1,sdv),'/')
 export<-data.frame(feature=rownames(M),selected=selected,highest_observed_mean_environment=high,overall_mean_percent=meanall,overall_prevalence=prevall,M,check.names=FALSE)
 write.csv(export,file.path(root,'tables',paste0(k,'_original_layout_annotations.csv')),row.names=FALSE)
 write.csv(data.frame(feature=rownames(Z),Z,check.names=FALSE),file.path(root,'tables',paste0(k,'_original_layout_row_zscores.csv')),row.names=FALSE)
 list(M=M,P=P,C=C,Z=Z,selected=selected,mu=meanall,prev=prevall,high=high)}
H<-lapply(c('bacteria','fungi'),prepare);names(H)<-c('bacteria','fungi')
heatpanel<-function(k,label){d<-H[[k]];N<-nrow(d$M);top<-.93;bottom<-.11;rh<-(top-bottom)/N;ys<-top-(seq_len(N)-.5)*rh
 grid.text(label,x=-.025,y=.998,just=c('left','top'),gp=gpar(fontsize=13,fontface='bold'))
 grid.text(if(k=='bacteria')'Core and selected bacterial genera' else 'Core and selected fungal genera',x=.32,y=.995,gp=gpar(fontsize=10,fontface='bold'))
 grid.text('Highest\nmean',x=.045,y=.958,gp=gpar(fontsize=6.2));grid.text('Overall\nprevalence',x=.115,y=.958,gp=gpar(fontsize=6.2));grid.text('Overall\nmean (%)',x=.23,y=.958,gp=gpar(fontsize=6.2))
 # Row group / highest observed mean strip.
 ns<-sum(d$selected);groupY<-function(first,last)mean(ys[c(first,last)])
 grid.rect(x=.007,y=groupY(1,ns),width=.014,height=ns*rh,gp=gpar(fill=selcol,col=NA));grid.rect(x=.007,y=groupY(ns+1,N),width=.014,height=(N-ns)*rh,gp=gpar(fill='#BDBDBD',col=NA))
 grid.text('Selected genera',x=-.012,y=groupY(1,ns),rot=90,gp=gpar(fontsize=7,fontface='bold'));grid.text('Other core genera',x=-.012,y=groupY(ns+1,N),rot=90,gp=gpar(fontsize=7,fontface='bold'))
 hp<-c(pal,Tied='#BBBBBB');grid.rect(x=.043,y=ys,width=.018,height=rh,gp=gpar(fill=unname(hp[d$high]),col=NA))
 # Aligned prevalence dot plot and abundance bars.
 grid.rect(x=.117,y=(top+bottom)/2,width=.084,height=top-bottom,gp=gpar(fill='white',col='#777777',lwd=.4));grid.points(x=.079+.076*d$prev,y=ys,pch=16,size=unit(.6,'mm'),gp=gpar(col='#444444'))
 xmax<-max(d$mu)*1.06;grid.rect(x=.173+.11*(d$mu/xmax)/2,y=ys,width=.11*d$mu/xmax,height=rh*.7,just='center',gp=gpar(fill='#888888',col=NA))
 for(x in c(0,.5,1)){grid.text(as.character(x),x=.079+.076*x,y=bottom-.02,gp=gpar(fontsize=6))}
 ticks<-pretty(c(0,xmax),n=2);ticks<-ticks[ticks>=0&ticks<=xmax];for(x in ticks)grid.text(format(x,trim=TRUE),x=.173+.11*x/xmax,y=bottom-.02,gp=gpar(fontsize=6))
 # True means are used in all environments, even when core membership is false.
 grad<-colorRampPalette(c('#2166AC','#F7F7F7','#B2182B'))(301);colmat<-matrix(grad[pmax(1,pmin(301,round((d$Z+1.5)/3*300)+1))],nrow=N)
 for(j in 1:3){xc<-.326+(j-.5)*.085;grid.rect(x=xc,y=ys,width=.085,height=rh,gp=gpar(fill=colmat[,j],col='white',lwd=.25));yes<-d$C[,j]==1;grid.points(x=rep(xc,sum(yes)),y=ys[yes],pch=16,size=unit(.45,'mm'),gp=gpar(col='#333333'));grid.text(envs[j],x=xc,y=bottom-.032,rot=45,just='right',gp=gpar(fontsize=8,col=pal[j]))}
 for(i in seq_len(N))grid.text(rownames(d$M)[i],x=.59,y=ys[i],just='left',gp=gpar(fontsize=6.7,col=if(d$selected[i])selcol else 'black',fontface=if(d$selected[i])'bold' else 'plain'))
}
focus<-function(k,g){m<-read.csv(file.path(root,'data',paste0(k,'_metadata.csv')));r<-read.csv(file.path(root,'data',paste0(k,'_Genus_relative.csv')),check.names=FALSE);v<-as.numeric(unlist(r[r$feature==g,-1],use.names=FALSE));m$value<-100*v[match(m$sample_id,names(r)[-1])];m$env<-factor(m$env,levels=envs);d<-read.csv(file.path(root,'tables',paste0(k,'_DA_primary.csv')));d<-d[d$feature==g,];stopifnot(nrow(d)==3);hh<-diff(range(m$value));if(hh==0)hh<-1
 p<-ggplot(m,aes(env,value,fill=env))+geom_boxplot(width=.58,outlier.shape=NA,linewidth=.35)+geom_point(position=position_jitter(width=.12,seed=123),size=.8,alpha=.55)+scale_fill_manual(values=pal)+labs(x=NULL,y='Relative abundance (%)',title=g)+theme_classic(base_size=9)+theme(legend.position='none',axis.text=element_text(color='black'),axis.text.x=element_text(angle=45,hjust=1),plot.title=element_text(face='bold',size=10),plot.margin=margin(7,6,4,6))
 for(i in seq_len(nrow(d))){xx<-match(strsplit(d$contrast[i],' vs ',fixed=TRUE)[[1]],envs);yy<-max(m$value)+hh*(.12+.16*(i-1));p<-p+annotate('segment',x=min(xx),xend=max(xx),y=yy,yend=yy,linewidth=.25)+annotate('text',x=mean(xx),y=yy+.05*hh,label=paste0('q = ',qfmt(d$q_validated_all_three_BH[i])),size=2.6)};p}
boxes<-list(focus('bacteria','Staphylococcus'),focus('bacteria','Rickettsia'),focus('fungi','Candida'),focus('fungi','Curvularia'),focus('fungi','Malassezia'))
draw<-function(){grid.newpage();pushViewport(viewport(x=.35,y=.755,width=.64,height=.44));heatpanel('bacteria','A');popViewport();pushViewport(viewport(x=.35,y=.287,width=.64,height=.47));heatpanel('fungi','D');popViewport()
 for(i in seq_along(boxes)){pushViewport(viewport(x=.84,y=c(.88,.67,.465,.27,.085)[i],width=.30,height=c(.20,.20,.19,.19,.16)[i]));print(boxes[[i]],newpage=FALSE);grid.text(c('B','C','E','F','G')[i],x=-.03,y=.998,just=c('left','top'),gp=gpar(fontsize=13,fontface='bold'));popViewport()}
 # Shared annotation key. Row scaling is descriptive, not a test.
 grid.text('Annotation: red names = selected genera; dot = core criterion met',x=.045,y=.035,just='left',gp=gpar(fontsize=7))
 for(i in 1:3){grid.rect(x=.055+.09*(i-1),y=.021,width=.012,height=.006,gp=gpar(fill=pal[i],col=NA));grid.text(envs[i],x=.066+.09*(i-1),y=.021,just='left',gp=gpar(fontsize=7))}
 grid.text('Highest observed mean',x=.045,y=.009,just='left',gp=gpar(fontsize=6.5))
 grad<-colorRampPalette(c('#2166AC','#F7F7F7','#B2182B'))(100);grid.raster(as.raster(matrix(grad,nrow=1)),x=.50,y=.021,width=.20,height=.007,interpolate=FALSE);grid.text('Row z-score of mean relative abundance',x=.50,y=.034,gp=gpar(fontsize=7));grid.text(c('-1.5','0','1.5'),x=c(.40,.50,.60),y=.009,gp=gpar(fontsize=6.5))
}
f<-file.path(root,'figures','Figure4_original_layout.pdf');tmp<-tempfile(fileext='.pdf');cairo_pdf(tmp,width=11,height=16.5);draw();dev.off();file.copy(tmp,f,overwrite=TRUE);unlink(tmp)
png(file.path(root,'figures','Figure4_original_layout.png'),width=11,height=16.5,units='in',res=300,type='cairo');draw();dev.off()
for(k in c('bacteria','fungi')){tmp<-tempfile(fileext='.pdf');cairo_pdf(tmp,width=7.2,height=8);grid.newpage();pushViewport(viewport(x=.51,y=.50,width=.94,height=.94));heatpanel(k,if(k=='bacteria')'A' else 'D');popViewport();dev.off();file.copy(tmp,file.path(root,'figures','single',paste0('original_layout_',k,'_annotated_heatmap.pdf')),overwrite=TRUE);unlink(tmp)}
