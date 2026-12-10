# Rscript code/plot_result2.R /result2_publication_dir
args<-commandArgs(TRUE);root<-if(length(args))args[1] else '.'
library(ggplot2);library(grid);library(ape)
pal<-c(Home='#769BCC',Office='#E3B171',Vehicle='#AE8CBA');envs<-names(pal)
dir.create(file.path(root,'figures','single'),recursive=TRUE,showWarnings=FALSE)
rd<-function(k,n,dir='data')read.csv(file.path(root,dir,paste0(k,'_',n,'.csv')),check.names=FALSE)
qfmt<-function(q)if(q<.001)formatC(q,digits=1,format='e') else sprintf('%.3f',q)
savepdf<-function(p,f,w,h){tmp<-tempfile(fileext='.pdf');ggsave(tmp,p,width=w,height=h,device=cairo_pdf);stopifnot(file.info(tmp)$size>1000);file.copy(tmp,f,overwrite=TRUE);unlink(tmp)}
th<-theme_classic(base_size=10)+theme(axis.text=element_text(color='black'),axis.text.x=element_text(angle=45,hjust=1),plot.title=element_text(face='bold',size=11),plot.subtitle=element_text(size=9),legend.title=element_text(size=9,face='bold'),legend.text=element_text(size=8),plot.margin=margin(8,8,6,6))
stack<-function(k,rank){d<-rd(k,paste0(rank,'_stack'));lev<-d$feature[d$env=='Home'];d$feature<-factor(d$feature,levels=rev(lev));d$env<-factor(d$env,levels=envs);n<-length(lev)
 cols<-if(rank=='Phylum')colorRampPalette(RColorBrewer::brewer.pal(min(8,max(3,n)),'Set3'))(n) else colorRampPalette(c('#999999','#ffffb3','#bebada','#fb8072','#80b1d3','#fdb462','#b3de69','#fccde5','#d9d9d9','#bc80bd','#ccebc5','#ffed6f','#1f78b4','#33a02c','#e31a1c','#ff7f00','#6a3d9a','#b15928','#a6cee3','#b2df8a','#8dd3c7'))(n)
 names(cols)<-rev(lev)
 ggplot(d,aes(env,100*relative,fill=feature))+geom_col(width=.65,color='black',linewidth=.15)+scale_y_continuous(expand=expansion(mult=c(0,.01)))+coord_cartesian(ylim=c(0,100))+scale_fill_manual(values=cols,breaks=lev)+labs(x=NULL,y='Mean relative abundance (%)',fill=rank,title=paste(if(k=='bacteria')'Bacteria' else 'Fungi','-',rank),subtitle=if(rank=='Phylum')'Top 10 phyla + Others' else 'Top 20 genera + Others')+th+theme(legend.key.height=unit(if(rank=='Genus')3.2 else 4,'mm'),legend.key.width=unit(3,'mm'))
}
da<-function(k){d<-rd(k,'DA_primary','tables');d<-d[!d$fit_review_required & !grepl('Others|Incertae|incertae|uncultured|unclassified',d$feature),];sig<-d[d$supported_validated,];score<-aggregate(sig$q_validated_all_three_BH,list(feature=sig$feature),min);score<-score[order(score$x,score$feature),];sel<-head(score$feature,20);d<-d[d$feature%in%sel,];d$feature<-factor(d$feature,levels=rev(sel));d$contrast<-factor(d$contrast,levels=c('Office vs Home','Vehicle vs Home','Vehicle vs Office'))
 # Keep all three contrasts for selected genera, including nonsignificant results.
 d$significance<-ifelse(d$supported_validated,'q < 0.05','q >= 0.05')
 ggplot(d,aes(contrast,feature))+geom_tile(aes(fill=coef),color='white',linewidth=.4)+geom_point(data=d[d$supported_validated,],shape=8,size=1.6)+scale_fill_gradient2(low='#4575B4',mid='white',high='#D73027',midpoint=0,name='Model\ncoefficient')+labs(x=NULL,y='Genus',title=paste(if(k=='bacteria')'Bacteria' else 'Fungi','- adjusted associations'),subtitle='Top 20 by minimum q; * q < 0.05')+th+theme(axis.text.y=element_text(size=8),legend.position='right')
}
focus<-function(k,g){m<-rd(k,'metadata');r<-rd(k,'Genus_relative');vec<-as.numeric(unlist(r[r$feature==g,-1],use.names=FALSE));stopifnot(length(vec)==nrow(m));m$abundance<-100*vec[match(m$sample_id,names(r)[-1])];m$env<-factor(m$env,levels=envs);d<-rd(k,'DA_primary','tables');d<-d[d$feature==g,];h<-diff(range(m$abundance));if(h==0)h<-1
 p<-ggplot(m,aes(env,abundance,fill=env))+geom_boxplot(width=.58,outlier.shape=NA,linewidth=.4)+geom_point(position=position_jitter(width=.12,seed=123),size=.8,alpha=.6)+scale_fill_manual(values=pal)+labs(x=NULL,y='Relative abundance (%)',title=g,subtitle='Tests adjusted for sampling batch and Task ID')+th+theme(legend.position='none')
 for(i in 1:nrow(d)){parts<-strsplit(d$contrast[i],' vs ',fixed=TRUE)[[1]];xx<-match(parts,envs);yy<-max(m$abundance)+h*(.12+.17*(i-1));p<-p+annotate('segment',x=min(xx),xend=max(xx),y=yy,yend=yy,linewidth=.3)+annotate('text',x=mean(xx),y=yy+h*.065,label=paste0('q = ',qfmt(d$q_validated_all_three_BH[i])),size=2.8)};p
}
# Main figure: composition remains source-defined; inference shown separately.
pp<-list(stack('bacteria','Phylum'),stack('bacteria','Genus'),da('bacteria'),stack('fungi','Phylum'),stack('fungi','Genus'),da('fungi'))
compose<-function(plots,file,w,h,nr,nc,heights=NULL){draw<-function(){grid.newpage();pushViewport(viewport(layout=grid.layout(nr,nc,heights=if(is.null(heights))unit(rep(1,nr),'null') else unit(heights,'null'))));for(i in seq_along(plots)){r<-ceiling(i/nc);c<-(i-1)%%nc+1;pushViewport(viewport(layout.pos.row=r,layout.pos.col=c));print(plots[[i]],newpage=FALSE);grid.text(LETTERS[i],x=.004,y=.998,just=c('left','top'),gp=gpar(fontsize=13,fontface='bold'));popViewport()};popViewport()}
 tmp<-tempfile(fileext='.pdf');cairo_pdf(tmp,width=w,height=h);draw();dev.off();file.copy(tmp,file.path(root,'figures',paste0(file,'.pdf')),overwrite=TRUE);unlink(tmp)
 png(file.path(root,'figures',paste0(file,'.png')),width=w,height=h,units='in',res=300,type='cairo');draw();dev.off()}
compose(pp,'Figure3_composite',17,11,2,3)
for(i in seq_along(pp))savepdf(pp[[i]],file.path(root,'figures','single',paste0('Figure3_',LETTERS[i],'.pdf')),if(i%%3==0)5.5 else 6,5.5)
fp<-list(focus('bacteria','Staphylococcus'),focus('bacteria','Pseudomonas'),focus('fungi','Malassezia'));compose(fp,'FigureS3_focus_genera',12,4.5,1,3);for(i in seq_along(fp))savepdf(fp[[i]],file.path(root,'figures','single',paste0('FigureS3_',LETTERS[i],'.pdf')),4,4.5)
# Effect agreement with/without each adjustment, for all tested features.
sp<-list();for(k in c('bacteria','fungi'))for(compare in c('without_task','without_sampling_batch')){
 d<-rd(k,paste0('sensitivity_',compare),'tables');d$status<-ifelse(d$supported_validated_primary&d$supported_validated_control,'Both',ifelse(d$supported_validated_primary,'Primary only',ifelse(d$supported_validated_control,'Control only','Neither')))
 p<-ggplot(d,aes(coef_control,coef_primary,color=status))+geom_abline(slope=1,intercept=0,color='grey50',linewidth=.4)+geom_point(size=.7,alpha=.45)+scale_color_manual(values=c(Both='#6A3D9A','Primary only'='#D95F02','Control only'='#1B9E77',Neither='grey75'))+labs(x=if(compare=='without_task')'Coefficient without Task ID' else 'Coefficient without sampling batch',y='Primary model coefficient',title=paste(k,if(compare=='without_task')'- household clustering' else '- sampling batch'),color=NULL)+th+theme(axis.text.x=element_text(angle=0,hjust=.5),legend.position='bottom');sp[[length(sp)+1]]<-p
}
compose(sp,'FigureS4_model_sensitivity',11,10,2,2)
# Reproduce the original top100 OTU taxonomy hierarchy with equal rank edges.
# Branch lengths encode classification depth only, NOT evolutionary distance.
treeplot<-function(k){d<-rd(k,'top100_OTUs');parts<-strsplit(as.character(d$taxonomy),';');paths<-lapply(seq_len(nrow(d)),function(i){x<-trimws(parts[[i]]);x<-sub('^[a-z]__','',x);x[x==''|is.na(x)]<-'Unclassified';x<-head(c(x,rep('Unclassified',7)),7);c('Root',sapply(seq_along(x),function(j)paste(c('Root',x[seq_len(j)]),collapse='/')),paste0('tip:',d$OTU_ID[i]))})
 internal<-unique(unlist(lapply(paths,function(x)head(x,-1))));tips<-paste0('tip:',d$OTU_ID);nodes<-c(tips,internal);edges<-unique(do.call(rbind,lapply(paths,function(x)cbind(head(x,-1),tail(x,-1)))));ed<-matrix(match(edges,nodes),ncol=2);tr<-list(edge=ed,tip.label=d$OTU_ID,Nnode=length(internal),edge.length=rep(1,nrow(ed)));class(tr)<-'phylo';tr<-ape::reorder.phylo(tr)
 topgen<-head(names(sort(tapply(d$mean_relative,d$Genus,sum),decreasing=TRUE)),10);cs<-setNames(colorRampPalette(c('#80b1d3','#fb8072','#b3de69','#bebada','#fdb462','#fccde5','#8dd3c7','#bc80bd','#ccebc5','#ffed6f'))(length(topgen)),topgen);g<-ifelse(d$Genus%in%topgen,d$Genus,'Other genera');col<-cs[g];col[is.na(col)]<-'grey70';cex<-.6+2.3*sqrt(d$mean_relative/max(d$mean_relative))
 ape::plot.phylo(tr,type='fan',show.tip.label=FALSE,edge.width=.5,edge.color='grey55',main=paste(if(k=='bacteria')'Bacteria' else 'Fungi','- top 100 OTUs'));ape::tiplabels(pch=21,bg=col,col=col,cex=cex);legend('topleft',legend=c(names(cs),'Other genera'),pch=16,col=c(cs,'grey70'),cex=.65,bty='n');mtext('Taxonomy hierarchy; edge lengths do not represent phylogenetic distances',side=1,line=1,cex=.7)
}
tmp<-tempfile(fileext='.pdf');cairo_pdf(tmp,width=14,height=7);par(mfrow=c(1,2),mar=c(2,1,3,1));treeplot('bacteria');treeplot('fungi');dev.off();file.copy(tmp,file.path(root,'figures','FigureS2_taxonomy_hierarchies.pdf'),overwrite=TRUE);unlink(tmp)
png(file.path(root,'figures','FigureS2_taxonomy_hierarchies.png'),width=14,height=7,units='in',res=300,type='cairo');par(mfrow=c(1,2),mar=c(2,1,3,1));treeplot('bacteria');treeplot('fungi');dev.off()
capture.output(sessionInfo(),file=file.path(root,'code','plot_sessionInfo.txt'))
