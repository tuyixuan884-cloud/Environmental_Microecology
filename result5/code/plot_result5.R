a<-commandArgs(TRUE);root<-if(length(a))a[1] else '.'
library(ggplot2);library(grid)
pal<-c(Home='#769BCC',Office='#E3B171',Vehicle='#AE8CBA');rd<-function(n)read.csv(file.path(root,'tables',paste0(n,'.csv')),check.names=FALSE)
b<-rd('community_tests');base<-theme_classic(base_size=10)+theme(axis.text.x=element_text(angle=45,hjust=1),plot.title=element_text(face='bold',size=11))
plots<-list()
for(n in c('KEGG_primary','FUNGuild_assigned')){
 title<-if(n=='KEGG_primary')'Predicted bacterial pathways' else 'Fungal guild annotations'
 z<-b[b$profile==n&b$scenario=='all_regions'&b$comparison=='overall',];d<-rd(paste0(n,'_PCoA'));ax<-rd(paste0(n,'_axes'))
 plots[[paste0(n,'_PCoA')]]<-ggplot(d,aes(Axis1,Axis2,color=env))+geom_point(size=1.6,alpha=.75)+stat_ellipse(type='norm',linewidth=.6)+scale_color_manual(values=pal)+base+labs(title=title,subtitle=sprintf('Task/batch-adjusted PERMANOVA: R² = %.3f; q = %.3g',z$R2,z$q),x=sprintf('PCoA1 (%.1f%%)',ax$percent[1]),y=sprintf('PCoA2 (%.1f%%)',ax$percent[2]),color=NULL)+theme(legend.position='bottom')
 d<-rd(paste0(n,'_dispersion'));d$env<-factor(d$env,names(pal));plots[[paste0(n,'_dispersion')]]<-ggplot(d,aes(env,distance,fill=env))+geom_boxplot(outlier.shape=NA,width=.6)+geom_jitter(width=.12,size=.65,alpha=.5)+scale_fill_manual(values=pal)+base+theme(legend.position='none')+labs(title=paste(title,'dispersion'),subtitle=sprintf('Blocked overall PERMDISP: q = %.3g',z$dispersion_q),x=NULL,y='Distance to group centroid')
 f<-rd(paste0(n,'_feature_tests'));s<-rd(paste0(n,'_feature_summary'));f<-f[f$model=='log_TSS',];rank<-aggregate(q~feature,f,min);sel<-head(rank$feature[order(rank$q,rank$feature)],20);f<-f[f$feature%in%sel,];f$feature<-factor(f$feature,rev(sel));labs<-sel
 if(n=='KEGG_primary')labs<-paste(sel,s$class3[match(sel,s$feature)],sep='  ')
 if(n=='FUNGuild_assigned'){mapping<-data.frame(display_id=sprintf('FG%02d',seq_along(sel)),feature=sel);write.csv(mapping,file.path(root,'tables/FUNGuild_display_label_key.csv'),row.names=FALSE);labs<-paste(mapping$display_id,ifelse(nchar(labs)>44,paste0(substr(labs,1,41),'...'),labs),sep='  ')}
 labs<-ifelse(sel%in%f$feature[f$singular],paste0('† ',labs),labs)
 labels<-setNames(vapply(labs,function(x){if(nchar(x)>76)x<-paste0(substr(x,1,73),'...');paste(strwrap(x,width=39),collapse='\n')},character(1)),sel)
 f$mark<-ifelse(f$q<.001,'***',ifelse(f$q<.01,'**',ifelse(f$q<.05,'*','')))
 plots[[paste0(n,'_effects')]]<-ggplot(f,aes(contrast,feature,fill=estimate))+geom_tile(color='white')+geom_text(aes(label=mark),size=3)+scale_fill_gradient2(low='#2166AC',mid='white',high='#B2182B',midpoint=0)+scale_y_discrete(labels=labels)+base+labs(title=paste(title,': top 20 by minimum q'),subtitle='Adjusted log2(relative + 10⁻⁶); * q < 0.05; † singular fit',x=NULL,y=NULL,fill='Estimate')+theme(axis.text.y=element_text(size=7),axis.text.x=element_text(size=8,angle=30,hjust=1),legend.position='bottom')
}
save<-function(p,f,w,h){ggsave(f,p,width=w,height=h,device=cairo_pdf,limitsize=FALSE)}
for(n in names(plots))save(plots[[n]],file.path(root,'figures/single',paste0(n,'.pdf')),if(grepl('effects',n))7 else 5,if(grepl('effects',n))9 else 4.5)
# Two rows, three columns: PCoA, effects, dispersion; all labels explicit.
keys<-c('KEGG_primary_PCoA','KEGG_primary_effects','KEGG_primary_dispersion','FUNGuild_assigned_PCoA','FUNGuild_assigned_effects','FUNGuild_assigned_dispersion')
cairo_pdf(file.path(root,'figures/Figure6_composite.pdf'),width=18,height=15);grid.newpage();pushViewport(viewport(layout=grid.layout(2,3,widths=c(1,1.55,1))))
for(i in seq_along(keys)){p<-plots[[keys[i]]]+labs(tag=LETTERS[i]);print(p,vp=viewport(layout.pos.row=ceiling(i/3),layout.pos.col=(i-1)%%3+1))};dev.off()
# Supplement: all pathways and all guild labels, followed by regional sensitivity estimates.
sp<-list();for(n in c('KEGG_all','FUNGuild_all')){d<-rd(paste0(n,'_PCoA'));z<-b[b$profile==n&b$scenario=='all_regions'&b$comparison=='overall',];ax<-rd(paste0(n,'_axes'));sp[[n]]<-ggplot(d,aes(Axis1,Axis2,color=env))+geom_point(size=1.5)+scale_color_manual(values=pal)+base+labs(title=if(n=='KEGG_all')'All KEGG pathways' else 'All fungal guild-table labels',subtitle=sprintf('R² = %.3f; q = %.3g; dispersion q = %.3g',z$R2,z$q,z$dispersion_q),x=sprintf('PCoA1 (%.1f%%)',ax$percent[1]),y=sprintf('PCoA2 (%.1f%%)',ax$percent[2]),color=NULL)}
sb<-b[b$comparison=='overall'&b$profile%in%c('KEGG_primary','FUNGuild_assigned'),];sp[['regions']]<-ggplot(sb,aes(scenario,R2,color=profile))+geom_point(size=3,position=position_dodge(.4))+scale_color_manual(values=c(KEGG_primary='#4C78A8',FUNGuild_assigned='#9C6FB0'),labels=c('Fungal guilds','Bacterial pathways'))+base+labs(title='Regional composition sensitivity',subtitle='All schemes retain residual surface-composition confounding',x=NULL,y='Adjusted-test environmental R²',color=NULL)+theme(legend.position='bottom')
cairo_pdf(file.path(root,'figures/FigureS12_sensitivity.pdf'),width=13,height=9);grid.newpage();pushViewport(viewport(layout=grid.layout(2,2)));for(i in seq_along(sp))print(sp[[i]],vp=viewport(layout.pos.row=ceiling(i/2),layout.pos.col=if(i==3)1:2 else (i-1)%%2+1));dev.off()
