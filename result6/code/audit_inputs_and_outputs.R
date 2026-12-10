a<-commandArgs(TRUE);root<-if(length(a))a[1] else '.';put<-function(x,n)write.csv(x,file.path(root,'tables',paste0(n,'.csv')),row.names=FALSE,na='')
exclude<-c('age_group','sex','occupation','smoking','cig_per_day','monthly_precip','household_member','home_clean_freq_per_day','office_clean_freq_per_day','car_clean_freq_inside_per_day','comorbidity_raw')
raw<-list()
for(k in c('bacteria','fungi')){
 m<-read.csv(file.path(root,'data',paste0(k,'_metadata.csv')),check.names=FALSE);raw[[k]]<-m
 audit<-lapply(names(m),function(v){x<-m[[v]];y<-x;y[tolower(as.character(y))%in%c('unknown','')]<-NA;data.frame(variable=v,raw_missing=sum(is.na(x)),missing_after_unknown=sum(is.na(y)),unique_values=length(unique(na.omit(y))),excluded_from_primary=v%in%exclude,reason=if(v%in%exclude)'Unverified units/definition, sparse personal records or all missing; see README' else 'Subject to effective-unit/level-size/rank checks')});put(do.call(rbind,audit),paste0(k,'_metadata_raw_audit'))
 z<-readRDS(file.path(root,'analysis_results',paste0(k,'_independent_unit_inputs.rds')));levels<-list()
 for(e in names(z$aggregated_metadata)){d<-z$aggregated_metadata[[e]];for(v in setdiff(names(d)[vapply(d,is.character,logical(1))],c('task_id','env'))){tb<-table(ifelse(is.na(d[[v]]),'[missing/conflicting]',d[[v]]));levels[[length(levels)+1]]<-data.frame(env=e,variable=v,level=names(tb),n_tasks=as.integer(tb))}}
 put(do.call(rbind,levels),paste0(k,'_categorical_level_counts'))
 # Full response/basis equivalence for the actual fitted environment contrast.
 g<-read.csv(file.path(root,'data',paste0(k,'_Genus_relative.csv')),check.names=FALSE);G<-as.matrix(g[,-1]);Y<-vegan::decostand(t(G[,m$sample_id,drop=FALSE]),'hellinger');for(v in c('task_id','batch','env'))m[[v]]<-factor(m[[v]])
 N<-model.matrix(~task_id+batch,m);q<-qr(N);N<-N[,sort(q$pivot[seq_len(q$rank)]),drop=FALSE];E<-model.matrix(~env,m)[,-1,drop=FALSE];fit<-vegan::rda(Y,E,N[,-1,drop=FALSE]);R2<-fit$CCA$tot.chi/fit$tot.chi;w<-read.csv(file.path(root,'tables',paste0(k,'_within_Task_tests_with_region_increment.csv')));delta<-abs(R2-w$R2[w$variable=='env']);stopifnot(delta<1e-10);put(data.frame(original_full_response_R2=R2,absolute_basis_R2_difference=delta),paste0(k,'_response_basis_equivalence'))
}
b<-raw$bacteria;f<-raw$fungi;f<-f[match(b$sample_id,f$sample_id),];diff<-list();for(v in setdiff(intersect(names(b),names(f)),'sample_id')){x<-ifelse(is.na(b[[v]]),'NA',as.character(b[[v]]));y<-ifelse(is.na(f[[v]]),'NA',as.character(f[[v]]));ii<-which(x!=y);if(length(ii))diff[[length(diff)+1]]<-data.frame(sample_id=b$sample_id[ii],variable=v,bacteria_record=x[ii],fungal_record=y[ii])};if(length(diff))put(do.call(rbind,diff),'cross_kingdom_metadata_discrepancies')
