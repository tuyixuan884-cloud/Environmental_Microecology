p<-c('ggplot2','lmerTest','emmeans','vegan','permute','ape')
missing<-p[!vapply(p,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing))install.packages(missing,repos='https://cloud.r-project.org')
