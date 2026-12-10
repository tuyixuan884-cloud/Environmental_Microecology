p<-c('vegan','permute','ape','lmerTest','emmeans','ggplot2');need<-p[!vapply(p,requireNamespace,logical(1),quietly=TRUE)];if(length(need))install.packages(need,repos='https://cloud.r-project.org')
