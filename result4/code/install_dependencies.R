p<-c('igraph','ggplot2');x<-p[!vapply(p,requireNamespace,logical(1),quietly=TRUE)];if(length(x))install.packages(x,repos='https://cloud.r-project.org')
