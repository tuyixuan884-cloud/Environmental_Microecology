# Replot: ggplot2, ape, RColorBrewer. Full models: remaining packages.
p<-c('ggplot2','ape','RColorBrewer','lme4','lmerTest','logging','dplyr','hash','optparse','data.table','pbapply','pheatmap')
x<-p[!vapply(p,requireNamespace,logical(1),quietly=TRUE)];if(length(x))install.packages(x,repos='https://cloud.r-project.org')
# Optional: use installed Maaslin2 instead of bundled official sources.
# if(!requireNamespace('BiocManager',quietly=TRUE))install.packages('BiocManager')
# BiocManager::install('Maaslin2')
