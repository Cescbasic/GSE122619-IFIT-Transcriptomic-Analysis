if(!requireNamespace('BiocManager',quietly=TRUE)) install.packages('BiocManager',repos='https://cloud.r-project.org')
BiocManager::install(c('edgeR','limma'),ask=FALSE,update=FALSE)
install.packages(c('ggplot2','plotly','htmlwidgets'),repos='https://cloud.r-project.org')
