# Manuscript-based reconstruction; not the recovered original script.
# Usage: Rscript IFIT_RNAseq_analysis.R metadata.tsv counts.tsv output_directory
# counts.tsv: first column gene symbol; remaining columns sample IDs.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=3) stop('Supply metadata.tsv, counts.tsv and output directory')
for(p in c('edgeR','limma','ggplot2','plotly','htmlwidgets')) if(!requireNamespace(p,quietly=TRUE)) stop('Missing package: ',p)
library(edgeR); library(limma); library(ggplot2)
meta <- read.delim(args[1], stringsAsFactors=FALSE, check.names=FALSE)
stopifnot(all(c('sample','group','race','sex','donor') %in% names(meta)))
meta$sample <- trimws(meta$sample)
meta$group <- factor(trimws(meta$group), levels=c('healthy','Msmeg','BCG','R179'))
meta$race <- factor(tolower(trimws(meta$race)),levels=c('white','poc'))
meta$sex <- factor(tolower(trimws(meta$sex)),levels=c('female','male'))
meta$donor <- factor(trimws(meta$donor))
stopifnot(!anyNA(meta[,c('sample','group','race','sex','donor')]), !anyDuplicated(meta$sample), all(nzchar(meta$sample)), all(nzchar(as.character(meta$donor))))
stopifnot(nrow(meta)==48, nlevels(meta$donor)==12, all(table(meta$donor,meta$group)==1))
for(v in c('race','sex')) { stopifnot(all(tapply(as.character(meta[[v]]),meta$donor,function(x) length(unique(x)))==1)); stopifnot(all(table(meta[[v]])==24)) }
raw <- read.delim(args[2],check.names=FALSE,stringsAsFactors=FALSE)
stopifnot(!anyDuplicated(names(raw)), !anyDuplicated(raw[[1]]), !anyNA(raw[[1]]), all(nzchar(raw[[1]])), setequal(names(raw)[-1],meta$sample))
counts <- as.matrix(raw[,-1,drop=FALSE]); rownames(counts) <- raw[[1]]
stopifnot(is.numeric(counts),all(is.finite(counts)),all(counts>=0),all(counts==floor(counts)))
counts <- counts[,meta$sample,drop=FALSE]
dir.create(args[3],recursive=TRUE,showWarnings=FALSE)
out <- normalizePath(args[3],mustWork=TRUE)
out <- tempfile('run_',tmpdir=out); stopifnot(dir.create(out))
probe <- file.path(out,'write_test'); stopifnot(file.create(probe)); unlink(probe)
write_tab <- function(x,name) write.table(x,file.path(out,name),sep='\t',quote=FALSE,row.names=FALSE,na='NA')
issues <- character()
optional <- function(expr,label) tryCatch(force(expr),error=function(e){issues <<- c(issues,paste(label,conditionMessage(e),sep=': ')); message(tail(issues,1)); NULL})
save_plot <- function(p,name,w=8,h=6) {
 for(ext in c('pdf','png','tiff')) optional(ggsave(file.path(out,paste0(name,'.',ext)),p,width=w,height=h,dpi=1200),paste(name,ext))
}
save_html <- function(p,name) optional(htmlwidgets::saveWidget(plotly::ggplotly(p),file.path(out,paste0(name,'.html')),selfcontained=FALSE),name)
write_tab(meta,'metadata_used.tsv')
y <- DGEList(counts=counts,group=meta$group)
qc <- function(mat,stage) data.frame(sample=rep(colnames(mat),each=nrow(mat)),logCPM=as.vector(mat),stage=stage)
q1 <- qc(cpm(y,log=TRUE,prior.count=2),'Unfiltered')
y <- y[filterByExpr(y,group=meta$group),,keep.lib.sizes=FALSE]
q2 <- qc(cpm(y,log=TRUE,prior.count=2),'Filtered')
y <- calcNormFactors(y,method='TMM')
logcpm <- cpm(y,log=TRUE,prior.count=2)
q <- rbind(q1,q2,qc(logcpm,'TMM')); q$sample <- factor(q$sample,levels=meta$sample); q$stage <- factor(q$stage,levels=c('Unfiltered','Filtered','TMM'))
q$group <- meta$group[match(q$sample,meta$sample)]
write_tab(q,'QC_logCPM.tsv')
save_plot(ggplot(q,aes(sample,logCPM,fill=group))+geom_violin(scale='width')+facet_wrap(~stage,ncol=1)+theme_bw()+theme(axis.text.x=element_text(angle=90,hjust=1)), 'QC_violin_plots',14,10)
pc <- prcomp(t(logcpm),scale.=FALSE); variance <- 100*pc$sdev^2/sum(pc$sdev^2)
pd <- cbind(meta,as.data.frame(pc$x[,1:2,drop=FALSE])); write_tab(pd,'PCA_scores.tsv'); write_tab(data.frame(PC=seq_along(variance),percent=variance),'PCA_variance.tsv')
p <- ggplot(pd,aes(PC1,PC2))+geom_point(aes(color=group,shape=sex),size=4)+stat_ellipse(aes(group=group,color=group),linewidth=.7)+labs(x=sprintf('PC1 (%.1f%%)',variance[1]),y=sprintf('PC2 (%.1f%%)',variance[2]))+theme_bw()+coord_fixed()
save_plot(p,'PCA_plot'); save_html(p,'PCA_plot_interactive')
write_tab(data.frame(sample=rownames(y$samples),y$samples),'QC_library_factors.tsv')
writeLines(issues,file.path(out,'export_issues.txt'))
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
message('QC outputs: ',out)
