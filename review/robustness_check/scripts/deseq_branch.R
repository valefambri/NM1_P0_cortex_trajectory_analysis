suppressPackageStartupMessages(library(DESeq2))
setwd("/home/gencore/gas361/3_DATA/VF/nm1_check/extra")
fig <- c("Nrg1","Ctnna2","Zbtb20","Cadm2","Csmd1","Nlgn1","Grik2","Nkain2","Robo2","Adgrb3","Mt1","Ftl1")
rd <- function(s) as.matrix(read.csv(sprintf("pb/astrocyte__%s.csv",s), row.names=1, check.names=FALSE))
P <- rd("Progenitor"); out <- list()
for (b in c("Synaptogenic","Homeostatic")) {
  B <- rd(b); stopifnot(identical(rownames(P),rownames(B)), identical(colnames(P),colnames(B)))
  m <- P + B
  cd <- data.frame(condition=factor(ifelse(grepl("^ko",colnames(m)),"KO","WT"),levels=c("WT","KO")), row.names=colnames(m))
  dds <- DESeq(DESeqDataSetFromMatrix(m[rowSums(m>=10)>=3,], cd, ~condition), quiet=TRUE)
  r <- as.data.frame(results(dds, contrast=c("condition","KO","WT"))); r$gene <- rownames(r); r$branch <- paste0("Progenitor+",b)
  write.csv(r, sprintf("deseq_astrocyte__branch_%s.csv",tolower(b)), row.names=FALSE)
  g <- r[match(fig,r$gene), c("branch","gene","baseMean","log2FoldChange","pvalue","padj")]
  g$baseMean <- round(g$baseMean); g$log2FoldChange <- round(g$log2FoldChange,3); g$pvalue <- signif(g$pvalue,3); g$padj <- signif(g$padj,3)
  cat(b, ": tested", nrow(r), "padj<0.05", sum(r$padj<0.05,na.rm=TRUE), "down", sum(r$padj<0.05&r$log2FoldChange<0,na.rm=TRUE), "up", sum(r$padj<0.05&r$log2FoldChange>0,na.rm=TRUE), "\n")
  out[[b]] <- g
}
G <- do.call(rbind,out); rownames(G) <- NULL; write.csv(G,"deseq_astrocyte_branch_figure_genes.csv",row.names=FALSE); options(width=200); print(G)
