suppressPackageStartupMessages(library(DESeq2))
setwd("/home/gencore/gas361/3_DATA/VF/nm1_check/extra")
fig <- list(excitatory=c("Ptprd","Satb2","Cadm2","Macrod2","Nrg3","Ralyl","Dlg2","Frmd4b","Dab1","Dbi","Mef2c","Nrxn1"),
            interneuron=c("Dcc","Lsamp","Ccser1","Frmd4a","Foxp2","Mpped2","Ctnna2","Meis2","Robo1","Dlg2","Satb2","Kcnd2"),
            astrocyte=c("Nrg1","Ctnna2","Zbtb20","Cadm2","Csmd1","Nlgn1","Grik2","Nkain2","Robo2","Adgrb3","Mt1","Ftl1"))
summ <- list(); genes <- list()
for (f in sort(list.files("pb", pattern="csv$"))) {
  lin <- sub("__.*","",f); grp <- sub(".*__","",sub(".csv","",f))
  m <- as.matrix(read.csv(file.path("pb",f), row.names=1, check.names=FALSE))
  cd <- data.frame(condition=factor(ifelse(grepl("^ko",colnames(m)),"KO","WT"),levels=c("WT","KO")), row.names=colnames(m))
  keep <- rowSums(m >= 10) >= 3
  dds <- DESeqDataSetFromMatrix(m[keep,], cd, ~condition)
  dds <- DESeq(dds, quiet=TRUE)
  r <- as.data.frame(results(dds, contrast=c("condition","KO","WT")))
  r$gene <- rownames(r); r$lineage <- lin; r$group <- grp
  write.csv(r, sprintf("deseq_%s__%s.csv",lin,grp), row.names=FALSE)
  g <- r[r$gene %in% fig[[lin]],]
  summ[[f]] <- data.frame(lineage=lin, group=grp, tested=nrow(r), padj05=sum(r$padj<0.05,na.rm=TRUE), padj10=sum(r$padj<0.1,na.rm=TRUE),
     down05=sum(r$padj<0.05 & r$log2FoldChange<0,na.rm=TRUE), up05=sum(r$padj<0.05 & r$log2FoldChange>0,na.rm=TRUE),
     frac_lfc_neg=round(mean(r$log2FoldChange<0,na.rm=TRUE),3), fig_n=nrow(g), fig_lfc_neg=sum(g$log2FoldChange<0), fig_p05=sum(g$pvalue<0.05,na.rm=TRUE), fig_padj10=sum(g$padj<0.1,na.rm=TRUE), fig_padj05=sum(g$padj<0.05,na.rm=TRUE),
     fig_median_lfc=round(median(g$log2FoldChange),3))
  g$lfc <- round(g$log2FoldChange,3); g$p <- signif(g$pvalue,3); g$q <- signif(g$padj,3)
  genes[[f]] <- g[match(fig[[lin]],g$gene), c("lineage","group","gene","baseMean","lfc","p","q")]
}
S <- do.call(rbind,summ); rownames(S) <- NULL; write.csv(S,"deseq_summary.csv",row.names=FALSE)
G <- do.call(rbind,genes); rownames(G) <- NULL; G$baseMean <- round(G$baseMean); write.csv(G,"deseq_figure_genes.csv",row.names=FALSE)
options(width=250); print(S); print(G[G$group=="lineage",])
