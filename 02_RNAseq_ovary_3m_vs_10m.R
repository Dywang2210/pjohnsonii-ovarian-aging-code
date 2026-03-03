
#读文件

setwd("/home/lish/ddg_adult/result/ourdata/W221209028_RNASeq_6ea")
count<-read.table("./count.txt",header=TRUE,row.names = 1)[,6:11]
colnames(count)=unlist(lapply(strsplit(colnames(count),"[.]"),"[[",9))

library(readxl)
data_stat<-read_xlsx("./data_stat_6.xlsx")
meta_info<-data.frame(raw_id=data_stat$生产样品编号,
                      sample_id=data_stat$样品名称,
                      group=unlist(lapply(strsplit(data_stat$样品名称,"[-]"),"[[",1)),
                      row.names = data_stat$生产样品编号)
colnames(count)=meta_info[colnames(count),"sample_id"]
#write.table(meta_info,"/home/wangdy/RNA-seq_wl/data/Aging-3mvs10m_metainfo")

# 去除所有count为0的基因

count<-count[apply(count,1,sum)>0,]

# 1. 标准化 ------------------------------------------------------------------

library(DESeq2)

rownames(meta_info)=meta_info$sample_id

#构建dds

dds<-DESeqDataSetFromMatrix(countData = count,colData = meta_info,design = ~ group)
vst<-vst(dds)
rlog<-rlog(dds)

#输出vst后续备用
vst_table<-vst@assays@data@listData[[1]]
write.table(vst_table,"/home/wangdy/RNA-seq_wl/results/3m_10m_Deseq2_vst_counts")


#PCA

plotPCA(rlog,intgroup=c("group"))
plotPCA(vst,intgroup=c("group"))+theme_bw()+
  guides(color=guide_legend(title = "Group"))+
  #guides(shape=guide_legend(title = "Age"))+
  scale_color_manual(values=c("3M"="#9F1326","10M"="#0072C1"),
                     label = c("3M","10M"))+
  theme_bw(base_size = 14) +
  theme(plot.title = element_text(hjust = 0.5,face = "bold",size = 14),
        axis.text = element_text(color = 'black',size=15,face = "bold"),
        axis.title = element_text(size = 14,face = "bold"),
        legend.text = element_text(size=14,face = "bold"),
        legend.title = element_text(size=14,face = "bold"),
        legend.background = element_rect(fill = "transparent")
        #legend.position = "top"
  ) +
  # 阈值分割线
  ggtitle('PCA - 3M vs 10M')
ggsave("/home/wangdy/RNA-seq_wl/plots/001_pca.pdf",width = 4.5,height = 3.2)


#标准化

dds_main = DESeq(dds)
normalized_counts<-counts(dds_main,normalized=T)
normalized_mean_counts = t(apply(normalized_counts,1,function(a){tapply(a,meta_info$group,mean)}))
#write.table(normalized_counts,"/home/wangdy/RNA-seq_wl/results/normalized_counts_3m_vs_10m")


# 2. 差异分析 -----------------------------------------------------------------

res<-as.data.frame(results(dds_main,contrast=c("group","10M","3M"),cooksCutoff = FALSE))
res<-cbind(res,normalized_mean_counts[rownames(res),c("3M","10M")])
res$group<-ifelse(res$padj<0.05&abs(res$log2FoldChange)>0,ifelse(res$log2FoldChange>0,"10M","3M"),"No-sig")
table(res$group)

  #  10M     3M No-sig 
  # 1943   1025  20126

gene_name<-read.table("/home/wangdy/RNA-seq_wl/data/gene_name.txt",sep = "\t",col.names = c("Ensembl","symbol"))
res$ensembl_id=rownames(res)
res<-merge(res,gene_name,by.x="ensembl_id",by.y="Ensembl",all.x=TRUE)

write.csv(res,"/home/wangdy/RNA-seq_wl/results/DE_results_3m_vs_10m.csv")

#火山图
deg<-read.csv("/home/wangdy/RNA-seq_wl/results/DE_results_3m_vs_10m.csv",row.names = 1)
deg$group[is.na(deg$group)==TRUE]<-"No-sig"
deg$group<-factor(deg$group,levels = c("3M","10M","No-sig"))

ggplot(deg,aes(x = log2FoldChange,y = -log10(padj))) +
  geom_point(aes(color = group),alpha = 1) +
  theme_classic(base_size = 16) +
  theme(aspect.ratio = 0.7,
        # 标题居中
        #plot.title = element_text(),
        plot.title = element_text(hjust = 0.5,face = "bold",size = 24),
        axis.text = element_text(color = 'black',size=24,face = "bold"),
        axis.title.x  = element_text(color = 'black',size=24,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=24,face = "bold"),
        legend.text = element_text(size=14,face = "bold"),
        legend.background = element_rect(fill = "transparent"),
        legend.position = "top"
        #legend.position = c(1.3,0.5)
  ) +
  scale_color_manual(name = '',
                     # color or three types
                     # c('Female'='#DA1212','noSig'='grey','Male'='#3E7C17')
                     values = c('3M'="#0072C1",
                                'No-sig'='grey',
                                '10M'="#9F1326"),
                     # legend labels
                     label = c('3M'='3M (num=1025)',
                               '10M'='10M (num=1943)',
                               'No-sig'='No-sig')) +
  # 阈值分割线
  geom_hline(yintercept = -log10(0.05),lty = 'dashed',size = 0.8) +
  geom_vline(xintercept = 0,lty = 'dashed',size = 0.8) +
  ggtitle('Ovary - 3M vs 10M')
ggsave("/home/wangdy/RNA-seq_wl/plots/002_diff_vocano.pdf",width = 9,height = 6)


# 3. 功能富集 -----------------------------------------------------------------

# GO enrichment

library(clusterProfiler)
library(org.Mm.eg.db)
library(DOSE)

enrich_go_kegg<-function(gene_id){
  result<-list()
  ensembl_2_entrezid<-bitr(gene_id,fromType ="ENSEMBL", toType = c("ENTREZID","SYMBOL"), OrgDb = org.Mm.eg.db)
  ego_ALL <- enrichGO(gene = ensembl_2_entrezid$ENTREZID,
                      OrgDb=org.Mm.eg.db,
                      keyType = "ENTREZID",
                      ont = "ALL",
                      pAdjustMethod = "BH",
                      minGSSize = 1,
                      pvalueCutoff = 0.05,
                      qvalueCutoff = 0.2,
                      readable = TRUE)
  result$ego_all<-as.data.frame(ego_ALL)
  #kegg_id<-bitr_kegg(ensembl_2_entrezid$ENTREZID,fromType = "ncbi-geneid",toType = "kegg",organism = "mmu")
  kegg<-enrichKEGG(gene = ensembl_2_entrezid$ENTREZID,organism = "mmu", keyType = "kegg",pAdjustMethod = "BH",pvalueCutoff = 0.05,qvalueCutoff = 0.05)
  result$kegg<-kegg@result
  result$kegg_ALL<-kegg
  result$ego_ALL<-ego_ALL
  return(result)
}

m3<-subset(res,res$group=="3M")[,"ensembl_id"]
enrich_3m<-enrich_go_kegg(m3)
m10<-subset(res,res$group=="10M")[,"ensembl_id"]
enrich_10m<-enrich_go_kegg(m10)

go_3m<-enrich_3m$ego_all
go_10m<-enrich_10m$ego_all
kegg_3m<-subset(enrich_3m$kegg,enrich_3m$kegg$pvalue<0.05)
kegg_10m<-subset(enrich_10m$kegg,enrich_10m$kegg$pvalue<0.05)

write.csv(go_3m,"/home/wangdy/RNA-seq_wl/results/go_3m.csv")
write.csv(go_10m,"/home/wangdy/RNA-seq_wl/results/go_10m.csv")
write.csv(kegg_3m,"/home/wangdy/RNA-seq_wl/results/kegg_3m.csv")
write.csv(kegg_10m,"/home/wangdy/RNA-seq_wl/results/kegg_10m.csv")

save(enrich_3m,enrich_10m,file="/home/wangdy/RNA-seq_wl/data/Aging-3mvs10m_Ovary_enrich.RData")

#GSEA

res_stat<-data.frame(gene_id=rownames(res),log2FoldChange=res$stat)

gsea_kegg_analysis<-function(res_stat){
  id_trans<-bitr(res_stat$gene_id,fromType ="ENSEMBL", toType = c("ENTREZID"), OrgDb = org.Mm.eg.db)
  id_trans2<-bitr_kegg(id_trans$ENTREZID,fromType = "ncbi-geneid",toType = "kegg",organism = "mmu")
  id_trans<-merge(id_trans,id_trans2,by.x="ENTREZID",by.y="ncbi-geneid")
  trans_stat<-merge(id_trans,res_stat,by.x="ENSEMBL",by.y="gene_id")
  genelist<-trans_stat$log2FoldChange
  names(genelist)=trans_stat$kegg
  genelist<-sort(genelist,decreasing = TRUE)
  mmu_gsekegg<-gseKEGG(geneList = genelist,
                        organism = "mmu",
                        keyType = "kegg",
                        pvalueCutoff = 1,
                        pAdjustMethod = "BH",
                        nPerm=10000)
  return(mmu_gsekegg)
}

gsea<-gsea_kegg_analysis(res_stat)
result<-gsea@result
result<-subset(result,abs(result$NES)>1&result$pvalue<0.05)

gsea$Group=ifelse(gsea$NES>0,"10M","3M")
write.csv(result,"/home/wangdy/RNA-seq_wl/results/gsea_3m_vs_10m.csv")

subset(gsea@result, grepl("Cytokine-cytokine receptor interaction", Description, fixed = TRUE))[, c("ID","Description","NES","pvalue","p.adjust","qvalue")]
subset(gsea@result, grepl("NF-kappa B signaling pathway", Description, fixed = TRUE))[, c("ID","Description","NES","pvalue","p.adjust","qvalue")]
# Cytokine-cytokine receptor interaction -> mmu04060
# NF-kappa B signaling pathway -> mmu04064
library(enrichplot)
library(ggplot2)

res_tab <- gsea@result

id_cyt <- "mmu04060"
id_nfk <- "mmu04064"

cyt_row <- res_tab[res_tab$ID == id_cyt, ]
nfk_row <- res_tab[res_tab$ID == id_nfk, ]

lab_cyt <- sprintf(
  "NES = %.2f\nNominal P = %.3g\nFDR(q) = %.3g",
  cyt_row$NES, cyt_row$pvalue, cyt_row$qvalue
)

lab_nfk <- sprintf(
  "NES = %.2f\nNominal P = %.3g\nFDR(q) = %.3g",
  nfk_row$NES, nfk_row$pvalue, nfk_row$qvalue
)


library(enrichplot)
library(ggplot2)

p_cyt <- gseaplot2(
  gsea,
  geneSetID = id_cyt,
  title = "Cytokine–cytokine receptor interaction"
)

p_nfk <- gseaplot2(
  gsea,
  geneSetID = id_nfk,
  title = "NF-κB signaling pathway"
)


add_stats_label <- function(p, gsea_obj, pathway_id){
  rr <- gsea_obj@result
  hit <- rr[rr$ID == pathway_id, , drop = FALSE]
  if(nrow(hit) == 0) stop("Pathway ID not found: ", pathway_id)

  lab <- sprintf("NES = %.2f\nNominal P = %.3g\nFDR(q) = %.3g",
                 hit$NES[1], hit$pvalue[1], hit$qvalue[1])

  if (inherits(p, "list")) {
    p[[1]] <- p[[1]] +
      annotate("text", x = Inf, y = Inf, label = lab,
               hjust = 1.05, vjust = 1.1, size = 4, fontface = "bold")
    return(p[[1]])
  } else {
    return(
      p + annotate("text", x = Inf, y = Inf, label = lab,
                   hjust = 1.05, vjust = 1.1, size = 4, fontface = "bold")
    )
  }
}

p_cyt2 <- add_stats_label(p_cyt, gsea, id_cyt)
p_nfk2 <- add_stats_label(p_nfk, gsea, id_nfk)

p_cyt2
p_nfk2

ggsave(
  "/home/wangdy/RNA-seq_wl/plots/004_GSEA_cytokine_cytokine.pdf",
  p_cyt2,
  width = 6.5,
  height = 4
)

ggsave(
  "/home/wangdy/RNA-seq_wl/plots/004_GSEA_nfkappab.pdf",
  p_nfk2,
  width = 6.5,
  height = 4
)

# 5. 衰老marker -------------------------------------------------------------

library(ggsignif)
library(ggpubr)

normalized_counts_3m_10m<-read.table("/home/wangdy/RNA-seq_wl/results/normalized_counts_3m_vs_10m")

library(reshape2)

#p15 cdkn2b ENSMUSG00000073802

cdkn2b<-normalized_counts_3m_10m["ENSMUSG00000073802",c(1,4,6,2,3,5)]%>%
  melt()%>%
  mutate(Age=rep(c("3M","10M"),each=3))

cdkn2b$Age=factor(cdkn2b$Age,levels = c("3M","10M"))

cdkn2b_plot<-cdkn2b%>%
  ggplot(.,aes(x=Age,y=value,fill=Age))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('3M'="#0072c1",
                               '10M'="#9f1326"))+
  theme_classic()+
  xlab("")+
  ylab("Normalized counts")+
  ggtitle("Cdkn2b")+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text = element_text(color = 'black',size=25,face = "bold"),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")+
  geom_signif(annotations = c("*"),
              y_position = 220,
              xmin = 1,
              xmax = 2,
              tip_length = 0)
cdkn2b_plot
ggsave("/home/wangdy/RNA-seq_wl/results/3m_10m_aging_marker/cdkn2b_normalized_counts.pdf",width = 5,height = 5)


#p16 cdkn2a ENSMUSG00000044303

cdkn2a<-normalized_counts_3m_10m["ENSMUSG00000044303",c(1,4,6,2,3,5)]%>%
  melt()%>%
  mutate(Age=rep(c("3M","10M"),each=3))

cdkn2a$Age=factor(cdkn2a$Age,levels = c("3M","10M"))

cdkn2a_plot<-cdkn2a%>%
  ggplot(.,aes(x=Age,y=value,fill=Age))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('3M'="#0072c1",
                               '10M'="#9f1326"))+
  theme_classic()+
  xlab("")+
  ylab("Normalized counts")+
  ggtitle("Cdkn2a (log2FC = 0.97, padj = 0.26)")+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text = element_text(color = 'black',size=25,face = "bold"),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")
  # geom_signif(annotations = c("NS."),
  #             y_position = 45,
  #             xmin = 1,
  #             xmax = 2,
  #             tip_length = 0)
cdkn2a_plot
ggsave("/home/wangdy/RNA-seq_wl/results/3m_10m_aging_marker/cdkn2a_normalized_counts.pdf",width = 7,height = 7)


#p21 cdkn1a ENSMUSG00000023067

cdkn1a<-normalized_counts_3m_10m["ENSMUSG00000023067",c(1,4,6,2,3,5)]%>%
  melt()%>%
  mutate(Age=rep(c("3M","10M"),each=3))

cdkn1a$Age=factor(cdkn1a$Age,levels = c("3M","10M"))

cdkn1a_plot<-cdkn1a%>%
  ggplot(.,aes(x=Age,y=value,fill=Age))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('3M'="#0072c1",
                               '10M'="#9f1326"))+
  theme_classic()+
  xlab("")+
  ylab("Normalized counts")+
  ggtitle("Cdkn2a (log2FC = 0.44, padj = 0.12)")+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text = element_text(color = 'black',size=25,face = "bold"),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")
  # geom_signif(annotations = c("*"),
  #             y_position = 1600,
  #             xmin = 1,
  #             xmax = 2,
  #             tip_length = 0)
cdkn1a_plot
ggsave("/home/wangdy/RNA-seq_wl/results/3m_10m_aging_marker/cdkn1a_normalized_counts.pdf",width = 7,height = 7)



#BRCA1 ENSMUSG00000017146

Brca1<-normalized_counts_3m_10m["ENSMUSG00000017146",c(1,4,6,2,3,5)]%>%
  melt()%>%
  mutate(Age=rep(c("3M","10M"),each=3))

Brca1$Age=factor(Brca1$Age,levels = c("3M","10M"))

Brca1_plot<-Brca1%>%
  ggplot(.,aes(x=Age,y=value,fill=Age))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('3M'="#0072c1",
                               '10M'="#9f1326"))+
  theme_classic()+
  xlab("")+
  ylab("Normalized counts")+
  ggtitle("Brca1")+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text = element_text(color = 'black',size=25,face = "bold"),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")+
  geom_signif(annotations = c("*"),
              y_position = 880,
              xmin = 1,
              xmax = 2,
              tip_length = 0)
Brca1_plot
ggsave("/home/wangdy/RNA-seq_wl/results/3m_10m_aging_marker/Brca1_normalized_counts.pdf",width = 5,height = 5)

#BRCA2 ENSMUSG00000041147

Brca2<-normalized_counts_3m_10m["ENSMUSG00000041147",c(1,4,6,2,3,5)]%>%
  melt()%>%
  mutate(Age=rep(c("3M","10M"),each=3))

Brca2$Age=factor(Brca1$Age,levels = c("3M","10M"))

Brca2_plot<-Brca2%>%
  ggplot(.,aes(x=Age,y=value,fill=Age))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('3M'="#0072c1",
                               '10M'="#9f1326"))+
  theme_classic()+
  xlab("")+
  ylab("Normalized counts")+
  ggtitle("Brca2")+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text = element_text(color = 'black',size=25,face = "bold"),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")+
  geom_signif(annotations = c("*"),
              y_position = 1700,
              xmin = 1,
              xmax = 2,
              tip_length = 0)
Brca2_plot
ggsave("/home/wangdy/RNA-seq_wl/results/3m_10m_aging_marker/Brca2_normalized_counts.pdf",width = 5,height = 5)

#Chek2 ENSMUSG00000029521

Chek2<-normalized_counts_3m_10m["ENSMUSG00000029521",c(1,4,6,2,3,5)]%>%
  melt()%>%
  mutate(Age=rep(c("3M","10M"),each=3))

Chek2$Age=factor(Brca1$Age,levels = c("3M","10M"))

Chek2_plot<-Chek2%>%
  ggplot(.,aes(x=Age,y=value,fill=Age))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('3M'="#0072c1",
                               '10M'="#9f1326"))+
  theme_classic()+
  xlab("")+
  ylab("Normalized counts")+
  ggtitle("Chek2")+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text = element_text(color = 'black',size=25,face = "bold"),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")+
  geom_signif(annotations = c("*"),
              y_position = 850,
              xmin = 1,
              xmax = 2,
              tip_length = 0)
Chek2_plot
ggsave("/home/wangdy/RNA-seq_wl/results/3m_10m_aging_marker/Chek2_normalized_counts.pdf",width = 5,height = 5)


#GDF9 ENSMUSG00000018238

Gdf9<-normalized_counts_3m_10m["ENSMUSG00000018238",c(1,4,6,2,3,5)]%>%
  melt()%>%
  mutate(Age=rep(c("3M","10M"),each=3))

Gdf9$Age=factor(Gdf9$Age,levels = c("3M","10M"))

Gdf9_plot<-Gdf9%>%
  ggplot(.,aes(x=Age,y=value,fill=Age))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('3M'="#0072c1",
                               '10M'="#9f1326"))+
  theme_classic()+
  xlab("")+
  ylab("Normalized counts")+
  ggtitle("Gdf9 (log2FC = -1.18, padj < 0.01)")+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text = element_text(color = 'black',size=25,face = "bold"),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")
  # geom_signif(annotations = c("***"),
  #             y_position = 600,
  #             xmin = 1,
  #             xmax = 2,
  #             tip_length = 0)
Gdf9_plot
ggsave("/home/wangdy/RNA-seq_wl/results/3m_10m_aging_marker/Gdf9_normalized_counts.pdf",width = 7,height = 7)

#Bmp15 ENSMUSG00000023279

Bmp15<-normalized_counts_3m_10m["ENSMUSG00000023279",c(1,4,6,2,3,5)]%>%
  melt()%>%
  mutate(Age=rep(c("3M","10M"),each=3))

Bmp15$Age=factor(Bmp15$Age,levels = c("3M","10M"))

Bmp15_plot<-Bmp15%>%
  ggplot(.,aes(x=Age,y=value,fill=Age))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('3M'="#0072c1",
                               '10M'="#9f1326"))+
  theme_classic()+
  xlab("")+
  ylab("Normalized counts")+
  ggtitle("Bmp15")+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text = element_text(color = 'black',size=25,face = "bold"),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")+
  geom_signif(annotations = c("***"),
              y_position = 600,
              xmin = 1,
              xmax = 2,
              tip_length = 0)
Bmp15_plot
ggsave("/home/wangdy/RNA-seq_wl/results/3m_10m_aging_marker/Bmp15_normalized_counts.pdf",width = 5,height = 5)


#Zp1 ENSMUSG00000024734

Zp1<-normalized_counts_3m_10m["ENSMUSG00000024734",c(1,4,6,2,3,5)]%>%
  melt()%>%
  mutate(Age=rep(c("3M","10M"),each=3))

Zp1$Age=factor(Zp1$Age,levels = c("3M","10M"))

Zp1_plot<-Zp1%>%
  ggplot(.,aes(x=Age,y=value,fill=Age))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('3M'="#0072c1",
                               '10M'="#9f1326"))+
  theme_classic()+
  xlab("")+
  ylab("Normalized counts")+
  ggtitle("Zp1")+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text = element_text(color = 'black',size=25,face = "bold"),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")+
  geom_signif(annotations = c("***"),
              y_position = 180,
              xmin = 1,
              xmax = 2,
              tip_length = 0)
Zp1_plot
ggsave("/home/wangdy/RNA-seq_wl/results/3m_10m_aging_marker/Zp1_normalized_counts.pdf",width = 5,height = 5)

#Fshr ENSMUSG00000032937

Fshr<-normalized_counts_3m_10m["ENSMUSG00000032937",c(1,4,6,2,3,5)]%>%
  melt()%>%
  mutate(Age=rep(c("3M","10M"),each=3))

Fshr$Age=factor(Fshr$Age,levels = c("3M","10M"))

Fshr_plot<-Fshr%>%
  ggplot(.,aes(x=Age,y=value,fill=Age))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('3M'="#0072c1",
                               '10M'="#9f1326"))+
  theme_classic()+
  xlab("")+
  ylab("Normalized counts")+
  ggtitle("Fshr")+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text = element_text(color = 'black',size=25,face = "bold"),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")+
  geom_signif(annotations = c("***"),
              y_position = 1500,
              xmin = 1,
              xmax = 2,
              tip_length = 0)
Fshr_plot
ggsave("/home/wangdy/RNA-seq_wl/results/3m_10m_aging_marker/Fshr_normalized_counts.pdf",width = 5,height = 5)


#Cd38 ENSMUSG00000032937

Cd38<-normalized_counts_3m_10m["ENSMUSG00000029084",c(1,4,6,2,3,5)]%>%
  melt()%>%
  mutate(Age=rep(c("3M","10M"),each=3))

Cd38$Age=factor(Cd38$Age,levels = c("3M","10M"))

Cd38_plot<-Cd38%>%
  ggplot(.,aes(x=Age,y=value,fill=Age))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('3M'="#0072c1",
                               '10M'="#9f1326"))+
  theme_classic()+
  xlab("")+
  ylab("Normalized counts")+
  ggtitle("Cd38")+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text = element_text(color = 'black',size=25,face = "bold"),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")+
  geom_signif(annotations = c("*"),
              y_position = 950,
              xmin = 1,
              xmax = 2,
              tip_length = 0)
Cd38_plot
ggsave("/home/wangdy/RNA-seq_wl/results/3m_10m_aging_marker/Cd38_normalized_counts.pdf",width = 5,height = 5)


#apoe ENSMUSG00000002985

apoe<-normalized_counts_3m_10m["ENSMUSG00000002985",c(1,4,6,2,3,5)]%>%
  melt()%>%
  mutate(Age=rep(c("3M","10M"),each=3))

apoe$Age=factor(apoe$Age,levels = c("3M","10M"))

apoe_plot<-apoe%>%
  ggplot(.,aes(x=Age,y=value,fill=Age))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('3M'="#0072c1",
                               '10M'="#9f1326"))+
  theme_classic()+
  xlab("")+
  ylab("Normalized counts")+
  ggtitle("Apoe (log2FC = 0.76, padj < 0.01)")+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text = element_text(color = 'black',size=25,face = "bold"),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")
  # geom_signif(annotations = c("***"),
  #             y_position = 30000,
  #             xmin = 1,
  #             xmax = 2,
  #             tip_length = 0)
apoe_plot
ggsave("/home/wangdy/RNA-seq_wl/results/3m_10m_aging_marker/apoe_normalized_counts.pdf",width = 7,height = 7)


# 6. 衰老特征hallmarker -------------------------------------------------------

library(readxl)


# 自定义hallmarker基因集

aging_hallmarkers_table<-read_xlsx("/home/wangdy/RNA-seq_wl/data/aging_hallmarkers/Aging_hallmarkers_GSEA.xlsx")
#去除炎症
aging_hallmarkers_table<-subset(aging_hallmarkers_table,aging_hallmarkers_table$Term!="Inflammatory response")


# 加载DE result

DE_results<-read.csv("/home/wangdy/RNA-seq_wl/results/DE_results_3m_vs_10m.csv",row.names = 1)
DE_results$Symbol_toupp=toupper(DE_results$symbol)

DE_results<-DE_results[duplicated(DE_results$Symbol_toupp)==FALSE,]

geneList <- DE_results$stat
names(geneList) <- DE_results$Symbol_toupp
geneList <- sort(geneList, decreasing = T)
geneList <- geneList[geneList != 0]


library(clusterProfiler)
set.seed(10000)
GSEA_results <- GSEA(geneList, TERM2GENE=aging_hallmarkers_table, verbose=FALSE, 
             minGSSize = 10, maxGSSize = 1000, pvalueCutoff=1)
results_table<-GSEA_results@result

pdf("/home/wangdy/RNA-seq_wl/plots/aging_pathways/3m_10m/003_GSEA.pdf",width = 7,height = 5)
ridgeplot(GSEA_results,
          showCategory = 20,
          fill = "pvalue", #填充色 "pvalue", "p.adjust", "qvalue" 
          core_enrichment = TRUE,#是否只使用 core_enriched gene
          label_format = 30,
          orderBy = "NES",
          decreasing = FALSE
          )+
  theme_bw()+
  theme(plot.title = element_text(size = 25),
        axis.text = element_text(color = 'black',size=20),
        axis.title.x  = element_blank(),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=20),
        legend.text = element_text(size=15),
        legend.title = element_text(size=20)
  )
dev.off()










