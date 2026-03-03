
# 0. 读文件 ------------------------------------------------------------------

count<-read.table("/home/wangdy/RNA-seq_wl/data/paraj_4group_ovary/pjohnsonii_feature_counts.txt",header=TRUE,row.names = 1)[,6:21]
colnames(count)=unlist(lapply(strsplit(colnames(count),"[.]"),"[[",10))
count<-count[,grep("P|N",colnames(count))]

#其中N-生理盐水组、P-菌组
meta_info<-data.frame(sample_id=colnames(count),
                      group=rep(c("Normal Saline","P.johnsonii"),each=4),
                      row.names = colnames(count))

# 去除所有count为0的基因
count<-count[apply(count,1,sum)>0,] # 剩下38997个基因

# 1. 标准化 ------------------------------------------------------------------

library(DESeq2)

#构建dds

dds<-DESeqDataSetFromMatrix(countData = count,colData = meta_info,design = ~ group)
vst<-vst(dds)
rlog<-rlog(dds)

#输出vst后续备用
vst_table<-vst@assays@data@listData[[1]]
#write.table(vst_table,"/home/wangdy/RNA-seq_wl/results/paraj_2group_ovary/Deseq2_vst_counts")

#PCA
library(ggplot2)
plotPCA(rlog,intgroup=c("group"))
plotPCA(vst,intgroup=c("group"))+theme_bw(base_size = 18)+
  guides(color=guide_legend(title = "Group"))+
  #guides(shape=guide_legend(title = "Age"))+
  scale_color_manual(values=c("#709AE199","#323232"))+
  theme(legend.position = c(0.68, 0.7),
        legend.background = element_rect(fill = "gray95"))
#标准化
dds_main = DESeq(dds)
normalized_counts<-counts(dds_main,normalized=T)
normalized_mean_counts = t(apply(normalized_counts,1,function(a){tapply(a,meta_info$group,mean)}))
write.table(normalized_counts,"/home/wangdy/RNA-seq_wl/results/paraj_2group_ovary/normalized_counts")
write.table(normalized_mean_counts,"/home/wangdy/RNA-seq_wl/results/paraj_2group_ovary/normalized_mean_counts")
ggsave(filename = "/home/wangdy/RNA-seq_wl/plots/paraj_2groups/001_pca.pdf",width = 6,height = 4)


# 2. 差异分析 -----------------------------------------------------------------

res<-as.data.frame(results(dds_main,contrast=c("group","P.johnsonii","Normal Saline"),cooksCutoff = FALSE))
res<-cbind(res,normalized_mean_counts[rownames(res),c("P.johnsonii","Normal Saline")])
res$group<-ifelse(res$padj<0.05,ifelse(res$log2FoldChange>0,"P.johnsonii","Normal Saline"),"No-sig")
table(res$group)

       # No-sig Normal Saline   P.johnsonii 
       #  17758          1636          1418

gene_name<-read.table("/home/wangdy/RNA-seq_wl/data/gene_name.txt",sep = "\t",col.names = c("Ensembl","symbol"))
res$ensembl_id=rownames(res)
res<-merge(res,gene_name,by.x="ensembl_id",by.y="Ensembl",all.x=TRUE)
write.csv(res,"/home/wangdy/RNA-seq_wl/results/paraj_2group_ovary/DE_results_PJO_vs_NS.csv")

#火山图

library(ggplot2)
library(ggrepel)
library(tidyverse)

#读取数据

res<-read.csv("/home/wangdy/RNA-seq_wl/results/paraj_2group_ovary/DE_results_PJO_vs_NS.csv",row.names = 1)
res$Group_padj<-ifelse(res$padj<0.05,ifelse(res$log2FoldChange>0,"P.johnsonii","Normal Saline"),"No-sig")
res$Group_padj[is.na(res$Group_padj)==TRUE]="No-sig"
res$Group<-factor(res$Group,levels = c("P.johnsonii","Normal Saline","No-sig"))

res$distance <- sqrt((res$log2FoldChange)^2 + (-log10(res$padj))^2)

label_up <- res %>%
  filter(log2FoldChange > 0) %>%
  arrange(desc(distance))%>%
  head(15)

label_down <- res %>%
  filter(log2FoldChange < 0) %>%
  arrange(desc(distance))%>%
  head(15)

label_genes <- rbind(label_up, label_down)


ggplot(res, aes(x = log2FoldChange, y = -log10(padj))) +
  geom_point(aes(color = Group_padj), alpha = 1) +
  geom_hline(yintercept = -log10(0.05), lty = 'dashed', size = 0.8) +
  geom_vline(xintercept = 0, lty = 'dashed', size = 0.8) +

  geom_text_repel(
    data = label_genes,
    aes(label = symbol),
    size = 5,
    color = "black",
    max.overlaps = 10,
    box.padding = 0.5,
    point.padding = 0.5,
    force = 5,
    force_pull = 0.1,
    segment.color = "grey80",
    nudge_x = ifelse(label_genes$log2FoldChange > 0, 2.5, -2.5),  # 控制偏移方向
    hjust = ifelse(label_genes$log2FoldChange > 0, 0, 1)          # 右侧左对齐，左侧右对齐
  ) +

  scale_color_manual(
    name = '',
    values = c('P.johnsonii'="#709AE199",
               'No-sig'='grey',
               'Normal Saline'="#323232"),
    labels = c('P.johnsonii (num=1418)',
               'Normal Saline (num=1636)',
               'No-sig')
  ) +
  theme_classic(base_size = 16) +
  theme(
    aspect.ratio = 0.7,
    plot.title = element_text(hjust = 0.5, face = "bold", size = 24),
    axis.text = element_text(color = 'black', size = 24, face = "bold"),
    axis.title.x = element_text(color = 'black', size = 24, face = "bold"),
    axis.title.y = element_text(color = 'black', size = 24, face = "bold"),
    legend.text = element_text(size = 14, face = "bold"),
    legend.background = element_rect(fill = "transparent"),
    legend.position = "top"
  ) +
  ggtitle('Ovary - P.johnsonii vs Normal Saline')

ggsave("/home/wangdy/RNA-seq_wl/plots/paraj_2groups/001_diff_vocano_padj0.05.pdf",width = 9,height = 6)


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
                      readable = TRUE)
  result$ego_all<-as.data.frame(ego_ALL)
  #kegg_id<-bitr_kegg(ensembl_2_entrezid$ENTREZID,fromType = "ncbi-geneid",toType = "kegg",organism = "mmu")
  kegg<-enrichKEGG(gene = ensembl_2_entrezid$ENTREZID,
                   organism = "mmu", 
                   keyType = "kegg",
                   pAdjustMethod = "BH",
                   pvalueCutoff = 0.05)
  result$kegg<-kegg@result
  result$kegg_ALL<-kegg
  result$ego_ALL<-ego_ALL
  return(result)
}

# 读表
library(clusterProfiler)
library(org.Mm.eg.db)
#de_pjo_ns<-read.csv("/home/wangdy/RNA-seq_wl/results/paraj_2group_ovary/DE_results_PJO_vs_NS.csv",row.names = 1)
de_pjo_ns<-res

pjo<-subset(de_pjo_ns,de_pjo_ns$Group_padj=="P.johnsonii")[,"ensembl_id"]
ns<-subset(de_pjo_ns,de_pjo_ns$Group_padj=="Normal Saline")[,"ensembl_id"]

enrich_pjo<-enrich_go_kegg(pjo)
enrich_ns<-enrich_go_kegg(ns)

go_pjo<-enrich_pjo$ego_all
go_ns<-enrich_ns$ego_all

ego_pjo<-enrich_pjo$ego_ALL
categorys<-c("protein folding",#蛋白质稳态
               "regulation of protein stability",#蛋白质稳态
               "mitotic nuclear division",#有丝分裂
               "meiosis I cell cycle process",#减数分裂
               "telomere maintenance",#端粒维持
               "telomere maintenance via telomere lengthening",#端粒维持
               "ATP metabolic process",#细胞呼吸
               "mitochondrial gene expression",#线粒体基因表达
               "oxidative phosphorylation",#氧化磷酸化
               "autophagy of mitochondrion"#线粒体自噬
            )
cnetplot(ego_pjo,showCategory = categorys,node_label="category",layout = 'graphopt')
#dh,graphopt,fr,kk,

kegg_pjo<-subset(enrich_pjo$kegg,enrich_pjo$kegg$pvalue<0.05)
kegg_ns<-subset(enrich_ns$kegg,enrich_ns$kegg$pvalue<0.05)

write.csv(go_pjo,"/home/wangdy/RNA-seq_wl/results/paraj_2group_ovary/go_pjo.csv")
write.csv(go_ns,"/home/wangdy/RNA-seq_wl/results/paraj_2group_ovary/go_ns.csv")

write.csv(kegg_pjo,"/home/wangdy/RNA-seq_wl/results/paraj_2group_ovary/kegg_pjo.csv")
write.csv(kegg_ns,"/home/wangdy/RNA-seq_wl/results/paraj_2group_ovary/kegg_ns.csv")

ekegg_pjo<-enrich_pjo$kegg_ALL
edox <- setReadable(ekegg_pjo, 'org.Mm.eg.db', 'ENTREZID')
edox@result$Description=unlist(lapply(strsplit(edox@result$Description," - M"),"[[",1))
write_excel_csv(edox@result,"/home/wangdy/RNA-seq_wl/results/paraj_2group_ovary/kegg_pjo_readable.csv")
categorys<-c("Oocyte meiosis",
             "Progesterone-mediated oocyte maturation")

cnetplot(edox, foldChange=geneList, 
         showCategory = categorys, 
         circular = TRUE, colorEdge = TRUE, 
         node_label="all",layout = 'graphopt')  ## categorySize can be scaled by 'pvalue' or 'geneNum'  

kegg_pjo<-edox@result


#弦图

kegg_pjo<-read.csv("/home/wangdy/RNA-seq_wl/results/paraj_2group_ovary/kegg_pjo_readable.csv")

library(GOplot)

plot_table_1<-subset(kegg_pjo,kegg_pjo$Description%in%c("Oocyte meiosis",
                                                  "Progesterone-mediated oocyte maturation",
                                                  "Longevity regulating pathway"))#[,c(3,9)]


plot_table_1$geneID<-toupper(gsub("/",",",plot_table_1$geneID))

de_pjo<-read.csv("/home/wangdy/RNA-seq_wl/results/paraj_4group_ovary/DE_results_PJO_vs_NS.csv",row.names = 1)
de_pjo$GeneID=toupper(de_pjo$symbol)
gene_list<-unique(unlist(strsplit(plot_table_1$geneID,",")))
plot_table_2<-subset(de_pjo,de_pjo$GeneID%in%gene_list)[,c("GeneID","log2FoldChange")]
rownames(plot_table_2)=plot_table_2$GeneID

plot_table_1<-plot_table_1[,c(4,7,10)]

plot_table<-do.call(rbind,
        apply(plot_table_1, 1,function(x){
          data.frame(kegg=x[1],
                     gene=strsplit(x[3],',')[[1]])}))

#整理表格
library(reshape2)
tmp2=dcast(plot_table,kegg~gene)
tmp2[is.na(tmp2)]=0
rownames(tmp2)=tmp2[,1]
tmp2=tmp2[,-1]
tmp2=t(tmp2)
tmp2[tmp2!=0]=1
tmp2=as.data.frame(tmp2)
tmp2$logFC=plot_table_2[rownames(tmp2),"log2FoldChange"]
cg=rownames(tmp2)%>%str_to_title()
tmp2=apply(tmp2,2,as.numeric)
rownames(tmp2)=cg

#画图
GOplot::GOChord(tmp2,
        space = 0.02, 
        gene.order = 'logFC', 
        gene.space = 0.27, 
        gene.size = 4,
        lfc.col=c('firebrick3', 'white'),
        ribbon.col=brewer.pal(length(plot_table_1$Description), "Set3"))

ggsave("/home/wangdy/RNA-seq_wl/plots/paraj_2groups/005_gochord.pdf",width = 8,height = 9)



# 4. 作图 -------------------------------------------------------------------

go_pjo<-read.csv("/home/wangdy/RNA-seq_wl/results/paraj_2group_ovary/go_pjo.csv",row.names = 1)
go_ns<-read.csv("/home/wangdy/RNA-seq_wl/results/paraj_2group_ovary/go_ns.csv",row.names = 1)
kegg_pjo<-read.csv("/home/wangdy/RNA-seq_wl/results/paraj_2group_ovary/kegg_pjo.csv",row.names = 1)
kegg_ns<-read.csv("/home/wangdy/RNA-seq_wl/results/paraj_2group_ovary/kegg_ns.csv",row.names = 1)

#挑选展示通路

intersect_pathway<-intersect(go_ns$Description,go_pjo$Description)
go_ns_unique<-subset(go_ns,!(go_ns$Description%in%intersect_pathway))
go_pjo_unique<-subset(go_pjo,!(go_pjo$Description%in%intersect_pathway))
go_ns_unique$Group="Down"
go_pjo_unique$Group="Up"
go_ns_unique$neglogp=log10(go_ns_unique$pvalue)
go_pjo_unique$neglogp=-log10(go_pjo_unique$pvalue)

pjo_pathway<-c("protein folding",#蛋白质稳态
               "regulation of protein stability",#蛋白质稳态
               "mitotic nuclear division",#有丝分裂
               "meiosis I cell cycle process",#减数分裂
               "spindle assembly",#纺锤体装配
               "double-strand break repair",#DNA修复
               "recombinational repair",#DNA修复
               "cellular amino acid metabolic process",#细胞氨基酸代谢
               "alpha-amino acid biosynthetic process",#细胞氨基酸合成
               "telomere maintenance",#端粒维持
               "telomere maintenance via telomere lengthening",#端粒维持
               "ATP metabolic process",#细胞呼吸
               "mitochondrial gene expression",#线粒体基因表达
               "oxidative phosphorylation",#氧化磷酸化
               "cellular respiration",#细胞呼吸
               "autophagy of mitochondrion",#线粒体自噬
               "mRNA splicing, via spliceosome")#RNA剪切
ns_pathway<-c("cilium movement",#鞭毛
              "cilium organization",
              "regulation of hormone secretion",#荷尔蒙分泌调节
              "glutathione metabolic process",
              "positive regulation of response to biotic stimulus",
              "I-kappaB kinase/NF-kappaB signaling",#炎症
              "interleukin-1 beta production",
              "regulation of innate immune response",
              "regulation of immune effector process",
              "toll-like receptor signaling pathway",
              "regulation of mitochondrial depolarization",#线粒体去极化
              "mitochondrial depolarization",
              "steroid metabolic process")#类固醇代谢

pjo_pathway_table<-subset(go_pjo_unique,go_pjo_unique$Description%in%pjo_pathway)
ns_pathway_table<-subset(go_ns_unique,go_ns_unique$Description%in%ns_pathway)

pathway_table<-rbind(pjo_pathway_table,ns_pathway_table)
pathway_table$Description=factor(pathway_table$Description,levels = c(ns_pathway,pjo_pathway[17:1]))
pathway_table$FoldEnrichment=(as.numeric(unlist(lapply(strsplit(pathway_table$GeneRatio,"/"),"[[",1)))/as.numeric(unlist(lapply(strsplit(pathway_table$GeneRatio,"/"),"[[",2))))/(as.numeric(unlist(lapply(strsplit(pathway_table$BgRatio,"/"),"[[",1)))/as.numeric(unlist(lapply(strsplit(pathway_table$BgRatio,"/"),"[[",2))))
pathway_table$`-log(pvalue)`=-log10(pathway_table$pvalue)

library(ggplot2)
library(patchwork)

ggplot(pathway_table, aes(x = neglogp, y = Description)) +
  geom_segment(
    aes(x = 0, xend = neglogp, yend = Description, color = Group),
    linewidth = 1
  ) +
  geom_point(aes(color = Group, size = Count)) +
  scale_color_manual(values = c("dodgerblue4", "firebrick")) +
  theme_bw() +
  #ggtitle("GO Enrichment Significance") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 15, face = "bold"),
    #axis.text.y = element_blank(),  # 隐藏y轴文本
    #axis.ticks.y = element_blank(), # 隐藏y轴刻度
    axis.text = element_text(color = "black", size = 14, face = "bold"),
    axis.title.x = element_text(color = "black", size = 14, face = "bold"),
    axis.title.y = element_blank(),
    legend.title = element_text(size=14,face = "bold"),
    legend.text = element_text(size=14,face = "bold"),
    legend.position = "right"  # 将图例放在底部
  ) +
  xlab("-log10(pvalue)") +
  scale_size_continuous(range = c(3, 8))  # 保持气泡大小范围一致

# 显示组合图形
combined_plot
ggsave("/home/wangdy/RNA-seq_wl/plots/paraj_2groups/004_2_go_pathway.pdf",height =7 ,width =10 )



#基因箱线图
library(ggsignif)
library(ggpubr)
normalized_counts<-read.table("/home/wangdy/RNA-seq_wl/results/paraj_2group_ovary/normalized_counts")
#sirt6
sirt6_table<-melt(normalized_counts["ENSMUSG00000034748",])
sirt6_table$Group=rep(c("Normal Saline","P.johnsonii"),each=4)
ggplot(sirt6_table,aes(x=Group,y=value,fill=Group))+
  geom_boxplot()+
  scale_fill_manual(values = c("#9bcd9b","#709AE199"))+
  ylab("Relative expression")+
  xlab("")+
  theme_classic()+
  theme(legend.position = "none")+
  ggtitle("Sirt6")+
  theme(# 标题居中
        plot.title = element_text(hjust = 0.5,size = 15,face = "bold"),
        axis.text = element_text(color = 'black',size=14,face = "bold"),
        axis.title.x  = element_text(color = 'black',size=14,face = "bold"),
        axis.title = element_text(color = 'black',face="bold"),
        axis.title.y   = element_text(size=14))+
  geom_signif(annotations = c("***"),
              y_position = 2700,
              xmin = 1,
              xmax = 2,
              tip_length = 0.02)

#cyp11a1
cyp11a1_table<-melt(normalized_counts["ENSMUSG00000032323",])
cyp11a1_table$Group=rep(c("Normal Saline","P.johnsonii"),each=4)
ggplot(cyp11a1_table,aes(x=Group,y=value,fill=Group))+
  geom_boxplot()+
  scale_fill_manual(values = c("#9bcd9b","#709AE199"))+
  ylab("Relative expression")+
  xlab("")+
  theme_classic()+
  theme(legend.position = "none")+
  ggtitle("cyp11a1")+
  theme(# 标题居中
        plot.title = element_text(hjust = 0.5,size = 15,face = "bold"),
        axis.text = element_text(color = 'black',size=14,face = "bold"),
        axis.title.x  = element_text(color = 'black',size=14,face = "bold"),
        axis.title = element_text(color = 'black',face="bold"),
        axis.title.y   = element_text(size=14))+
  geom_signif(annotations = c("***"),
              y_position = 1200000,
              xmin = 1,
              xmax = 2,
              tip_length = 0.02)

#plod1
plod1_table<-melt(normalized_counts["ENSMUSG00000019055",])
plod1_table$Group=rep(c("Normal Saline","P.johnsonii"),each=4)
ggplot(plod1_table,aes(x=Group,y=value,fill=Group))+
  geom_boxplot()+
  scale_fill_manual(values = c("#9bcd9b","#709AE199"))+
  ylab("Relative expression")+
  xlab("")+
  theme_classic()+
  theme(legend.position = "none")+
  ggtitle("plod1")+
  theme(# 标题居中
        plot.title = element_text(hjust = 0.5,size = 15,face = "bold"),
        axis.text = element_text(color = 'black',size=14,face = "bold"),
        axis.title.x  = element_text(color = 'black',size=14,face = "bold"),
        axis.title = element_text(color = 'black',face="bold"),
        axis.title.y   = element_text(size=14))+
  geom_signif(annotations = c("*"),
              y_position = 16000,
              xmin = 1,
              xmax = 2,
              tip_length = 0.02)


# 6. GSEA -----------------------------------------------------------------

#GSEA

gsea_kegg_analysis<-function(log2fc_table){
  id_trans<-bitr(log2fc_table$gene_id,fromType ="ENSEMBL", toType = c("ENTREZID"), OrgDb = org.Mm.eg.db)
  id_trans2<-bitr_kegg(id_trans$ENTREZID,fromType = "ncbi-geneid",toType = "kegg",organism = "mmu")
  id_trans<-merge(id_trans,id_trans2,by.x="ENTREZID",by.y="ncbi-geneid")
  trans_log2<-merge(id_trans,log2fc_table,by.x="ENSEMBL",by.y="gene_id")
  genelist<-trans_log2$log2FoldChange
  names(genelist)=trans_log2$kegg
  genelist<-sort(genelist,decreasing = TRUE)
  mmu_gsekegg<-gseKEGG(geneList = genelist,
                        organism = "mmu",
                        keyType = "kegg",
                        pvalueCutoff = 1,
                        pAdjustMethod = "BH",
                        nPerm=10000)
  result<-mmu_gsekegg@result
  result<-subset(result,abs(result$NES)>1&result$pvalue<0.05)
  return(result)
}

de_pjo_ns<-read.csv("/home/wangdy/RNA-seq_wl/results/paraj_2group_ovary/DE_results_PJO_vs_NS.csv",row.names = 1)

res_log2fc_pjo_ns<-data.frame(gene_id=de_pjo_ns$ensembl_id,log2FoldChange=de_pjo_ns$log2FoldChange)
gsea_pjo_ns<-gsea_kegg_analysis(res_log2fc_pjo_ns)

gsea_pjo_ns$Group=ifelse(gsea_pjo_ns$NES>0,"PJO","NS")

write.csv(gsea_pjo_ns,"/home/wangdy/RNA-seq_wl/results/paraj_4group_ovary/gsea_PJO_NS.csv")

# 6. GSEA - GO -----------------------------------------------------------------

library(DESeq2)
library(clusterProfiler)
library(org.Mm.eg.db)   # 小鼠
library(dplyr)

res_df <- as.data.frame(res) %>%
  filter(!is.na(log2FoldChange))


gene_df <- bitr(
  res_df$ensembl_id,
  fromType = "ENSEMBL",
  toType   = "ENTREZID",
  OrgDb    = org.Mm.eg.db
)


gene_fc <- merge(
  gene_df,
  res_df,
  by.x = "ENSEMBL",
  by.y = "ensembl_id"
)


geneList <- gene_fc$stat
names(geneList) <- gene_fc$ENTREZID

# 排序（必须）
geneList <- sort(geneList, decreasing = TRUE)


gsea_go_bp <- gseGO(
  geneList     = geneList,
  OrgDb        = org.Mm.eg.db,
  ont          = "BP",          # Biological Process
  keyType      = "ENTREZID",
  pvalueCutoff = 1,
  verbose      = TRUE
)
gsea_go_mf <- gseGO(
  geneList     = geneList,
  OrgDb        = org.Mm.eg.db,
  ont          = "MF",          # Biological Process
  keyType      = "ENTREZID",
  pvalueCutoff = 1,
  verbose      = TRUE
)

gsea_res <- as.data.frame(gsea_go_bp)
sig_go <- gsea_res %>%
  filter(qvalue < 0.25)
write_excel_csv(sig_go,"/home/wangdy/RNA-seq_wl/results/paraj_2group_ovary/gsea_go_bp_PJO_NS_q0.25.csv")

gsea_mf_res <- as.data.frame(gsea_go_mf)
sig_mf_go <- gsea_mf_res %>%
  filter(qvalue < 0.25)
write_excel_csv(sig_mf_go,"/home/wangdy/RNA-seq_wl/results/paraj_2group_ovary/gsea_go_mf_PJO_NS_q0.25.csv")



# gsea图

library(enrichplot)
library(ggplot2)

res_tab <- gsea_go_bp@result

id_nfk <- "GO:0043123"
id_il1 <- "GO:0032611"

p_nfk<-gseaplot2(
  gsea_go_bp,
  geneSetID = "GO:0043123",  # 用 Description 或 ID
  title = "positive regulation of 
I-kappaB kinase/NF-kappaB signaling",
  base_size = 12
)
p_il1<-gseaplot2(
  gsea_go_bp,
  geneSetID = "GO:0032611",  # 用 Description 或 ID
  title = "Interleukin-1 beta production",
  base_size = 12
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

p_nfk2 <- add_stats_label(p_nfk, gsea_go_bp, id_nfk)
p_il12 <- add_stats_label(p_il1, gsea_go_bp, id_il1)

p_nfk2
p_il12

ggsave(
  "/home/wangdy/RNA-seq_wl/plots/paraj_2groups/007_GSEA_nfk.pdf",
  p_nfk2,
  width = 5.5,
  height = 4
)

ggsave(
  "/home/wangdy/RNA-seq_wl/plots/paraj_2groups/007_GSEA_il1.pdf",
  p_il12,
  width = 5.5,
  height = 4
)

# 8. 结合小鼠单细胞公共list -----------------------------------------------------------

#读取cell marker list
cell_marker<-read.csv("/home/wangdy/RNA-seq_wl/data/cell_marker.csv")[,7:8]

##paraj数据集

#读取差异表达基因list
de_pjo_ns<-read.csv("/home/wangdy/RNA-seq_wl/results/paraj_2group_ovary/DE_results_PJO_vs_NS.csv",row.names = 1)
de_pjo_ns<-subset(de_pjo_ns,de_pjo_ns$group!="No-sig")[,c(1,3,10,11)]

#取交集:这些marker中哪些发生了差异
de_cell_marker<-merge(cell_marker,de_pjo_ns,by.x="gene",by.y="symbol",all.x=TRUE)

#去NA
de_cell_marker_2<-na.omit(de_cell_marker)

#差异marker占总体marker比例
df_summary<-cbind("de_cell_marker"=table(de_cell_marker_2$cluster),
                  "all_cell_marker"=table(de_cell_marker$cluster))%>%as.data.frame()
df_summary$Cluster=rownames(df_summary)
df_summary$Ratio=df_summary$de_cell_marker/df_summary$all_cell_marker

#上下调marker比例
paraj_cluster<-table(de_cell_marker_2[de_cell_marker_2$group=="P.johnsonii","cluster"])%>%as.data.frame()
colnames(paraj_cluster)=c("Cluster","Paraj_freq")
NS_cluster<-table(de_cell_marker_2[de_cell_marker_2$group=="Normal Saline","cluster"])%>%as.data.frame()
colnames(NS_cluster)=c("Cluster","ns_freq")
paraj_ns_cluster<-merge(paraj_cluster,NS_cluster,by="Cluster")
paraj_ns_cluster$ratio_paraj_ns=paraj_ns_cluster$Paraj_freq/paraj_ns_cluster$ns_freq

##衰老数据集

#读取衰老差异数据集
de_3m_10m<-read.csv("/home/wangdy/RNA-seq_wl/results/DE_results_3m_vs_10m.csv",row.names = 1)
de_3m_10m<-subset(de_3m_10m,de_3m_10m$group!="No-sig")[,c(1,3,10,11)]

#取交集:这些marker中哪些发生了差异
de_aging_cell_marker<-merge(cell_marker,de_3m_10m,by.x="gene",by.y="symbol",all.x=TRUE)

#去NA
de_aging_cell_marker_2<-na.omit(de_aging_cell_marker)

#差异marker占总体marker比例
df_aging_summary<-cbind("de_cell_marker"=table(de_aging_cell_marker_2$cluster),
                  "all_cell_marker"=table(de_aging_cell_marker$cluster))%>%as.data.frame()
df_aging_summary$Cluster=rownames(df_aging_summary)
df_aging_summary$Ratio=df_aging_summary$de_cell_marker/df_aging_summary$all_cell_marker

#上下调marker比例
m3_cluster<-table(de_aging_cell_marker_2[de_aging_cell_marker_2$group=="3M","cluster"])%>%as.data.frame()
colnames(m3_cluster)=c("Cluster","m3_freq")
m10_cluster<-table(de_aging_cell_marker_2[de_aging_cell_marker_2$group=="10M","cluster"])%>%as.data.frame()
colnames(m10_cluster)=c("Cluster","m10_freq")
m3_m10_cluster<-merge(m3_cluster,m10_cluster,by="Cluster")
m3_m10_cluster$ratio_m3_m10=m3_m10_cluster$m3_freq/m3_m10_cluster$m10_freq


# 9. 衰老hallmarker GSEA ---------------------------------------------------

library(readxl)


# 自定义hallmarker基因集

aging_hallmarkers_table<-read_xlsx("/home/wangdy/RNA-seq_wl/data/aging_hallmarkers/Aging_hallmarkers_GSEA.xlsx")


#代替SASP的基因集
# SASP_replace<-read.csv("/home/liuhs/mouse_216/mouse/public/mouse_aging_senmayo.csv")[,c(1,2)]
# SASP_replace$symbol<-toupper(SASP_replace$symbol)

# 加载DE result

DE_results<-read.csv("/home/wangdy/RNA-seq_wl/results/paraj_2group_ovary/DE_results_PJO_vs_NS.csv",row.names = 1)
DE_results$Symbol_toupp=toupper(DE_results$symbol)

DE_results<-DE_results[duplicated(DE_results$Symbol_toupp)==FALSE,]

geneList <- DE_results$log2FoldChange
names(geneList) <- DE_results$Symbol_toupp
geneList <- sort(geneList, decreasing = T)
geneList <- geneList[geneList != 0]


library(clusterProfiler)
set.seed(10000)
GSEA_results <- GSEA(geneList, TERM2GENE=aging_hallmarkers_table, verbose=FALSE, 
             minGSSize = 15, maxGSSize = 1000, pvalueCutoff=1)
results_table<-GSEA_results@result

pdf("/home/wangdy/RNA-seq_wl/plots/paraj_2groups/002_GSEA_agingset.pdf",width = 7,height = 5)
ridgeplot(GSEA_results,
          showCategory = 20,
          fill = "pvalue", #填充色 "pvalue", "p.adjust", "qvalue" 
          core_enrichment = TRUE,#是否只使用 core_enriched gene
          label_format = 30,
          orderBy = "NES",
          decreasing = TRUE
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

### replace SASP
library(clusterProfiler)
set.seed(123456)
GSEA_results <- GSEA(geneList, TERM2GENE=SASP_replace, verbose=FALSE, pvalueCutoff=1)
results_table<-GSEA_results@result

gseaplot2(GSEA_results, title = GSEA_results$Description[1], geneSetID = 1)


# 10. 关键通路热图 ---------------------------------------------------

library(ComplexHeatmap)
library(circlize)

#读GO表
go_pjo<-read.csv("/home/wangdy/RNA-seq_wl/results/paraj_2group_ovary/go_pjo.csv",row.names = 1)
go_ns<-read.csv("/home/wangdy/RNA-seq_wl/results/paraj_2group_ovary/go_ns.csv",row.names = 1)

#读count表
normalized_counts<-read.table("/home/wangdy/RNA-seq_wl/results/paraj_4group_ovary/normalized_counts",row.names = NULL)[,1:9]
colnames(normalized_counts)[1]="Ensembl"

gene_name<-read.table("/home/wangdy/RNA-seq_wl/data/gene_name.txt",sep = "\t",col.names = c("Ensembl","symbol"))

normalized_counts<-merge(gene_name,normalized_counts,by="Ensembl")

#colnames(normalized_counts)[3:10]=c("GF-1","GF-2","GF-3","SPF-1","SPF-2")
rownames(normalized_counts)=normalized_counts$Ensembl

#GO:0016209 antioxidant activity

GO0016209<-unlist(strsplit(go_pjo["GO:0016209","geneID"],"/"))

GO0016209_table<-subset(normalized_counts,normalized_counts$symbol%in%GO0016209)
rownames(GO0016209_table)=GO0016209_table$symbol
GO0016209_table<-GO0016209_table[,3:10]
colnames(GO0016209_table)=c("N-1","N-2","N-3","N-4","P-1","P-2","P-3","P-4")

matGO0016209 = t(scale(t(as.matrix(GO0016209_table)), center = TRUE, scale = TRUE))
col_fun <- colorRamp2(
  c(-2, 0, 2), 
  c("royalblue4","white","#9F1326")
  )
p <- Heatmap(matGO0016209, 
        name = " ", #图例名称
        col = col_fun, #颜色设置 
        column_title = "Antioxidant activity",   ##列标题
        column_title_gp = gpar(fontsize = 16, fontface = "bold"),##列标题格式设置
        # column_title_gp = gpar(fill = "red",                      ##将标题设置方块填充颜色
        #                        col = "white",                     ##字体颜色
        #                        border = "blue",                   ##边界颜色
        #                        fontsize = 16,                     ##字体大小
        #                        fontface = "bold"),
        show_column_dend = F,
        cluster_rows = F,
        border_gp = gpar(col = "black", lty = 1), ##整个边界线设置
        rect_gp = gpar(col = "grey40", lwd = 1,lwd=0.2),    ##热图矩阵线设置
        row_names_side = "right",                 ##行名位置设置
        row_names_gp = gpar(fontsize = 10),        
        column_names_side = "bottom",                ##列名位置设置
        column_names_rot = 90,                     ##列名旋转设置
        column_km = 2                             ##列切割  或者直接设置位置column_split = 2
       )
pdf("/home/wangdy/RNA-seq_wl/plots/paraj_2groups/006_01_heatmap_antioxidant.pdf",width=4,height=4)
p
dev.off()



#GO:0016209 lipid oxidation

GO0034440<-unlist(strsplit(go_ns["GO:0034440","geneID"],"/"))

GO0034440_table<-subset(normalized_counts,normalized_counts$symbol%in%GO0034440)
rownames(GO0034440_table)=GO0034440_table$symbol
GO0034440_table<-GO0034440_table[,3:10]
colnames(GO0034440_table)=c("N-1","N-2","N-3","N-4","P-1","P-2","P-3","P-4")

matGO0034440 = t(scale(t(as.matrix(GO0034440_table)), center = TRUE, scale = TRUE))
col_fun <- colorRamp2(
  c(-2, 0, 2), 
  c("royalblue4","white","#9F1326")
  )
p <- Heatmap(matGO0034440, 
        name = " ", #图例名称
        col = col_fun, #颜色设置 
        column_title = "Lipid oxidation",   ##列标题
        column_title_gp = gpar(fontsize = 16, fontface = "bold"),##列标题格式设置
        # column_title_gp = gpar(fill = "red",                      ##将标题设置方块填充颜色
        #                        col = "white",                     ##字体颜色
        #                        border = "blue",                   ##边界颜色
        #                        fontsize = 16,                     ##字体大小
        #                        fontface = "bold"),
        show_column_dend = F,
        cluster_rows = F,
        border_gp = gpar(col = "black", lty = 1), ##整个边界线设置
        rect_gp = gpar(col = "grey40", lwd = 1,lwd=0.2),    ##热图矩阵线设置
        row_names_side = "right",                 ##行名位置设置
        row_names_gp = gpar(fontsize = 10),        
        column_names_side = "bottom",                ##列名位置设置
        column_names_rot = 90,                     ##列名旋转设置
        column_km = 2                             ##列切割  或者直接设置位置column_split = 2
       )
pdf("/home/wangdy/RNA-seq_wl/plots/paraj_2groups/006_02_heatmap_lipid_oxidation.pdf",width=4,height=5)
p
dev.off()



#GO:0007249 I-kappaB kinase/NF-kappaB signaling

GO0007249<-unlist(strsplit(go_ns["GO:0007249","geneID"],"/"))

GO0007249_table<-subset(normalized_counts,normalized_counts$symbol%in%GO0007249)
rownames(GO0007249_table)=GO0007249_table$symbol
GO0007249_table<-GO0007249_table[,3:10]
colnames(GO0007249_table)=c("N-1","N-2","N-3","N-4","P-1","P-2","P-3","P-4")

matGO0007249 = t(scale(t(as.matrix(GO0007249_table)), center = TRUE, scale = TRUE))
col_fun <- colorRamp2(
  c(-2, 0, 2), 
  c("royalblue4","white","#9F1326")
  )
p <- Heatmap(matGO0007249, 
        name = " ", #图例名称
        col = col_fun, #颜色设置 
        column_title = "I-kappaB kinase/NF-kappaB signaling",   ##列标题
        column_title_gp = gpar(fontsize = 16, fontface = "bold"),##列标题格式设置
        # column_title_gp = gpar(fill = "red",                      ##将标题设置方块填充颜色
        #                        col = "white",                     ##字体颜色
        #                        border = "blue",                   ##边界颜色
        #                        fontsize = 16,                     ##字体大小
        #                        fontface = "bold"),
        show_column_dend = F,
        cluster_rows = F,
        border_gp = gpar(col = "black", lty = 1), ##整个边界线设置
        rect_gp = gpar(col = "grey40", lwd = 1,lwd=0.2),    ##热图矩阵线设置
        row_names_side = "right",                 ##行名位置设置
        row_names_gp = gpar(fontsize = 10),        
        column_names_side = "bottom",                ##列名位置设置
        column_names_rot = 90,                     ##列名旋转设置
        column_km = 2                             ##列切割  或者直接设置位置column_split = 2
       )
pdf("/home/wangdy/RNA-seq_wl/plots/paraj_2groups/006_03_heatmap_NF-kappaB.pdf",width=6,height=6.2)
p
dev.off()


#GO:0032611 interleukin-1 beta production

GO0032611<-unlist(strsplit(go_ns["GO:0032611","geneID"],"/"))

GO0032611_table<-subset(normalized_counts,normalized_counts$symbol%in%GO0032611)
rownames(GO0032611_table)=GO0032611_table$symbol
GO0032611_table<-GO0032611_table[,3:10]
colnames(GO0032611_table)=c("N-1","N-2","N-3","N-4","P-1","P-2","P-3","P-4")

matGO0032611 = t(scale(t(as.matrix(GO0032611_table)), center = TRUE, scale = TRUE))
col_fun <- colorRamp2(
  c(-2, 0, 2), 
  c("royalblue4","white","#9F1326")
  )
p <- Heatmap(matGO0032611, 
        name = " ", #图例名称
        col = col_fun, #颜色设置 
        column_title = "Interleukin-1 beta production",   ##列标题
        column_title_gp = gpar(fontsize = 16, fontface = "bold"),##列标题格式设置
        # column_title_gp = gpar(fill = "red",                      ##将标题设置方块填充颜色
        #                        col = "white",                     ##字体颜色
        #                        border = "blue",                   ##边界颜色
        #                        fontsize = 16,                     ##字体大小
        #                        fontface = "bold"),
        show_column_dend = F,
        cluster_rows = F,
        border_gp = gpar(col = "black", lty = 1), ##整个边界线设置
        rect_gp = gpar(col = "grey40", lwd = 1,lwd=0.2),    ##热图矩阵线设置
        row_names_side = "right",                 ##行名位置设置
        row_names_gp = gpar(fontsize = 10),        
        column_names_side = "bottom",                ##列名位置设置
        column_names_rot = 90,                     ##列名旋转设置
        column_km = 2                             ##列切割  或者直接设置位置column_split = 2
       )
pdf("/home/wangdy/RNA-seq_wl/plots/paraj_2groups/006_04_heatmap_interleukin-1β.pdf",width=6,height=6.2)
p
dev.off()



#GO:0002224 toll-like receptor signaling pathway

GO0002224<-unlist(strsplit(go_ns["GO:0002224","geneID"],"/"))

GO0002224_table<-subset(normalized_counts,normalized_counts$symbol%in%GO0002224)
rownames(GO0002224_table)=GO0002224_table$symbol
GO0002224_table<-GO0002224_table[,3:10]
colnames(GO0002224_table)=c("N-1","N-2","N-3","N-4","P-1","P-2","P-3","P-4")

matGO0002224 = t(scale(t(as.matrix(GO0002224_table)), center = TRUE, scale = TRUE))
col_fun <- colorRamp2(
  c(-2, 0, 2), 
  c("royalblue4","white","#9F1326")
  )
group <- factor(c(rep("Normal", 4), rep("P.johnsonii", 4)), 
                levels = c("Normal", "P.johnsonii"))
p <- Heatmap(matGO0002224, 
        name = " ", #图例名称
        col = col_fun, #颜色设置 
        column_title = "toll-like receptor signaling pathway",   ##列标题
        column_title_gp = gpar(fontsize = 16, fontface = "bold"),##列标题格式设置
        # column_title_gp = gpar(fill = "red",                      ##将标题设置方块填充颜色
        #                        col = "white",                     ##字体颜色
        #                        border = "blue",                   ##边界颜色
        #                        fontsize = 16,                     ##字体大小
        #                        fontface = "bold"),
        show_column_dend = F,
        cluster_rows = F,
        border_gp = gpar(col = "black", lty = 1), ##整个边界线设置
        rect_gp = gpar(col = "grey40", lwd = 1,lwd=0.2),    ##热图矩阵线设置
        row_names_side = "right",                 ##行名位置设置
        row_names_gp = gpar(fontsize = 10),        
        column_names_side = "bottom",                ##列名位置设置
        column_names_rot = 90,                     ##列名旋转设置
        column_split = group                            ##列切割  或者直接设置位置column_split = 2
       )
pdf("/home/wangdy/RNA-seq_wl/plots/paraj_2groups/006_05_heatmap_toll-like_receptor_signaling.pdf",width=7,height=7.5)
p
dev.off()






