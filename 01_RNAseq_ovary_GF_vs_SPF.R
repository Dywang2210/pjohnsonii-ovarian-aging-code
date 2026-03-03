
# 1. 读数据 ------------------------------------------------------------------


#有菌无菌比较

GF_count<-read.table("/home/lish/ddg_adult/result/ourdata/mouse12/count.txt",header = T)[,c(1,16,17,18)]
colnames(GF_count)=c("Geneid","GF-O1","GF-O2","GF-O3")

SPF_count<-read.table("/home/lish/ddg_adult/result/ourdata/W221214030_RNASeq_11ea/count.txt",header = T)[,c(1,7,8,9,10,11,12,13,14,15,16,17)]
colnames(SPF_count)[2:12]=unlist(lapply(strsplit(colnames(SPF_count)[2:12],"[.]"),"[[",9))

SPF_info<-read_excel("/home/lish/ddg_adult/result/ourdata/W221214030_RNASeq_11ea/data_stat_11.xlsx")[c(6,7),]
SPF_info$生产样品编号<-unlist(lapply(strsplit(SPF_info$生产样品编号,"-"),"[[",1))

SPF_count<-SPF_count[,c("Geneid",SPF_info$生产样品编号)]
colnames(SPF_count)=c("Geneid",SPF_info$客户样本名称)

SPF_GF_count <- merge(GF_count,SPF_count)
rownames(SPF_GF_count)=SPF_GF_count$Geneid
SPF_GF_count<-SPF_GF_count[,-1]

# 去除所有count为0的基因

SPF_GF_count<-SPF_GF_count[apply(SPF_GF_count,1,sum)>0,]


# 2. 标准化 ------------------------------------------------------------------

library(DESeq2)

#制作metainfo
SPF_GF_metainfo<-data.frame(sample_id=colnames(SPF_GF_count),group=rep(c(rep("GF",3),rep("SPF",2))))

#构建dds

dds<-DESeqDataSetFromMatrix(countData = SPF_GF_count, colData = SPF_GF_metainfo, design = ~ group)
vst<-vst(dds)
rlog<-rlog(dds)
vst_table<-vst@assays@data@listData[[1]]


#PCA
library(ggprism)
plotPCA(rlog,intgroup=c("group"))
plotPCA(vst,intgroup=c("group"))+
  guides(color=guide_legend(title = "Group"))+
  ylim(-20,25)+
  scale_color_manual(values=c("SPF"="#FBB463","GF"="#7DACCA"),
                     label = c("SPF","GF"))+
  theme_bw(base_size = 14) +
  theme(plot.title = element_text(hjust = 0.5,face = "bold",size = 14),
        axis.text = element_text(color = 'black',size=15,face = "bold"),
        axis.title = element_text(size = 14,face = "bold"),
        legend.text = element_text(size=14,face = "bold"),
        legend.title = element_text(size=14,face = "bold")
        #legend.position = "top"
  ) +
  # 阈值分割线
  ggtitle('PCA - SPF vs GF')
#ggsave("/home/wangdy/RNA-seq_wl/plots/001_SPF_GF_pca.pdf",width = 4.5,height = 3.2)


#标准化

dds_main = DESeq(dds)
normalized_counts<-counts(dds_main,normalized=T)
normalized_mean_counts = t(apply(normalized_counts,1,function(a){tapply(a,SPF_GF_metainfo$group,mean)}))
write.table(normalized_counts,"/home/wangdy/RNA-seq_wl/results/normalized_counts_GF_vs_SPF")

# 3. 差异分析 -----------------------------------------------------------------

res<-as.data.frame(results(dds_main,contrast=c("group","GF","SPF"),cooksCutoff = FALSE))
res<-cbind(res,normalized_mean_counts[rownames(res),c("GF","SPF")])

#阈值用padj<0.05
res$group<-ifelse(res$padj<0.05&abs(res$log2FoldChange)>0,ifelse(res$log2FoldChange>0,"GF","SPF"),"No-sig")
table(res$group)

  #   GF No-sig    SPF 
  # 4424  15011   4212

gene_name<-read.table("/home/wangdy/RNA-seq_wl/data/gene_name.txt",sep = "\t",col.names = c("Ensembl","symbol"))
res$ensembl_id=rownames(res)
res<-merge(res,gene_name,by.x="ensembl_id",by.y="Ensembl",all.x=TRUE)

write.csv(res,"/home/wangdy/RNA-seq_wl/results/DE_results_GF_vs_SPF.csv")

#火山图
deg<-read.csv("/home/wangdy/RNA-seq_wl/results/DE_results_GF_vs_SPF.csv",row.names = 1)
deg[is.na(deg$group)==TRUE,"group"]="No-sig"
deg$group<-factor(deg$group,levels = c("SPF","GF","No-sig"))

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
                     values = c('SPF'="#FBB463",
                                'No-sig'='grey',
                                'GF'="#7DACCA"),
                     # legend labels
                     label = c('SPF'='SPF (num=4212)',
                               'No-sig'='No-sig',
                               'GF'='GF (num=4424)')) +
  # 阈值分割线
  geom_hline(yintercept = -log10(0.05),lty = 'dashed',size = 0.8) +
  geom_vline(xintercept = 0,lty = 'dashed',size = 0.8) +
  ggtitle('Ovary - SPF vs GF')
ggsave("/home/wangdy/RNA-seq_wl/plots/GF_SPF/002_diff_vocano.pdf",width = 8,height = 6)


# 4. 功能富集 -----------------------------------------------------------------

# GO enrichment

res<-read.csv("/home/wangdy/RNA-seq_wl/results/DE_results_GF_vs_SPF.csv")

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

GF<-subset(res,res$group=="GF")[,"ensembl_id"]
enrich_GF<-enrich_go_kegg(GF)
SPF<-subset(res,res$group=="SPF")[,"ensembl_id"]
enrich_SPF<-enrich_go_kegg(SPF)

go_GF<-enrich_GF$ego_all
go_SPF<-enrich_SPF$ego_all
kegg_GF<-subset(enrich_GF$kegg,enrich_GF$kegg$pvalue<0.05)
kegg_SPF<-subset(enrich_SPF$kegg,enrich_SPF$kegg$pvalue<0.05)

write.csv(go_GF,"/home/wangdy/RNA-seq_wl/results/go_GF.csv")
write.csv(go_SPF,"/home/wangdy/RNA-seq_wl/results/go_SPF.csv")
write.csv(kegg_GF,"/home/wangdy/RNA-seq_wl/results/kegg_GF.csv")
write.csv(kegg_SPF,"/home/wangdy/RNA-seq_wl/results/kegg_SPF.csv")

all_de<-c(GF,SPF)
enrich_all<-enrich_go_kegg(all_de)
ego_all<-enrich_all$ego_all
kegg_all<-enrich_all$kegg

save(enrich_GF,enrich_SPF,file="/home/wangdy/RNA-seq_wl/data/Aging-GFvsSPF_Ovary_enrich.RData")
save(enrich_all,file="/home/wangdy/RNA-seq_wl/data/Aging-GFvsSPF_allDE_Ovary_enrich.RData")

load("/home/wangdy/RNA-seq_wl/data/Aging-GFvsSPF_Ovary_enrich.RData")
load("/home/wangdy/RNA-seq_wl/data/Aging-GFvsSPF_allDE_Ovary_enrich.RData")

#GSEA

res_log2fc<-data.frame(gene_id=res$ensembl_id,log2FoldChange=res$log2FoldChange)
data_sort<-res_log2fc%>%arrange(desc(log2FoldChange))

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

gsea<-gsea_kegg_analysis(data_sort)
gsea$Group=ifelse(gsea$NES>0,"GF","SPF")
write.csv(gsea,"/home/wangdy/RNA-seq_wl/results/gsea_GF_vs_SPF.csv")


# 5. 跟3m vs 10m取交集看看 ------------------------------------------------------

deg_3m_10m<-read.csv("/home/wangdy/RNA-seq_wl/results/DE_results_3m_vs_10m.csv",row.names = 1)
deg_3m<-subset(deg_3m_10m,deg_3m_10m$group=="3M")
deg_10m<-subset(deg_3m_10m,deg_3m_10m$group=="10M")

SPF_3m<-intersect(deg_3m$ensembl_id,SPF)
GF_10M<-intersect(deg_10m$ensembl_id,GF)
GF_3m<-intersect(deg_3m$ensembl_id,GF)
SPF_10m<-intersect(deg_10m$ensembl_id,SPF)

enrich_SPF_3m<-enrich_go_kegg(SPF_3m)
enrich_GF_10m<-enrich_go_kegg(GF_10M)

go_SPF_3m<-enrich_SPF_3m$ego_all
go_GF_10m<-enrich_GF_10m$ego_all

kegg_GF_10m<-subset(enrich_GF_10m$kegg,enrich_GF_10m$kegg$pvalue<0.05)
kegg_SPF_3m<-subset(enrich_SPF_3m$kegg,enrich_SPF_3m$kegg$pvalue<0.05)

write.csv(kegg_GF_10m,"/home/wangdy/RNA-seq_wl/results/kegg_GF_10m.csv")
write.csv(kegg_SPF_3m,"/home/wangdy/RNA-seq_wl/results/kegg_SPF_3m.csv")
write.csv(go_GF_10m,"/home/wangdy/RNA-seq_wl/results/go_GF_10m.csv")
write.csv(go_SPF_3m,"/home/wangdy/RNA-seq_wl/results/go_SPF_3m.csv")

#挑选一些与卵巢衰老相关的通路展示

kegg_SPF$Description = unlist(lapply(strsplit(kegg_SPF$Description," - "),"[[",1))
kegg_GF$Description = unlist(lapply(strsplit(kegg_GF$Description," - "),"[[",1))

show_SPF<-subset(kegg_SPF,kegg_SPF$Description%in%c("Cell cycle",
                                          "Homologous recombination",
                                          "Oocyte meiosis",
                                          "Progesterone-mediated oocyte maturation",
                                          "mRNA surveillance pathway",
                                          "DNA replication"))
show_SPF$Group="SPF"
show_SPF<-show_SPF[order(show_SPF$Count),]

show_GF<-subset(kegg_GF,kegg_GF$Description%in%c("GnRH signaling pathway",
                                                 "Longevity regulating pathway",
                                                 "Nucleotide excision repair",
                                                 "MAPK signaling pathway"))
show_GF$Group="GF"
show_GF<-show_GF[order(show_GF$Count),]

show_SPF$Description=factor(show_SPF$Description,levels = unique(show_SPF$Description))
show_SPF$gene_ratio<-as.numeric(unlist(lapply(strsplit(show_SPF$GeneRatio,"/"),"[[",1)))/as.numeric(unlist(lapply(strsplit(show_SPF$GeneRatio,"/"),"[[",2)))
library(ggplot2)
ggplot(show_SPF,aes(y=Description,x=gene_ratio))+geom_point(aes(color=pvalue,size=Count))+theme_bw()+
  scale_colour_gradient(high = "orange", low = "red", na.value = NA)+
  xlab("")+
  ylab("")+
  labs(color="Pvalue",size="Count")+
  theme(axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 12))+
  ggtitle("GF - DOWN")

show_GF$Description=factor(show_GF$Description,levels = unique(show_GF$Description))
show_GF$gene_ratio<-as.numeric(unlist(lapply(strsplit(show_GF$GeneRatio,"/"),"[[",1)))/as.numeric(unlist(lapply(strsplit(show_GF$GeneRatio,"/"),"[[",2)))
library(ggplot2)
ggplot(show_GF,aes(y=Description,x=gene_ratio))+geom_point(aes(color=pvalue,size=Count))+theme_bw()+
  scale_colour_gradient(high = "orange", low = "red", na.value = NA)+
  xlab("")+
  ylab("")+
  labs(color="Pvalue",size="Count")+
  theme(axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 12))+
  ggtitle("GF - UP")


#衰老卵巢中卵泡储备减少和减数分裂缺陷
#GO:0051321减数分裂相关
#卵泡发育相关BMP15/FSHR/PCYT1B/BRCA2/BMPRIB/CSMD1
#GO:0006644磷脂代谢

GO0051321<-unlist(strsplit(go_SPF_3m["GO:0051321","geneID"],"/"))
GO0006644<-unlist(strsplit(go_GF_10m["GO:0006644","geneID"],"/"))
GO0008585<-unlist(strsplit(go_SPF_3m["GO:0008585","geneID"],"/"))

normalized_counts<-read.table("/home/wangdy/RNA-seq_wl/results/normalized_counts_GF_vs_SPF",row.names = NULL)
colnames(normalized_counts)[1]="Ensembl"

normalized_counts<-merge(gene_name,normalized_counts,by="Ensembl")

colnames(normalized_counts)[3:7]=c("GF-1","GF-2","GF-3","SPF-1","SPF-2")
rownames(normalized_counts)=normalized_counts$Ensembl
pheatmap::pheatmap(normalized_counts[,3:7],scale = "row",show_rownames = FALSE)
show_counts<-subset(normalized_counts,normalized_counts$Ensembl%in%union(GF,SPF))
library("RColorBrewer")
exp <- apply(show_counts[,3:7], 1, scale)
rownames(exp) <- colnames(show_counts)[3:7]
exp <- t(exp)

pheatmap::pheatmap(exp,show_rownames = FALSE)


GO0051321_table<-subset(normalized_counts,normalized_counts$Gene_name%in%GO0051321)
rownames(GO0051321_table)=GO0051321_table$Gene_name
GO0051321_table<-GO0051321_table[,3:7]
colnames(GO0051321_table)=c("GF-1","GF-2","GF-3","SPF-1","SPF-2")
pheatmap::pheatmap(GO0051321_table,scale = "row",cluster_rows = FALSE)

GO0008585_table<-subset(normalized_counts,normalized_counts$Gene_name%in%GO0008585)
rownames(GO0008585_table)=GO0008585_table$Gene_name
GO0008585_table<-GO0008585_table[,3:7]
colnames(GO0008585_table)=c("GF-1","GF-2","GF-3","SPF-1","SPF-2")
pheatmap::pheatmap(GO0008585_table,scale = "row",cluster_rows = FALSE,cluster_cols = FALSE)


# 6. 所有差异基因通路图 ------------------------------------------------------------

load("/home/wangdy/RNA-seq_wl/data/Aging-GFvsSPF_allDE_Ovary_enrich.RData")
go_all<-enrich_all$ego_all
kegg_all<-enrich_all$kegg
kegg_all$Description = unlist(lapply(strsplit(kegg_all$Description," - "),"[[",1))

show_term<-subset(kegg_all,kegg_all$Description%in%c("Cell cycle",
                                          "Homologous recombination",
                                          "Oocyte meiosis",
                                          "Nucleotide excision repair",
                                          "Progesterone-mediated oocyte maturation",
                                          "mRNA surveillance pathway",
                                          "DNA replication",
                                          "GnRH signaling pathway",
                                          "Longevity regulating pathway",
                                          "Cellular senescence"))
show_table<-subset(kegg_all,kegg_all$Description%in%show_term$Description)[-9,]
show_table$Description<-factor(show_table$Description,levels = show_table$Description[order(-log10(show_table$pvalue))]) 

ggplot(show_table,aes(x = -log10(pvalue),y = Description)) +
  geom_point(aes(color = -log10(pvalue)),size=4) +
  theme_bw(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5,face = "bold",size = 24),
        axis.text = element_text(color = 'black',size=15,face = "bold"),
        axis.title.x  = element_blank(),
        axis.title = element_blank(),
        legend.text = element_text(size=14,face = "bold"),
        legend.title = element_text(size=14,face = "bold"),
        legend.background = element_rect(fill = "transparent")
        #legend.position = "top"
  ) +
  scale_color_continuous(low = "blue", high = "red") +
  # 阈值分割线
  ggtitle('Ovary - SPF vs GF')
ggsave("/home/wangdy/RNA-seq_wl/plots/003_KEGG_all_DEkegg.pdf",width = 9,height = 5)


# 7. 卵巢功能相关热图 ------------------------------------------------------

normalized_counts<-read.table("/home/wangdy/RNA-seq_wl/results/normalized_counts_GF_vs_SPF",row.names = NULL)
colnames(normalized_counts)[1]="Ensembl"

gene_name<-read.table("/home/wangdy/RNA-seq_wl/data/gene_name.txt",sep = "\t",col.names = c("Ensembl","symbol"))

normalized_counts<-merge(gene_name,normalized_counts,by="Ensembl")

colnames(normalized_counts)[3:7]=c("GF-1","GF-2","GF-3","SPF-1","SPF-2")
rownames(normalized_counts)=normalized_counts$Ensembl

#GO:0007292 雌性配子生成

GO0007292<-unlist(strsplit(go_SPF_3m["GO:0007292","geneID"],"/"))

GO0007292_table<-subset(normalized_counts,normalized_counts$symbol%in%GO0007292)
rownames(GO0007292_table)=GO0007292_table$symbol
GO0007292_table<-GO0007292_table[,3:7]
colnames(GO0007292_table)=c("GF-1","GF-2","GF-3","SPF-1","SPF-2")

pheatmap::pheatmap(GO0007292_table,
                   main="Female Gamete Generation",
                   scale = "row",
                   fontsize = 10,
                   cluster_rows = FALSE,
                   cluster_cols = FALSE,
                   color = colorRampPalette(colors = c("royalblue4","white","#9F1326"))(100))
matGO0007292 = t(scale(t(as.matrix(GO0007292_table)), center = TRUE, scale = TRUE))
col_fun <- colorRamp2(
  c(-2, 0, 2), 
  c("royalblue4","white","#9F1326")
  )
p <- Heatmap(matGO0007292, 
        name = " ", #图例名称
        col = col_fun, #颜色设置 
        column_title = "Female Gamete Generation",   ##列标题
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
pdf("/home/wangdy/RNA-seq_wl/plots/002_SPF_female_gamate_generation.pdf",width=4,height=6)
p
dev.off()

#GO:0042445 hormone metabolic process

GO0042445<-unlist(strsplit(go_SPF_3m["GO:0042445","geneID"],"/"))

GO0042445_table<-subset(normalized_counts,normalized_counts$symbol%in%GO0042445)
rownames(GO0042445_table)=GO0042445_table$symbol
GO0042445_table<-GO0042445_table[,3:7]
colnames(GO0042445_table)=c("GF-1","GF-2","GF-3","SPF-1","SPF-2")

matGO0042445 = t(scale(t(as.matrix(GO0042445_table)), center = TRUE, scale = TRUE))
col_fun <- colorRamp2(
  c(-2, 0, 2), 
  c("royalblue4","white","#9F1326")
  )
p <- Heatmap(matGO0042445, 
        name = " ", #图例名称
        col = col_fun, #颜色设置 
        column_title = "Hormone Metabolic Process",   ##列标题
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
pdf("/home/wangdy/RNA-seq_wl/plots/002_SPF_hormone_metabolic_process.pdf",width=4.1,height=5)
p
dev.off()



# 8. 基因marker -------------------------------------------------------------

library(ggsignif)
library(ggpubr)

normalized_counts_GF_SPF<-read.table("/home/wangdy/RNA-seq_wl/results/normalized_counts_GF_vs_SPF",row.names = 1)

library(reshape2)

#p16 cdkn2a ENSMUSG00000044303

cdkn2a<-normalized_counts_GF_SPF["ENSMUSG00000044303",]%>%
  melt()%>%
  mutate(Age=c(rep("GF",3),rep("SPF",2)))

cdkn2a$Age=factor(cdkn2a$Age,levels = c("GF","SPF"))

cdkn2a_plot<-cdkn2a%>%
  ggplot(.,aes(x=Age,y=value,fill=Age))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('GF'="#FBB463",
                               'SPF'="#7DACCA"))+
  theme_classic()+
  xlab("")+
  ylab("Normalized counts")+
  ggtitle("Cdkn2a")+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text = element_text(color = 'black',size=25,face = "bold"),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")+
  geom_signif(annotations = c("0.34"),
              y_position = 30,
              xmin = 1,
              xmax = 2,
              textsize = 5,
              tip_length = 0)
cdkn2a_plot
ggsave("/home/wangdy/RNA-seq_wl/results/GF_SPF_aging_marker/001_cdkn2a_normalized_counts.pdf",width = 5,height = 5)


#cdkn2b ENSMUSG00000044303

cdkn2b<-normalized_counts_GF_SPF["ENSMUSG00000073802",]%>%
  melt()%>%
  mutate(Age=c(rep("GF",3),rep("SPF",2)))

cdkn2b$Age=factor(cdkn2b$Age,levels = c("SPF","GF"))

cdkn2b_plot<-cdkn2b%>%
  ggplot(.,aes(x=Age,y=value,fill=Age))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('GF'="#7DACCA",
                               'SPF'="#FBB463"))+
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
  geom_signif(annotations = c("***"),
              y_position = 3800,
              xmin = 1,
              xmax = 2,
              textsize = 5,
              tip_length = 0)
cdkn2b_plot
ggsave("/home/wangdy/RNA-seq_wl/results/GF_SPF_aging_marker/001_cdkn2b_normalized_counts.pdf",width = 5,height = 5)

#chek2 ENSMUSG00000029521

chek2<-normalized_counts_GF_SPF["ENSMUSG00000029521",]%>%
  melt()%>%
  mutate(Age=c(rep("GF",3),rep("SPF",2)))

chek2$Age=factor(chek2$Age,levels = c("SPF","GF"))

chek2_plot<-chek2%>%
  ggplot(.,aes(x=Age,y=value,fill=Age))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('GF'="#7DACCA",
                               'SPF'="#FBB463"))+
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
  geom_signif(annotations = c("**"),
              y_position = 500,
              xmin = 1,
              xmax = 2,
              textsize = 5,
              tip_length = 0)
chek2_plot
ggsave("/home/wangdy/RNA-seq_wl/results/GF_SPF_aging_marker/001_chek2_normalized_counts.pdf",width = 5,height = 5)


#brca1 ENSMUSG00000017146

brca1<-normalized_counts_GF_SPF["ENSMUSG00000017146",]%>%
  melt()%>%
  mutate(Age=c(rep("GF",3),rep("SPF",2)))

brca1$Age=factor(brca1$Age,levels = c("SPF","GF"))

brca1_plot<-brca1%>%
  ggplot(.,aes(x=Age,y=value,fill=Age))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('GF'="#7DACCA",
                               'SPF'="#FBB463"))+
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
              y_position = 420,
              xmin = 1,
              xmax = 2,
              textsize = 5,
              tip_length = 0)
brca1_plot
ggsave("/home/wangdy/RNA-seq_wl/results/GF_SPF_aging_marker/001_brca1_normalized_counts.pdf",width = 5,height = 5)

#brca2 ENSMUSG00000041147

brca2<-normalized_counts_GF_SPF["ENSMUSG00000041147",]%>%
  melt()%>%
  mutate(Age=c(rep("GF",3),rep("SPF",2)))

brca2$Age=factor(brca2$Age,levels = c("SPF","GF"))

brca2_plot<-brca2%>%
  ggplot(.,aes(x=Age,y=value,fill=Age))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('GF'="#7DACCA",
                               'SPF'="#FBB463"))+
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
  geom_signif(annotations = c("***"),
              y_position = 850,
              xmin = 1,
              xmax = 2,
              textsize = 5,
              tip_length = 0)
brca2_plot
ggsave("/home/wangdy/RNA-seq_wl/results/GF_SPF_aging_marker/001_brca2_normalized_counts.pdf",width = 5,height = 5)


# 9. 衰老特征hallmarker -------------------------------------------------------

library(readxl)


# 自定义hallmarker基因集

aging_hallmarkers_table<-read_xlsx("/home/wangdy/RNA-seq_wl/data/aging_hallmarkers/Aging_hallmarkers_GSEA.xlsx")


# 加载DE result

DE_results<-read.csv("/home/wangdy/RNA-seq_wl/results/DE_results_GF_vs_SPF.csv",row.names = 1)
DE_results$Symbol_toupp=toupper(DE_results$symbol)

DE_results<-DE_results[duplicated(DE_results$Symbol_toupp)==FALSE,]

geneList <- DE_results$log2FoldChange
names(geneList) <- DE_results$Symbol_toupp
geneList <- sort(geneList, decreasing = T)
geneList <- geneList[geneList != 0]


library(clusterProfiler)
set.seed(10000)
GSEA_results <- GSEA(geneList, TERM2GENE=aging_hallmarkers_table, verbose=FALSE, 
             minGSSize = 10, maxGSSize = 1000, pvalueCutoff=1)
results_table<-GSEA_results@result


# 10. 弦图 -------------------------------------------------------

library(tidyverse)
library(GOplot)
library(reshape2)
library(readr)
library(RColorBrewer)

go_spf <- read.csv("/home/wangdy/RNA-seq_wl/results/go_SPF.csv", row.names = 1)

plot_table_1 <- subset(
  go_spf,
  go_spf$Description %in% c(
    "female gamete generation",
    "oocyte development",
    "ovarian follicle development",
    "oocyte maturation",
    "hormone secretion"
  )
)

plot_table_1$geneID <- toupper(gsub("/", ",", plot_table_1$geneID))

de_gf_spf <- read.csv("/home/wangdy/RNA-seq_wl/results/DE_results_GF_vs_SPF.csv", row.names = 1)
de_gf_spf$GeneID <- toupper(de_gf_spf$symbol)
de_gf_spf$log2FoldChange <- de_gf_spf$log2FoldChange * (-1)

keep_genes <- toupper(c(
  "OOG1", "CCNB1", "CCNB2", "BRCA2",
  "CYP17A1", "FSHR"
))

top_n_per_term <- 10

go_long <- plot_table_1 %>%
  transmute(
    Description,
    gene = strsplit(geneID, ",")
  ) %>%
  unnest(gene) %>%
  mutate(gene = str_trim(gene)) %>%
  filter(gene != "")


go_long2 <- merge(go_long,de_gf_spf[,c("GeneID","log2FoldChange")],by.x="gene",by.y="GeneID")


go_selected <- go_long2 %>%
  group_by(Description) %>%
  group_modify(~{
    df <- .x

    
    keep_in_term <- df %>%
      filter(gene %in% keep_genes) %>%
      arrange(desc(log2FoldChange))

    keep_in_term <- keep_in_term %>%
      distinct(gene, .keep_all = TRUE)

    n_keep <- nrow(keep_in_term)
    n_rest <- max(top_n_per_term - n_keep, 0)

    rest <- df %>%
      filter(!(gene %in% keep_in_term$gene)) %>%
      arrange(desc(log2FoldChange)) %>%
      distinct(gene, .keep_all = TRUE) %>%
      slice_head(n = n_rest)

    bind_rows(keep_in_term, rest)
  }) %>%
  ungroup()


plot_table_1 <- go_selected %>%
  group_by(Description) %>%
  summarise(geneID = paste(unique(gene), collapse = ","), .groups = "drop") %>%
  right_join(plot_table_1, by = "Description") 


gene_list <- unique(go_selected$gene)

plot_table_2 <- de_gf_spf %>%
  filter(GeneID %in% gene_list) %>%
  dplyr::select(GeneID, log2FoldChange) %>%
  distinct(GeneID, .keep_all = TRUE)

rownames(plot_table_2) <- plot_table_2$GeneID


write_excel_csv(plot_table_1, "/home/wangdy/RNA-seq_wl/results/F3_F10_goplot_table1.csv")
write_excel_csv(plot_table_2, "/home/wangdy/RNA-seq_wl/results/F3_F10_goplot_table2.csv")


plot_table_1_sub <- plot_table_1[, c(1, 2)]  
plot_table <- do.call(rbind,
                      apply(plot_table_1_sub, 1, function(x){
                        data.frame(go = x[1],
                                   gene = strsplit(x[2], ',')[[1]])
                      }))

tmp2 <- dcast(plot_table, go ~ gene)
tmp2[is.na(tmp2)] <- 0
rownames(tmp2) <- tmp2[, 1]
tmp2 <- tmp2[, -1]
tmp2 <- t(tmp2)
tmp2[tmp2 != 0] <- 1
tmp2 <- as.data.frame(tmp2)


tmp2$logFC <- plot_table_2[rownames(tmp2), "log2FoldChange"]

cg <- rownames(tmp2) %>% str_to_title()
tmp2 <- apply(tmp2, 2, as.numeric)
rownames(tmp2) <- cg

GOChord(
  tmp2,
  title = "DE Genes related to ovarian function",
  space = 0.02,
  gene.order = 'logFC',
  gene.space = 0.22,
  gene.size = 4,
  lfc.col = c('firebrick3', 'white'),
  ribbon.col = brewer.pal(n = length(plot_table_1_sub$Description), "Set3")
)

ggsave("/home/wangdy/RNA-seq_wl/plots/004_DE_pathway_GFvsSPF.pdf", width = 8, height = 9)


































