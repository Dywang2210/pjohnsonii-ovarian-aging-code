

# 1. 读文件 ------------------------------------------------------------------

count<-read.table("/home/lish/ddg_adult/result/ourdata/mouse12/count.txt",header=TRUE,row.names = 1)[,6:11]
colnames(count)=paste(unlist(lapply(strsplit(colnames(count),"[.]"),"[[",9)),unlist(lapply(strsplit(colnames(count),"[.]"),"[[",10)),sep = "-")

meta_info<-data.frame(sample_id=colnames(count),
                      group=unlist(lapply(strsplit(colnames(count),"[-]"),"[[",1)),
                      row.names = colnames(count))

# 去除所有count为0的基因

count<-count[apply(count,1,sum)>0,]

# 2. 标准化 ------------------------------------------------------------------

library(DESeq2)

#构建dds

dds<-DESeqDataSetFromMatrix(countData = count,colData = meta_info,design = ~ group)
vst<-vst(dds)
rlog<-rlog(dds)

#PCA
library(ggplot2)
plotPCA(rlog,intgroup=c("group"))
plotPCA(vst,intgroup=c("group"))+theme_bw()+
  guides(color=guide_legend(title = "Group"))+
  #guides(shape=guide_legend(title = "Age"))+
  scale_color_manual(values=c("F3"="#9F1326","F10"="#0072C1"),
                     label = c("GF-3M","GF-10M"))+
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
  ggtitle('PCA - GF-3M vs GF-10M')
ggsave("/home/wangdy/RNA-seq_wl/plots/001_F3_F10_pca.pdf",width = 4.5,height = 3.2)


#标准化

dds_main = DESeq(dds)
normalized_counts<-counts(dds_main,normalized=T)
normalized_mean_counts = t(apply(normalized_counts,1,function(a){tapply(a,meta_info$group,mean)}))
#write.table(normalized_counts,"/home/wangdy/RNA-seq_wl/results/normalized_counts_F3_vs_F10")


# 2. 差异分析 -----------------------------------------------------------------

res<-as.data.frame(results(dds_main,contrast=c("group","F10","F3"),cooksCutoff = FALSE))
res<-cbind(res,normalized_mean_counts[rownames(res),c("F3","F10")])
res$group<-ifelse(res$padj<0.05,ifelse(res$log2FoldChange>0,"F10","F3"),"No-sig")
table(res$group)

  #  F10     F3 No-sig 
  #  177     45  17924 

gene_name<-read.table("/home/wangdy/RNA-seq_wl/data/gene_name.txt",sep = "\t",col.names = c("Ensembl","symbol"))
res$ensembl_id=rownames(res)
res<-merge(res,gene_name,by.x="ensembl_id",by.y="Ensembl",all.x=TRUE)
write.csv(res,"/home/wangdy/RNA-seq_wl/results/DE_results_F3_vs_F10.csv")

#火山图
deg<-read.csv("/home/wangdy/RNA-seq_wl/results/DE_results_F3_vs_F10.csv",row.names = 1)
deg$group[is.na(deg$group)==TRUE]<-"No-sig"
deg$group<-factor(deg$group,levels = c("F3","F10","No-sig"))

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
                     values = c('F3'="#0072C1",
                                'No-sig'='grey',
                                'F10'="#9F1326"),
                     # legend labels
                     label = c('F3'='GF-3M (num=177)',
                               'No-sig'='No-sig',
                               'F10'='GF-10M (num=45)')) +
  # 阈值分割线
  geom_hline(yintercept = -log10(0.05),lty = 'dashed',size = 0.8) +
  geom_vline(xintercept = 0,lty = 'dashed',size = 0.8) +
  ggtitle('Ovary - GF-3M vs GF-10M')
ggsave("/home/wangdy/RNA-seq_wl/plots/F3_F10/000_diff_vocano_F3_F10.pdf",width = 8,height = 6)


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

F3<-subset(res,res$group=="F3")[,"ensembl_id"]
enrich_F3<-enrich_go_kegg(F3)
F10<-subset(res,res$group=="F10")[,"ensembl_id"]
enrich_F10<-enrich_go_kegg(F10)

go_F3<-enrich_F3$ego_all
go_F10<-enrich_F10$ego_all
kegg_F3<-subset(enrich_F3$kegg,enrich_F3$kegg$pvalue<0.05)
kegg_F10<-subset(enrich_F10$kegg,enrich_F10$kegg$pvalue<0.05)

save(enrich_F3,enrich_F10,file="/home/wangdy/RNA-seq_wl/data/GF-FMT-F3vsF10_Ovary_enrich.RData")

write.csv(go_F3,"/home/wangdy/RNA-seq_wl/results/go_F3.csv")
write.csv(go_F10,"/home/wangdy/RNA-seq_wl/results/go_F10.csv")
write.csv(kegg_F3,"/home/wangdy/RNA-seq_wl/results/kegg_F3.csv")
write.csv(kegg_F10,"/home/wangdy/RNA-seq_wl/results/kegg_F10.csv")

#GSEA

res_stat<-data.frame(gene_id=res$ensembl_id,stat=res$stat)

gsea_kegg_analysis<-function(stat_table){
  id_trans<-bitr(stat_table$gene_id,fromType ="ENSEMBL", toType = c("ENTREZID"), OrgDb = org.Mm.eg.db)
  id_trans2<-bitr_kegg(id_trans$ENTREZID,fromType = "ncbi-geneid",toType = "kegg",organism = "mmu")
  id_trans<-merge(id_trans,id_trans2,by.x="ENTREZID",by.y="ncbi-geneid")
  trans_stat<-merge(id_trans,stat_table,by.x="ENSEMBL",by.y="gene_id")
  genelist<-trans_stat$stat
  names(genelist)=trans_stat$kegg
  genelist<-sort(genelist,decreasing = TRUE)
  mmu_gsekegg<-gseKEGG(geneList = genelist,
                        organism = "mmu",
                        keyType = "kegg",
                        pvalueCutoff = 1,
                        pAdjustMethod = "BH",
                        nPerm=10000)
  result<-mmu_gsekegg
  return(result)
}

gsea<-gsea_kegg_analysis(res_stat)
result<-subset(gsea@result,abs(gsea@result$NES)>1&gsea@result$pvalue<0.05)
result$Group=ifelse(result$NES>0,"F10","F3")
write.csv(result,"/home/wangdy/RNA-seq_wl/results/gsea_F3_vs_F10.csv")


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
  "/home/wangdy/RNA-seq_wl/plots/F3_F10/004_GSEA_cytokine_cytokine.pdf",
  p_cyt2,
  width = 6.5,
  height = 4
)

ggsave(
  "/home/wangdy/RNA-seq_wl/plots/F3_F10/004_GSEA_cytokine_nfkappab.pdf",
  p_nfk2,
  width = 6.5,
  height = 4
)

# 绘制热图

# 绘制热图

library(dplyr)
library(stringr)
library(pheatmap)
library(org.Mm.eg.db)
library(AnnotationDbi)

# 确保 meta_info 的行顺序与矩阵列一致
stopifnot(all(colnames(normalized_counts) %in% meta_info$sample_id))

meta_info <- meta_info %>%
  mutate(group = factor(group, levels = c("F3","F10"), labels = c("GF-OY","GF-OA"))) %>%
  arrange(group)

# 按 meta_info 排序矩阵列
mat <- normalized_counts[, meta_info$sample_id, drop = FALSE]

# 顶部分组条
ann_col <- data.frame(Group = meta_info$group)
rownames(ann_col) <- meta_info$sample_id
ann_col$Group <- factor(ann_col$Group, levels = c("GF-OY","GF-OA"))  # 固定顺序

# 分组颜色（新增）
ann_colors <- list(
  Group = c(
    "GF-OY" = "#7184BB",
    "GF-OA" = "#E27C94"
  )
)

get_leading_symbols_from_gsea <- function(gsea_obj, pathway_id, top_n = 25){
  rr <- gsea_obj@result
  hit <- rr[rr$ID == pathway_id, , drop = FALSE]
  if(nrow(hit) == 0) stop("Pathway ID not found: ", pathway_id)

  # core_enrichment: "mmu:12345/mmu:67890/..."
  kegg_ids <- unlist(strsplit(hit$core_enrichment[1], "/"))
  entrez <- gsub("^mmu:", "", kegg_ids)

  map <- AnnotationDbi::select(
    org.Mm.eg.db,
    keys = entrez,
    keytype = "ENTREZID",
    columns = c("SYMBOL")
  ) %>%
    distinct(ENTREZID, SYMBOL) %>%
    filter(!is.na(SYMBOL))

  unique(map$SYMBOL)[1:min(top_n, length(unique(map$SYMBOL)))]
}

ens <- rownames(mat)

ens2sym <- AnnotationDbi::select(
  org.Mm.eg.db,
  keys = ens,
  keytype = "ENSEMBL",
  columns = c("ENSEMBL","SYMBOL")
) %>%
  distinct(ENSEMBL, SYMBOL) %>%
  filter(!is.na(SYMBOL))

# 只保留能映射到 SYMBOL 的行
mat_sym <- mat[ens2sym$ENSEMBL, , drop = FALSE]
rownames(mat_sym) <- ens2sym$SYMBOL

mat_sym <- rowsum(mat_sym, group = rownames(mat_sym)) / as.vector(table(rownames(mat_sym)))

plot_heatmap_z <- function(mat_symbol, genes_symbol, ann_col, ann_colors,
                           title = "", cluster_cols = FALSE,
                           file = NULL, width = 4.8, height = 4.2){

  genes_use <- intersect(genes_symbol, rownames(mat_symbol))
  if(length(genes_use) < 5) stop("Too few genes found in matrix after mapping. Found: ", length(genes_use))

  hm <- mat_symbol[genes_use, , drop = FALSE]

  # 行Z-score
  hm_z <- t(scale(t(hm)))
  hm_z[is.na(hm_z)] <- 0

  # 固定色标 -2~2（像示例图）
  breaks <- seq(-2, 2, length.out = 101)
  cols <- colorRampPalette(c("#2166AC", "white", "#B2182B"))(100)

  p <- pheatmap(
    hm_z,
    cluster_rows = TRUE,
    cluster_cols = cluster_cols,
    annotation_col = ann_col,
    annotation_colors = ann_colors,   # 新增：应用分组颜色
    show_colnames = FALSE,
    fontsize_row = 10,
    border_color = NA,
    color = cols,
    breaks = breaks,
    main = title
  )

  if(!is.null(file)){
    pdf(file, width = width, height = height)
    print(p)
    dev.off()
  }

  invisible(p)
}

genes_cyt <- get_leading_symbols_from_gsea(gsea, id_cyt, top_n = 15)
genes_nfk <- get_leading_symbols_from_gsea(gsea, id_nfk, top_n = 15)

# Cytokine 热图
heatmap_cyt<-plot_heatmap_z(
  mat_symbol = mat_sym,
  genes_symbol = genes_cyt,
  ann_col = ann_col,
  ann_colors = ann_colors,
  title = "Cytokine–cytokine receptor interaction (leading-edge genes)",
  cluster_cols = FALSE,
  file = "/home/wangdy/RNA-seq_wl/plots/Heatmap_cytokine_leadingedge.pdf",
  width = 5.2,
  height = 4.6
)

ggsave("/home/wangdy/RNA-seq_wl/plots/F3_F10/004_heatmap_cytokine_cytokine.pdf",heatmap_cyt,width = 6.5,height = 3)

# NF-κB 热图
heatmap_nfk<-plot_heatmap_z(
  mat_symbol = mat_sym,
  genes_symbol = genes_nfk,
  ann_col = ann_col,
  ann_colors = ann_colors,
  title = "NF-κB signaling pathway (leading-edge genes)",
  cluster_cols = FALSE,
  file = "/home/wangdy/RNA-seq_wl/plots/Heatmap_NFkB_leadingedge.pdf",
  width = 5.2,
  height = 4.6
)

ggsave("/home/wangdy/RNA-seq_wl/plots/F3_F10/004_heatmap_nfkappab.pdf",heatmap_nfk,width = 6.5,height = 3)




#通路富集图

go_F3<-read.csv("/home/wangdy/RNA-seq_wl/results/go_F3.csv",row.names = 1)
go_F10<-read.csv("/home/wangdy/RNA-seq_wl/results/go_F10.csv",row.names = 1)
kegg_F3<-read.csv("/home/wangdy/RNA-seq_wl/results/kegg_F3.csv",row.names = 1)
kegg_F10<-read.csv("/home/wangdy/RNA-seq_wl/results/kegg_F10.csv",row.names = 1)

kegg_F3$Description<-unlist(lapply(strsplit(kegg_F3$Description," - "),"[[",1))
kegg_F10$Description<-unlist(lapply(strsplit(kegg_F10$Description," - "),"[[",1))

#kegg - F3
plot_F3<-subset(kegg_F3,kegg_F3$Description%in%c("Glycolysis / Gluconeogenesis",
                                                 "Protein digestion and absorption",
                                                 "Integrin signaling"))%>%
  mutate(Group="GF-OY")%>%
  mutate(log10p=-log10(pvalue))
  
  
plot_F10<-subset(kegg_F10,kegg_F10$Description%in%c("B cell receptor signaling pathway",
                                                    "Th1 and Th2 cell differentiation",
                                                    "Th17 cell differentiation",
                                                    "Cell adhesion molecule (CAM) interaction",
                                                    "Antigen processing and presentation",
                                                    "Phagosome"))%>%
  mutate(Group="GF-OA")%>%
  mutate(log10p=log10(pvalue))
plot_F10<-plot_F10[6:1,]

plot_FMT<-rbind(plot_F3,plot_F10)
plot_FMT$Description=factor(plot_FMT$Description,levels = plot_FMT$Description[9:1])
plot_FMT$gene_ratio<-as.numeric(unlist(lapply(strsplit(plot_FMT$GeneRatio,"/"),"[[",1)))/as.numeric(unlist(lapply(strsplit(plot_FMT$GeneRatio,"/"),"[[",2)))
plot_FMT$Group<-factor(plot_FMT$Group,levels = c("GF-OY","GF-OA"),labels = c("GF-OY","GF-OA"))

library(ggplot2)
ggplot(plot_FMT,aes(y=Description,x=Group))+geom_point(aes(color=-log10(pvalue)))+theme_bw()+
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
  ggtitle('Ovary - GF-OY vs GF-OA')
ggsave("/home/wangdy/RNA-seq_wl/plots/F3_F10/003_kegg_F3_F10.pdf",width = 9,height = 5)

# 5. 衰老marker -------------------------------------------------------------

library(ggsignif)
library(ggpubr)

normalized_counts_F3_F10<-read.table("/home/wangdy/RNA-seq_wl/results/normalized_counts_F3_vs_F10")

library(reshape2)

# Cdkn2a ENSMUSG00000044303
Cdkn2a<-normalized_counts_F3_F10["ENSMUSG00000044303",1:6]%>%
  melt()%>%
  mutate(Age=rep(c("F10","F3"),each=3))

Cdkn2a$Age=factor(Cdkn2a$Age,levels = c("F3","F10"),labels = c("GF-3M","GF-10M"))

your_font_size <- 2
Cdkn2a_plot<-Cdkn2a%>%
  ggplot(.,aes(x=Age,y=value,fill=Age))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('GF-3M'="#0072c1",
                               'GF-10M'="#9f1326"))+
  theme_classic()+
  xlab("")+
  ylab("Normalized counts")+
  ggtitle("Cdkn2a")+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text = element_text(color = 'black',size=25,face = "bold"),
        axis.text.x = element_text(angle = 30,hjust = 1),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")+
  geom_signif(annotations = c("**"),
              y_position = 160,
              xmin = 1,
              xmax = 2,
              tip_length = 0)
Cdkn2a_plot

ggsave("/home/wangdy/RNA-seq_wl/plots/F3_F10/002_cdkn2a_normalized_counts.pdf",width = 5,height = 5)


# Cdkn1a ENSMUSG00000023067
cdkn1a<-normalized_counts_F3_F10["ENSMUSG00000023067",1:6]%>%
  melt()%>%
  mutate(Age=rep(c("F10","F3"),each=3))

cdkn1a$Age=factor(cdkn1a$Age,levels = c("F3","F10"),labels = c("GF-3M","GF-10M"))

your_font_size <- 2
cdkn1a_plot<-cdkn1a%>%
  ggplot(.,aes(x=Age,y=value,fill=Age))+
  geom_boxplot(alpha=0.8)+
  ylim(0,2000)+
  scale_fill_manual(values = c('GF-3M'="#0072c1",
                               'GF-10M'="#9f1326"))+
  theme_classic()+
  xlab("")+
  ylab("Normalized counts")+
  ggtitle("cdkn1a")+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text = element_text(color = 'black',size=25,face = "bold"),
        axis.text.x = element_text(angle = 30,hjust = 1),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")+
  geom_signif(annotations = c("NS."),
              y_position = 1800,
              xmin = 1,
              xmax = 2,
              tip_length = 0)
cdkn1a_plot

ggsave("/home/wangdy/RNA-seq_wl/plots/F3_F10/002_cdkn1a_normalized_counts.pdf",width = 5,height = 5)




# apoe ENSMUSG00000002985
Apoe<-normalized_counts_F3_F10["ENSMUSG00000002985",1:6]%>%
  melt()%>%
  mutate(Age=rep(c("F10","F3"),each=3))

Apoe$Age=factor(Apoe$Age,levels = c("F3","F10"),labels = c("GF-3M","GF-10M"))

Apoe_plot<-Apoe%>%
  ggplot(.,aes(x=Age,y=value,fill=Age))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('GF-3M'="#0072c1",
                               'GF-10M'="#9f1326"))+
  theme_classic()+
  xlab("")+
  ylab("Normalized counts")+
  ggtitle("Apoe")+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text = element_text(color = 'black',size=25,face = "bold"),
        axis.text.x = element_text(angle = 30,hjust = 1),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")+
  geom_signif(annotations = c("***"),
              y_position = 22000,
              xmin = 1,
              xmax = 2,
              tip_length = 0)
Apoe_plot

ggsave("/home/wangdy/RNA-seq_wl/plots/F3_F10/002_Apoe_normalized_counts.pdf",width = 5,height = 5)

# col3a1 ENSMUSG00000002985
col3a1<-normalized_counts_F3_F10["ENSMUSG00000026043",1:6]%>%
  melt()%>%
  mutate(Age=rep(c("F10","F3"),each=3))

col3a1$Age=factor(col3a1$Age,levels = c("F3","F10"),labels = c("GF-3M","GF-10M"))

col3a1_plot<-col3a1%>%
  ggplot(.,aes(x=Age,y=value,fill=Age))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('GF-3M'="#0072c1",
                               'GF-10M'="#9f1326"))+
  theme_classic()+
  xlab("")+
  ylab("Normalized counts")+
  ggtitle("Col3a1")+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text = element_text(color = 'black',size=25,face = "bold"),
        axis.text.x = element_text(angle = 30,hjust = 1),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")+
  geom_signif(annotations = c("***"),
              y_position = 23000,
              xmin = 1,
              xmax = 2,
              tip_length = 0)
col3a1_plot

ggsave("/home/wangdy/RNA-seq_wl/plots/F3_F10/002_col3a1_normalized_counts.pdf",width = 5,height = 5)


# zp3 ENSMUSG00000004948
zp3<-normalized_counts_F3_F10["ENSMUSG00000004948",1:6]%>%
  melt()%>%
  mutate(Age=rep(c("F10","F3"),each=3))

zp3$Age=factor(zp3$Age,levels = c("F3","F10"),labels = c("GF-3M","GF-10M"))

zp3_plot<-zp3%>%
  ggplot(.,aes(x=Age,y=value,fill=Age))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('GF-3M'="#0072c1",
                               'GF-10M'="#9f1326"))+
  theme_classic()+
  xlab("")+
  ylab("Normalized counts")+
  ggtitle("Zp3")+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text = element_text(color = 'black',size=25,face = "bold"),
        axis.text.x = element_text(angle = 30,hjust = 1),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")+
  geom_signif(annotations = c("**"),
              y_position = 900,
              xmin = 1,
              xmax = 2,
              tip_length = 0)
zp3_plot

ggsave("/home/wangdy/RNA-seq_wl/plots/F3_F10/002_zp3_normalized_counts.pdf",width = 5,height = 5)

# gdf9 ENSMUSG00000018238
gdf9<-normalized_counts_F3_F10["ENSMUSG00000018238",1:6]%>%
  melt()%>%
  mutate(Age=rep(c("F10","F3"),each=3))

gdf9$Age=factor(gdf9$Age,levels = c("F3","F10"),labels = c("GF-3M","GF-10M"))

gdf9_plot<-gdf9%>%
  ggplot(.,aes(x=Age,y=value,fill=Age))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('GF-3M'="#0072c1",
                               'GF-10M'="#9f1326"))+
  theme_classic()+
  xlab("")+
  ylab("Normalized counts")+
  ggtitle("Gdf9")+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text = element_text(color = 'black',size=25,face = "bold"),
        axis.text.x = element_text(angle = 30,hjust = 1),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")+
  geom_signif(annotations = c("*"),
              y_position = 1300,
              xmin = 1,
              xmax = 2,
              tip_length = 0)
gdf9_plot

ggsave("/home/wangdy/RNA-seq_wl/plots/F3_F10/002_gdf9_normalized_counts.pdf",width = 5,height = 5)


# bmp15 ENSMUSG00000023279
bmp15<-normalized_counts_F3_F10["ENSMUSG00000023279",1:6]%>%
  melt()%>%
  mutate(Age=rep(c("F10","F3"),each=3))

bmp15$Age=factor(bmp15$Age,levels = c("F3","F10"),labels = c("GF-3M","GF-10M"))

bmp15_plot<-bmp15%>%
  ggplot(.,aes(x=Age,y=value,fill=Age))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('GF-3M'="#0072c1",
                               'GF-10M'="#9f1326"))+
  theme_classic()+
  xlab("")+
  ylab("Normalized counts")+
  ggtitle("Bmp15")+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text = element_text(color = 'black',size=25,face = "bold"),
        axis.text.x = element_text(angle = 30,hjust = 1),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")+
  geom_signif(annotations = c("**"),
              y_position = 400,
              xmin = 1,
              xmax = 2,
              tip_length = 0)
bmp15_plot

ggsave("/home/wangdy/RNA-seq_wl/plots/F3_F10/002_bmp15_normalized_counts.pdf",width = 5,height = 5)



# 6.弦图（卵巢功能相关基因） --------------------------------------------------------------------

library(tidyverse)
library(GOplot)

F3_go<-read.csv("/home/wangdy/RNA-seq_wl/results/go_F3.csv",row.names = 1)
#F10_go<-read.csv("/home/wangdy/RNA-seq_wl/results/go_F10.csv",row.names = 1)
plot_table_1<-subset(F3_go,F3_go$Description%in%c("female gamete generation",
                                                  "female gonad development",
                                                  "oogenesis",
                                                  "oocyte development",
                                                  "ovulation cycle",
                                                  "ovarian follicle development"))#[,c(3,9)]


plot_table_1$geneID<-toupper(gsub("/",",",plot_table_1$geneID))

de_f3_10<-read.csv("/home/wangdy/RNA-seq_wl/results/DE_results_F3_vs_F10.csv",row.names = 1)
de_f3_10$GeneID=toupper(de_f3_10$symbol)
gene_list<-unique(unlist(strsplit(plot_table_1$geneID,",")))
plot_table_2<-subset(de_f3_10,de_f3_10$GeneID%in%gene_list)[,c("GeneID","log2FoldChange")]
plot_table_2$log2FoldChange<-plot_table_2$log2FoldChange*(-1)
rownames(plot_table_2)=plot_table_2$GeneID

write_excel_csv(plot_table_1,"/home/wangdy/RNA-seq_wl/results/F3_F10_goplot_table1.csv")
write_excel_csv(plot_table_2,"/home/wangdy/RNA-seq_wl/results/F3_F10_goplot_table2.csv")

plot_table_1<-plot_table_1[,c(3,8,9)]

plot_table<-do.call(rbind,
        apply(plot_table_1, 1,function(x){
          data.frame(go=x[1],
                     gene=strsplit(x[3],',')[[1]])}))

#整理表格
library(reshape2)
tmp2=dcast(plot_table,go~gene)
tmp2[is.na(tmp2)]=0
rownames(tmp2)=tmp2[,1]
tmp2=tmp2[,-1]
tmp2=t(tmp2)
tmp2[tmp2!=0]=1
tmp2=as.data.frame(tmp2)
tmp2$logFC=plot_table_2[rownames(tmp2),"log2FoldChange"]
cg=rownames(tmp2)
tmp2=apply(tmp2,2,as.numeric)
rownames(tmp2)=cg

#画图
GOChord(tmp2,
        title="DE Genes related to ovarian function",
        space = 0.02, 
        gene.order = 'logFC', 
        gene.space = 0.25, 
        gene.size = 3,
        lfc.col=c('firebrick3', 'firebrick3'),
        ribbon.col=brewer.pal(length(plot_table_1$Description), "Set3"))


# 7. 衰老hallmarker GSEA ----------------------------------------------------

library(readxl)


# 自定义hallmarker基因集

aging_hallmarkers_table<-read_xlsx("/home/wangdy/RNA-seq_wl/data/aging_hallmarkers/Aging_hallmarkers_GSEA.xlsx")


#代替SASP的基因集
SASP_replace<-read.csv("/home/liuhs/mouse_216/mouse/public/mouse_aging_senmayo.csv")[,c(1,2)]
SASP_replace$symbol<-toupper(SASP_replace$symbol)

# 加载DE result

DE_results<-read.csv("/home/wangdy/RNA-seq_wl/results/DE_results_F3_vs_F10.csv",row.names = 1)
DE_results$Symbol_toupp=toupper(DE_results$symbol)

DE_results<-DE_results[duplicated(DE_results$Symbol_toupp)==FALSE,]

geneList <- DE_results$log2FoldChange
names(geneList) <- DE_results$Symbol_toupp
geneList <- sort(geneList, decreasing = T)
geneList <- geneList[geneList != 0]


library(clusterProfiler)
set.seed(123456)
GSEA_results <- GSEA(geneList, TERM2GENE=aging_hallmarkers_table, verbose=FALSE, 
             minGSSize = 10, maxGSSize = 1000, pvalueCutoff=1)
results_table<-GSEA_results@result


### replace SASP
library(clusterProfiler)
set.seed(123456)
GSEA_results <- GSEA(geneList, TERM2GENE=SASP_replace, verbose=FALSE, pvalueCutoff=1)
results_table<-GSEA_results@result










