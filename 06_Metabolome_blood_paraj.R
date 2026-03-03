
setwd("~/metabolome_wl")
library(ropls)
library(tidyverse)

# 1. 数据预处理 ----------------------------------------------------------------

###数据导入###

## 代谢物浓度表
library(readxl)

knn_filter_org<-read_excel("./MWY-23-1218-04-a_2023-11-17-17-01-41/1.Data_Assess/all_group/ALL_sample_data.xlsx")
rownames(knn_filter_org)<-knn_filter_org$Index
coln<-colnames(knn_filter_org)[str_detect(colnames(knn_filter_org), "PJO|SNF|MED|NS|QC")]
knn_org<-knn_filter_org[,c("Index",coln)] %>% column_to_rownames(var = "Index")

## 样本信息
library(readxl)
sample_info <- read_excel("./MWY-23-1218-04-a_2023-11-17-17-01-41/1.Data_Assess/all_group/sample_info.xlsx")

# 2. log 转换 -------------------------------------------------------------------

c <- knn_org[,!str_detect(colnames(knn_org),pattern = "^QC")]
dim(c)
logc <- log10(c)
head(logc)
write.csv(c,"/home/wangdy/metabolome_wl/results/blood_paraj_4group/metab_c.csv")
write.csv(logc,"/home/wangdy/metabolome_wl/results/blood_paraj_4group/metab_logc.csv")

# 3. 检测到一级代谢物数量 -----------------------------------------------------------

org_mix<-read_excel("./MWY-23-1218-04-a_2023-11-17-17-01-41/1.Data_Assess/all_group/ALL_sample_data_raw.xlsx")

aa<-as.data.frame(table(org_mix$物质一级分类))
aa<-aa[order(aa$Freq),]
aa$Var1<-factor(aa$Var1,levels = aa$Var1)
aa$label_position=ifelse(aa$Freq>100,
                         aa$Freq-7,
                         ifelse(aa$Freq>9,
                                aa$Freq-5,
                                aa$Freq-2))

detected_metabolites<-ggplot2::ggplot(aa,aes(x=Freq,y=Var1)) +
  theme_classic()+
  geom_col(fill="#9BBEA9")+
  labs(x="Numbers",y="")+
  geom_text(aes(x = label_position, y = Var1,
                label = Freq),
            color = 'black')+
  theme(text = element_text(size = 18))
detected_metabolites
sum(aa$Freq)
#检测到1579种代谢物

#272种代谢物可能因cv过滤被滤掉了
unaa<-subset(org_mix,!(org_mix$Index%in%knn_filter_org$Index))

# 4. PCA样本聚类 --------------------------------------------------------------

#PCA（主成分分析）
# BiocManager::install("PCAtools")
# BiocManager::install("patchwork")
# install.packages("FactoMineR")
# install.packages("factoextra")
library(PCAtools)
library(patchwork)
library(FactoMineR)
library(factoextra)

logc<-read.csv("/home/wangdy/metabolome_wl/results/blood_paraj_4group/metab_logc.csv",row.names = 1)
meta_data<-read_excel("/home/wangdy/metabolome_wl/MWY-23-1218-04-a_2023-11-17-17-01-41/1.Data_Assess/all_group/sample_info.xlsx")

logc<-logc[,grep("PJO|NS",colnames(logc))]
colnames(logc)=gsub("[.]","-",colnames(logc))
meta_data<-meta_data[grep("PJO|NS",meta_data$Group),]

scale_logc<- t(scale(t(logc), center = T, scale = T)) 
round(sum(scale_logc[1,]),2)  ## 要看小数点，不然sum结果不是0

scale_logc<-na.omit(scale_logc)
plot(scale_logc, main="scaled data")

pca<-prcomp(t(scale_logc),center = F,scale.= F)  ## 已经对样本做标准化，不需要了
plot(pca$x, main="after PCA")
pca.sum=summary(pca)

rownames(meta_data)<-meta_data$Sample
meta_data$Label<-c(rep('P.johnsonii',8),rep("Normal Saline",8))

library(ggsci)
pdf(file="/home/wangdy/metabolome_wl/plots/blood_paraj_4group/001_pca_P_N.pdf", width = 6,height = 5)
fviz_pca_ind(pca, 
             #fill.ind=Group,
             geom.ind = "point",   ## 显示点，不显示文字
             pointshape = 20, 
             pointsize = 6,
             palette = c("#323232","#709AE199"),  
             col.ind=meta_data$Label, 
             mean.point=F, 
             addEllipses = T) + 
  theme_bw(base_size = 16,base_rect_size=2) +
  theme(panel.grid.minor = element_blank())+
  #guides(color=guide_legend(title= NULL))+
  theme(axis.title =element_text(size = 20),
        axis.text =element_text(size = 20, color = 'black'))+
  theme(axis.text.x = element_text(size = 20))+
  theme(axis.text.y = element_text(size = 20))+
  theme(plot.title = element_blank(),
        legend.title = element_blank(),
        legend.position = "top",
        legend.text = element_text(size=20))+
  theme(panel.border = element_rect(fill=NA,
                                    color="black", 
                                    size=1, 
                                    linetype="solid"))#加个边框
dev.off()


# 5. 差异分析 -----------------------------------------------------------------

######T-test检验和FC计算##########

FC_Ttests_Anal<-function(groupA,groupB,mt_df){
  Pvalue<-c(rep(0,nrow(mt_df))) 
  names(Pvalue)=rownames(mt_df)
  FC<-c(rep(0,nrow(mt_df))) 
  names(FC)=rownames(mt_df)
  
  for(i in rownames(mt_df)){
    if(sd(mt_df[i,groupA])==0&&sd(mt_df[i,groupB])==0){
      Pvalue[i] <-NA
      FC[i]<-NA
    }else{
      ## test检验
      print(i)
      y=t.test(as.numeric(mt_df[i,groupA]),as.numeric(mt_df[i,groupB]))
      Pvalue[i]<-y$p.value
      ## 下面传入的是缺失值填充完之后的矩阵c计算FC
      FC[i]<-mean(as.numeric(c[i,groupA]))/mean(as.numeric(c[i,groupB]))
    }
  }
  res=data.frame(Pvalue=Pvalue,
                 FC=FC,
                 row.names = rownames(mt_df))
  return(res)
}


##########比较1 - p.john vs normal saline ###########

###

groupA = meta_data$Sample[meta_data$Group=="PJO"]
groupB = meta_data$Sample[meta_data$Group=="NS"]

PJOvsNS <- FC_Ttests_Anal(groupA=groupA,
                          groupB =groupB,
                          mt_df = logc)

PJOvsNS$FDR=p.adjust(PJOvsNS$Pvalue, "BH")
PJOvsNS$log2FC=log2(PJOvsNS$FC)

dfPJOvsNS<-scale_logc[,grep("PJO|NS",colnames(scale_logc))]
group_PJOvsNS<-meta_data$Label[grep("PJO|NS",meta_data$Group)]%>%as.character()
oplsda_PJOvsNS<-ropls::opls(t(dfPJOvsNS),    ## 样本在行，代谢物在列
                          group_PJOvsNS, ## 分组
                          predI = 1,# OPLS设为1
                          orthoI = 1 # 正交分量数 pls=0,opls=1
                          # 当设置为NA时，执行OPLS，并使用交叉验证(最多9个正交分量)自动计算正交分量的数量。
)
vipVn_PJOvsNS<-data.frame(vip=getVipVn(oplsda_PJOvsNS))
vipVn_PJOvsNS$vip_1<-if_else(vipVn_PJOvsNS$vip>1,"T","F")
table(vipVn_PJOvsNS$vip_1)

#   F   T 
# 840 467 

PJOvsNS$vip<-vipVn_PJOvsNS[rownames(PJOvsNS),]$vip

#write.csv(PJOvsNS,"./results/blood_paraj_4group/PJOvsNS.csv")


# 7. 通路富集 -----------------------------------------------------------

#菌vs生理盐水（鼠）
PJOvsNS<-read.csv("/home/wangdy/metabolome_wl/results/blood_paraj_4group/PJOvsNS.csv")
PJOvsNS<-merge(changeid_4group,PJOvsNS,by.x="Index",by.y = "X")
diff_PJOvsNS<-PJOvsNS%>%filter(.,vip>1&Pvalue<0.05)%>%mutate(.,Group=ifelse(log2FC>0,"PJO","NS"))
#write_excel_csv(diff_PJOvsNS,"/home/wangdy/metabolome_wl/results/blood_paraj_4group/diff_PJOvsNS.csv")
table(diff_PJOvsNS$Group)
#  NS PJO 
# 145 250
PJO_metorigin_input<-subset(diff_PJOvsNS,diff_PJOvsNS$Group=="PJO")[,c("HMDB","cpd_ID","Match")]
NS_metorigin_input<-subset(diff_PJOvsNS,diff_PJOvsNS$Group=="NS")[,c("HMDB","cpd_ID","Match")]
write.csv(PJO_metorigin_input,"/home/wangdy/metabolome_wl/results/blood_paraj_4group/Metorigin/PJO_metorigin_input.csv")
write.csv(NS_metorigin_input,"/home/wangdy/metabolome_wl/results/blood_paraj_4group/Metorigin/NS_metorigin_input.csv")

# 通路富集图

## PJO vs NS

#load PJO up table
MPEA_PJO_up_Microbiota <- read.csv("/home/wangdy/metabolome_wl/results/blood_paraj_4group/Metorigin/MetOrigin_PJO/03_Function_Analysis/MPEA_Results_Microbiota.csv",row.names = 1)
MPEA_PJO_up_Host <- read.csv("/home/wangdy/metabolome_wl/results/blood_paraj_4group/Metorigin/MetOrigin_PJO/03_Function_Analysis/MPEA_Results_Host.csv",row.names = 1)
MPEA_PJO_up_Co_Metabolism <- read.csv("/home/wangdy/metabolome_wl/results/blood_paraj_4group/Metorigin/MetOrigin_PJO/03_Function_Analysis/MPEA_Results_Co-Metabolism.csv",row.names = 1)

MPEA_PJO_up_Microbiota$micro_source<-"Micro_Metabolism"
MPEA_PJO_up_Co_Metabolism$micro_source<-"Co_Metabolism"
MPEA_PJO_up_Host$micro_source<-"H_Metabolism"

MPEA_PJO<-do.call(rbind,list(MPEA_PJO_up_Microbiota,
                            MPEA_PJO_up_Co_Metabolism,
                            MPEA_PJO_up_Host))

#load NS up table
MPEA_NS_up_Microbiota <- read.csv("/home/wangdy/metabolome_wl/results/blood_paraj_4group/Metorigin/MetOrigin_NS/03_Function_Analysis/MPEA_Results_Microbiota.csv",row.names = 1)
MPEA_NS_up_Host <- read.csv("/home/wangdy/metabolome_wl/results/blood_paraj_4group/Metorigin/MetOrigin_NS/03_Function_Analysis/MPEA_Results_Host.csv",row.names = 1)
MPEA_NS_up_Co_Metabolism <- read.csv("/home/wangdy/metabolome_wl/results/blood_paraj_4group/Metorigin/MetOrigin_NS/03_Function_Analysis/MPEA_Results_Co-Metabolism.csv",row.names = 1)

MPEA_NS_up_Microbiota$micro_source<-"Micro_Metabolism"
MPEA_NS_up_Co_Metabolism$micro_source<-"Co_Metabolism"
MPEA_NS_up_Host$micro_source<-"H_Metabolism"

MPEA_NS<-do.call(rbind,list(MPEA_NS_up_Microbiota,
                           MPEA_NS_up_Co_Metabolism,
                           MPEA_NS_up_Host))

MPEA_PJO_up_diff<-subset(MPEA_PJO,MPEA_PJO$Pvalue<0.05)
MPEA_NS_up_diff<-subset(MPEA_NS,MPEA_NS$Pvalue<0.05)

MPEA_PJO_up_diff$group<-"PJO up"
MPEA_NS_up_diff$group<-"PJO down"

MPEA_PJO_up_diff<-MPEA_PJO_up_diff[order(MPEA_PJO_up_diff$Pvalue,decreasing = FALSE),]
MPEA_NS_up_diff<-MPEA_NS_up_diff[order(MPEA_NS_up_diff$Pvalue,decreasing = TRUE),]

MPEA_PJO_up_diff$neglogp=-log(MPEA_PJO_up_diff$Pvalue)
MPEA_NS_up_diff$neglogp=log(MPEA_NS_up_diff$Pvalue)

plot_table<-rbind(MPEA_PJO_up_diff,MPEA_NS_up_diff)

#共同拥有的通路
intersect(MPEA_PJO_up_diff$Name,MPEA_NS_up_diff$Name)
plot_table[c(36,38,41),"Name"]=paste(plot_table[c(36,38,41),"Name"]," ",sep = "")
plot_table[27,"Name"]=paste(" ",plot_table[27,"Name"],sep = "")

#install.packages("ggbreak")
library(ggbreak)

nrow(plot_table)
plot_table$Name<-factor(plot_table$Name,levels = unique(plot_table$Name[42:1]))
ggplot(plot_table,aes(x=neglogp,y=Name,fill=micro_source))+
  geom_col(position="stack")+
  theme_bw()+
  theme(panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        panel.border = element_blank(),
        legend.title = element_blank(),
        legend.text = element_text(size=10,face = "bold"),
        axis.text = element_text(color="black",size=10,face = "bold"),
        axis.line.x = element_line(color='black'),
        axis.ticks.y = element_blank(),
        axis.text.y = element_blank(),
        #legend.position = "top",
        plot.title = element_text(face = "bold"))+
  #coord_flip()+
  #geom_segment(aes(y=0, yend=0,x=0,xend=18.5))+
  geom_text(data = plot_table[which(plot_table$neglogp>0),],aes(x=-0.01, y=Name, label=Name),
            hjust=1, size=4)+
  geom_text(data = plot_table[which(plot_table$neglogp<0),],aes(x=0.01, y=Name, label=Name),
            hjust=0, size=4)+
  # geom_text(data = A[which(A$ratio>0),],aes(label=Padj),
  #           hjust=-0.1, size=4, color='red')+
  # geom_text(data = A[which(A$ratio<0),],aes(label=Padj),
  #           hjust=1.1, size=4, color="red")+
  scale_fill_manual(values = c(
    "Micro_Metabolism"="#4D7587",
    "H_Metabolism"="#976276",
    "Co_Metabolism"="#E1AB8D"))+
  labs(x='-log(Pvalue)', y='')+
  ggtitle(expression(bold(bolditalic('P.Johnsonii')~ "serum metabolome")))+
  scale_x_break(c(10, 18))
ggsave("/home/wangdy/metabolome_wl/results/blood_paraj_4group/Metorigin/plots/Metorigin_pathway_PJO_NS.pdf",device = "pdf",width = 15,height = 8)

#Origin百分比

Origin_pjo<-read.csv("/home/wangdy/metabolome_wl/results/blood_paraj_4group/Metorigin/MetOrigin_PJO/02_Origin_Analysis/Metabolites_Origin.csv")
Origin_ns<-read.csv("/home/wangdy/metabolome_wl/results/blood_paraj_4group/Metorigin/MetOrigin_NS/02_Origin_Analysis/Metabolites_Origin.csv")
tttt<-rbind(Origin_pjo,Origin_ns)
tttt$sample="P.johnsonii vs Normal saline"
table(tttt$Origin)

tttt[grep("Host",tttt$Origin),"Group"]="Host"
tttt[grep("Microbiota",tttt$Origin),"Group"]="Microbiota"
tttt[grep("Host; Microbiota",tttt$Origin),"Group"]="Co-Metabolism"
tttt[grep("Unknown",tttt$Origin),"Group"]="Unknown"

tttt[is.na(tttt$Group)==TRUE,"Group"]="Others"
table(tttt$Group)

tttt$Group<-factor(tttt$Group,levels = c(
  "Microbiota",
  "Co-Metabolism",
  "Host",
  "Others",
  "Unknown"))
table(tttt$Group)

origin_barplot<-ggplot2::ggplot(tttt,aes(x=sample,fill=Group)) +
  geom_bar(stat = "count",position = "fill") +
  xlab("")+ylab("% of Origin")+
  #scale_fill_manual(values  = c("#4D7587","#85AEC9","#976276","#E1AB8D","#AE6944","#C6BEB0"))+
  theme_classic()+
  theme(axis.title =element_text(size = 24,face = "bold", color = 'black'),axis.text =element_text(size = 24,face = "bold", color = 'black'))+	
  theme(axis.text.y = element_text(size = 24,face = "bold"),axis.text.x = element_blank(),	
        legend.text = element_text(size=14,face = "bold"),legend.position = "right",legend.title = element_text(size=14,face = "bold"),
        axis.line.x=element_line(size=1.2),axis.line.y=element_line(size=1.2))+
  theme(plot.title = element_text(size = 24,face = "bold"))+
  #scale_y_continuous(labels = scales::percent)+
  scale_fill_manual(name = '',
                    values = c('Microbiota'='#4D7587',
                               'Co-Metabolism'='#E1AB8D',
                               "Host"="#976276",
                               'Others'='#9FB6CD',
                               'Unknown'='gray'),
                    label = c('Microbiota'='Microbiota (num=51)',
                              'Co-Metabolism'='Co-Metabolism (num=63)',
                              "Host"="Host (num=5)",
                              'Others'='Others (num=119)',
                              'Unknown'="Unknown (num=157)"))+
  ggtitle("Origin of differential metabolites")
origin_barplot
ggsave("/home/wangdy/metabolome_wl/plots/blood_paraj_4group/005_bar_plot.pdf",device = "pdf",width = 6.5,height = 6.5)


# 9. 图 --------------------------------------------------------------------

#火山图

library(ggrepel)

PJOvsNS<-read.csv("/home/wangdy/metabolome_wl/results/blood_paraj_4group/PJOvsNS.csv")
changeid_4group<-read.csv("/home/wangdy/metabolome_wl/results/blood_paraj_4group/id_correct/changeid_final.csv")

PJOvsNS<-merge(changeid_4group,PJOvsNS,by.x="Index",by.y = "X")
PJOvsNS$Group=ifelse(PJOvsNS$vip>1&PJOvsNS$Pvalue<0.05,ifelse(PJOvsNS$log2FC>0,"PJO","NS"),"No-sig")

PJOvsNS$distance <- sqrt((PJOvsNS$log2FC)^2 + (-log10(PJOvsNS$Pvalue))^2)

# 分别选出最远的上调与下调基因
label_up <- PJOvsNS %>%
  filter(log2FC > 0) %>%
  arrange(desc(distance)) %>%
  slice(1:10)

label_down <- PJOvsNS %>%
  filter(log2FC < 0) %>%
  arrange(desc(distance)) %>%
  slice(1:10)

label_genes <- rbind(label_up, label_down)

ggplot(PJOvsNS,aes(x = log2FC,y = -log10(Pvalue))) +
  geom_point(aes(color = Group),alpha = 1) +
   geom_text_repel(
    data = label_genes,
    aes(label = Compounds),
    size = 5,
    color = "black",
    max.overlaps = 8,
    box.padding = 0.5,
    point.padding = 0.5,
    force = 5,
    force_pull = 0.1,
    segment.color = "grey80",
    # nudge_x = ifelse(label_genes$log2FC > 0, 0.5, -0.5),  # 控制偏移方向
    # hjust = ifelse(label_genes$log2FC > 0, 0, 0.5)          # 右侧左对齐，左侧右对齐
  )+
  xlim(c(-3,3))+
  xlab("log2FoldChange")+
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
                     values = c('PJO'="#709AE199",
                                'No-sig'='grey',
                                'NS'="#323232"),
                     limits = c("PJO","No-sig","NS"),
                     # legend labels
                     label = c('PJO'='Upregulated:250',
                               'No-sig'='No-sig:912',
                               'NS'='Downregulated:145')) +
  # 阈值分割线
  geom_hline(yintercept = -log10(0.05),lty = 'dashed',size = 0.8) +
  geom_vline(xintercept = 0,lty = 'dashed',size = 0.8) +
  ggtitle(expression(bold(bolditalic('P.Johnsonii')~ "vs Normal Saline")))+
  theme(plot.title = element_text(face = "bold"))
ggsave("/home/wangdy/metabolome_wl/plots/blood_paraj_4group/002_diff_vocano_P_N.pdf",width = 9,height = 9)

#代谢物种类堆积柱状图

library(tidyverse)

metab_type_abundance<-apply(knn_filter_org[,grep("PJO|NS",colnames(knn_filter_org))], 2, function(x){tapply(x, knn_filter_org$`Class I`, sum)})
metadata<-data.frame(sample_id=colnames(metab_type_abundance),
                     group=rep(c("P.Johnsonii","Normal Saline"),each=8))
metab_abundance_mean<-apply(metab_type_abundance,1,function(x){tapply(x,metadata$group,mean)}) %>% t() %>% as.data.frame()
metab_type_abundance$sum=apply(metab_type_abundance, 1, sum)
metab_type_abundance<-metab_type_abundance[order(metab_type_abundance$sum,decreasing = T),]

metab_mean_prop<-metab_abundance_mean
metab_mean_prop$`Normal Saline`=metab_mean_prop$`Normal Saline`/sum(metab_mean_prop$`Normal Saline`)
metab_mean_prop$P.Johnsonii=metab_mean_prop$P.Johnsonii/sum(metab_mean_prop$P.Johnsonii)
metab_mean_prop<-metab_mean_prop[rownames(metab_type_abundance),]

top10<-metab_mean_prop[c(1:6,8:11),]
others<-apply(metab_mean_prop[!rownames(metab_mean_prop)%in%rownames(top10),],2,sum)%>%as.data.frame(.)
colnames(others) <- "Others"
mat<-rbind(top10,t(others))
mat<-mat%>%rownames_to_column(var = "Class") %>% gather(key = "Group",value = "value", -"Class")
mat$Class <- factor(mat$Class,levels = unique(mat$Class))
mat$Group <- factor(mat$Group,levels=c("P.Johnsonii","Normal Saline"))
abundance_stacked_bar1<-ggplot2::ggplot(mat) +
  geom_bar(aes(x = Group,y=value,fill = Class),stat = "identity",position = "fill",colour= 'black',width = 0.5) +
  scale_fill_manual(values  = c("#6686c6","#a0c1db","gray","#E65F92","#c77364","#ce8f5c",
                                "#7bac80","#75a5c0","#b5181a","#b72d9e",
                                "#e4cccb","#f6f0eb","#e8c755","#d5d456","#cfe74f","#39cf40",
                                "#3e6926","#0a0883","#49ddd0","#e0f8f7",
                                "#651d91","#9d3eaf","#b9a3d0","#5b5a5b","#8f8f8f"))+
  theme_classic()+
  theme(plot.title = element_text(hjust = 0.5))+
  guides(color=guide_legend(title = NULL))+
  scale_y_continuous(expand = c(0,0))+
  theme(axis.title =element_text(size = 15,face = "bold",color = "black"),
        axis.line = element_line(size =1.2),
        axis.text = element_text(size = 14,face = "bold",color = "black"),
        axis.text.x = element_text(angle = 0),
        legend.text = element_text(size=10,face = "bold",color = "black"),
        legend.position = "right",
        legend.title = element_blank(),
        plot.margin = margin(t = 1,  # 顶部边缘距离
                            r = 1,  # 右边边缘距离
                            b = 1,  # 底部边缘距离
                            l = 1,  # 左边边缘距离
                            unit = "cm"))+
  xlab("")+ylab("% of Class")+guides(fill = guide_legend( ncol = 1, byrow = TRUE))
abundance_stacked_bar1

ggsave("/home/wangdy/metabolome_wl/plots/blood_paraj_4group/003_stackbar_P_N.pdf",width = 8,height = 6)

#差异代谢物种类

PJOvsNS<-read.csv("/home/wangdy/metabolome_wl/results/blood_paraj_4group/PJOvsNS.csv")
changeid_4group<-read.csv("/home/wangdy/metabolome_wl/results/blood_paraj_4group/id_correct/changeid_final.csv")

PJOvsNS<-merge(changeid_4group,PJOvsNS,by.x="Index",by.y = "X")
PJOvsNS$Group=ifelse(PJOvsNS$vip>1&PJOvsNS$Pvalue<0.05,ifelse(PJOvsNS$log2FC>0,"PJO","NS"),"No-sig")

diff_PJOvsNS<-subset(PJOvsNS,PJOvsNS$Group!="No-sig")

diff_class<-as.data.frame(table(diff_PJOvsNS$Class.I))
diff_class<-diff_class[order(diff_class$Freq,decreasing = FALSE),]


diff_class$Var1<-factor(diff_class$Var1,levels = diff_class$Var1)
diff_class$label_position=ifelse(diff_class$Freq>50,
                         diff_class$Freq-7,
                         ifelse(diff_class$Freq>10,
                                diff_class$Freq-5,
                                diff_class$Freq+2))

diff_metabolites<-ggplot2::ggplot(diff_class,aes(x=Freq,y=Var1)) +
  theme_classic()+
  geom_col(fill="#CDBA96")+
  scale_x_continuous(expand = c(0,0))+
  labs(x="Numbers",y="")+
  geom_text(aes(x = label_position, y = Var1,
                label = Freq),
            color = 'black',family="Arial",size=3)+
  theme(text = element_text(size = 18))+
  ggtitle("Differential metabolite count")+
  theme(axis.title = element_text(
                        family = "Arial",##坐标轴标签字体
                        #face='bold', ##字体外形（粗斜体等）
                        size=10, ##字体大小
                        lineheight = 1,
                        color = "black"),##标签行间距的倍数
        axis.text = element_text(
                        family = "Arial",##字体
                        #face="bold", ##字体外形（粗斜体等）
                        color="black",
                        size=10),
        plot.title = element_text(family = "Arial",##字体
                                  size=15))

diff_metabolites

ggsave("/home/wangdy/metabolome_wl/plots/blood_paraj_4group/003_diff_metab_class.pdf",width = 8,height = 6)


# 11. 点图 ------------------------------------------------------------------

#paraj arg通路

#load abundance数据

paraj_logc<-read.csv("/home/wangdy/metabolome_wl/results/blood_paraj_4group/metab_logc.csv",row.names = 1)
id_change<-read.csv("/home/wangdy/metabolome_wl/results/blood_paraj_4group/id_correct/changeid_final.csv")
#取代谢物L-Glutamic acid; Oxoglutaric acid; L-Arginine; Citrulline; L-Glutamine; N-Acetyl-L-glutamic acid; Ornithine
arg_metab<-subset(id_change,id_change$Match%in%c("L-Glutamic acid","Oxoglutaric acid","L-Arginine","Citrulline","L-Glutamine","N-Acetylglutamic acid","Ornithine"))
dotplot_logc<-paraj_logc[arg_metab$Index,grep("PJO|NS",colnames(paraj_logc))]
dotplot_logc$metab=arg_metab$Compounds
dotplot_logc<-melt(dotplot_logc)
dotplot_logc[grep("PJO",dotplot_logc$variable),"Group"]="P.johnsonii"
dotplot_logc[grep("NS",dotplot_logc$variable),"Group"]="Normal Saline"

supp.labs <- c("L-Glutamic Acid",paste(expression(alpha),"Ketoglutaric Acid",sep = "-"),"L-Arginine","L-Citrulline","L-Glutamine","N-Acetyl-L-Glutamic Acid","L-Ornithine") # 这个是我们希望展示出来的标签名
names(supp.labs) <- arg_metab$Compounds # 这个是我们希望隐藏的标签名

library(ggpubr)
ggplot(dotplot_logc,aes(x=Group,y=value,color=Group))+
  geom_beeswarm(alpha=0.5)+
  # stat_summary(fun.data="mean_sdl", fun.args = list(mult=1),
  #                geom="errorbar", color="black", width=0.3) +
  # stat_summary(fun.y=mean, geom="point", color="black")+
  geom_boxplot(fill=NA,width=0.5)+
  facet_grid(.~metab, scales = "free_y",labeller = labeller(metab = supp.labs))+
  stat_compare_means(label="p.signif",method = "t.test",label.x.npc = "middle")+
  theme_bw()+
  ylab("Abundance")+
  xlab("")+
  scale_colour_discrete(
    breaks = c("Normal Saline","P.johnsonii"),
    labels = c("Normal Saline",expression(bold(bolditalic('P.Johnsonii')))))+
  scale_color_manual(values=c("#9BCD9B","#709AE199"))+
  theme(axis.text.x = element_blank(),
        legend.position = "top",
        legend.text = element_text(size=12,face = "bold"),
        legend.title = element_text(size=12,face = "bold"),
        axis.title.y   = element_text(color = 'black',size=12,face = "bold"),
        strip.text = element_text(size=10,face = "bold"))
ggsave("/home/wangdy/metabolome_wl/plots/blood_paraj_4group/004_arg_metab.pdf",width = 15,height = 4)

# 14. 差异代谢物列表 -------------------------------------------------------------

diff_PJOvsNS<-read.csv("/home/wangdy/metabolome_wl/results/blood_paraj_4group/diff_PJOvsNS.csv")
pjo_metab<-subset(diff_PJOvsNS,diff_PJOvsNS$Group=="PJO")

pjo_origin<-read.csv("/home/wangdy/metabolome_wl/results/blood_paraj_4group/Metorigin/MetOrigin_PJO/02_Origin_Analysis/Metabolites_Origin.csv")
pjo_origin<-pjo_origin[grep("Metabolite",pjo_origin$Name,invert = TRUE),]
pjo_origin<-subset(pjo_origin,pjo_origin$HMDBID%in%pjo_metab$HMDB)
hmdb_origin<-pjo_origin[,c("HMDBID","Origin")]
pjo_metab<-merge(pjo_metab,hmdb_origin,by.x="HMDB",by.y="HMDBID",all.x = TRUE)
pjo_metab<-distinct(pjo_metab)

#读上清代谢表
library(readxl)
saline<-read_xlsx("/home/wangdy/metabolome_wl/MWY-23-1218-02-a_2023-09-05-08-41-24/1.Data_Assess/all_group/ALL_sample_data.xlsx")
intersect_compounds<-intersect(saline$Compounds,pjo_metab$Compounds)
rownames(pjo_metab)=pjo_metab$Compounds
pjo_metab[intersect_compounds,"Supernatant"]="Yes"

#读上清培养基代谢
diff_SQ_Y<-read.csv("/home/wangdy/metabolome_wl/results/medium_supernatant_6sample/diff_SQ_Y_metab.csv")
intersect_SQ_Y<-intersect(diff_SQ_Y$Compounds,pjo_metab$Compounds)
pjo_metab[intersect_SQ_Y,"SQ_Y"]="Yes"

#衰老过程中下调
diff_blood_3m_10m<-read.csv("/home/wangdy/metabolome_wl/results/diffsig_metabolistes_month3_vs_10.csv")[,c("Index","type")]
blood_3m_10m<-read_xlsx("/home/wangdy/metabolome_wl/MWY-22-2157-07-a_2023-01-18-15-46-59/1.Data_Assess/all_group/ALL_sample_data.xlsx")
diff_blood_3m_10m<-merge(blood_3m_10m[,c("Index","Compounds","物质","cpd_ID","HMDB")],diff_blood_3m_10m,by="Index")

m3_blood_intersect<-intersect(diff_blood_3m_10m$Compounds[diff_blood_3m_10m$type=="month3"],pjo_metab$Compounds)
m10_blood_intersct<-intersect(diff_blood_3m_10m$Compounds[diff_blood_3m_10m$type=="month10"],pjo_metab$Compounds)
pjo_metab[m3_blood_intersect,"aging_serum"]="aging_down"
pjo_metab[m10_blood_intersct,"aging_serum"]="aging_up"

#FMT过程
diff_fmt<-read.csv("/home/wangdy/metabolome_wl/results/FMT_diffsig_F3vs10.csv")[c("X","type")]
blood_fmt<-read_xlsx("/home/wangdy/metabolome_wl/MWY-22-2157-07-a_2023-01-18-15-46-59/1.Data_Assess/all_group/ALL_sample_data.xlsx")
diff_fmt<-merge(blood_fmt[,c("Index","Compounds","物质","cpd_ID","HMDB")],diff_fmt,by.x="Index",by.y="X")

f3_blood_intersect<-intersect(diff_fmt$Compounds[diff_fmt$type=="F3"],pjo_metab$Compounds)
f10_blood_intersct<-intersect(diff_fmt$Compounds[diff_fmt$type=="F10"],pjo_metab$Compounds)
pjo_metab[f3_blood_intersect,"FMT_serum"]="FMT-3m"
pjo_metab[f10_blood_intersct,"FMT_serum"]="FMT-10m"
pjo_metab$p.johnsonii_serum="Yes"
a<-subset(pjo_metab,is.na(pjo_metab$Supernatant)==FALSE|is.na(pjo_metab$SQ_Y)==FALSE|
            is.na(pjo_metab$aging_serum)==FALSE|is.na(pjo_metab$FMT_serum)==FALSE)
write_excel_csv(pjo_metab,"/home/wangdy/metabolome_wl/results/integrate_files/candidate_metab_list_01.csv")


#3-(3-Hydroxyphenyl)Propionate Acid

metab_3hppa<-melt(c["MEDN0406",])
metab_3hppa$Group=rep(c("P.johnsonii","Normal Saline"),each=8)

ggplot(metab_3hppa,aes(x=Group,y=log2(value),fill=Group))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('P.johnsonii'="#709AE199",
                               'Normal Saline'="#323232"))+
  theme_bw()+
  xlab("")+
  ylab("log2(Relative Abundance)")+
  ggtitle("3-(3-Hydroxyphenyl)Propionate Acid")+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text.y = element_text(color = 'black',size=25, face = "bold"),
        axis.text.x = element_text(color = 'black',size=25, face = "bold", angle = 45, hjust = 1),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")+
  geom_signif(annotations = c("***"),
              y_position = 20,
              xmin = 1,
              xmax = 2,
              textsize = 5,
              tip_length = 0)+
  ylim(c(5,21))
ggsave("/home/wangdy/metabolome_wl/plots/blood_paraj_4group/004_3hppa.pdf",width = 7,height = 7)


#L-Citrulline

metab_Citrulline<-melt(c["MEDN0010",])
metab_Citrulline$Group=rep(c("P.johnsonii","Normal Saline"),each=8)

ggplot(metab_Citrulline,aes(x=Group,y=log2(value),fill=Group))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('P.johnsonii'="#709AE199",
                               'Normal Saline'="#323232"))+
  theme_bw()+
  xlab("")+
  ylab("log2(Relative Abundance)")+
  ggtitle("L-Citrulline")+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text.y = element_text(color = 'black',size=25, face = "bold"),
        axis.text.x = element_text(color = 'black',size=25, face = "bold", angle = 45, hjust = 1),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")+
  geom_signif(annotations = c("***"),
              y_position = 25.5,
              xmin = 1,
              xmax = 2,
              textsize = 5,
              tip_length = 0)+
  ylim(c(20,26))
ggsave("/home/wangdy/metabolome_wl/plots/blood_paraj_4group/004_Citrulline.pdf",width = 7,height = 7)


#L-Arginine

metab_Arginine<-melt(c["MEDN0007",])
metab_Arginine$Group=rep(c("P.johnsonii","Normal Saline"),each=8)

ggplot(metab_Arginine,aes(x=Group,y=log2(value),fill=Group))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('P.johnsonii'="#709AE199",
                               'Normal Saline'="#323232"))+
  theme_bw()+
  xlab("")+
  ylab("log2(Relative Abundance)")+
  ggtitle("L-Arginine")+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text.y = element_text(color = 'black',size=25, face = "bold"),
        axis.text.x = element_text(color = 'black',size=25, face = "bold", angle = 45, hjust = 1),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")+
  geom_signif(annotations = c("***"),
              y_position = 22,
              xmin = 1,
              xmax = 2,
              textsize = 5,
              tip_length = 0)+
  ylim(c(18,22.5))
ggsave("/home/wangdy/metabolome_wl/plots/blood_paraj_4group/004_Arginine.pdf",width = 7,height = 7)

#大黄酸

metab_Emodic_acid<-melt(c["MW0169109",])
metab_Emodic_acid$Group=rep(c("P.johnsonii","Normal Saline"),each=8)

ggplot(metab_Emodic_acid,aes(x=Group,y=log2(value),fill=Group))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('P.johnsonii'="#709AE199",
                               'Normal Saline'="#323232"))+
  theme_bw()+
  xlab("")+
  ylab("log2(Relative Abundance)")+
  ggtitle("Emodic acid")+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text.y = element_text(color = 'black',size=25, face = "bold"),
        axis.text.x = element_text(color = 'black',size=25, face = "bold", angle = 45, hjust = 1),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")+
  geom_signif(annotations = c("**"),
              y_position = 18,
              xmin = 1,
              xmax = 2,
              textsize = 5,
              tip_length = 0)+
  ylim(c(10,18.5))
ggsave("/home/wangdy/metabolome_wl/plots/blood_paraj_4group/004_Emodic_acid.pdf",width = 7,height = 7)

# 17. 差异代谢物来源 ------------------------------------------------------------


pjo_origin<-read.csv("/home/wangdy/metabolome_wl/results/blood_paraj_4group/Metorigin/MetOrigin_PJO/02_Origin_Analysis/Metabolites_Origin.csv")
ns_origin<-read.csv("/home/wangdy/metabolome_wl/results/blood_paraj_4group/Metorigin/MetOrigin_NS/02_Origin_Analysis/Metabolites_Origin.csv")

pjo_origin<-subset(pjo_origin, is.na(pjo_origin$Links)==FALSE)
ns_origin<-subset(ns_origin, is.na(ns_origin$Links)==FALSE)

pjo_origin$Group="P"
ns_origin$Group="N"

diff_oringin<-rbind(pjo_origin,ns_origin)

tttt<-unique(diff_oringin[,c(1,2,5)])

tttt$Origin[grep("Host; Microbiota",tttt$Origin)]="Co-Metabolism"
tttt$Origin[grep("Host",tttt$Origin)]="Host"
tttt$Origin[grep("Microbiota",tttt$Origin)]="Microbiota"
tttt$Origin[grep("Drug|Food related|Environment",tttt$Origin)]="Others"

library(dplyr)

origin_df <- tttt %>%
  count(Origin) %>%
  mutate(
    prop = n / sum(n),
    label = paste0(Origin, "\n", n, " (", scales::percent(prop, accuracy = 0.1), ")")
  )

ggplot(origin_df, aes(x = "", y = n, fill = Origin)) +
  geom_bar(stat = "identity", width = 1, color = "white") +
  coord_polar(theta = "y") +
  theme_void() +
  geom_text(aes(label = label),
            position = position_stack(vjust = 0.5),
            size = 5) +
  scale_fill_manual(values = c(
    "Microbiota" = "#03989E",
    "Co-Metabolism" = "#F4C492",
    "Host" = "#976276",
    "Others" = "#d3d3d3"
  ))+
  theme(legend.position = "none")

ggsave("/home/wangdy/metabolome_wl/plots/blood_paraj_4group/005_pie_plot.pdf", width = 5.5, height = 5.5)



#微生物来源的差异倍数排序


diff_PJOvsNS<-read.csv("/home/wangdy/metabolome_wl/results/blood_paraj_4group/diff_PJOvsNS.csv")
diff_PJOvsNS_origin<-subset(diff_PJOvsNS,diff_PJOvsNS$HMDB%in%diff_oringin$HMDBID)
diff_PJOvsNS_origin<-merge(diff_PJOvsNS_origin,tttt[,c("HMDBID","Origin")],by.x="HMDB",by.y="HMDBID")
diff_PJOvsNS_origin<-unique(diff_PJOvsNS_origin)
microbiota_origin<-subset(diff_PJOvsNS_origin,diff_PJOvsNS_origin$Origin=="Microbiota")
co_origin<-subset(diff_PJOvsNS_origin,diff_PJOvsNS_origin$Origin=="Co-Metabolism")
host_origin<-subset(diff_PJOvsNS_origin,diff_PJOvsNS_origin$Origin=="Host")

#棒棒糖图microbiota

library(dplyr)
library(ggplot2)
library(forcats)

# 1) 取上调Top10 + 下调Bottom10
df_plot <- microbiota_origin %>%
  filter(!is.na(log2FC), !is.na(Compounds)) %>%
  mutate(Direction = ifelse(log2FC >= 0, "Up", "Down"))

top_up <- df_plot %>%
  filter(log2FC > 0) %>%
  slice_max(order_by = log2FC, n = 10, with_ties = FALSE)

top_down <- df_plot %>%
  filter(log2FC < 0) %>%
  slice_min(order_by = log2FC, n = 10, with_ties = FALSE)  # 最负的10个

df_20 <- bind_rows(top_up, top_down) %>%
  # 按log2FC排序，让y轴从下到上更“顺”
  arrange(log2FC) %>%
  mutate(Compounds = fct_inorder(Compounds))

# 2) 画棒棒糖图
ggplot(df_20, aes(x = log2FC, y = Compounds)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.6, color = "grey50") +
  geom_segment(aes(x = 0, xend = log2FC, y = Compounds, yend = Compounds),
               linewidth = 1.1, color = "#03989E") +
  geom_point(size = 3.2, color = "#03989E") +
  labs(x = "log2FC", y = "Compounds") +
  theme_classic(base_size = 12) +
  theme(
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12)
  )+
  ylab("")+
  xlab("log2FoldChange")
ggsave("/home/wangdy/metabolome_wl/plots/blood_paraj_4group/006_microbiota_origin_plot.pdf",width = 7.5,height = 4)


#棒棒糖图co

# 1) 取上调Top10 + 下调Bottom10
df_plot <- co_origin %>%
  filter(!is.na(log2FC), !is.na(Compounds)) %>%
  mutate(Direction = ifelse(log2FC >= 0, "Up", "Down"))

top_up <- df_plot %>%
  filter(log2FC > 0) %>%
  slice_max(order_by = log2FC, n = 10, with_ties = FALSE)

top_down <- df_plot %>%
  filter(log2FC < 0) %>%
  slice_min(order_by = log2FC, n = 10, with_ties = FALSE)  # 最负的10个

df_20 <- bind_rows(top_up, top_down) %>%
  # 按log2FC排序，让y轴从下到上更“顺”
  arrange(log2FC) %>%
  mutate(Compounds = fct_inorder(Compounds))

# 2) 画棒棒糖图
ggplot(df_20, aes(x = log2FC, y = Compounds)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.6, color = "grey50") +
  geom_segment(aes(x = 0, xend = log2FC, y = Compounds, yend = Compounds),
               linewidth = 1.1, color = "#F4C492") +
  geom_point(size = 3.2, color = "#F4C492") +
  labs(x = "log2FC", y = "Compounds") +
  theme_classic(base_size = 12) +
  theme(
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12)
  )+
  ylab("")+
  xlab("log2FoldChange")
ggsave("/home/wangdy/metabolome_wl/plots/blood_paraj_4group/006_co_origin_plot.pdf",width = 7.5,height = 4)


#棒棒糖图host

# 1) 取上调Top10 + 下调Bottom10
df_plot <- host_origin %>%
  filter(!is.na(log2FC), !is.na(Compounds)) %>%
  mutate(Direction = ifelse(log2FC >= 0, "Up", "Down"))

top_up <- df_plot %>%
  filter(log2FC > 0) %>%
  slice_max(order_by = log2FC, n = 3, with_ties = FALSE)

top_down <- df_plot %>%
  filter(log2FC < 0)

df_4 <- bind_rows(top_up, top_down) %>%
  arrange(log2FC) %>%
  mutate(Compounds = fct_inorder(Compounds))

# 2) 画棒棒糖图
ggplot(df_4, aes(x = log2FC, y = Compounds)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.6, color = "grey50") +
  geom_segment(aes(x = 0, xend = log2FC, y = Compounds, yend = Compounds),
               linewidth = 1.1, color = "#976276") +
  geom_point(size = 3.2, color = "#976276") +
  labs(x = "log2FC", y = "Compounds") +
  theme_classic(base_size = 12) +
  theme(
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12)
  )+
  ylab("")+
  xlab("log2FoldChange")
ggsave("/home/wangdy/metabolome_wl/plots/blood_paraj_4group/006_host_origin_plot.pdf",width = 7.5,height = 1.5)








