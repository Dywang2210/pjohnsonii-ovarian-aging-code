setwd("~/metabolome_wl/Paraj_fecal/")
library(ropls)
library(tidyverse)

# 1. 数据预处理 ----------------------------------------------------------------

# 读取表格
all_sample_data<-read_xlsx("/home/wangdy/metabolome_wl/Paraj_fecal/data/all_sample_data.xlsx")
rownames(all_sample_data)<-all_sample_data$Index
coln<-colnames(all_sample_data)[str_detect(colnames(all_sample_data), "P|N")]
knn_org<-all_sample_data[,c("Index",coln)] %>% column_to_rownames(var = "Index")

## 样本信息
library(readxl)
sample_info <- read_excel("/home/wangdy/metabolome_wl/Paraj_fecal/data/sample_info.xlsx")


# 2. log 转换 -------------------------------------------------------------------

c <- knn_org
dim(c)
logc <- log10(c)
head(logc)
# write.csv(c,"/home/wangdy/metabolome_wl/Paraj_fecal/results/metab_c.csv")
# write.csv(logc,"/home/wangdy/metabolome_wl/Paraj_fecal/results/metab_logc.csv")

# 3. PCA样本聚类 --------------------------------------------------------------

#PCA（主成分分析）
library(PCAtools)
library(patchwork)
library(FactoMineR)
library(factoextra)

# logc<-read.csv("/home/wangdy/metabolome_wl/Paraj_fecal/results/metab_logc.csv",row.names = 1)

# colnames(logc)=gsub("[.]","-",colnames(logc))

scale_logc<- t(scale(t(logc), center = T, scale = T)) 

scale_logc<-na.omit(scale_logc)

pca<-prcomp(t(scale_logc),center = F,scale.= F)  ## 已经对样本做标准化，不需要了
plot(pca$x, main="after PCA")
pca.sum=summary(pca)

rownames(sample_info)<-sample_info$Sample

library(ggsci)
pdf(file="/home/wangdy/metabolome_wl/Paraj_fecal/plots/001_pca_P_N.pdf", width = 6,height = 5)
fviz_pca_ind(pca, 
             #fill.ind=Group,
             geom.ind = "point",   ## 显示点，不显示文字
             pointshape = 20, 
             pointsize = 6,
             palette = c("#323232","#709AE199"),  
             col.ind=rep(c("P.johnsonii","Normal saline"),each=5), 
             # col.ind=sample_info$Group, 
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

# 4. 差异分析 -----------------------------------------------------------------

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


groupA = sample_info$Sample[sample_info$Group=="P"]
groupB = sample_info$Sample[sample_info$Group=="N"]

PJOvsNS <- FC_Ttests_Anal(groupA=groupA,
                           groupB =groupB,
                           mt_df = logc)

PJOvsNS$FDR=p.adjust(PJOvsNS$Pvalue, "BH")
PJOvsNS$log2FC=log2(PJOvsNS$FC)

dfPJOvsNS<-scale_logc
# group_PJOvsNS<-sample_info$Group
group_PJOvsNS<-rep(c("P","N"),each=5)
oplsda_PJOvsNS<-ropls::opls(t(dfPJOvsNS),    ## 样本在行，代谢物在列
                          group_PJOvsNS, ## 分组
                          predI = 1,# OPLS设为1
                          orthoI = 1, # 正交分量数 pls=0,opls=1
                          permI = 200
)
vipVn_PJOvsNS<-data.frame(vip=getVipVn(oplsda_PJOvsNS))
vipVn_PJOvsNS$vip_1<-if_else(vipVn_PJOvsNS$vip>1,"T","F")
table(vipVn_PJOvsNS$vip_1)

#    F    T 
# 1654 1024 

PJOvsNS$vip<-vipVn_PJOvsNS[rownames(PJOvsNS),]$vip

metabolites_info<-all_sample_data[,1:19]
PJOvsNS<-cbind(metabolites_info,PJOvsNS[metabolites_info$Index,])
PJOvsNS$Group=ifelse(PJOvsNS$vip>1&PJOvsNS$Pvalue<0.05,ifelse(PJOvsNS$log2FC>0,"P","N"),"Unbias")

PJO_metorigin_input<-subset(PJOvsNS,PJOvsNS$Group=="P")[,c("HMDB","cpd_ID","Compounds")]
NS_metorigin_input<-subset(PJOvsNS,PJOvsNS$Group=="N")[,c("HMDB","cpd_ID","Compounds")]
write_excel_csv(PJO_metorigin_input,"/home/wangdy/metabolome_wl/Paraj_fecal/results/PJO_metorigin_input.csv")
write_excel_csv(NS_metorigin_input,"/home/wangdy/metabolome_wl/Paraj_fecal/results/NS_metorigin_input.csv")

# 5. 差异代谢物通路富集 -----------------------------------------------------------------

#load P up table
MPEA_P_up_Microbiota <- read.csv("/home/wangdy/metabolome_wl/Paraj_fecal/results/MetOrigin_PJO/03_Pathway_Analysis/MPEA_Results_Microbiota.csv",row.names = 1)
MPEA_P_up_Host <- read.csv("/home/wangdy/metabolome_wl/Paraj_fecal/results/MetOrigin_PJO/03_Pathway_Analysis/MPEA_Results_Host.csv",row.names = 1)
MPEA_P_up_Co_Metabolism <- read.csv("/home/wangdy/metabolome_wl/Paraj_fecal/results/MetOrigin_PJO/03_Pathway_Analysis/MPEA_Results_Co-Metabolism.csv",row.names = 1)

MPEA_P_up_Microbiota$micro_source<-"Micro_Metabolism"
MPEA_P_up_Co_Metabolism$micro_source<-"Co_Metabolism"
MPEA_P_up_Host$micro_source<-"H_Metabolism"

MPEA_P<-do.call(rbind,list(MPEA_P_up_Microbiota,
                            MPEA_P_up_Co_Metabolism,
                            MPEA_P_up_Host))

#load N up table
MPEA_N_up_Microbiota <- read.csv("/home/wangdy/metabolome_wl/Paraj_fecal/results/MetOrigin_NS/03_Pathway_Analysis/MPEA_Results_Microbiota.csv",row.names = 1)
MPEA_N_up_Host <- read.csv("/home/wangdy/metabolome_wl/Paraj_fecal/results/MetOrigin_NS/03_Pathway_Analysis/MPEA_Results_Host.csv",row.names = 1)
MPEA_N_up_Co_Metabolism <- read.csv("/home/wangdy/metabolome_wl/Paraj_fecal/results/MetOrigin_NS/03_Pathway_Analysis/MPEA_Results_Co-Metabolism.csv",row.names = 1)

MPEA_N_up_Microbiota$micro_source<-"Micro_Metabolism"
MPEA_N_up_Co_Metabolism$micro_source<-"Co_Metabolism"

MPEA_N<-do.call(rbind,list(MPEA_N_up_Co_Metabolism,
                           MPEA_N_up_Microbiota))

MPEA_P_up_diff<-subset(MPEA_P,MPEA_P$Pvalue<0.05)
MPEA_N_up_diff<-subset(MPEA_N,MPEA_N$Pvalue<0.05)

MPEA_P_up_diff$group<-"P up"
MPEA_N_up_diff$group<-"P down"

MPEA_P_up_diff<-MPEA_P_up_diff[order(MPEA_P_up_diff$Pvalue,decreasing = FALSE),]
MPEA_N_up_diff<-MPEA_N_up_diff[order(MPEA_N_up_diff$Pvalue,decreasing = FALSE),]

MPEA_P_up_diff$neglogp=-log(MPEA_P_up_diff$Pvalue)
MPEA_N_up_diff$neglogp=log(MPEA_N_up_diff$Pvalue)

plot_table<-rbind(MPEA_P_up_diff,MPEA_N_up_diff)

#共同拥有的通路
intersect(MPEA_P_up_diff$Name,MPEA_N_up_diff$Name)

plot_table$Name<-factor(plot_table$Name,levels = plot_table$Name[17:1])
ggplot(plot_table,aes(x=neglogp,y=Name,fill=micro_source))+
  geom_col()+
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
        legend.position = "top",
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
    "Micro_Metabolism"="#03989E",
    "H_Metabolism"="#D0CEC1",
    "Co_Metabolism"="#F4C492"))+
  labs(x='-log(Pvalue)', y='')+
  ggtitle("P vs N metabolome")+
  annotate("text",x=7,y=15,label="P up",size=5)+
  annotate("text",x=-7,y=6,label="P down",size=5)
ggsave("/home/wangdy/metabolome_wl/Paraj_fecal/plots/002_metorigin_pathway.pdf",device = "pdf",width = 7.5,height = 5.5)

# 6. 代谢物丰度 -----------------------------------------------------------------

HPPA3<-reshape2::melt(logc["MADN0111",])
colnames(HPPA3)=c("Sample_id","value")
HPPA3$Group=rep(c("P. johnsonii","Normal saline"),each=5)

library(ggplot2)
library(ggpubr)

ggplot(HPPA3,aes(x=Group,y=log2(value),fill=Group))+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('P. johnsonii'="#89ABE3",
                               'Normal saline'="#323232"))+
  theme_bw()+
  xlab("")+
  ylab("log2(Relative Abundance)")+
  ggtitle("3-(3-Hydroxyphenyl)Propionate Acid")+
  ylim(c(2.3,3.1))+
  geom_signif(annotations = c("0.076"),
              y_position = 3,
              xmin = 1,
              xmax = 2,textsize = 8,
              tip_length = 0)+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text = element_text(color = 'black',size=25,face = "bold"),
        axis.text.x = element_text(angle = 45,hjust=1,vjust = 1),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")
ggsave("/home/wangdy/metabolome_wl/Paraj_fecal/plots/003_3hppa.pdf",width = 7.5,height = 7.5)












