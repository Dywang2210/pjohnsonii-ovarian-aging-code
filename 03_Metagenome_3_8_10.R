setwd("~/metagenomic_wl")
library(tidyverse)

# Step1. Metagenomic data -------------------------------------------------

abundance_table<-read.table("./data/merged_abundance_table_species.txt",header = 1,row.names = 1)
colnames(abundance_table)<-lapply(strsplit(colnames(abundance_table),"_|X"),"[[",2)%>%unlist()%>%gsub("[.]","_",.)
abundance_table<-abundance_table[,grep("^8_",colnames(abundance_table),invert = T)]

count_table<-read.table("./data/merged_modify_counts_species.txt",header=1,row.names = 1)
colnames(count_table)<-lapply(strsplit(colnames(count_table),"_|X"),"[[",2)%>%unlist()%>%gsub("[.]","_",.)
count_table<-count_table[,grep("^8_",colnames(count_table),invert = T)]

metadata<-data.frame(row.names = colnames(abundance_table),sample_id=colnames(abundance_table),age=paste(unlist(lapply(strsplit(colnames(abundance_table),"_"),"[[",1)),"month",sep = " "))
metadata<-subset(metadata,metadata$age!="8 month")

abundance_table$sum<-rowSums(abundance_table)
abundance_table<-abundance_table[order(abundance_table$sum,decreasing = TRUE),]
abundance_table$sum<-NULL
#save(abundance_table,count_table,metadata,file = "./data/metagenomic_wl_data.RData")


# Step2. PCA --------------------------------------------------------------

## 3-10 months
library(ggplot2)
library(tidyverse)
load("/home/wangdy/metagenomic_wl/data/metagenomic_wl_data.RData")
pca<-prcomp(t(abundance_table))
pcaData=as.data.frame(pca$x[,1:2])
percentVar <- pca$sdev^2 / sum(pca$sdev^2) 
pcaData<-cbind(pcaData,metadata[rownames(pcaData),])
pcaData[pcaData$age=="3 month","Group"]="3M"
pcaData[pcaData$age=="10 month","Group"]="10M"
pca<-ggplot(pcaData,aes(x = PC1, y = PC2,color=Group))+
  geom_point(size = 7)+
  #ggrepel::geom_text_repel(data = pcaData,aes(label=sample_id))+
  stat_ellipse(aes(color = Group,fill=Group),
               #linetype = 'dashed',
               geom = "polygon",alpha = 1/4,level = 0.95,
               size = 1, show.legend = FALSE)+
  #scale_color_npg()+
  #scale_fill_npg()+
  theme_classic()+
  xlab(paste0("PC1", ": ", round(percentVar[1] * 100),"% variance")) +
  ylab(paste0("PC2", ": ", round(percentVar[2] * 100),"% variance")) +
  labs(color="Group")+
  scale_color_discrete(breaks=c("3M","10M"))+
  scale_color_manual(values = c('3M'="#0072c1",
                               '10M'="#9f1326"))+
  theme( #调整图例
    #legend.position = c(0.53,0.95),
    #legend.direction = "horizontal",
    #legend.background = element_rect(fill = "gray95"),
    axis.line  = element_line(size=1.2),
    #text = element_text(size=15),
    axis.text.x=element_text(hjust=1, size=25,face = "bold",color = "black"),
    axis.title = element_text(size=35,face = "bold",color = "black"),
    axis.text.y = element_text(size =25,face = "bold",color = "black"),
    legend.text=element_text(size=27,face = "bold",color = "black"),
    legend.title=element_text(size=25,face = "bold",color = "black"))
pca
#ggsave(pca,filename ='/home/wangdy/metagenomic_wl/plots/001_metagenomic_pca_3_10_months.pdf',width = 10, height = 8, useDingbats=FALSE)


# Step3. abundance stacked bar ------------------------------------

library(ggplot2)
library(tidyverse)
load("/home/wangdy/metagenomic_wl/data/metagenomic_wl_data.RData")
abundance_table_mean<-apply(abundance_table,1,function(x){tapply(x,metadata$age,mean)}) %>% t() %>% as.data.frame()
top20<-abundance_table_mean[1:20,]
others<-apply(abundance_table_mean[!rownames(abundance_table_mean)%in%rownames(top20),],2,sum)%>%as.data.frame(.)
colnames(others) <- "Others"
mat<-rbind(top20,t(others))
mat<-mat%>%rownames_to_column(var = "species") %>% gather(key = "age",value = "value", -"species")
mat$species <- factor(mat$species,levels = unique(mat$species))
mat$age <- factor(mat$age,levels=c("3 month","10 month"))
abundance_stacked_bar1<-ggplot2::ggplot(mat) +
  geom_bar(aes(x = age,y=value,fill = species),stat = "identity",position = "fill",colour= 'black') +
  scale_fill_manual(values  = c("#6686c6","#a0c1db","gray","#E65F92","#c77364","#ce8f5c",
                                "#7bac80","#75a5c0","#b5181a","#b72d9e",
                                "#e4cccb","#f6f0eb","#e8c755","#d5d456","#cfe74f","#39cf40",
                                "#3e6926","#0a0883","#49ddd0","#e0f8f7",
                                "#651d91","#9d3eaf","#b9a3d0","#5b5a5b","#8f8f8f"))+
  theme_classic()+
  theme(plot.title = element_text(hjust = 0.5))+
  guides(color=guide_legend(title = NULL))+
  theme(axis.title =element_text(size = 30,face = "bold",color = "black"),
        axis.line = element_line(size =1.2),
        axis.text = element_text(size = 25,face = "bold",color = "black"),
        axis.text.x = element_text(angle = 45, vjust =0.5),
        legend.text = element_text(size=15,face = "bold",color = "black"),
        legend.position = "right",
        legend.title = element_blank())+
  xlab("")+ylab("% of species")+guides(fill = guide_legend( ncol = 1, byrow = TRUE))
abundance_stacked_bar1
#ggsave(abundance_stacked_bar1,filename ='/home/wangdy/metagenomic_wl/plots/002_metagenomic_stacked_bar_3_8_10_months.pdf',width = 9, height = 9, useDingbats=FALSE)

#所有样本堆积图

#phylum
library(ggplot2)
library(tidyverse)
load("/home/wangdy/metagenomic_wl/data/metagenomic_wl_data.RData")
phylum_abundance<-read.table("/home/wangdy/metagenomic_wl/data/merged_abundance_table_phylum.txt",header = T,row.names = 1)
colnames(phylum_abundance)<-lapply(strsplit(colnames(phylum_abundance),"_|X"),"[[",2)%>%unlist()%>%gsub("[.]","_",.)
phylum_abundance<-phylum_abundance[,grep("8",colnames(phylum_abundance),invert = T)]

library(tidyr)
library(tibble)
mat<-phylum_abundance%>%rownames_to_column(var = "Phylum") %>% gather(key = "Sample",value = "value", -"Phylum")
mat$species <- factor(mat$Phylum,levels = unique(mat$Phylum))
abundance_stacked_bar1<-ggplot2::ggplot(mat) +
  geom_bar(aes(x = Sample,y=value,fill = Phylum),stat = "identity",position = "fill",colour= 'black') +
  scale_fill_manual(values  = c("mediumpurple4","palevioletred3","paleturquoise2","palegreen3","palegoldenrod","lightsalmon","indianred"))+
  theme_classic()+
  theme(plot.title = element_text(hjust = 0.5))+
  guides(color=guide_legend(title = NULL))+
  theme(axis.title =element_text(size = 22,face = "bold",color = "black"),
        axis.line = element_line(size =1.2),
        axis.line.x = element_blank(),
        axis.text = element_text(size = 12,face = "bold",color = "black"),
        axis.text.x = element_text(angle = 45, vjust =0.5),
        legend.text = element_text(size=15,face = "bold",color = "black"),
        legend.position = "right",
        legend.title = element_blank(),
        title = element_text(size = 25,face = "bold",color = "black"))+
  xlab("")+
  ylab("Relative Abundance(%)")+
  scale_y_discrete(expand = c(0, 0))+
  scale_x_discrete(expand = c(0.05,0.1))+
  guides(fill = guide_legend( ncol = 1, byrow = TRUE))+
  ggtitle("Phylum")
abundance_stacked_bar1
#ggsave("/home/wangdy/metagenomic_wl/plots/002_phylum_all_stacked.pdf",width = 7.5,height = 5.5)


#Genus
load("/home/wangdy/metagenomic_wl/data/metagenomic_wl_data.RData")
Genus_abundance<-read.table("/home/wangdy/metagenomic_wl/data/merged_abundance_table_genus.txt",header = T,row.names = 1)
colnames(Genus_abundance)<-lapply(strsplit(colnames(Genus_abundance),"_|X"),"[[",2)%>%unlist()%>%gsub("[.]","_",.)
Genus_abundance<-Genus_abundance[,grep("8",colnames(Genus_abundance),invert = T)]

library(tidyr)
library(tibble)
Genus_abundance$sum=apply(Genus_abundance,1,sum)
Genus_abundance<-Genus_abundance[order(Genus_abundance$sum,decreasing = T),]
top20<-Genus_abundance[1:20,]
others<-apply(Genus_abundance[!rownames(Genus_abundance)%in%rownames(top20),],2,sum)%>%as.data.frame(.)
colnames(others) <- "Others"
mat<-rbind(top20,t(others))
mat$sum<-NULL

mat<-mat%>%rownames_to_column(var = "Genus") %>% gather(key = "Sample",value = "value", -"Genus")
mat$Genus <- factor(mat$Genus,levels = unique(mat$Genus))
abundance_stacked_bar1<-ggplot2::ggplot(mat) +
  geom_bar(aes(x = Sample,y=value,fill = Genus),stat = "identity",position = "fill",colour= 'black') +
  scale_fill_manual(values  = c("skyblue","pink2","darkseagreen3","salmon1","palegoldenrod",
                                "plum4","paleturquoise","indianred","rosybrown3","tomato4",
                                "tan4","thistle","peachpuff","sienna3","lightgoldenrod4",
                                "olivedrab","mediumaquamarine","maroon","lightcyan3","skyblue4","grey"))+
  theme_classic()+
  theme(plot.title = element_text(hjust = 0.5))+
  guides(color=guide_legend(title = NULL))+
  theme(axis.title =element_text(size = 22,face = "bold",color = "black"),
        axis.line = element_line(size =1.2),
        axis.line.x = element_blank(),
        axis.text = element_text(size = 12,face = "bold",color = "black"),
        axis.text.x = element_text(angle = 45, vjust =0.5),
        legend.key.size = unit(10,"pt"),
        legend.text = element_text(size=10,face = "bold",color = "black"),
        legend.position = "right",
        legend.title = element_blank(),
        title = element_text(size = 25,face = "bold",color = "black"))+
  xlab("")+
  ylab("Relative Abundance(%)")+
  scale_y_discrete(expand = c(0, 0))+
  scale_x_discrete(expand = c(0.05,0.1))+
  guides(fill = guide_legend( ncol = 1, byrow = TRUE))+
  ggtitle("Genus")
abundance_stacked_bar1
ggsave("/home/wangdy/metagenomic_wl/plots/002_genus_all_stacked.pdf",width = 7.5,height = 5.5)

#Speices
load("/home/wangdy/metagenomic_wl/data/metagenomic_wl_data.RData")
Species_abundance<-abundance_table

library(tidyr)
library(tibble)
Species_abundance$sum=apply(Species_abundance,1,sum)
Species_abundance<-Species_abundance[order(Species_abundance$sum,decreasing = T),]
top20<-Species_abundance[1:20,]
others<-apply(Species_abundance[!rownames(Species_abundance)%in%rownames(top20),],2,sum)%>%as.data.frame(.)
colnames(others) <- "Others"
mat<-rbind(top20,t(others))
mat$sum<-NULL

mat<-mat%>%rownames_to_column(var = "Species") %>% gather(key = "Sample",value = "value", -"Species")
mat$Species <- factor(mat$Species,levels = unique(mat$Species))
abundance_stacked_bar1<-ggplot2::ggplot(mat) +
  geom_bar(aes(x = Sample,y=value,fill = Species),stat = "identity",position = "fill",colour= 'black') +
  scale_fill_manual(values  = c("skyblue","pink2","darkseagreen3","salmon1","palegoldenrod",
                                "plum4","paleturquoise","indianred","rosybrown3","tomato4",
                                "tan4","thistle","peachpuff","sienna3","lightgoldenrod4",
                                "olivedrab","mediumaquamarine","maroon","lightcyan3","skyblue4","grey"))+
  theme_classic()+
  theme(plot.title = element_text(hjust = 0.5))+
  guides(color=guide_legend(title = NULL))+
  theme(axis.title =element_text(size = 22,face = "bold",color = "black"),
        axis.line = element_line(size =1.2),
        axis.line.x = element_blank(),
        axis.text = element_text(size = 12,face = "bold",color = "black"),
        axis.text.x = element_text(angle = 45, vjust =0.5),
        legend.key.size = unit(10,"pt"),
        legend.text = element_text(size=10,face = "bold",color = "black"),
        legend.position = "right",
        legend.title = element_blank(),
        title = element_text(size = 25,face = "bold",color = "black"))+
  xlab("")+
  ylab("Relative Abundance(%)")+
  scale_y_discrete(expand = c(0, 0))+
  scale_x_discrete(expand = c(0.05,0.1))+
  guides(fill = guide_legend( ncol = 1, byrow = TRUE))+
  ggtitle("Species")
abundance_stacked_bar1
ggsave("/home/wangdy/metagenomic_wl/plots/002_Species_all_stacked.pdf",width = 7.5,height = 5.5)


# Step4. Alpha diversity --------------------------------------------------
#https://zhuanlan.zhihu.com/p/386944776
library(vegan)
library(reshape2)


alpha_diversity <- function(x, tree = NULL) {
  observed_species <- estimateR(x)[1, ]
  Chao1 <- estimateR(x)[2, ]
  ACE <- estimateR(x)[4, ]
  Shannon <- vegan::diversity(x, index = 'shannon',base = 2)
  Simpson <- vegan::diversity(x, index = 'simpson')    #注意，这里是Gini-Simpson 指数
  goods_Coverage <- 1 - rowSums(x == 1) / rowSums(x)
  
  #保留四位小数
  Shannon <- sprintf("%0.4f", Shannon)
  Simpson <- sprintf("%0.4f", Simpson)
  goods_Coverage <- sprintf("%0.4f", goods_Coverage)
  
  result <- data.frame(observed_species, ACE,Chao1, Shannon, Simpson, goods_Coverage)
  
  if (!is.null(tree)) {
    PD_whole_tree <- pd(x, tree, include.root = FALSE)[1]
    names(PD_whole_tree) <- 'PD_whole_tree'
    result <- cbind(result, PD_whole_tree)
    
    result <- data.frame(observed_species, ACE,Chao1, Shannon, Simpson,
                         PD_whole_tree ,goods_Coverage)
  }
  
  
  result
}

summarySE <- function(data=NULL, measurevar, groupvars=NULL, na.rm=FALSE,
                      conf.interval=.95, .drop=TRUE) {
  library(plyr)
  
  # New version of length which can handle NA's: if na.rm==T, don't count them
  length2 <- function (x, na.rm=FALSE) {
    if (na.rm) sum(!is.na(x))
    else       length(x)
  }
  
  # This does the summary. For each group's data frame, return a vector with
  # N, mean, and sd
  datac <- ddply(data, groupvars, .drop=.drop,
                 .fun = function(xx, col) {
                   c(N    = length2(xx[[col]], na.rm=na.rm),
                     mean = mean   (xx[[col]], na.rm=na.rm),
                     sd   = sd     (xx[[col]], na.rm=na.rm)
                   )
                 },
                 measurevar
  )
  
  # Rename the "mean" column    
  datac <- rename(datac, c("mean" = measurevar))
  
  datac$se <- datac$sd / sqrt(datac$N)  # Calculate standard error of the mean
  
  # Confidence interval multiplier for standard error
  # Calculate t-statistic for confidence interval: 
  # e.g., if conf.interval is .95, use .975 (above/below), and use df=N-1
  ciMult <- qt(conf.interval/2 + .5, datac$N-1)
  datac$ci <- datac$se * ciMult
  
  return(datac)
}


load("/home/wangdy/metagenomic_wl/data/metagenomic_wl_data.RData")
otu_t<-t(count_table)
alpha <- alpha_diversity(otu_t)
alpha$ACE<-NULL
alpha$goods_Coverage <- NULL
alpha$age <- metadata$age
otu_diversity_long <- alpha %>% gather(key = "index",value = "value", -"age")
otu_diversity_long$value <- as.numeric(otu_diversity_long$value)
Data_summary <- summarySE(otu_diversity_long, measurevar="value", groupvars=c("age","index"))
otu_diversity_long$age <- factor(otu_diversity_long$age,levels=c("3 month","10 month"))

colnames(otu_diversity_long)=c("Group","index","value")
alpha_4fig_3_8_10<-ggplot(otu_diversity_long, aes(x=Group, y=value,fill=Group)) + 
  #geom_violin(trim=FALSE,color="white") + #绘制小提琴图, “color=”设置小提琴图的轮廓线的颜色(以下设为背景为白色，其实表示不要轮廓线)
  #"trim"如果为TRUE(默认值),则将小提琴的尾部修剪到数据范围。如果为FALSE,不修剪尾部。
  geom_boxplot(width=0.2,position=position_dodge(0.9))+
  theme_classic()+theme(axis.title =element_text(size = 20,face = "bold",color = "black"),
                        axis.text =element_text(size = 20,face = "bold",color = "black"))+
  theme(axis.text.x = element_text(size = 25,hjust = 1,angle = 45,face = "bold",color = "black"),
        axis.text.y = element_text(size = 25,face = "bold",color = "black"),
        axis.line = element_line(size =1.2),
        legend.text = element_text(size=16,face = "bold",color = "black"),
        legend.title  = element_text(size=14,face = "bold",color = "black"),
        strip.text = element_text(size=14,face = "bold",color = "black"))+
  #scale_fill_manual(values=c("#51659C","#9A668C","#4DA2AF","#F1C8C8"))+
  #scale_fill_npg()+
  geom_signif(comparisons = list(c("3 month", "8 month"),c("8 month", "10 month"),c("3 month", "10 month")),
              map_signif_level = F,step_increase = 0.1)+ylab("")+xlab("")+
  stat_summary(fun=mean, geom="point", size=2) +
  facet_wrap(~index,scales = "free",nrow =2)
#ggsave(alpha_4fig_3_8_10,filename = "/home/wangdy/metagenomic_wl/plots/002_alpha_4fig_3_8_10.pdf",width = 9,height = 9)
otu_diversity_long$index=gsub("Chao1","Chao",otu_diversity_long$index)
otu_diversity_long$index=gsub("observed_species","observed species",otu_diversity_long$index)

alpha_fig<-function(factor){
  p<-ggplot(otu_diversity_long[otu_diversity_long$index==factor,],aes(x = Group,y = value,fill=Group))+
    stat_boxplot(geom = "errorbar", width=0.3,lwd=1.2)+
    geom_boxplot(lwd=1.2,fatten = 1.2)+theme_classic()+
    #scale_fill_manual(values=c("#9A668C","#51659C","#CFB5C8","#B0C5C3"))+
    scale_fill_npg()+
    geom_signif(comparisons = list(c("3 month", "8 month"),c("8 month", "10 month"),c("3 month", "10 month")),
                map_signif_level = F,step_increase = 0.1,size = 1.2,textsize = 10,
                tip_length = 0,vjust = 0.2)+ylab(paste(factor," diversity indices",sep = ""))+
    stat_summary(fun=mean, geom="point", size=2) +xlab("")+
    #scale_x_discrete(limits=c("WT-M","WT-F","Apc-M","Apc-F"))+	
    theme(axis.title =element_text(size = 28,face = "bold", color = 'black'),
          axis.text =element_text(size = 35,face = "bold", color = 'black'))+	
    theme(axis.text = element_text(size = 28,face = "bold"),axis.text.x = element_text(angle = 45, hjust =1,face = "bold"),	
          legend.text = element_text(size=15,face = "bold"),legend.position = "right",legend.title = NULL,
          axis.line.x=element_line(size=1.2),axis.line.y=element_line(size=1.2))+theme(legend.position = 'none')
  
  p
   ggsave(p,filename =paste("/home/wangdy/metagenomic_wl/plots/003",factor,"alpha_diversity.pdf",sep = "_"),
      width = 7, height = 9, useDingbats=FALSE)
}
unique(otu_diversity_long$index)                         
alpha_fig("observed species")                         
alpha_fig("Shannon")                         
alpha_fig("Simpson")                         
alpha_fig("Chao")                         

# 3-10 month
alpha_fig<-function(factor){
  p<-ggplot(otu_diversity_long[otu_diversity_long$index==factor,],aes(x = Group,y = value,fill=Group))+
    stat_boxplot(geom = "errorbar", width=0.3,lwd=1.2)+
    geom_boxplot(lwd=1.2,fatten = 1.2)+theme_classic()+
    #scale_fill_manual(values=c("#9A668C","#51659C","#CFB5C8","#B0C5C3"))+
    #scale_fill_npg()+
    geom_signif(comparisons = list(c("3 month", "10 month")),
                map_signif_level = F,step_increase = 0.1,size = 1.2,textsize = 10,
                tip_length = 0,vjust = 0.2)+ylab(paste(factor," diversity indices",sep = ""))+
    stat_summary(fun=mean, geom="point", size=2) +xlab("")+
    #scale_x_discrete(limits=c("WT-M","WT-F","Apc-M","Apc-F"))+	
    theme(axis.title =element_text(size = 28,face = "bold", color = 'black'),
          axis.text =element_text(size = 35,face = "bold", color = 'black'))+	
    theme(axis.text = element_text(size = 28,face = "bold"),axis.text.x = element_text(angle = 45, hjust =1,face = "bold"),	
          legend.text = element_text(size=15,face = "bold"),legend.position = "right",legend.title = NULL,
          axis.line.x=element_line(size=1.2),axis.line.y=element_line(size=1.2))+theme(legend.position = 'none')
  
  p
  ggsave(p,filename =paste("/home/wangdy/metagenomic_wl/plots/003",factor,"alpha_diversity_3_10_month.pdf",sep = "_"),
     width = 7, height = 9, useDingbats=FALSE)
}
alpha_fig("observed species")                         
alpha_fig("Shannon")                         
alpha_fig("Simpson")                         
alpha_fig("Chao")     

otu_diversity_long[otu_diversity_long$age=="3 month","Group"]="3M"
otu_diversity_long[otu_diversity_long$age=="10 month","Group"]="10M"
otu_diversity_long$Group<-factor(otu_diversity_long$Group,levels = c("3M","10M"))
#observed species
ggplot(otu_diversity_long[otu_diversity_long$index=="observed_species",],aes(x = Group,y = value,fill=Group))+
    stat_boxplot(geom = "errorbar", width=0.3,lwd=1.2)+
    geom_boxplot(lwd=1.2,fatten = 1.2)+theme_classic()+
    ylim(0,65)+
    scale_fill_manual(values = c('3M'="#0072c1",
                               '10M'="#9f1326"))+
    #scale_fill_npg()+
    geom_signif(comparisons = list(c("3M", "10M")),
                map_signif_level = F,step_increase = 5,size = 1.2,textsize = 10,
                tip_length = 0,vjust = -0.2)+ylab("Observed species")+
    stat_summary(fun=mean, geom="point", size=2) +xlab("")+
    #scale_x_discrete(limits=c("WT-M","WT-F","Apc-M","Apc-F"))+	
    theme(axis.title =element_text(size = 28,face = "bold", color = 'black'),
          axis.text =element_text(size = 35,face = "bold", color = 'black'))+	
    theme(axis.text = element_text(size = 28,face = "bold"),axis.text.x = element_text(face = "bold"),	
          legend.text = element_text(size=15,face = "bold"),legend.position = "right",legend.title = NULL,
          axis.line.x=element_line(size=1.2),axis.line.y=element_line(size=1.2))+theme(legend.position = 'none')
ggsave("/home/wangdy/metagenomic_wl/plots/002_alpha_observed_species.pdf",width = 4.5,height = 5.5)

#shannon
ggplot(otu_diversity_long[otu_diversity_long$index=="Shannon",],aes(x = Group,y = value,fill=Group))+
    stat_boxplot(geom = "errorbar", width=0.3,lwd=1.2)+
    geom_boxplot(lwd=1.2,fatten = 1.2)+theme_classic()+
    ylim(0,4)+
    scale_fill_manual(values = c('3M'="#0072c1",
                               '10M'="#9f1326"))+
    #scale_fill_npg()+
    geom_signif(comparisons = list(c("3M", "10M")),
                map_signif_level = F,step_increase = 5,size = 1.2,textsize = 10,
                tip_length = 0,vjust = -0.2)+ylab("Shannon")+
    stat_summary(fun=mean, geom="point", size=2) +xlab("")+
    #scale_x_discrete(limits=c("WT-M","WT-F","Apc-M","Apc-F"))+	
    theme(axis.title =element_text(size = 28,face = "bold", color = 'black'),
          axis.text =element_text(size = 35,face = "bold", color = 'black'))+	
    theme(axis.text = element_text(size = 28,face = "bold"),axis.text.x = element_text(face = "bold"),	
          legend.text = element_text(size=15,face = "bold"),legend.position = "right",legend.title = NULL,
          axis.line.x=element_line(size=1.2),axis.line.y=element_line(size=1.2))+theme(legend.position = 'none')
ggsave("/home/wangdy/metagenomic_wl/plots/002_alpha_shannon.pdf",width = 4.5,height = 5.5)

#simpson
ggplot(otu_diversity_long[otu_diversity_long$index=="Simpson",],aes(x = Group,y = value,fill=Group))+
    stat_boxplot(geom = "errorbar", width=0.3,lwd=1.2)+
    geom_boxplot(lwd=1.2,fatten = 1.2)+theme_classic()+
    ylim(0,1)+
    scale_fill_manual(values = c('3M'="#0072c1",
                               '10M'="#9f1326"))+
    #scale_fill_npg()+
    geom_signif(comparisons = list(c("3M", "10M")),
                map_signif_level = F,step_increase = 5,size = 1.2,textsize = 10,
                tip_length = 0,vjust = -0.2)+ylab("Simpson")+
    stat_summary(fun=mean, geom="point", size=2) +xlab("")+
    #scale_x_discrete(limits=c("WT-M","WT-F","Apc-M","Apc-F"))+	
    theme(axis.title =element_text(size = 28,face = "bold", color = 'black'),
          axis.text =element_text(size = 35,face = "bold", color = 'black'))+	
    theme(axis.text = element_text(size = 28,face = "bold"),axis.text.x = element_text(face = "bold"),	
          legend.text = element_text(size=15,face = "bold"),legend.position = "right",legend.title = NULL,
          axis.line.x=element_line(size=1.2),axis.line.y=element_line(size=1.2))+theme(legend.position = 'none')
ggsave("/home/wangdy/metagenomic_wl/plots/002_alpha_simpson.pdf",width = 4.5,height = 5.5)




# Step5. Beta diversity ---------------------------------------------------

#load packages
#devtools::install_github("pmartinezarbizu/pairwiseAdonis/pairwiseAdonis")
#devtools::install_local("/home/wangdy/metagenomic_wl/package/pairwiseAdonis-master/pairwiseAdonis/")
library(pairwiseAdonis)
library(limma)
library(phyloseq)
library(vegan)
library(ape)
library(ggpubr)
library(patchwork)

#load data
load("/home/wangdy/metagenomic_wl/data/metagenomic_wl_data.RData")

sample_3_month=metadata[which(metadata$age=="3 month"),]$sample_id
sample_10_month=metadata[which(metadata$age=="10 month"),]$sample_id

# Bray-Curtis distance on species relative abundance
bray_dist <- vegan::vegdist(t(abundance_table), method = "bray")

# PCoA
res = pcoa(bray_dist,correction = "none")

kk <- as.data.frame(res$vectors[, c("Axis.1","Axis.2")])
kk$sample <- rownames(kk)

ggdata =left_join(kk,metadata,c("sample"="sample_id"))
ggdata$age<- factor(ggdata$age,levels=c("3 month","10 month"))
ggdata$Group <- factor(ifelse(ggdata$age=="3 month","3M","10M"), levels=c("3M","10M"))
x_label<-round(res$values$Rel_corr_eig[1]*100,2)
y_label<-round(res$values$Rel_corr_eig[2]*100,2)

adonis_res <- vegan::adonis2(bray_dist ~ age, data = metadata, permutations = 999)
adonis_res

R2 <- adonis_res$R2[1]
P  <- adonis_res$`Pr(>F)`[1]



p_3_10<-ggplot(data = ggdata,aes(x=`Axis.1`,y=`Axis.2`,colour=Group))+
  geom_point(size= 4)+
  stat_ellipse(type = "t", linetype = 1)+
  scale_color_discrete(breaks=c("3M","10M"))+
  scale_color_manual(values = c('3M'="#0072c1",
                               '10M'="#9f1326"))+
  theme_classic()+
  theme(plot.title = element_text(hjust = 0.5))+
  guides(color=guide_legend(title = NULL),shape=guide_legend(title = NULL))+
  #geom_hline(yintercept=0) + geom_vline(xintercept=0)+
  theme(axis.title =element_text(size = 30,color = "black",face = "bold"),
        axis.text =element_text(size = 25,color = "black",face = "bold"))+
  theme(legend.text = element_text(size=20,color = "black",face = "bold"),legend.position = "top")+
  xlab(paste0("PCoA1 ",x_label,"%"))+ylab(paste0("PCoA2 ",y_label,"%"))+
  annotate("R")

p_3_10

ggsave(p_3_10,filename ='/home/wangdy/metagenomic_wl/plots/004_beta_diversity_3_10.pdf',width =6.5, height = 5, useDingbats=FALSE)

# Step6. 差异微生物 ------------------------------------------------------------

load("/home/wangdy/metagenomic_wl/data/metagenomic_wl_data.RData")
FC_u_test<-function(groupA,groupB,data){
  Pvalue<-c(rep(0,nrow(data))) 
  names(Pvalue)=rownames(data)
  FC<-c(rep(0,nrow(data))) 
  names(FC)=rownames(data)
  for(i in rownames(data)){
    ## u 检验
    u=wilcox.test(as.numeric(data[i,colnames(data)%in%groupA]),as.numeric(data[i,colnames(data)%in%groupB]))
    Pvalue[i]<-u$p.value
    ## 下面传入的是缺失值填充完之后的矩阵c计算FC
    FC[i]<-mean(as.numeric(data[i,colnames(data)%in%as.character(groupA)]))/mean(as.numeric(data[i,colnames(data)%in%as.character(groupB)]))
    #}
  }
  
  res=data.frame(Pvalue=Pvalue,
                 FC=FC,
                 row.names = rownames(data))
  return(res)
}

### 3 month vs 10 month

groupB_3month=metadata$sample_id[grep(metadata$age,pattern = "3 month")]
groupA_10month=metadata$sample_id[grep(metadata$age,pattern = "10 month")]
fVSm_3_10<-FC_u_test(groupA=groupA_10month,
                     groupB=groupB_3month,
                     data = abundance_table)
fVSm_3_10$FDR=p.adjust(fVSm_3_10$Pvalue, "BH")
fVSm_3_10$log2FC=log2(fVSm_3_10$FC)
DEM_3_10=fVSm_3_10[fVSm_3_10$Pvalue<=0.05,]
DEM_3_10=na.omit(DEM_3_10)
DEM_3_10<-DEM_3_10[order(DEM_3_10$log2FC,decreasing = T),]
data_3_10=abundance_table[rownames(DEM_3_10),as.character(c(groupB_3month,groupA_10month))]
rownames(data_3_10)=gsub("_"," ",rownames(data_3_10))
diff_3m_10m<-cbind(data_3_10,DEM_3_10)
#write.csv(diff_3m_10m,"./metagenomic_wl/results/diff_metagenomic_3m_vs_10m.csv")
df_sub=t(scale(t(data_3_10)))#"#A59B95
library(ComplexHeatmap)
library(circlize)
# ha1 = HeatmapAnnotation(Type=factor(c(rep("3 month",8),rep("10 month",8)),
#                                     levels = c("3 month","10 month")),
#                         col = list(Type = c("3 month" ="#CFB5C8" ,"10 month" ="#9A668C")),show_legend = F)
# mi=c("#CFB5C8","#B0C5C3","#9A668C","#51659C")
df_sub_3_10=t(scale(t(data_3_10)))
#pdf("/home/wangdy/metagenomic_wl/plots/005_heatmap_diff_microbio_3_10.pdf",width = 6,height = 4)
ht_list_3_10=Heatmap(df_sub_3_10, cluster_rows = F,
                     cluster_columns = T,
                     show_column_names = F,
                     show_row_names = T,
                     show_row_dend=F,
                     show_column_dend =F,
                     row_names_max_width =unit(80, "mm"),
                     # max_text_width(
                     # rownames(df_sub_F_TH)), 
                     row_order = rownames(df_sub_3_10),
                     col=colorRamp2(c(-1, 0, 1), c("#336699", "white", "#CC3333")),
                     #top_annotation = ha1,
                     column_split =factor(c(rep("3M",8),rep("10M",8)),
                                          levels = c("3M","10M")),
                     cluster_column_slices = F,
                     row_gap = unit(0, "mm"), column_gap = unit(1, "mm"), border = TRUE,
                     row_names_gp = gpar(fontsize=15 ,fontface = "bold.italic"),
                     column_title_gp = gpar(fontsize=15 ,fontface = "bold"),
                     show_heatmap_legend = T,
                     heatmap_legend_param = list(title = "",just="left"))


draw(ht_list_3_10, heatmap_legend_side = "left")
#dev.off()


#火山图
library(ggrepel)
vocano_3_10<-fVSm_3_10[complete.cases(fVSm_3_10),]
vocano_3_10$type=if_else(vocano_3_10$log2FC> 0&vocano_3_10$Pvalue<0.05,"Up",
                       if_else(vocano_3_10$log2FC<0&vocano_3_10$Pvalue<0.05,"Down","NoSig"))
vocano_3_10$type=factor(vocano_3_10$type,levels = c("Up","Down","NoSig"))
rownames(vocano_3_10)=gsub("_"," ",rownames(vocano_3_10))
label<-rownames(vocano_3_10)[vocano_3_10$type!="NoSig"]
label<-paste(substr(label, start = 1,stop = 1),unlist(lapply(strsplit(label," "),"[[",2)),sep = ".")
vocano_3_10[vocano_3_10$type!="NoSig","label"]=label
vocano_plot_3_10<-ggplot(vocano_3_10,aes(x = log2FC,y = -log10(Pvalue))) +
  geom_point(aes(color = type),size = 3) +
  geom_text_repel(aes(x = log2FC,y = -log10(Pvalue),label=label))+
  theme_bw(base_rect_size=2)+
  theme(aspect.ratio = 0.8,
        # 标题居中
        plot.title = element_text(color = 'black',size=20,face = "bold",hjust = 0.5 ),
        axis.text = element_text(color = 'black',size=16,face = "bold"),
        # axis.title.x  = element_text(color = 'black',size=30),
        # axis.title.y   = element_text(color = 'black',size=24),
        axis.title = element_text(color = 'black',size=18,face = "bold"),
        #axis.line = element_line(size = 1.2),
        legend.text = element_text(size=16,face = "bold"),legend.position = "top") +
  guides(color=guide_legend(title = NULL),shape=guide_legend(title = NULL))+
  scale_color_manual(values=c('#DA1212','#3E7C17','grey'))+
  geom_hline(yintercept = -log10(0.05),lty = 'dashed',size = 0.8) +
  geom_vline(xintercept=0,lty = 'dashed',size = 0.8) +#添加横线|FoldChange|>1
  ggtitle('10 month vs 3 month')+
# geom_text_repel( data = Data_gene,aes(x = log2FC,y = -log10(FDR),Group = Data_gene$name),
#                  force=30,color="black",size=9,point.padding = 0.5,hjust = 0.5,
#                  fontface = "bold.italic",
#                  arrow = arrow(length = unit(0.01, "npc"), type = "open", ends = "last"),
#                  segment.color="black",segment.size=0.2,nudge_y=1)+
  ylab('-Log10(Pvalue)')+#修改y轴名称
  xlab('Log2(Fold Change)')
vocano_plot_3_10
#ggsave(vocano_plot_3_10,filename ='/home/wangdy/metagenomic_wl/plots/005_diff_vocano_3_10.pdf',width =5, height = 5, useDingbats=FALSE)

#单个菌小提琴图

load("/home/wangdy/metagenomic_wl/data/metagenomic_wl_data.RData")
akk_paraj_abundance<-abundance_table[c("Parabacteroides_johnsonii","Akkermansia_muciniphila"),]
akk_paraj_abundance$Species=rownames(akk_paraj_abundance)
akk_paraj_plot_table<-melt(akk_paraj_abundance)
akk_paraj_plot_table$Group=factor(rep(c("3M","10M"),each=16),levels = c("3M","10M"))
akk_paraj_plot_table$Species=factor(akk_paraj_plot_table$Species,
                                    levels = c("Akkermansia_muciniphila","Parabacteroides_johnsonii"),
                                    labels = c("Akkermansia muciniphila","Parabacteroides johnsonii"))

ggplot(akk_paraj_plot_table,aes(x=Group,y=value,fill=Group))+
  geom_violin()+
  geom_boxplot(width=0.05,position=position_dodge(0.9),fill="white",alpha=0.5)+
  facet_wrap(.~Species,scales = "free_y")+
  theme_prism(base_size = 18)+
  geom_signif(comparisons = list(c("3M","10M")),
              map_signif_level = T,
              textsize = 5, vjust = -0.2,
              tip_length = 0,
              test = wilcox.test)+
  scale_fill_manual(values = c('3M'="#0072c1",'10M'="#9f1326"))+
  ylab("Realtive abundance")+
  xlab("")+
  theme(strip.text.x = element_text(size = 15,face="bold.italic"),
        legend.position = "none")
ggsave("/home/wangdy/metagenomic_wl/plots/009_akk_paraj_violin_plot.pdf",width = 8,height = 6)

## 热图

### 通路标记
library(MicrobiomeProfiler)

## 差异KO基因做通路分析
ko2 <- MicrobiomeProfiler::enrichKO(rownames(KO_diff))
ko2_diff<-ko2@result %>% filter(p.adjust<0.05)
ko2_diff$has<-str_replace_all(ko2_diff$ID,pattern = "map",
                              replacement = "hsa")

intersect(ko2_diff$has,Older_kegg_res$ID)
## Glycine, serine and threonine metabolism 也是这条通路
intersect(ko2_diff$has,young_kegg_res$ID)
# 无
intersect(ko2_diff$has,young_kegg@result$ID)

View(ko2_diff[which(ko2_diff$has%in% intersect(ko2_diff$has,young_kegg@result$ID)),])
View(ko2_diff[which(ko2_diff$has%in% intersect(ko2_diff$has,Older_kegg@result$ID)),])


ko2_p<-ko2@result %>% filter(pvalue<0.05)
ko2_p$has<-str_replace_all(ko2_p$ID,pattern = "map",
                           replacement = "hsa")

# intersect(ko2_p$has,Older_kegg_res$ID)
# Glycine, serine and threonine metabolism
intersect(ko2_p$has,young_kegg_res$ID)

## 所有KO基因做通路分析
ko <- MicrobiomeProfiler::enrichKO(rownames(KO_U[KO_U$Pvalue<0.05,]))
ko_diff<-ko@result %>% filter(p.adjust<0.05)
ko_p<-ko@result %>% filter(pvalue<0.05)

ko_p$mmu<-str_replace_all(ko_p$ID,pattern = "map",
                          replacement = "mmu")
intersect(ko_p$has,young_kegg_res$ID)
intersect(ko_p$has,Older_kegg_res$ID)
# https://blog.51cto.com/u_10721944/5398518


# 补：门、属的变化 ----------------------------------------------------------------
#界（Kingdon）、门（Phylum）、纲（Class）、目（Order）、科（Family）、 属（Genus）、 种（Species）
library(ggplot2)
library(tidyverse)
load("/home/wangdy/metagenomic_wl/data/metagenomic_wl_data.RData")
#phylum
phylum_abundance_table<-read.table("./data/merged_abundance_table_phylum.txt",header = 1,row.names = 1)
colnames(phylum_abundance_table)<-lapply(strsplit(colnames(phylum_abundance_table),"_|X"),"[[",2)%>%unlist()
phylum_abundance_table$sum<-rowSums(phylum_abundance_table)
phylum_abundance_table<-phylum_abundance_table[order(phylum_abundance_table$sum,decreasing = TRUE),]
phylum_abundance_table$sum<-NULL
phylum_abundance_table_mean<-apply(phylum_abundance_table,1,function(x){tapply(x,metadata$age,mean)}) %>% t() %>% as.data.frame()
phylum_abundance_table_mean<-phylum_abundance_table_mean[,1:2]
mat<-phylum_abundance_table_mean%>%rownames_to_column(var = "phylum") %>% gather(key = "age",value = "value", -"phylum")
mat$phylum <- factor(mat$phylum,levels = unique(rownames(phylum_abundance_table)))
mat$age <- factor(mat$age,levels=c("3 month","10 month"))
phylum_stacked_bar1<-ggplot2::ggplot(mat) +
  geom_bar(aes(x = age,y=value,fill = phylum),stat = "identity",position = "fill",colour= 'black') +
  scale_fill_manual(values  = c("#6686c6","#a0c1db","gray","#E65F92","#c77364","#ce8f5c","#b5181a"))+
                                # "#7bac80","#75a5c0","#b5181a","#b72d9e",
                                # "#e4cccb","#f6f0eb","#e8c755","#d5d456","#cfe74f","#39cf40",
                                # "#3e6926","#0a0883","#49ddd0","#e0f8f7",
                                # "#651d91","#9d3eaf","#b9a3d0","#5b5a5b","#8f8f8f"))+
  theme_classic()+
  theme(plot.title = element_text(hjust = 0.5))+
  guides(color=guide_legend(title = NULL))+
  theme(axis.title =element_text(size = 30,face = "bold",color = "black"),
        axis.line = element_line(size =1.2),
        axis.text = element_text(size = 25,face = "bold",color = "black"),
        axis.text.x = element_text(angle = 45, vjust =0.5),
        legend.text = element_text(size=20,face = "bold",color = "black"),
        legend.position = "right",
        legend.title = element_blank())+
  xlab("")+ylab("% of Phylum")+guides(fill = guide_legend( ncol = 1, byrow = TRUE))
#ggsave(phylum_stacked_bar1,filename ='/home/wangdy/metagenomic_wl/plots/002_phylum_stacked_bar_3_10_months.pdf',width = 6, height = 6, useDingbats=FALSE)
groupB_3month=metadata$sample_id[grep(metadata$age,pattern = "3 month")]
groupA_10month=metadata$sample_id[grep(metadata$age,pattern = "10 month")]
colnames(phylum_abundance_table)=gsub("[.]","_",colnames(phylum_abundance_table))
diff_phylum<-FC_u_test(groupA=groupA_10month,
                     groupB=groupB_3month,
                     data = phylum_abundance_table)
diff_phylum$FDR=p.adjust(diff_phylum$Pvalue, "BH")
diff_phylum$log2FC=log2(diff_phylum$FC)
diff_phylum<-cbind(diff_phylum,phylum_abundance_table_mean[rownames(diff_phylum),])
#write.csv(diff_phylum,"./results/metagenomic_3mvs10m_abundance_diff_phylum.csv")

#差异门箱线图

library(ggplot2)
library(tidyverse)
load("/home/wangdy/metagenomic_wl/data/metagenomic_wl_data.RData")
#phylum
phylum_abundance_table<-read.table("/home/wangdy/metagenomic_wl/data/merged_abundance_table_phylum.txt",header = 1,row.names = 1)
colnames(phylum_abundance_table)<-lapply(strsplit(colnames(phylum_abundance_table),"_|X"),"[[",2)%>%gsub("[.]","_",.)%>%unlist()
phylum_abundance_table<-phylum_abundance_table[,grep("^8",colnames(phylum_abundance_table),invert = TRUE)]
melt_table<-melt(phylum_abundance_table["Verrucomicrobia",])%>%mutate(Group=rep(c("3M","10M"),each=8))

library(ggpubr)
melt_table$Group<-factor(melt_table$Group,levels = c("3M","10M"))
ggplot(melt_table,aes(x=Group,y=value,fill=Group))+
  geom_boxplot()+
  theme_bw()+
  xlab("")+
  ylab("Relative abundance")+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('3M'="#0072c1",
                               '10M'="#9f1326"))+
  theme_classic()+
  ggtitle("Verrucomicrobia")+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text = element_text(color = 'black',size=25,face = "bold"),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")+
  geom_signif(annotations = c("*"),
              y_position = 11,
              xmin = 1,
              xmax = 2,
              tip_length = 0)



#family
family_abundance_table<-read.table("./data/merged_abundance_table_family.txt",header = 1,row.names = 1)
colnames(family_abundance_table)<-lapply(strsplit(colnames(family_abundance_table),"_|X"),"[[",2)%>%unlist()
family_abundance_table$sum<-rowSums(family_abundance_table)
family_abundance_table<-family_abundance_table[order(family_abundance_table$sum,decreasing = TRUE),]
family_abundance_table$sum<-NULL
family_abundance_table_mean<-apply(family_abundance_table,1,function(x){tapply(x,metadata$age,mean)}) %>% t() %>% as.data.frame()
family_abundance_table_mean<-family_abundance_table_mean[,1:2]
family_abundance_table_mean<-apply(family_abundance_table,1,function(x){tapply(x,metadata$age,mean)}) %>% t() %>% as.data.frame()
top20<-family_abundance_table_mean[1:20,]
others<-apply(family_abundance_table_mean[!rownames(family_abundance_table_mean)%in%rownames(top20),],2,sum)%>%as.data.frame(.)
colnames(others) <- "Others"
mat<-rbind(top20,t(others))
mat_3_10<-mat[,c(2,1)]

mat_3_10<-mat_3_10%>%rownames_to_column(var = "family") %>% gather(key = "age",value = "value", -"family")
mat_3_10$family <- factor(mat_3_10$family,levels = unique(rownames(mat)))
mat_3_10$age <- factor(mat_3_10$age,levels=c("3 month","10 month"))

family_stacked_bar1<-ggplot2::ggplot(mat_3_10) +
  geom_bar(aes(x = age,y=value,fill = family),stat = "identity",position = "fill",colour= 'black') +
  scale_fill_manual(values  = c("#6686c6","#a0c1db","gray","#E65F92","#c77364","#ce8f5c","#b5181a",
  "#7bac80","#75a5c0","#b5181a","#b72d9e",
  "#e4cccb","#f6f0eb","#e8c755","#d5d456","#cfe74f","#39cf40",
  "#3e6926","#0a0883","#49ddd0","#e0f8f7"))+
  # "#651d91","#9d3eaf","#b9a3d0","#5b5a5b","#8f8f8f"))+
  theme_classic()+
  theme(plot.title = element_text(hjust = 0.5))+
  guides(color=guide_legend(title = NULL))+
  theme(axis.title =element_text(size = 25,face = "bold",color = "black"),
        axis.line = element_line(size =1.2),
        axis.text = element_text(size = 20,face = "bold",color = "black"),
        axis.text.x = element_text(angle = 45, vjust =0.5),
        legend.text = element_text(size=14,face = "bold",color = "black"),
        legend.position = "right",
        legend.title = element_blank())+
  xlab("")+ylab("% of family")+guides(fill = guide_legend( ncol = 1, byrow = TRUE))
family_stacked_bar1
ggsave(family_stacked_bar1,filename ='/home/wangdy/metagenomic_wl/plots/002_family_stacked_bar_3_10_months.pdf',width = 8, height = 9, useDingbats=FALSE)
groupB_3month=metadata$sample_id[grep(metadata$age,pattern = "3 month")]
groupA_10month=metadata$sample_id[grep(metadata$age,pattern = "10 month")]
colnames(family_abundance_table)=gsub("[.]","_",colnames(family_abundance_table))
diff_family<-FC_u_test(groupA=groupA_10month,
                       groupB=groupB_3month,
                       data = family_abundance_table)
diff_family$FDR=p.adjust(diff_family$Pvalue, "BH")
diff_family$log2FC=log2(diff_family$FC)
diff_family<-cbind(diff_family,family_abundance_table_mean[rownames(diff_family),])
#write.csv(diff_family,"./results/metagenomic_3mvs10m_abundance_diff_family.csv")

#genus
genus_abundance_table<-read.table("/home/wangdy/metagenomic_wl/data/merged_abundance_table_genus.txt",header = 1,row.names = 1)
colnames(genus_abundance_table)<-lapply(strsplit(colnames(genus_abundance_table),"_|X"),"[[",2)%>%unlist()
genus_abundance_table$sum<-rowSums(genus_abundance_table)
genus_abundance_table<-genus_abundance_table[order(genus_abundance_table$sum,decreasing = TRUE),]
genus_abundance_table$sum<-NULL
genus_abundance_table_mean<-apply(genus_abundance_table,1,function(x){tapply(x,metadata$age,mean)}) %>% t() %>% as.data.frame()
top20<-genus_abundance_table_mean[1:20,]
others<-apply(genus_abundance_table_mean[!rownames(genus_abundance_table_mean)%in%rownames(top20),],2,sum)%>%as.data.frame(.)
colnames(others) <- "Others"
mat<-rbind(top20,t(others))
mat<-mat[,c(2,1)]
mat<-mat%>%rownames_to_column(var = "genus") %>% gather(key = "age",value = "value", -"genus")
mat$genus <- factor(mat$genus,levels = c(unique(rownames(genus_abundance_table)),"Others"))
mat$age <- factor(mat$age,levels=c("3 month","8 month","10 month"))
genus_stacked_bar1<-ggplot2::ggplot(mat) +
  geom_bar(aes(x = age,y=value,fill = genus),stat = "identity",position = "fill",colour= 'black') +
  scale_fill_manual(values  = c("#6686c6","#a0c1db","gray","#E65F92","#c77364","#ce8f5c",
                                "#7bac80","#75a5c0","#b5181a","#b72d9e","#e4cccb","#f6f0eb",
                                "#e8c755","#d5d456","#cfe74f","#39cf40","#3e6926","#0a0883",
                                "#49ddd0","#e0f8f7","#651d91","#9d3eaf","#b9a3d0","#5b5a5b",
                                "#8f8f8f"))+
  theme_classic()+
  theme(plot.title = element_text(hjust = 0.5))+
  guides(color=guide_legend(title = NULL))+
  theme(axis.title =element_text(size = 30,face = "bold",color = "black"),
        axis.line = element_line(size =1.2),
        axis.text = element_text(size = 25,face = "bold",color = "black"),
        axis.text.x = element_text(angle = 45, vjust =0.5),
        legend.text = element_text(size=15,face = "bold",color = "black"),
        legend.position = "right",
        legend.title = element_blank())+
  xlab("")+ylab("% of genus")+guides(fill = guide_legend( ncol = 1, byrow = TRUE))
genus_stacked_bar1
ggsave(genus_stacked_bar1,filename ='/home/wangdy/metagenomic_wl/plots/002_genus_stacked_bar_3_10_months.pdf',width = 9, height = 9, useDingbats=FALSE)
groupB_3month=metadata$sample_id[grep(metadata$age,pattern = "3 month")]
groupA_10month=metadata$sample_id[grep(metadata$age,pattern = "10 month")]
colnames(genus_abundance_table)=gsub("[.]","_",colnames(genus_abundance_table))
diff_genus<-FC_u_test(groupA=groupA_10month,
                       groupB=groupB_3month,
                       data = genus_abundance_table)
diff_genus$FDR=p.adjust(diff_genus$Pvalue, "BH")
diff_genus$log2FC=log2(diff_genus$FC)
diff_genus<-cbind(diff_genus,genus_abundance_table_mean[rownames(diff_genus),c("3 month","10 month")])
#write.csv(diff_genus,"./results/metagenomic_3mvs10m_abundance_diff_genus.csv")

#差异属箱线图

library(ggplot2)
library(tidyverse)
load("/home/wangdy/metagenomic_wl/data/metagenomic_wl_data.RData")
#genus
genus_abundance_table<-read.table("/home/wangdy/metagenomic_wl/data/merged_abundance_table_genus.txt",header = 1,row.names = 1)
colnames(genus_abundance_table)<-lapply(strsplit(colnames(genus_abundance_table),"_|X"),"[[",2)%>%gsub("[.]","_",.)%>%unlist()
genus_abundance_table<-genus_abundance_table[,grep("^8",colnames(genus_abundance_table),invert = TRUE)]
melt_table<-melt(genus_abundance_table["Escherichia",])%>%mutate(Group=rep(c("3M","10M"),each=8))

library(ggpubr)
melt_table$Group<-factor(melt_table$Group,levels = c("3M","10M"))
ggplot(melt_table,aes(x=Group,y=value,fill=Group))+
  geom_boxplot()+
  theme_bw()+
  xlab("")+
  ylab("Relative abundance")+
  geom_boxplot(alpha=0.8)+
  scale_fill_manual(values = c('3M'="#0072c1",
                               '10M'="#9f1326"))+
  theme_classic()+
  ggtitle("Escherichia")+
  theme(aspect.ratio = 1.2,
        # 标题居中
        plot.title = element_text(hjust = 0.5,size = 25,face = "bold",vjust = 1),
        axis.text = element_text(color = 'black',size=25,face = "bold"),
        axis.title.x  = element_text(color = 'black',size=25,face = "bold"),
        axis.title = element_text(color = 'black'),
        axis.title.y   = element_text(color = 'black',size=25,face = "bold"),
        legend.position = "none")+
  geom_signif(annotations = c("**"),
              y_position = 0.7,
              xmin = 1,
              xmax = 2,
              tip_length = 0)
ggsave("/home/wangdy/metagenomic_wl/plots/005_diffgenus_Escherichia.pdf",width = 4,height = 4.5)


#class
class_abundance_table<-read.table("./data/merged_abundance_table_class.txt",header = 1,row.names = 1)
colnames(class_abundance_table)<-lapply(strsplit(colnames(class_abundance_table),"_|X"),"[[",2)%>%unlist()
class_abundance_table$sum<-rowSums(class_abundance_table)
class_abundance_table<-class_abundance_table[order(class_abundance_table$sum,decreasing = TRUE),]
class_abundance_table$sum<-NULL
class_abundance_table_mean<-apply(class_abundance_table,1,function(x){tapply(x,metadata$age,mean)}) %>% t() %>% as.data.frame()
top20<-class_abundance_table_mean[1:20,]
others<-apply(class_abundance_table_mean[!rownames(class_abundance_table_mean)%in%rownames(top20),],2,sum)%>%as.data.frame(.)
colnames(others) <- "Others"
mat<-rbind(top20,t(others))
mat<-mat%>%rownames_to_column(var = "class") %>% gather(key = "age",value = "value", -"class")
mat$class <- factor(mat$class,levels = c(unique(rownames(class_abundance_table)),"Others"))
mat$age <- factor(mat$age,levels=c("3 month","8 month","10 month"))
class_stacked_bar1<-ggplot2::ggplot(mat) +
  geom_bar(aes(x = age,y=value,fill = class),stat = "identity",position = "fill",colour= 'black') +
  scale_fill_manual(values  = c("#6686c6","#a0c1db","gray","#E65F92","#c77364","#ce8f5c",
                                "#7bac80","#75a5c0","#b5181a","#b72d9e","#e4cccb","#f6f0eb",
                                "#e8c755","#d5d456","#cfe74f","#39cf40","#3e6926","#0a0883",
                                "#49ddd0","#e0f8f7","#651d91","#9d3eaf","#b9a3d0","#5b5a5b",
                                "#8f8f8f"))+
  theme_classic()+
  theme(plot.title = element_text(hjust = 0.5))+
  guides(color=guide_legend(title = NULL))+
  theme(axis.title =element_text(size = 30,face = "bold",color = "black"),
        axis.line = element_line(size =1.2),
        axis.text = element_text(size = 25,face = "bold",color = "black"),
        axis.text.x = element_text(angle = 45, vjust =0.5),
        legend.text = element_text(size=15,face = "bold",color = "black"),
        legend.position = "right",
        legend.title = element_blank())+
  xlab("")+ylab("% of class")+guides(fill = guide_legend( ncol = 1, byrow = TRUE))
#ggsave(class_stacked_bar1,filename ='/home/wangdy/metagenomic_wl/plots/002_class_stacked_bar_3_8_10_months.pdf',width = 9, height = 9, useDingbats=FALSE)
groupB_3month=metadata$sample_id[grep(metadata$age,pattern = "3 month")]
groupA_10month=metadata$sample_id[grep(metadata$age,pattern = "10 month")]
colnames(class_abundance_table)=gsub("[.]","_",colnames(class_abundance_table))
diff_class<-FC_u_test(groupA=groupA_10month,
                      groupB=groupB_3month,
                      data = class_abundance_table)
diff_class$FDR=p.adjust(diff_class$Pvalue, "BH")
diff_class$log2FC=log2(diff_class$FC)
diff_class<-cbind(diff_class,class_abundance_table_mean[rownames(diff_class),c("3 month","10 month")])
#write.csv(diff_class,"./results/metagenomic_3mvs10m_abundance_diff_class.csv")

#order
order_abundance_table<-read.table("./data/merged_abundance_table_order.txt",header = 1,row.names = 1)
colnames(order_abundance_table)<-lapply(strsplit(colnames(order_abundance_table),"_|X"),"[[",2)%>%unlist()
order_abundance_table$sum<-rowSums(order_abundance_table)
order_abundance_table<-order_abundance_table[order(order_abundance_table$sum,decreasing = TRUE),]
order_abundance_table$sum<-NULL
order_abundance_table_mean<-apply(order_abundance_table,1,function(x){tapply(x,metadata$age,mean)}) %>% t() %>% as.data.frame()
top20<-order_abundance_table_mean[1:20,]
others<-apply(order_abundance_table_mean[!rownames(order_abundance_table_mean)%in%rownames(top20),],2,sum)%>%as.data.frame(.)
colnames(others) <- "Others"
mat<-rbind(top20,t(others))
mat<-mat%>%rownames_to_column(var = "order") %>% gather(key = "age",value = "value", -"order")
mat$order <- factor(mat$order,levels = c(unique(rownames(order_abundance_table)),"Others"))
mat$age <- factor(mat$age,levels=c("3 month","8 month","10 month"))
order_stacked_bar1<-ggplot2::ggplot(mat) +
  geom_bar(aes(x = age,y=value,fill = order),stat = "identity",position = "fill",colour= 'black') +
  scale_fill_manual(values  = c("#6686c6","#a0c1db","gray","#E65F92","#c77364","#ce8f5c",
                                "#7bac80","#75a5c0","#b5181a","#b72d9e","#e4cccb","#f6f0eb",
                                "#e8c755","#d5d456","#cfe74f","#39cf40","#3e6926","#0a0883",
                                "#49ddd0","#e0f8f7","#651d91","#9d3eaf","#b9a3d0","#5b5a5b",
                                "#8f8f8f"))+
  theme_classic()+
  theme(plot.title = element_text(hjust = 0.5))+
  guides(color=guide_legend(title = NULL))+
  theme(axis.title =element_text(size = 30,face = "bold",color = "black"),
        axis.line = element_line(size =1.2),
        axis.text = element_text(size = 25,face = "bold",color = "black"),
        axis.text.x = element_text(angle = 45, vjust =0.5),
        legend.text = element_text(size=15,face = "bold",color = "black"),
        legend.position = "right",
        legend.title = element_blank())+
  xlab("")+ylab("% of order")+guides(fill = guide_legend( ncol = 1, byrow = TRUE))
#ggsave(order_stacked_bar1,filename ='/home/wangdy/metagenomic_wl/plots/002_order_stacked_bar_3_8_10_months.pdf',width = 9, height = 9, useDingbats=FALSE)
groupB_3month=metadata$sample_id[grep(metadata$age,pattern = "3 month")]
groupA_10month=metadata$sample_id[grep(metadata$age,pattern = "10 month")]
colnames(order_abundance_table)=gsub("[.]","_",colnames(order_abundance_table))
diff_order<-FC_u_test(groupA=groupA_10month,
                      groupB=groupB_3month,
                      data = order_abundance_table)
diff_order$FDR=p.adjust(diff_order$Pvalue, "BH")
diff_order$log2FC=log2(diff_order$FC)
diff_order<-cbind(diff_order,order_abundance_table_mean[rownames(diff_order),c("3 month","10 month")])
#write.csv(diff_order,"./results/metagenomic_3mvs10m_abundance_diff_order.csv")



#######################PLS-DA####################
load("/home/wangdy/metagenomic_wl/data/metagenomic_wl_data.RData")
abundance_table<-abundance_table[,8:23]
scale_abundance<- t(scale(t(abundance_table), center = T, scale = T))
round(sum(scale_logc[1,]),2)  ## 要看小数点，不然sum结果不是0

df3vs10<-na.omit(scale_abundance)
group_3vs10<-factor(rep(c("3 month","10 month"),each=8))
oplsda_3vs10<-ropls::opls(t(df3vs10),    ## 样本在行，代谢物在列
                          group_3vs10, ## 分组
                          predI = 1,# OPLS设为1
                          orthoI = 1 # 正交分量数 pls=0,opls=1
                          # 当设置为NA时，执行OPLS，并使用交叉验证(最多9个正交分量)自动计算正交分量的数量。
)
vipVn_3vs10<-data.frame(vip=getVipVn(oplsda_3vs10))
vipVn_3vs10$vip_1<-if_else(vipVn_3vs10$vip>1,"T","F")
table(vipVn_3vs10$vip_1)
vipVn_3vs10<-vipVn_3vs10[order(vipVn_3vs10$vip,decreasing = T),]
vipVn_3vs10_plot<-vipVn_3vs10[1:15,]
rownames(vipVn_3vs10_plot)<-gsub("_"," ",rownames(vipVn_3vs10_plot))
vipVn_3vs10_plot$species=factor(rownames(vipVn_3vs10_plot),levels = rownames(vipVn_3vs10_plot)[15:1])
ggplot(vipVn_3vs10_plot,aes(x=vip,y=species))+geom_point()+theme_bw()+xlab("")+ylab("")
ggsave("~/metagenomic_wl/plots/005_vip.pdf",width = 4.5,height = 5.5)



# Step9. Network ----------------------------------------------------------

load("/home/wangdy/metagenomic_wl/data/metagenomic_wl_data.RData")
abundance_table<-abundance_table[,grep("^10",colnames(abundance_table))]
abundance_table<-abundance_table[rowSums(abundance_table)>0,]

# 加载包
library(igraph)
library(psych)

cor = corr.test(t(abundance_table),use="pairwise",method="spearman",adjust="fdr",alpha=.05)
cor.r = cor$r%>%as.data.frame() # 取相关性矩阵R值
cor.p = cor$p%>%as.data.frame() # 取相关性矩阵p值


###转换为长数据过滤
cor.r$node1 = rownames(cor.r)
cor.p$node1 = rownames(cor.p)

r = cor.r %>% gather(key="node2",value = "r",-node1)%>%data.frame()
p = cor.p %>% gather(key="node2",value = "p",-node1)%>%data.frame()

###将r值和p值合成一个数据表
cor.data<-merge(r,p,by=c("node1","node2"))

###保留保留p<0.05且|r|>0.5的变量间相关关系，添加网络属性
cor.data<-cor.data%>%
  filter(abs(r)>=0.3,p<=0.05,node1!=node2)%>%
  mutate(
    linetype = ifelse(r>0,"positive","negtive"),
    linesize = abs(r)
  )

###整理网络节点属性

library(dplyr)
library(tidyr)
####计算每个节点具有的连接数
c(as.character(cor.data$node1),as.character(cor.data$node2))%>%
  as_tibble()%>%
  group_by(value)%>%
  summarise(n=n())->vertices
colnames(vertices)<-c("node","n")
#发现cor.test问题？

#添加变量分类属性
phylum_info<-read.csv("/home/wangdy/metagenomic_wl/results/phylum_info.csv")
colnames(phylum_info)=c("node","phylum")
vertices %>% 
  select(-n)%>%
  left_join(phylum_info,by="node")->vertices
#按照节点属性排序
vertices$phylum=factor(vertices$phylum,levels = unique(vertices$phylum))
vertices = arrange(vertices,phylum)

#构建graph结构
g<-graph_from_data_frame(cor.data,vertices = vertices,directed = FALSE)
g

is_simple(g)
E(g)$weight<-1
is_weighted(g)
vcount(g)
ecount(g)

###计算节点连接数
V(g)$degree<-degree(g)
g

###graph保存到本地
write_graph(g,file="/home/wangdy/metagenomic_wl/results/cor_graph.gml",format = "gml")
net.data<-igraph::as_data_frame(g,what="both")$edges
write.csv(net.data,"/home/wangdy/metagenomic_wl/results/cor_net_data.csv",quote=FALSE,col.names = NA,row.names = FALSE)
vertices<-igraph::as_data_frame(g,what="both")$vertices
write.csv(vertices,"/home/wangdy/metagenomic_wl/results/cor_vertices.csv",quote=FALSE,col.names = NA,row.names = FALSE)

###准备网络图布局数据
layout1<-layout_in_circle(g)
layout2<-layout_with_fr(g)
layout3<-layout_on_grid(g)
layout4<-layout_as_star(g)
layout5<-layout_nicely(g)
layout6<-layout_with_gem(g)
layout7<-layout_on_sphere(g)

###设置绘图颜色
color<-c("mediumpurple4","palevioletred3","paleturquoise2","palegreen3","palegoldenrod","lightsalmon","indianred")
names(color)<-unique(V(g)$phylum)
V(g)$point.col<-color[match(V(g)$phylum,names(color))]#设置节点颜色

###设置边颜色
E(g)$color<-ifelse(E(g)$linetype=="positive","darkred","royalblue")

#pdf("/home/wangdy/metagenomic_wl/plots/007_speaman_cor_network_sphere_nolabel.pdf",width = 10,height = 15)
par(mar=c(1,1,1,1))
plot.igraph(g,layout=layout7,
            #节点颜色
            vertex.color=V(g)$point.col,
            #vertex.frame.color="black",
            vertex.border=V(g)$point.col,
            #节点大小
            shape=1,
            vertex.size=V(g)$degree*0.65,
            rescale=TRUE,
            #节点标签
            vertex.label=g$name,#g$name
            vertex.label.cex=0.5,
            vertex.label.dist=0,
            vertex.label.col="black",
            #链接属性
            edge.arrow.size=0.5,
            edge.width=abs(E(g)$r)*0.5,
            edge.curved=FALSE
            )
dev.off()

# Step10. lefse ----------------------------------------------------------

merged_abundance<-read.table("/home/wangdy/metagenomic_wl/data/merged_abundance_table.txt",header = T,row.names = 1)
merged_abundance<-merged_abundance[-1,-1]
colnames(merged_abundance)<-lapply(strsplit(colnames(merged_abundance),"_"),"[[",1)%>%unlist()%>%gsub("[.]","-",.)%>%gsub("X","",.)
merged_abundance<-merged_abundance[,grep("3-|10-",colnames(merged_abundance))]
merged_abundance<-merged_abundance[apply(merged_abundance, 1, sum)>0,]

write.csv(merged_abundance,"/home/wangdy/metagenomic_wl/results/000_lefse_3Mvs10M_input.csv")















