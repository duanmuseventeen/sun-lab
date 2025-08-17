rm(list = ls())#????R????

if (!requireNamespace("BiocManager", quietly = TRUE))
install.packages("BiocManager")
install.packages("wordcloud2")
BiocManager::install("maftools")



###library(TCGAbiolinks)
library(maftools)

workdir <- "D:/bioinformatics/work_temp/KRAS"
setwd(workdir)

cliquery <- read.csv("MSKCC_KRAS_clinical.csv")
## 第一列必须为Tumor_Sample_Barcode？？？
colnames(cliquery)[1] <- "Tumor_Sample_Barcode"

file <- "MSKCC_KRAS.maf"
maf <- read.maf(maf = file, clinicalData = cliquery, isTCGA = F)

oncoplot(maf = maf, top = 50)#????ѡ???ض?????

# 注释突变类型
col <- RColorBrewer::brewer.pal(n = 10, name = "Paired")
names(col) <- c("Frame_Shift_Del", "Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Ins", "In_Frame_Ins", "Splice_Site", "In_Frame_Del", "Nonstop_Mutation", "Translation_Start_Site", "Multi_Hit")

oncoplot(maf = maf, top = 20)#????ѡ???ض?????


# histology
#racecolors <- RColorBrewer::brewer.pal(n = 4, name = "Spectral")
#names(racecolors) <- c("LUAD", "LUSC", "LUNE", "NSCLC")

# 注释smoking
#statuscolors <- c("#2D9EE6", "#1CE66F")
#names(statuscolors) <- c("Ever", "Never")

# 注释sex
#gendercolors <- c("grey", "black")
#names(gendercolors) <- c("Female", "Male")

# 注释突变类型
groupcolors <- c("#FA3C19", "#0053FA")
names(groupcolors) <- c("other", "G12X")

annocolors <- list(
  #histology = racecolors,#ע?????ٴ?????????????Ӧ
  #smoking = statuscolors,#ע?????ٴ?????????????Ӧ
  #sex = gendercolors,
  group = groupcolors
)

gene<-c('KRAS','TP53','KEAP1','STK11','PTPRD','EGFR','ALK','BRAF')

#gene<-c('ALK','TP53')
oncoplot(maf = maf,
         colors = col,
         #top = 30,#显示top30基因
         clinicalFeatures = c("group"),
         annotationColor = annocolors,
         titleFontSize = 2,
         showTitle = T,
         writeMatrix = T,
         sortByAnnotation = TRUE,
         legendFontSize=2,#突变类型说明的大小
         removeNonMutated=T,#是否去掉突变
         annotationFontSize=2,#分组注释文字的大小
         ###sortByAnnotation = TRUE,#最左侧的是分组顺序
         genes=gene,#自定义基因集
         keepGeneOrder=T#按基因顺序
)


gene<-c('PTPRA','PTPRB','PTPRC','PTPRD','PTPRE','PTPRF','PTPRG','PTPRH','PTPRJ','PTPRK','PTPRM','PTPRN','PTPRO','PTPRN2','PTPRQ','PTPRR','PTPRS','PTPRT','PTPRU','PTPRZ1')
gene<-c('ACTB','ACTL6A','ACTL6B','ARID1A','ARID1B','ARID2','BCL11A','BCL11B','BCL7A','BCL7B','BCL7C','BICRA','BICRAL','BRD7','BRD9','DPF2','DPF3','PBRM1','PHF10','SMARCA1','SMARCA2','SMARCA3','SMARCA4','SMARCA5','SMARCAD1','SMARCAL1','SMARCB1','SMARCC1','SMARCC2','SMARCD1','SMARCD2','SMARCD3','SMARCE1','SS18')
gene<-c('ARID1A','ARID1B','ARID2','PBRM1','SMARCA4','SMARCB1','SMARCD1')

oncoplot(maf =maf, 
         fontSize = 0.8 ,#基因及突变率文字大小
         colors = col,#???û??????Ĵ?С
         showTumorSampleBarcodes = F ,#显示样本
         clinicalFeatures = c("cohort","sex"),#最左侧的是分组顺序
         annotationColor = annocolors,#?????ٴ?ע?͵???ɫ
         titleFontSize=2,#标题大小
         legendFontSize=1,#突变类型说明的大小
         removeNonMutated=T,#是否去掉突变
         writeMatrix=F,#????һ???????ļ?????ʱ??֪????ɶ??
         annotationFontSize=1,#分组注释文字的大小
         sortByAnnotation = TRUE,#最左侧的是分组顺序
         genes=gene,
         keepGeneOrder=F#按基因顺序
)

#????TOP_x?Ĺ?ͻ??
#exclusive/co-occurance event analysis on top 10 mutated genes.
Interact <- somaticInteractions(maf = maf, top = 25, pvalue = c(0.05, 0.1))
#??ȡPֵ??????Fisherȷ?и??ʷ?
Interact$gene_sets

tmb_table = tmb(maf = maf)   #默认以log10转化的TMB绘图
tmb_table = tmb(maf = maf,logScale = F)   #不log
write.csv(tmb_table,"tmb_results.csv")




#?????ض??????Ĺ?ͻ??
Interact <- somaticInteractions(maf = maf, genes = c('PTPRA','PTPRB','PTPRC','PTPRD','PTPRE','PTPRF','PTPRG','PTPRH','PTPRJ','PTPRK','PTPRM','PTPRN','PTPRO','PTPRN2','PTPRQ','PTPRR','PTPRS','PTPRT','PTPRU','PTPRZ1'), pvalue = c(0.05, 0.1))
#??ȡpֵ??????Fisherȷ?и??ʷ???????ͼ
Interact$gene_sets

#ͻ??????
plotmafSummary(maf = maf, rmOutlier = TRUE, addStat = 'median', dashboard = TRUE, titvRaw = FALSE)


#????Ϊ???ƴ???
#install.packages("wordcloud2")#??װһ?μ???
library(wordcloud2)
a <- as.data.frame(table(maf@data$Hugo_Symbol))#??��??ǰ?ĵ?MAF?ļ?
da <- subset(a,Freq >= 3) #3????minMut??????ֵ
wordcloud2(da)

#???»???ͻ??λ??ͼ????????ͼ????AAColΪ??????ͻ????????
lollipopPlot(maf = maf, gene = 'PTPRKRASACol = 'HGVSp_Short', showMutationRate = TRUE)#????֮????AI????һ??

#?????ò????ˣ?????
# ??ͼ
#pdf("oncoplotTop20_col.pdf", width = 15, height = 10)
oncoplot(
  maf = maf,
  colors = col, # ??ͻ????ɫ
  annotationColor = annocolors, # ???ٴ???Ϣ??ɫ
  top = 30,
  ## ??cliquery??Ҫչʾ??????????
  clinicalFeatures = c("race_list", "vital_status", "gender"), 
  titleFontSize = 2,
  annotationFontSize = 1.5,
  legendFontSize = 1.5, showTitle = F,
  writeMatrix = F
)
#dev.off()
