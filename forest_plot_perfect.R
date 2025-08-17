rm(list = ls())#????R????
library(forestplot)
workdir <- "D:/bioinformatics/work_temp/EGFR"
setwd(workdir)
mydata <- read.csv('OP-OS-forest.csv',header = FALSE)
#tiff('Figure 1.tiff',height = 6000,width = 4000,res= 600)
forestplot(labeltext = as.matrix(mydata[,1:7]),
           #前7列作为文本展示
           mean = mydata$V8, #均值
           lower = mydata$V9, #下限
           upper = mydata$V10, #上限
           is.summary = c(F,F,F,F,F,F,F,F,F,F),#TRUE则为汇总值，加粗
           txt_gp = fpTxtGp(ticks = gpar(cex=0.8),xlab = gpar(cex = 0.8),cex=1),#?��?????x???̶ȴ?С??x????ǩ??С??ǰ???????ִ?С
           graphwidth=unit(40,"mm"),  ##ɭ??ͼ?Ŀ???
           xticks = c(0,1,2),#2???X轴刻度线        
           clip = c(0,2), #1???可信区间展示范围        
           ci.vertices.height = 0.05,
           zero = 1, #????设置参照值，HR为        
           boxsize = 0.2, #4???点估计的大小    
           lineheight = unit(8,'mm'),#????ͼ??行距  
           colgap = unit(4,'mm'),#4????ͼ??列间距
           lwd.zero = 2,#???ò3??参考线粗细    
           lwd.ci = 1,#?????2??区间估计线的粗细
           lwd.xaxis=1,#????X????2ĴX轴的粗细xlog=FALSE,
           grid = FALSE,
           lty.ci = 1,
           col=fpColors(box='#458B00',  summary= "#8B008B",lines = 'black',zero = '#7AC5CD'),
           #ʹ??fpColors定义图形元素的颜色，从左到右依次为点估计方形，汇总值，区间估计线，参考线t                 Atezo                              Doce?ɾ轴标签   
           xlab="atezolizumab docetaxol",
           graph.pos = 7)#????ɭ??ͼ??λ?ã???森林图位置，此处为第七列出现

