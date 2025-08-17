rm(list = ls())#????R????
library("survival")
library("survminer")
#?????Ͻ?import ?????ļ?

workdir <- "D:/bioinformatics/work_temp/EGFR/revision"
setwd(workdir)
testData <- read.csv("F6A-new.csv")

fit <- survfit(Surv(pfs, status) ~ group, data = testData)
print(fit)

#Summary of survival curves
#summary(fit)
# Access to the sort summary table
#summary(fit)$table

#d <- data.frame(time = fit$time,n.risk = fit$n.risk,n.event = fit$n.event,n.censor = fit$n.censor,surv = fit$surv,upper = fit$upper,lower = fit$lower)
#head(d)

#???Ի????? -Ŀǰ??ã?????Change color, linetype by strata, risk.table color by strata
p3 <-ggsurvplot(fit,
                size = 0.6,#curve line
                censor.size = 6, #censor point size
                legend.title="No. at risk",#???ӱ???
                pval.method=F,#??ʾ???鷽??
                pval = T, pval.size=5,#??ʾpֵ
                conf.int = F,#??ʾ????????????
                ##censor.shape = 123, #ɾʧ??????״
                pval.coord = c(0, 0.03), #????Pval??λ?ã?ע??????????HR&95CI????һ??
                break.time.by = 10,#X????С??λ
                xlim = c(0, 50),#????????ʱ?䷶Χ
                risk.table = TRUE, # Add risk table
           risk.table.col = "strata", # Change risk table color by groups
           xlab = "PFS (months)",   # customize X axis label.?ı?X??????Progression Free
           linetype = "strata", # Change line type by groups
           legend.labs =
             c("chemo","ICI-mono","ICI+AA","ICI+chemo","ICI+chemo+AA"),    # change legend labels.?ı???????ǩ
           ggtheme = theme_bw(), # Change ggplot2 theme
           palette = c("#000000","#BD9C64","#F5AFAF","#34D973","#B206F5"))
p3



c("20ins","classical","G719X","L861Q","other","S768I"),    # change legend labels.?ı???????ǩ
ggtheme = theme_bw(), # Change ggplot2 theme
palette = c("#0000FF","#0B8C55","#F5AFAF","#F4AF19","#AD0009","#F40A98"))#?????Ǹı???????ɫ??






  c("chemo","ICI-mono","ICI+AA","ICI+chemo","ICI+chemo+AA"),    # change legend labels.?ı???????ǩ
ggtheme = theme_bw(), # Change ggplot2 theme
palette = c("#000000","#BD9C64","#F5AFAF","#34D973","#B206F5"))#?????Ǹı???????ɫ??

  c("G12X","non-G12X"),    # change legend labels.?ı???????ǩ
ggtheme = theme_bw(), # Change ggplot2 theme
palette = c("#000099","#AD0000"))#?????Ǹı???????ɫ??


  c("20ins","classical","uncommon"),    # change legend labels.?ı???????ǩ
palette = c("#0000FF","#0B8C55","#DB1F00"))#?????Ǹı???????ɫ??

res_cox<-coxph(Surv(PFS, event) ~ group, data = testData)
p3$plot = p3$plot + ggplot2::annotate("text",x = 25, y = 0.24,
                                      label = paste("HR=",round(summary(res_cox)$conf.int[1],2))) + ggplot2::annotate("text",x = 25, y = 0.16,
                                                                                                                      label = paste("(","95%CI:",round(summary(res_cox)$conf.int[3],2),"-",round(summary(res_cox)$conf.int[4],2),")",sep = ""))+
  ggplot2::annotate("text",x = 25, y = 0.08,
                    label = paste("p=",round(summary(res_cox)$coef[5],4)))
p3



#?ֶ?????HR????????????
p3$plot = p3$plot + ggplot2::annotate("text",x = 25, y = 0.24,
                                      label = paste("HR=")) + ggplot2::annotate("text",x = 25, y = 0.16,
                                                                                label = paste("95%CI:"))
p3
#######??????ʱ???ã???????
#######??????ʱ???ã???????
#######??????ʱ???ã???????
###????COX?ع?hazard ratioֵ??????Ϣ
res_cox<-coxph(Surv(DFS, DFSstatus) ~ group, data = testData)
p3$plot = p3$plot + ggplot2::annotate("text",x = 25, y = 0.24,
                                      label = paste("HR=",round(summary(res_cox)$conf.int[1],2))) + ggplot2::annotate("text",x = 25, y = 0.16,
                                                                                                                       label = paste("(","95%CI:",round(summary(res_cox)$conf.int[3],2),"-",round(summary(res_cox)$conf.int[4],2),")",sep = ""))+
  ggplot2::annotate("text",x = 25, y = 0.08,
                    label = paste("p=",round(summary(res_cox)$coef[5],4)))
p3

#????Ϊ??һ?ָ??Ի?,??ʱ?ò???
ggsurvplot(
  fit,                     # survfit object with calculated statistics.
  censor.shape = 124,censor.size = 2,conf.int = FALSE, #ɾʧ??????״?ʹ?С
  pval = TRUE,             # show p-value of log-rank test.
  conf.int = TRUE,         # show confidence intervals for 
  # point estimaes of survival curves.
  conf.int.style = "step",  # customize style of confidence intervals
  xlab = "Time in days",   # customize X axis label.?ı?X??????
  break.time.by = 200,     # break X axis in time intervals by 200.
  ggtheme = theme_light(), # customize plot and risk table with a theme.
  risk.table = "abs_pct",  # absolute number and percentage at risk.
  risk.table.y.text.col = T,# colour risk table text annotations.
  risk.table.y.text = FALSE,# show bars instead of names in text annotations
  # in legend of risk table.
  ncensor.plot = TRUE,      # plot the number of censored subjects at time t
  surv.median.line = "hv",  # add the median survival pointer.
  legend.labs = 
    c("Male", "Female"),    # change legend labels.
  palette = 
    c("#E7B800", "#2E9FDF") # custom color palettes.
)
