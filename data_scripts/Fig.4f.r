rm(list = ls())
stop("Source_Data_Fig.xlsx does not contain Fig.4f or its gene-expression and metabolite input matrices. Supply the original matrices before running this script.")
setwd("E:\\BaiduSyncdisk\\02_Microbiome\\07_article_mannuscript\\05_小麦manuscript\\03_返修\\10_new_cor")
library(vegan)
library(dplyr)
library(ggcor)
library(ggplot2)
library(linkET)
library(RColorBrewer)


head(df)
head(environment)
# 环境因子的相关性分析及展示
set.seed(123)
qcorrplot(correlate(environment), type = "lower", diag = FALSE,method = "spearman") + 
  geom_square()+
  scale_fill_gradient2(high = '#0173b2', mid = 'white',low = '#df8f06')  #颜色设置

# 计算OTU与环境因子之间的mantel test的r值和p值
###mantel_test() using 'bray' dist method for 'spec'.
# mantel_test() using 'euclidean' dist method for 'env'
df_mantel <- mantel_test(df,environment,mantel_fun = "mantel",
                         spec_select = list(up_regulated = 1:204,
                                            down_regulated = 205:223))#将数据分组

df_mantel <- df_mantel %>% 
  mutate(df_r = cut(r, breaks = c(-Inf, 0.1, 0.5, 0.9, Inf),
                    labels = c("< 0.1", "0.1 - 0.5", "0.5 - 0.9", ">= 0.9")),#定义Mantel的R值范围标签
         df_p = cut(p, breaks = c(-Inf, 0.01, 0.05, Inf),
                    labels = c("< 0.01", "0.01 - 0.05", ">= 0.05")))#定义Mantel的P值范围标签
write.table(df_mantel,file = "mantel_result_link_up_down_genes_20met.txt",sep = "\t",quote = F,row.names = F)

###绘图

qcorrplot(correlate(environment), type = "lower", diag = FALSE,method = "spearman") +
  geom_circle2()+
  scale_fill_gradientn(colours = colorRampPalette(colors =c("#0099CC","white","#D272A5"),space="Lab")(20),
                       limits = c(-1, 1),
                       breaks = seq(-1,1,0.5))+  #颜色设置
  geom_mark(r = NA,sig_thres = 0.05, size = 5, colour = "black",only_mark = TRUE)+ #显著性标签
  geom_couple(df_mantel, aes(colour = df_p,size = df_r),
              curvature = nice_curvature())+
  scale_size_manual(values = c(0.5, 1, 1.5, 2))+#连线粗细设置
  # scale_color_manual(values = c("#8DD3C7","blue","#BC80BD"))+#线条颜色设置
  scale_colour_manual(values = c( "#54A4CC","#E19EC4","#D2D2D2")) +
  guides(fill = guide_colorbar(title = "spearman's r", order = 1),#图例相关设置
         size = guide_legend(title = "Mantel's r",order = 2),
         color = guide_legend(title = "Mantel's p", order = 3),
         linetype = "none")
ggsave("DEGgenes_mantel_test_spearman_20met_lower.pdf",height = 10,width = 15)
a <- correlate(environment,method = "spearman")
write.table(a$r,file = "20_met_r.txt",sep = "\t",quote = F,row.names = T)
write.table(a$p,file = "20_met_p.txt",sep = "\t",quote = F,row.names = T)
