setwd("/data/Figure1c")
library(multcompView)
library(tidyverse)
library(tibble)

set.seed(123)
df <- read.table("Shannon.txt",header = T,sep = "\t",check.names = F)
df$Group <- factor(df$Group,levels = c("BMS-RS","RMS-RS","PMS-RS"))

df$Shannon <- as.numeric(df$Shannon)
anova_Shannon <- aov(Shannon~Group,data=df)
summary(anova_Shannon)

#Normality testing was performed on the data.
lm1<-lm(Shannon~Group,data=df)
summary(lm1)
anova(lm1)
hist(lm1$residuals)
shapiro.test(lm1$residuals)

# Multiple pairwise comparisons were conducted using Tukey’s HSD test
tukey_Shannon <- TukeyHSD(anova_Shannon)
cld <- multcompView::multcompLetters4(anova_Shannon,tukey_Shannon)

dt <- df %>% group_by(Group) %>% 
  summarise(w=mean(Shannon), sd = sd(Shannon),max = max(Shannon)) %>%
  arrange(desc(w)) %>%
  ungroup() %>%
  left_join(.,as.data.frame.list(cld$Group) %>% select(1) %>% 
              rownames_to_column("Group"))

mycolor<-c("#D8E9F7","#D6C4DD","#DFABCF")

p_Shannon <- ggplot(data = df,mapping = aes(x = Group,y = Shannon,fill = Group)) + 
  stat_boxplot(geom="errorbar",position = position_dodge(0.75),width = 0.3) +
  geom_boxplot(aes(fill = Group),outlier.shape = NA) + 
  geom_point(aes(color = Group), position=position_jitterdodge(jitter.width = 0.05, dodge.width = 0.75),alpha = 0.6) +
  geom_text(data = dt, aes(x = Group,y = max, label = Letters), nudge_x = 0.05, nudge_y = 0.5) +
  theme_bw()+
  ylim(4.5,max(df$Shannon) + 1)+
  scale_fill_manual(values = mycolor)+
  scale_color_manual(values = mycolor)

ggsave("Figure1c_Shannon.pdf",width = 6,height = 4)
