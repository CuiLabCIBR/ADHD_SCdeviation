library(ggplot2)
library(tidyverse)
library(R.matlab)
library(ppcor)

rm(list=ls())
# set resolution
Yeoresolution <- 17
if (Yeoresolution == 7){
  Yeoresolution.delLM = 6
}else if (Yeoresolution == 17){
  Yeoresolution.delLM = 15
}
element_num <- Yeoresolution.delLM*(Yeoresolution.delLM+1)/2

# input directory
wd <- getwd()
homepath <- str_split_i(wd, "Normative_model", 1)
demopath <- paste0(homepath, '/Normative_model/demography')
interfileFolder <- paste0(homepath, '/Normative_model/interfileFolder_ABCD')
functionFolder <- paste0(homepath, "/Normative_model/functions")
resultFolder <- paste0(homepath, "/Normative_model/results_ABCD")
functionFolder.SCDev <- paste0(homepath, "/SC_development/Rcode_SCdevelopment/gamfunction")
FigureFolder <- paste0(homepath, '/Normative_model/Figures_ABCD/Yeo', Yeoresolution,'/CV75')
source(paste0(functionFolder.SCDev, '/SCrankcorr.R'))

## load data
DistanceYeo17 <- readMat("D:/xuxiaoyu/Atlas/CBIG-stable_projects-brain_parcellation-Schaefer2018_LocalGlobal/S376Yeo17_SArank_distance.mat")
deviationdf <- readRDS(paste0(interfileFolder, '/SCdata_Yeo',Yeoresolution, '_CV75_sumSCinvnode.deviations_TDtest_ADHD.rds'))
gamresultsum.df.ADHD <- readRDS(paste0(interfileFolder, '/AllSCDeviation_NormSymptom_Age_Yeo', Yeoresolution,'_CV75_ADHD_randsigm.rds'))
gamresultsum.df.TD <- readRDS(paste0(interfileFolder, '/AllSCDeviation_NormSymptom_Age_Yeo', Yeoresolution,'_CV75_TD_randsigm.rds'))
gamresultsum.df.ADHD.SC <- gamresultsum.df.ADHD[str_detect(gamresultsum.df.ADHD$parcel, "SC."),]
gamresultsum.df.TD.SC <- gamresultsum.df.TD[str_detect(gamresultsum.df.TD$parcel, "SC."),]
rm(gamresultsum.df.ADHD); rm(gamresultsum.df.TD)

## 1. Mean Deviation ~ S-A axis
# ADHD
deviationdf.ADHD <- deviationdf %>% filter(if_TD=="ADHD")
deviationSCmat.ADHD <- deviationdf.ADHD %>% dplyr::dplyr::select(ends_with("_deviationZ") & starts_with("SC."))
deviationSCmat.mean.ADHD <- base::colMeans(deviationSCmat.ADHD)
deviationSCmat.ADHD.df <- data.frame(SClabel = names(deviationSCmat.ADHD), 
                                     deviationMean = deviationSCmat.mean.ADHD)
deviationSCmat.ADHD.df$if_TD <- "ADHD"
# TD
deviationdf.TD <- deviationdf %>% filter(if_TD=="TD")
deviationSCmat.TD <- deviationdf.TD %>% dplyr::dplyr::select(ends_with("_deviationZ") & starts_with("SC."))
deviationSCmat.mean.TD <- base::colMeans(deviationSCmat.TD)
deviationSCmat.TD.df <- data.frame(SClabel = names(deviationSCmat.TD), 
                                     deviationMean = deviationSCmat.mean.TD)
deviationSCmat.TD.df$if_TD <- "TD"

rankdf <- SCrankcorr(deviationSCmat.ADHD.df, "deviationMean", Yeoresolution.delLM, T)
rankdf$SClabel <- paste0("SC.", 1:120, "_deviationZ")

# Merge data
deviationSCmat.df <- rbind(deviationSCmat.ADHD.df, deviationSCmat.TD.df) %>% left_join(
  dplyr::select(rankdf, SClabel, SCrank), by="SClabel"
)

deviationSCmat.ADHD.df <- deviationSCmat.ADHD.df %>% 
  left_join(dplyr::select(rankdf, SClabel, SCrank), by="SClabel") %>%
  mutate(distance = DistanceYeo17$dist.matrix.avg[lower.tri(DistanceYeo17$dist.matrix.avg, diag=T)])

deviationSCmat.ADHD.df.clean <- deviationSCmat.ADHD.df %>% filter(distance > 0)

deviationSCmat.TD.df <- deviationSCmat.TD.df %>% 
  left_join(dplyr::select(rankdf, SClabel, SCrank), by="SClabel") %>%
  mutate(distance = DistanceYeo17$dist.matrix.avg[lower.tri(DistanceYeo17$dist.matrix.avg, diag=T)])

deviationSCmat.TD.df.clean <- deviationSCmat.TD.df %>% filter(distance > 0)


## Compute correlation in each group
corr.ADHD <- pcor.test(deviationSCmat.ADHD.df.clean$deviationMean, deviationSCmat.ADHD.df.clean$SCrank, 
                       deviationSCmat.ADHD.df.clean$distance, method = "spearman")
# estimate      p.value statistic   n gp   Method
# 1 0.3325345 0.0005628564  3.561091 105  1 spearman

corr.TD <- pcor.test(deviationSCmat.TD.df.clean$deviationMean, deviationSCmat.TD.df.clean$SCrank, 
                       deviationSCmat.TD.df.clean$distance, method = "spearman")
#   estimate   p.value statistic   n gp   Method
# 1 0.1261214 0.2020452  1.284016 105  1 spearman

deviationSCmat.df <- deviationSCmat.df %>% 
  left_join(dplyr::select(deviationSCmat.TD.df, SClabel, distance), by="SClabel")
deviationSCmat.df <- deviationSCmat.df %>% filter(distance > 0)
## interaction
lmmod <- lm(deviationMean ~ SCrank * if_TD + distance, data=deviationSCmat.df)
lmmod.null <- lm(deviationMean ~ SCrank + if_TD + distance, data=deviationSCmat.df)
anova(lmmod, lmmod.null)
# F=5.15, P=0.02425 *

## Plot
residual.ADHD <- residuals(lm(deviationMean ~ distance, data = deviationSCmat.ADHD.df.clean))
residual.TD <- residuals(lm(deviationMean ~ distance, data = deviationSCmat.TD.df.clean))

deviation.all <- data.frame(residual=c(residual.ADHD, residual.TD), if_TD=c(rep("ADHD",105), rep("TD",105)),
                            SCrank=c(deviationSCmat.ADHD.df.clean$SCrank, deviationSCmat.TD.df.clean$SCrank))
deviation.all$if_TD <- factor(deviation.all$if_TD, levels = c("TD", "ADHD"))

scatter <- ggplot(data=deviation.all)+
  geom_point(aes(x=SCrank, y=residual, color=if_TD), size=1.8)+
  geom_smooth(aes(x=SCrank, y=residual, fill=if_TD), method ="lm", color="black", alpha=0.3, linewidth=1.2)+
  scale_color_manual(values = c("gray", "#B2182B"), labels=c("TD test", "ADHD"))+
  scale_fill_manual(values = c("gray", "#B2182B"), labels=c("TD test", "ADHD"))+
  labs(x="S-A connectional axis rank", y="Average SC deviation \n(distance-adjusted)", color=NULL, fill=NULL)+
  #scale_y_continuous(breaks = c(-0.015, -0.010, -0.005,0, 0.005, 0.010), labels = c(-15,-10, -5, 0, 5, 10))+
  scale_y_continuous(breaks = c(-0.1, 0, 0.1))+
  scale_x_continuous(breaks = c(0,20,40,60,80,100,120))+
  theme_classic()+
  theme(axis.text=element_text(size=20, color="black"), 
        axis.title =element_text(size=20, color="black"),aspect.ratio = 1,
        plot.background=element_rect(fill="white"),
        panel.background=element_rect(fill="white"),
        plot.title = element_text(size=20, hjust = 0.5),
        legend.text = element_text(size=20, color='black'),
        legend.position = c(0.75, 0.15),
        legend.justification = c(0, 1),
        legend.background = element_blank(),
        legend.key = element_blank())
scatter
ggsave(paste0(FigureFolder, '/Normative_Trajectory/AvgDeivation_SCrankcorr_Interaction_ControlDistance.tiff'),scatter, width=17, height =16, units = "cm", create.dir = TRUE)

## Age effects
gamresultsum.df.ADHD.SC <- gamresultsum.df.ADHD.SC %>% 
  left_join(dplyr::select(deviationSCmat.TD.df, SClabel,SCrank, distance), join_by(parcel==SClabel))
gamresultsum.df.TD.SC <- gamresultsum.df.TD.SC %>% 
  left_join(dplyr::select(deviationSCmat.TD.df, SClabel,SCrank, distance), join_by(parcel==SClabel))

gamresultsum.df.ADHD.clean <- gamresultsum.df.ADHD.SC %>% filter(distance > 0)
gamresultsum.df.TD.clean <- gamresultsum.df.TD.SC %>% filter(distance > 0)

corr.ADHD <- pcor.test(gamresultsum.df.ADHD.clean$partialRsq, gamresultsum.df.ADHD.clean$SCrank, 
                       gamresultsum.df.ADHD.clean$distance, method = "spearman")
#    estimate      p.value statistic   n gp   Method
# 1 -0.3406397 0.0004027012  -3.65913 105  1 spearman

corr.TD <- pcor.test(gamresultsum.df.TD.clean$partialRsq, gamresultsum.df.TD.clean$SCrank, 
                       gamresultsum.df.TD.clean$distance, method = "spearman")
#   estimate    p.value statistic   n gp   Method
# 1 -0.1814572 0.06525937 -1.863565 105  1 spearman

residual.ADHD <- residuals(lm(partialRsq ~ distance, data = gamresultsum.df.ADHD.clean))
residual.TD <- residuals(lm(partialRsq ~ distance, data = gamresultsum.df.TD.clean))

deviation.all <- data.frame(residual=c(residual.ADHD, residual.TD), if_TD=c(rep("ADHD",105), rep("TD",105)),
                            SCrank=c(gamresultsum.df.ADHD.clean$SCrank, gamresultsum.df.TD.clean$SCrank))
deviation.all$if_TD <- factor(deviation.all$if_TD, levels = c("TD", "ADHD"))
scatter <- ggplot(data=deviation.all)+
  geom_point(aes(x=SCrank, y=residual, color=if_TD), size=1.8)+
  geom_smooth(aes(x=SCrank, y=residual, fill=if_TD), method ="lm", color="black", alpha=0.3, linewidth=1.2)+
  scale_color_manual(values = c("gray", "#B2182B"), labels=c("TD test", "ADHD"))+
  scale_fill_manual(values = c("gray", "#B2182B"), labels=c("TD test", "ADHD"))+
  labs(x="S-A connectional axis rank", y=expression("Age effect (partial " * italic(R)^2*", distance-adjusted)"), color=NULL, fill=NULL)+
  scale_x_continuous(breaks = c(0,20,40,60,80,100,120))+
  theme_classic()+
  theme(axis.text=element_text(size=20, color="black"), 
        axis.title =element_text(size=20, color="black"),aspect.ratio = 1.02,
        plot.background=element_rect(fill="white"),
        panel.background=element_rect(fill="white"),
        plot.title = element_text(size=20, hjust = 0.5),
        legend.text = element_text(size=20, color='black'),
        legend.position = c(0.75, 0.99),
        legend.justification = c(0, 1),
        legend.background = element_blank(),
        legend.key = element_blank())
scatter
ggsave(paste0(FigureFolder, '/SCstrength_Age/Deviationcompare/DeviationRsq_SCrankcorr_ControlDistance.tiff'),
       scatter, width=17, height =16, units = "cm", create.dir = TRUE)

## interaction
gamresultdf <- rbind(gamresultsum.df.ADHD.clean[,c("partialRsq", "SCrank", "distance")],
                     gamresultsum.df.TD.clean[,c("partialRsq", "SCrank", "distance")])
gamresultdf$if_TD <- c(rep("ADHD",105), rep("TD",105))

lmmod <- lm(partialRsq ~ SCrank * if_TD + distance, data=gamresultdf)
lmmod.null <- lm(partialRsq ~ SCrank + if_TD + distance, data=gamresultdf)
anova(lmmod, lmmod.null)
# F=9.8258, P=0.001973 **
