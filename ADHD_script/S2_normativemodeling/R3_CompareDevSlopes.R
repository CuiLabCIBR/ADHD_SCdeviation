library(ggplot2)
library(tidyverse)
library(mgcv)
library(readxl)
library(openxlsx)
library(parallel)
library(gamlss)
library(scales)
library(corrplot)
library(effsize)
library(coin)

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

# load data
SCdata <- readRDS(paste0(interfileFolder, '/SCdata_Yeo',Yeoresolution, '_CV75_sumSCinvnode.sum.msmtcsd.merge.rds'))
SCdata$sex <- as.factor(SCdata$demo_sex_v2)
SCdata <- SCdata %>% mutate(WB_SCmean = rowMeans(dplyr::select(.,starts_with("SC."))))

SCdata.TD.trainset <- readRDS(paste0(interfileFolder, "/SCdata.TD.trainset_SCYeo", element_num, ".rds"))
SCdata.TD.testset <- readRDS(paste0(interfileFolder, "/SCdata.TD.testset_SCYeo", element_num, ".rds"))
SCdata.ADHD <- SCdata %>% filter(if_TD == 0)

mod.TD.sum <- readRDS(paste0(interfileFolder, "/GAMLSS_Yeo", Yeoresolution,".TDtraining.sum.rds"))
mod.ADHD.sum <- readRDS(paste0(interfileFolder, "/GAMLSS_Yeo", Yeoresolution,".ADHD.sum.rds"))
source(paste0(functionFolder, "/Construct_gamlss_set.R"))
source(paste0(functionFolder, "/plotmatrix.R"))
source(paste0(functionFolder.SCDev, '/SCrankcorr.R'))

deviationdf <- readRDS(paste0(interfileFolder, '/SCdata_Yeo',Yeoresolution, '_CV75_sumSCinvnode.deviations_TDtest_ADHD.rds'))

# Derivative
################
DerivativeTD.sum <- readRDS(paste0(interfileFolder, "/FirstDeirvative_GAMLSS_Yeo", Yeoresolution,".TDtraining.sum.rds"))
DerivativeADHD.sum <- readRDS(paste0(interfileFolder, "/FirstDeirvative_GAMLSS_Yeo", Yeoresolution,".ADHD.sum.rds"))

DerivativeTD.avg <- lapply(DerivativeTD.sum, function(x) mean(x$derivativemean))
DerivativeTD.avg <- unlist(DerivativeTD.avg)
DerivativeADHD.avg <- lapply(DerivativeADHD.sum, function(x) mean(x$derivativemean))
DerivativeADHD.avg <- unlist(DerivativeADHD.avg)

CentileTD.P50.1 <- lapply(mod.TD.sum, function(x) (x$centiles_strat[[1]][3,1]+x$centiles_strat[[2]][3,1])/2)
CentileTD.P50.1 <- unlist(CentileTD.P50.1)

CentileADHD.P50.1 <- lapply(mod.ADHD.sum, function(x) (x$centiles_strat[[1]][3,1]+x$centiles_strat[[2]][3,1])/2)
CentileADHD.P50.1 <- unlist(CentileADHD.P50.1)

Derivative.df <- data.frame(SClabel= paste0("SC.", 1:element_num), 
                            DerivativeTD.avg=DerivativeTD.avg / CentileTD.P50.1, 
                            DerivativeADHD.avg=DerivativeADHD.avg / CentileADHD.P50.1)

### Assign Connection Types
matindex <- matrix(NA, 15, 15)
matindex[lower.tri(matindex, diag = T)] <- 1:element_num
Type.S <- as.numeric(matindex[1:4, 1:4])
Type.SA <- as.numeric(matindex[5:15, 1:4])
Type.A <- as.numeric(matindex[5:15, 5:15])

Type.S <- Type.S[! is.na(Type.S)]
Type.SA <- Type.SA[! is.na(Type.SA)]
Type.A <- Type.A[! is.na(Type.A)]

Derivative.df$Type <- NA
Derivative.df$Type[Type.S] <- "SS"
Derivative.df$Type[Type.A] <- "AA"
Derivative.df$Type[Type.SA] <- "SA"

# T test for three type
resultdf <- data.frame(Type=c("SS", "AA", "SA"), Tvalue=rep(NA, 3),df=rep(NA, 3), Pvalue=rep(NA, 3), cohend=rep(NA, 3))
n=0
Derivative.df.l <- Derivative.df %>% pivot_longer(
  cols = c(DerivativeTD.avg, DerivativeADHD.avg),
  names_to = "group",
  values_to = "Derivative.avg"
)%>%
  mutate(group = ifelse(group == "DerivativeTD.avg", "TD", "ADHD"))

for (t in c("SS", "AA", "SA")){
  df.tmp <- Derivative.df.l %>% filter(Type == t)

  ttest.res <- t.test(Derivative.avg ~ group, data=df.tmp, paired = T)
  df <- ttest.res$parameter
  difference <- df.tmp %>% group_by(SClabel) %>% 
    summarise(diff = Derivative.avg[group=="ADHD"]-Derivative.avg[group=="TD"])
  cohend.tmp <- mean(difference$diff) / sd(difference$diff) 
  n=n+1
  resultdf$Tvalue[n] <- ttest.res$statistic
  resultdf$df[n] <- as.numeric(df)
  resultdf$Pvalue[n] <- ttest.res$p.value
  resultdf$cohend[n] <- cohend.tmp
}
resultdf$Pvalue.fdr <- p.adjust(resultdf$Pvalue, method = "fdr")
print(resultdf)
#   Type     Tvalue df      Pvalue     cohend Pvalue.fdr
# 1   SS  1.1495548  9 0.279957724  0.3635212 0.38823236
# 2   AA -2.8597601 65 0.005693769 -0.3520121 0.01708131
# 3   SA -0.8716647 43 0.388232360 -0.1314084 0.38823236

stats_df <- Derivative.df.l %>% group_by(Type, group) %>%
  summarise(
    mean_deviation = mean(Derivative.avg, na.rm = TRUE),
    sd_deviation = sd(Derivative.avg, na.rm = TRUE),
    .groups = "drop"
  )

stats_df$group <- factor(stats_df$group, levels = c("TD", "ADHD"))
stats_df$Type <- factor(stats_df$Type, levels = c("SS", "SA", "AA"))
barplot <- ggplot(stats_df, aes(x = Type, y = mean_deviation, fill = group)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_errorbar(
    aes(ymin = mean_deviation - sd_deviation, ymax = mean_deviation + sd_deviation),
    position = position_dodge(width = 0.8),
    width = 0.25,
    color = "black"
  ) +
  labs(
    x = "Type of connections",
    y = "Developmental slope",
    fill = NULL
  ) +
  scale_fill_manual(values = c("gray", "#B2182B")) +
  theme_classic()+
  theme(axis.text=element_text(size=18.4, color="black"), 
        axis.title =element_text(size=18.4, color="black"),aspect.ratio = 0.95,
        plot.background=element_rect(fill="white"),
        panel.background=element_rect(fill="white"),
        plot.title = element_text(size=16, hjust = 0.5),
        legend.text = element_text(size=18.5, color="black"), legend.title = element_text(size=20, color="black"))
barplot
ggsave(paste0(FigureFolder, "/Normative_Trajectory/DevSlopes_barplotm.tiff"), barplot, width=17, height =15.7, units = "cm", create.dir = TRUE)


