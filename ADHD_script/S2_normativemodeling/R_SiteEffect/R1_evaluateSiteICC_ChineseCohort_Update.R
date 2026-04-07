
## This script is used to evaluate the site differences.
## ICC

library(ggplot2)
library(tidyverse)
library(lme4)
library(lmerTest)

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
interfileFolder <- paste0(homepath, '/Normative_model/interfileFolder_EFNYnoCCNPUpdate')
functionFolder <- paste0(homepath, "/Normative_model/functions")
resultFolder <- paste0(homepath, "/Normative_model/results_EFNYnoCCNPUpdate")
functionFolder.SCDev <- paste0(homepath, "/SC_development/Rcode_SCdevelopment/gamfunction")
FigureFolder <- paste0(homepath, '/Normative_model/Figures_EFNYnoCCNPUpdate/Yeo', Yeoresolution,'/CV75')

source(paste0(functionFolder, "/plotmatrix.R"))

deviationdf <- readRDS(paste0(interfileFolder, '/SCdata_Yeo',Yeoresolution, '_CV75.deviations_ADHD_All.rds'))

## ADHD
deviationdf.ADHD <- deviationdf %>% filter(visit=="0")
deviationdf.ADHD$site <- deviationdf.ADHD$site %>% droplevels()

ICC.ADHD <- data.frame(SClabel=paste0("SC.", 1:element_num, "_deviationZ"), 
                     ICC_site=rep(NA, element_num), failcoverged=rep(NA, element_num))

for (i in 1:element_num){
  region <- paste0("SC.", i, "_deviationZ")
  formula.lm <- as.formula(sprintf("%s ~ age + mean_fd + sex + (1|site)", region))
  m <- lmer(formula.lm, data=deviationdf.ADHD,
            control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
  
  vc <- as.data.frame(VarCorr(m))
  var_site <- vc$vcov[vc$grp == "site"]
  var_res  <- attr(VarCorr(m), "sc")^2
  
  ICC_site <- var_site / (var_site + var_res)
  ICC.ADHD$ICC_site[i] = ICC_site
  if (! is.null(m@optinfo$conv$lme4$messages)){
    ICC.ADHD$failcoverged[i] = str_detect(m@optinfo$conv$lme4$messages, "fail")
  }else{
    ICC.ADHD$failcoverged[i] = 0
  }
}

## Plot
lmthr <- max(ICC.ADHD$ICC_site) # 0.1843629
describe(ICC.ADHD$ICC_site)
#    vars   n mean   sd median trimmed mad min max range skew kurtosis se
# X1    1 120 0.02 0.04      0    0.01   0   0 0.18  0.18  2.4     5.24  0
summary(ICC.ADHD$ICC_site)
#     Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.00000 0.00000 0.00000 0.02098 0.02131 0.18436 

axeslabels=c("VS.P", "SM.A", "VS.C", "SM.B", "DA.A", "DA.B", "FP.C", "DM.C", "VA.A", "TP", "FP.A", "VA.B", "DM.A", "FP.B", "DM.B") 
axeslabelsGap=T
PaletteSet <- list(Name="RdBu", drirection=-1, lmmin = -lmthr, lmmax = lmthr, anglex=0, angley=0,
                   hjustx = 1, hjusty = 1, vjustx = 1, vjusty=0.5)

ICCADHD <- plotmatrix(dataname="ICC.ADHD", variable="ICC_site", 
                    ds.resolution=Yeoresolution.delLM, Pvar=NA, 
                    NAcol="gray", lmthr=NA, axeslabels=axeslabels, 
                    axeslabelsGap=F, linerange_frame=NA, PaletteSet=PaletteSet, Pvar.noFDR=NA)
ICCADHD

ggsave(paste0(FigureFolder, "/SiteEffects/Site_ICC_ADHD.tiff"), ICCADHD, height = 14, width = 16.5, units = "cm")


#### Statistical test
## ADHD
for (i in 1:element_num){
  region <- paste0("SC.", i, "_deviationZ")
  formula.lm <- as.formula(sprintf("%s ~ age + mean_fd + sex + factor(site)", region))
  formula.null <- as.formula(sprintf("%s ~ age + mean_fd + sex", region))
  m1 <- lm(formula.lm, data=deviationdf.ADHD)
  m0 <- lm(formula.null, data=deviationdf.ADHD)
  
  r <- anova(m0, m1)
  ICC.ADHD$anova.P[i] = r$`Pr(>F)`[2]
}

ICC.ADHD$anova.P.fdr <- p.adjust(ICC.ADHD$anova.P, method = "fdr")

write.csv(ICC.ADHD, paste0(resultFolder, "/ICC_site_ADHD.csv"), row.names = F)


