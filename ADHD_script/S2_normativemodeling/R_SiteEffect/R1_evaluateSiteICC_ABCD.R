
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
interfileFolder <- paste0(homepath, '/Normative_model/interfileFolder_ABCD')
functionFolder <- paste0(homepath, "/Normative_model/functions")
resultFolder <- paste0(homepath, "/Normative_model/results_ABCD")
functionFolder.SCDev <- paste0(homepath, "/SC_development/Rcode_SCdevelopment/gamfunction")
FigureFolder <- paste0(homepath, '/Normative_model/Figures_ABCD/Yeo', Yeoresolution,'/CV75')
source(paste0(functionFolder, "/plotmatrix.R"))
deviationdf <- readRDS(paste0(interfileFolder, '/SCdata_Yeo',Yeoresolution, '_CV75_sumSCinvnode.deviations_TDtest_ADHD.rds'))

## TD
deviationdf.TD <- deviationdf %>% filter(if_TD=="TD")
deviationdf.TD$siteID <- deviationdf.TD$siteID %>% droplevels()

ICC.TD <- data.frame(SClabel=paste0("SC.", 1:element_num, "_deviationZ"), 
                     ICC_site=rep(NA, element_num), failcoverged=rep(NA, element_num))

for (i in 1:element_num){
  region <- paste0("SC.", i, "_deviationZ")
  formula.lm <- as.formula(sprintf("%s ~ age + meanFD + sex + (1|siteID) + (1|subID)", region))
  m <- lmer(formula.lm, data=deviationdf.TD,
            control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
  
  vc <- as.data.frame(VarCorr(m))
  var_site <- vc$vcov[vc$grp == "siteID"]
  var_sub <- vc$vcov[vc$grp == "subID"]
  var_res  <- attr(VarCorr(m), "sc")^2
  
  ICC_site <- var_site / (var_site + var_sub + var_res)
  ICC.TD$ICC_site[i] = ICC_site
  if (! is.null(m@optinfo$conv$lme4$messages)){
    ICC.TD$failcoverged[i] = str_detect(m@optinfo$conv$lme4$messages, "fail")
  }else{
    ICC.TD$failcoverged[i] = 0
  }
}

## ADHD
deviationdf.ADHD <- deviationdf %>% filter(if_TD=="ADHD")
deviationdf.ADHD$siteID <- deviationdf.ADHD$siteID %>% droplevels()

ICC.ADHD <- data.frame(SClabel=paste0("SC.", 1:element_num, "_deviationZ"), 
                     ICC_site=rep(NA, element_num), failcoverged=rep(NA, element_num))

for (i in 1:element_num){
  region <- paste0("SC.", i, "_deviationZ")
  formula.lm <- as.formula(sprintf("%s ~ age + meanFD + sex + (1|siteID) + (1|subID)", region))
  m <- lmer(formula.lm, data=deviationdf.ADHD,
            control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
  
  vc <- as.data.frame(VarCorr(m))
  var_site <- vc$vcov[vc$grp == "siteID"]
  var_sub <- vc$vcov[vc$grp == "subID"]
  var_res  <- attr(VarCorr(m), "sc")^2
  
  ICC_site <- var_site / (var_site + var_sub + var_res)
  ICC.ADHD$ICC_site[i] = ICC_site
  if (! is.null(m@optinfo$conv$lme4$messages)){
    ICC.ADHD$failcoverged[i] = str_detect(m@optinfo$conv$lme4$messages, "fail")
  }else{
    ICC.ADHD$failcoverged[i] = 0
  }
}

## Plot
lmthr <- max(c(ICC.TD$ICC_site, ICC.ADHD$ICC_site)) # 0.05192592
axeslabels=c("VS.P", "SM.A", "VS.C", "SM.B", "DA.A", "DA.B", "FP.C", "DM.C", "VA.A", "TP", "FP.A", "VA.B", "DM.A", "FP.B", "DM.B") 
axeslabelsGap=T
PaletteSet <- list(Name="RdBu", drirection=-1, lmmin = -lmthr, lmmax = lmthr, anglex=0, angley=0,
                   hjustx = 1, hjusty = 1, vjustx = 1, vjusty=0.5)
ICCTD <- plotmatrix(dataname="ICC.TD", variable="ICC_site", 
                    ds.resolution=Yeoresolution.delLM, Pvar=NA, 
                    NAcol="white", lmthr=NA, axeslabels=axeslabels, 
                    axeslabelsGap=F, linerange_frame=NA, PaletteSet=PaletteSet, Pvar.noFDR=NA)
ICCTD

ICCADHD <- plotmatrix(dataname="ICC.ADHD", variable="ICC_site", 
                    ds.resolution=Yeoresolution.delLM, Pvar=NA, 
                    NAcol="white", lmthr=NA, axeslabels=axeslabels, 
                    axeslabelsGap=F, linerange_frame=NA, PaletteSet=PaletteSet, Pvar.noFDR=NA)
ICCADHD

ggsave(paste0(FigureFolder, "/SiteEffects/Site_ICC_TDtest.tiff"), ICCTD, height = 14, width = 16.5, units = "cm")
ggsave(paste0(FigureFolder, "/SiteEffects/Site_ICC_ADHD.tiff"), ICCADHD, height = 14, width = 16.5, units = "cm")


#### Statistical test
## TD
for (i in 1:element_num){
  region <- paste0("SC.", i, "_deviationZ")
  formula.lm <- as.formula(sprintf("%s ~ age + meanFD + sex + factor(siteID) + (1|subID)", region))
  formula.null <- as.formula(sprintf("%s ~ age + meanFD + sex + (1|subID)", region))
  m1 <- lmer(formula.lm, data=deviationdf.TD,
            control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)),
            REML = F)
  m0 <- lmer(formula.null, data=deviationdf.TD,
             control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)),
             REML = F)
  
  r <- anova(m0, m1)
  ICC.TD$anova.P[i] = r$`Pr(>Chisq)`[2]
}
## ADHD
for (i in 1:element_num){
  region <- paste0("SC.", i, "_deviationZ")
  formula.lm <- as.formula(sprintf("%s ~ age + meanFD + sex + factor(siteID) + (1|subID)", region))
  formula.null <- as.formula(sprintf("%s ~ age + meanFD + sex + (1|subID)", region))
  m1 <- lmer(formula.lm, data=deviationdf.ADHD,
             control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)),
             REML = F)
  m0 <- lmer(formula.null, data=deviationdf.ADHD,
             control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)),
             REML = F)
  
  r <- anova(m0, m1)
  ICC.ADHD$anova.P[i] = r$`Pr(>Chisq)`[2]
}

ICC.TD$anova.P.fdr <- p.adjust(ICC.TD$anova.P, method = "fdr")
ICC.ADHD$anova.P.fdr <- p.adjust(ICC.ADHD$anova.P, method = "fdr")

write.csv(ICC.TD, paste0(resultFolder, "/ICC_site_TD.csv"), row.names = F)
write.csv(ICC.ADHD, paste0(resultFolder, "/ICC_site_ADHD.csv"), row.names = F)

# TD
#   vars   n  mean   sd median trimmed  mad min  max range skew kurtosis se
# X1    1 120 0.01 0.01   0.01    0.01 0.01   0 0.05  0.05 1.57     2.55  0
# ADHD
#   vars   n  mean   sd    median trimmed  mad min  max range skew kurtosis se
# X1    1 120 0.01   0.01    0.01   0.01  0.01  0 0.05  0.05 0.89     0.58  0


