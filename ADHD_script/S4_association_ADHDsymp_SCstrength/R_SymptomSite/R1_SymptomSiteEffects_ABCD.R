rm(list=ls())
library(mgcv);
library(parallel)
library(tidyverse)
library(psych)
library(chorddiag)
library(circlize)
library(RColorBrewer)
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
source(paste0(functionFolder.SCDev, "/gamminteraction.R"))
source(paste0(functionFolder.SCDev, "/SCrankcorr.R"))
source(paste0(functionFolder, "/plotmatrix.R"))
source(paste0(functionFolder, "/index2network.R"))
# Load data
SCdata <- readRDS(paste0(interfileFolder, '/SCdata_Yeo',Yeoresolution, '_CV75_sumSCinvnode.sum.msmtcsd.merge.rds'))
SCdata$sex <- as.factor(SCdata$demo_sex_v2)

SCdata.TD.trainset_noNA <- readRDS(paste0(interfileFolder, "/SCdata.TD.trainset_SCYeo", element_num, ".rds"))
deviation <- readRDS(paste0(interfileFolder, '/SCdata_Yeo',Yeoresolution, '_CV75_sumSCinvnode.deviations_TDtest_ADHD.rds'))

SCdata <- SCdata %>% filter(scanID %in% c(SCdata.TD.trainset_noNA$scanID, deviation$scanID))

SCdata.ADHD <- SCdata %>% filter(if_TD==0)
SCdata.TD <- SCdata %>% filter(if_TD==1)


## Site effects on CBCL symptoms
SCdata.TD$siteID <- droplevels(SCdata.TD$siteID)
SCdata.ADHD$siteID <- droplevels(SCdata.ADHD$siteID)

symptomvar <- c("cbcl_scr_dsm5_adhd_t","cbcl_scr_syn_attention_t")

## TD
ICC.TD <- data.frame(symptomvar=symptomvar, 
                     ICC_site=rep(NA, 2), failcoverged=rep(NA, 2), 
                     Fstats=rep(NA, 2), Pvalue=rep(NA, 2))

for (i in 1:2){
  var <- symptomvar[i]
  formula.lm <- as.formula(sprintf("%s ~ age + sex + (1|siteID) + (1|subID)", var))
  m <- lmer(formula.lm, data=SCdata.TD,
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
  
  formula.lm <- as.formula(sprintf("%s ~ age + sex + factor(siteID) + (1|subID)", var))
  formula.null <- as.formula(sprintf("%s ~ age + sex + (1|subID)", var))
  m1 <- lmer(formula.lm, data=SCdata.TD,
             control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)),
             REML = F)
  m0 <- lmer(formula.null, data=SCdata.TD,
             control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)),
             REML = F)
  
  r <- anova(m0, m1)
  ICC.TD$Pvalue[i] = r$`Pr(>Chisq)`[2]
  ICC.TD$Fstats[i] = r$Chisq[2]
}


## ADHD
ICC.ADHD <- data.frame(symptomvar=symptomvar, 
                     ICC_site=rep(NA, 2), failcoverged=rep(NA, 2), 
                     Fstats=rep(NA, 2), Pvalue=rep(NA, 2))

for (i in 1:2){
  var <- symptomvar[i]
  formula.lm <- as.formula(sprintf("%s ~ age + sex + (1|siteID) + (1|subID)", var))
  m <- lmer(formula.lm, data=SCdata.ADHD,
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
  
  formula.lm <- as.formula(sprintf("%s ~ age + sex + factor(siteID) + (1|subID)", var))
  formula.null <- as.formula(sprintf("%s ~ age + sex + (1|subID)", var))
  m1 <- lmer(formula.lm, data=SCdata.ADHD,
             control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)),
             REML = F)
  m0 <- lmer(formula.null, data=SCdata.ADHD,
             control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)),
             REML = F)
  
  r <- anova(m0, m1)
  ICC.ADHD$Pvalue[i] = r$`Pr(>Chisq)`[2]
  ICC.ADHD$Fstats[i] = r$Chisq[2]
}

## Merge
ICC.TD$diagnosis <- "TD"; ICC.ADHD$diagnosis <- "ADHD"
ICC.df <- rbind(ICC.TD, ICC.ADHD)

write.csv(ICC.df, paste0(resultFolder, "/ICC_symptom_TD_ADHD.csv"), row.names = F)

