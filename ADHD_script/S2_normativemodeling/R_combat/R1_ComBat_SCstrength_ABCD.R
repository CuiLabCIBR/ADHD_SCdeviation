#devtools::install_github("jcbeer/longCombat")
library(longCombat)
library(ggplot2)
library(tidyverse)
library(mgcv)
library(readxl)
library(openxlsx)
library(parallel)
library(scales)
library(invgamma)
library(lme4)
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

SCdata.TD.trainset_noNA <- readRDS(paste0(interfileFolder, "/SCdata.TD.trainset_SCYeo", element_num, ".rds"))
deviation <- readRDS(paste0(interfileFolder, '/SCdata_Yeo',Yeoresolution, '_CV75_sumSCinvnode.deviations_TDtest_ADHD.rds'))

SCdata <- SCdata %>% filter(scanID %in% c(SCdata.TD.trainset_noNA$scanID, deviation$scanID))

# ComBat
featurenames <- paste0("SC.", 1:element_num)
batchdf <- SCdata %>% 
  select(all_of(c(featurenames, "eventname2", "siteID", "if_TD", "age", "sex", "meanFD", "subID"))) %>% 
  drop_na()

batchdf <- batchdf %>% mutate(time_num = case_when(
  eventname2 == "baselineYear1Arm1" ~ 0,
  eventname2 == "2YearFollowUpYArm1" ~ 2,
  eventname2 == "4YearFollowUpYArm1" ~ 4,
  TRUE ~ NA_real_
))

batchdf <- batchdf %>%
  mutate(across(starts_with("SC."), log))

batchdf$sex <- as.factor(batchdf$sex)
batchdf$siteID <- as.factor(batchdf$siteID)
simdata_combat <- longCombat(idvar='subID', 
                             timevar='time_num',
                             batchvar='siteID', 
                             features=featurenames, 
                             formula='age + if_TD + sex + meanFD',
                             ranef='(1|subID)',
                             data=batchdf)
simdata_harmonized <- simdata_combat$data_combat
simdata_harmonized <- simdata_harmonized %>%
  mutate(across(ends_with(".combat"), exp))


simdata_harmonized$siteID <- NULL
simdata_harmonized <- simdata_harmonized %>% mutate(
  eventname2 = case_when(
    time_num == 0 ~ "baselineYear1Arm1",
    time_num == 2 ~ "2YearFollowUpYArm1",
    time_num == 4 ~ "4YearFollowUpYArm1"
  )
)
simdata_harmonized$time_num <- NULL

Behavior <- SCdata %>% select(! starts_with("SC."))
simdata_harmonized <- simdata_harmonized %>% left_join(Behavior, join_by(subID, eventname2))

corr.test(SCdata$SC.120, simdata_harmonized$SC.120.combat)

saveRDS(simdata_harmonized, paste0(interfileFolder, '/SCdata_Yeo',Yeoresolution, 
                                   '_CV75_sumSCinvnode.ComBatLong.rds'))
