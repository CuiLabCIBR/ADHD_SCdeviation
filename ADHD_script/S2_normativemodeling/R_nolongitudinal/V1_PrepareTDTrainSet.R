
library(tidyverse)
library(mgcv)
library(readxl)
library(openxlsx)
library(parallel)
library(gamlss)
library(scales)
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

SCdata.TD <- SCdata %>% filter(if_TD==1)
SCdata.TD <- SCdata.TD %>% mutate(WB_SCmean = rowMeans(dplyr::select(.,starts_with("SC."))))
n0 = nrow(SCdata.TD)

SCdata.TD <- SCdata.TD %>% filter(WB_SCmean>mean(WB_SCmean)-3*sd(WB_SCmean), WB_SCmean<mean(WB_SCmean)+3*sd(WB_SCmean))
n1 = nrow(SCdata.TD)
boxplot(SCdata.TD$WB_SCmean)
print(paste(n1, "obs included,", (n0-n1), "obs were removed due to extreme deviation of WB_SCmean."))

SCdata.TD.unique <- SCdata.TD %>% group_by(subID) %>% filter(n() == 1) %>% ungroup()
SCdata.TD.long <- SCdata.TD %>% group_by(subID) %>% filter(n() > 1) %>% ungroup()

table(SCdata.TD.unique$eventname)
# 2_year_follow_up_y_arm_1 4_year_follow_up_y_arm_1    baseline_year_1_arm_1 
# 1367                      250                        1656 
table(SCdata.TD.long$eventname)
# 2_year_follow_up_y_arm_1 4_year_follow_up_y_arm_1    baseline_year_1_arm_1 
# 1511                      404                        1503

## Samples with only one visit will be sampled stratified by sex, site and eventname.
SCdata.TD.unique$site_sex_eventname <- paste0(SCdata.TD.unique$siteID, "_", SCdata.TD.unique$sex, "_", SCdata.TD.unique$eventname)

set.seed(925)
stratify <- "site_sex_eventname"
stratify.var <- SCdata.TD.unique[ ,stratify]
SPLIT <- split(1:NROW(SCdata.TD.unique), stratify.var)
LAPPLY <- lapply(SPLIT,function(X){sample(x=X,size=length(X)*7/10,replace=F)})
index_set_training.unique <- unlist(LAPPLY)
SCdata.TD.unique$site_sex_eventname <- NULL
SCdata.TD.unique.trainset <- SCdata.TD.unique[index_set_training.unique,]
#SCdata.TD.testset <- SCdata.TD[index_set_test,]
SCdata.TD.unique.testset <- SCdata.TD.unique %>% filter(!(subID %in% SCdata.TD.unique.trainset$subID))
#SCdata.TD.trainset <- SCdata.TD %>% filter(!(subID %in% SCdata.TD.testset$subID))
print(paste("In unique samples,", nrow(SCdata.TD.unique.trainset), "obs in the training set,", nrow(SCdata.TD.unique.testset), "obs in the test set."))
# In unique samples, 2237 obs in the training set, 1036 obs in the test set.

## Samples with over one visit will be sampled stratified by sex and site.
SCdata.TD.long.list <- SCdata.TD.long %>% group_by(subID) %>% reframe(subID = unique(subID), siteID=unique(siteID), sex=unique(sex))
SCdata.TD.long.list$site_sex <- paste0(SCdata.TD.long.list$siteID, "_", SCdata.TD.long.list$sex)

set.seed(925)
stratify <- "site_sex"
stratify.var <- SCdata.TD.long.list[ ,stratify]
SPLIT <- split(1:NROW(SCdata.TD.long.list), stratify.var)
LAPPLY <- lapply(SPLIT,function(X){sample(x=X,size=length(X)*7/10,replace=F)})
index_set_training.longitude <- unlist(LAPPLY)
SCdata.TD.longitude.trainset <- SCdata.TD.long %>% filter(subID %in% SCdata.TD.long.list$subID[index_set_training.longitude])
SCdata.TD.longitude.testset <- SCdata.TD.long %>% filter(!(subID %in% SCdata.TD.long.list$subID[index_set_training.longitude]))
SCdata.TD.longitude.trainset <- SCdata.TD.longitude.trainset %>% 
  group_by(subID) %>% slice_sample(n=1) %>% ungroup()

print(paste("In longitudinal samples,", nrow(SCdata.TD.longitude.trainset), "obs in the training set,", nrow(SCdata.TD.longitude.testset), "obs in the test set."))
# In longitudinal samples, 1124 obs in the training set, 1055 obs in the test set.

SCdata.TD.trainset <- rbind(SCdata.TD.unique.trainset, SCdata.TD.longitude.trainset)
SCdata.TD.testset <- rbind(SCdata.TD.unique.testset, SCdata.TD.longitude.testset)

SCdata.TD.trainset <- SCdata.TD.trainset %>% group_by(siteID) %>%
  filter(n() > 30) %>%
  ungroup()
SCdata.TD.testset <- SCdata.TD.testset %>% group_by(siteID) %>%
  filter(n() > 30) %>%
  ungroup()
print(paste(nrow(SCdata.TD.trainset), "obs in the training set,", nrow(SCdata.TD.testset), "obs in the test set."))
print(paste(sum(table(SCdata.TD.testset$subID) > 1) / length(unique(SCdata.TD.testset$subID)), "subjects have longitudinal data in test set."))
print(paste(sum(table(SCdata.TD.trainset$subID) > 1) / length(unique(SCdata.TD.trainset$subID)), "subjects have longitudinal data in training set."))
# "3360 obs in the training set, 2085 obs in the test set."
# "0.328793774319066 subjects have longitudinal data in test set."
# "0 subjects have longitudinal data in training set."

SCdata.TD.trainset[,c("siteID", "sex")] <- lapply(SCdata.TD.trainset[,c("siteID", "sex")], as.factor)
SCdata.TD.testset[,c("siteID", "sex")] <- lapply(SCdata.TD.testset[,c("siteID", "sex")], as.factor)

SCdata.TD.trainset_noNA <- SCdata.TD.trainset %>% drop_na(c(paste0("SC.", 1:element_num), "age", "sex", "siteID","scanID", "meanFD"))
SCdata.TD.testset_noNA <- SCdata.TD.testset %>% drop_na(c(paste0("SC.", 1:element_num), "age", "sex", "siteID","scanID", "meanFD"))
saveRDS(SCdata.TD.trainset_noNA, paste0(interfileFolder, "/SCdata.TD.trainset_nolongitud_SCYeo", element_num, ".rds"))
saveRDS(SCdata.TD.testset_noNA, paste0(interfileFolder, "/SCdata.TD.testset_SCYeo", element_num, ".rds"))


