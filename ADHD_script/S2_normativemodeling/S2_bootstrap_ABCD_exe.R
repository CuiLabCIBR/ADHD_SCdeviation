rm(list=ls())
library(tidyverse)

# set resolution
Yeoresolution <- 17
if (Yeoresolution == 7){
  Yeoresolution.delLM = 6
}else if (Yeoresolution == 17){
  Yeoresolution.delLM = 15
}
element_num <- Yeoresolution.delLM*(Yeoresolution.delLM+1)/2

# input directory
wd <- normalizePath(getwd(), winslash = "/")
homepath <- dirname(wd)
demopath <- paste0(homepath, '/Normative_model/demography')
interfileFolder <- paste0(homepath, '/Normative_model/interfileFolder_ABCD')
functionFolder <- paste0(homepath, "/functions")
resultFolder <- paste0(homepath, "/Normative_model/results_ABCD")
FigureFolder <- paste0(homepath, '/Normative_model/Figures_ABCD/Yeo', Yeoresolution,'/CV75')

# load data
SCdataTD <- readRDS(paste0(interfileFolder, "/SCdata.TD.trainset_SCYeo", element_num, ".rds"))
source(paste0(wd, "/S2_bootstrap_ABCD.R"))

if (!dir.exists(paste0(interfileFolder, "/bootstrap"))){
  dir.create(paste0(interfileFolder, "/bootstrap"), recursive = TRUE)
}

# get input
n <- commandArgs(trailingOnly = TRUE)
n <- as.numeric(n)

for (i in 1:element_num){
  SClabel <- paste0("SC.", i)
  SCdata.sum75.merge.TD <- SCdataTD %>% dplyr::select(all_of(c(SClabel, "age", "sex", "meanFD", "siteID", "scanID")))
  SCdata.sum75.merge.TD$sex <- factor(SCdata.sum75.merge.TD$sex, levels=c(1,2), labels=c("M", "F"))
  SCdata.sum75.merge.TD$siteID <- as.factor(SCdata.sum75.merge.TD$siteID)

  execute_boot(n, SClabel)
}

# "WB_SCmean"
SCdata.sum75.merge.TD <- SCdataTD %>% dplyr::select(all_of(c("WB_SCmean", "age", "sex", "meanFD", "siteID", "scanID")))
SCdata.sum75.merge.TD$sex <- factor(SCdata.sum75.merge.TD$sex, levels=c(1,2), labels=c("M", "F"))
SCdata.sum75.merge.TD$siteID <- as.factor(SCdata.sum75.merge.TD$siteID)

execute_boot(n, "WB_SCmean")

