rm(list=ls())
library(mgcv)
library(parallel)
library(tidyverse)
library(psych)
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
source(paste0(functionFolder.SCDev, "/SCrankcorr.R"))
source(paste0(functionFolder, "/parallelmediation_randsite.R"))
source(paste0(functionFolder, "/plotmatrix.R"))
# Load data
SCdata.sum75.merge.ADHDTD <- readRDS(paste0(interfileFolder, '/SCdata_Yeo',Yeoresolution, '_CV75_sumSCinvnode.deviations_TDtest_ADHD.rds'))
SCdata.sum75.merge.ADHDTD$sex <- as.factor(SCdata.sum75.merge.ADHDTD$sex)
SCdata.sum75.merge.ADHDTD$meanFD <- as.numeric(SCdata.sum75.merge.ADHDTD$meanFD)
SCdata.sum75.merge.ADHDTD$if_TD <- factor(SCdata.sum75.merge.ADHDTD$if_TD, levels = c("TD", "ADHD"))
SCdata.ADHD <- SCdata.sum75.merge.ADHDTD %>% filter(if_TD=="ADHD")


dataname <- "SCdata.ADHD"
symptomvar <- c("cbcl_scr_dsm5_adhd_t","cbcl_scr_syn_attention_t")
X_var <- "age"

# linear mediation
for (VOI in symptomvar){
  if (!file.exists(paste0(interfileFolder, '/MultiMediation_SCDeviation_', VOI,'_Age_CV75_Yeo', Yeoresolution,'_ADHDall_RandSite.rds'))){
    print(VOI)
    if (VOI == "cbcl_scr_dsm5_adhd_t"){
      mediator <- "SC.119_deviationZ"
    }else{
      mediator <- "SC.109_deviationZ"
    }
    
    resultsum.df <- parallelmediation(mediator, dataname, out_var=VOI, X_var, covariates="sex+meanFD", boottime=10000, longitudinal=T)
    
    saveRDS(resultsum.df, paste0(interfileFolder, '/MultiMediation_SCDeviation_', VOI,'_Age_CV75_Yeo', Yeoresolution,'_ADHDall_RandSite.rds'))
  }
}


SC_symptom.list <- list()

for (VOI in symptomvar){
  resultsum.df <- readRDS(paste0(interfileFolder, '/MultiMediation_SCDeviation_', VOI,'_Age_CV75_Yeo', Yeoresolution,'_ADHDall_RandSite.rds'))
  SC_symptom.list[[VOI]] <- resultsum.df
}

View(SC_symptom.list[["cbcl_scr_dsm5_adhd_t"]]$mediation) # SC.119_deviationZ
SC_symptom.list[["cbcl_scr_dsm5_adhd_t"]]$mediator

View(SC_symptom.list[["cbcl_scr_syn_attention_t"]]$mediation) # SC.109_deviationZ
SC_symptom.list[["cbcl_scr_syn_attention_t"]]$mediator

p.adjust(c(SC_symptom.list[["cbcl_scr_dsm5_adhd_t"]]$mediation$pvalue[16], SC_symptom.list[["cbcl_scr_syn_attention_t"]]$mediation$pvalue[16]), method="fdr")

# [1] 0.01288963 0.01288963









