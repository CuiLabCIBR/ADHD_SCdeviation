rm(list=ls())
library(ggplot2)
library(tidyverse)
library(openxlsx)
library(parallel)
library(gamlss)
library(scales)
library(tableone)
library(psych)
library(purrr)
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
interfileFolder_ABCD <- paste0(homepath, '/Normative_model/interfileFolder_ABCD')
functionFolder <- paste0(homepath, "/Normative_model/functions")
resultFolder <- paste0(homepath, "/Normative_model/results_EFNYnoCCNPUpdate")
functionFolder.SCDev <- paste0(homepath, "/SC_development/Rcode_SCdevelopment/gamfunction")
FigureFolder <- paste0(homepath, '/Normative_model/Figures_EFNYnoCCNPUpdate/Yeo', Yeoresolution,'/CV75')

# Load data
SCdata <- readRDS(paste0(interfileFolder, '/SCdata_Yeo',Yeoresolution, '_CV75_sumSCinvnode.sum.msmtcsd.merge.rds'))
SCdata$sex <- as.factor(SCdata$sex)
SCdata$diagnosis <- factor(SCdata$ADHD, levels=c(0,1), labels = c("TD", "ADHD"))
SCdata$visit <- "0"

# source function
source(paste0(functionFolder, "/Construct_gamlss_set_SigmaRE.R"))

SCdata.TD.trainset <- readRDS(paste0(interfileFolder, "/SCdata.allTD_EFNYnoCCNP.SCYeo", element_num, ".rds"))
SCdata.ADHD <- SCdata %>% filter(diagnosis=="ADHD")
SCdata.ADHD <- SCdata.ADHD %>% mutate(WB_SCmean = rowMeans(dplyr::select(.,starts_with("SC."))))
SCdata.ADHD.base <- SCdata.ADHD %>% filter(visit=="0") # N=480
SCdata.ADHD.base <- SCdata.ADHD.base %>% filter(WB_SCmean>=mean(WB_SCmean)-3*sd(WB_SCmean), WB_SCmean<=mean(WB_SCmean)+3*sd(WB_SCmean))
# n=476

SCdata.ADHD <- SCdata.ADHD %>% filter(ID %in% SCdata.ADHD.base$ID)

## 1. For ADHD dataset, all TD will be assigned as training set.
########################################

## Fit normative models
SCdata.TD.trainset <- as.data.frame(SCdata.TD.trainset)
SCdata.TD.trainset[,c("sex", "site")] <- lapply(SCdata.TD.trainset[,c("sex", "site")], as.factor)
dataname <- "SCdata.TD.trainset"
smoothterm <- "age"
covariates <- "sex+mean_fd"
randomvar <- "site"
mu.df <- degree <- 2
sigma.df <- 2
distribution.fam <- "BCCG"
IDvar <- "ID"
quantile.vec <- c(0.025, 0.5, 0.975)
stratify <- c("sex", "site")
if (! file.exists(paste0(interfileFolder, "/GAMLSS_Yeo", Yeoresolution,".TDtraining.All_SigmaRE.rds"))){
  mod120.training.sum <- mclapply(1:element_num, function(i){
    dependentvar <- paste0("SC.", i)
    sumlist <- construct_gamlss(dataname, dependentvar, smoothterm, covariates,randomvar, 
                                mu.df, sigma.df, degree, distribution.fam,IDvar, quantile.vec, stratify)
    
    return(sumlist)
  }, mc.cores = 30)
  ## Replace SC.21 model referring to the model evaluation result
  SCdata.TD.trainset2 <- SCdata.TD.trainset
  SCdata.TD.trainset2 <- SCdata.TD.trainset2 %>% filter(SC.21 < mean(SC.21)+3*sd(SC.21), SC.21 > mean(SC.21)-3*sd(SC.21))

  sumlist <- construct_gamlss("SCdata.TD.trainset2", "SC.21", smoothterm, covariates,randomvar,
                             mu.df, sigma.df, degree, distribution.fam,IDvar, quantile.vec, stratify)
  mod120.training.sum[[21]] <- sumlist

  saveRDS(mod120.training.sum, paste0(interfileFolder, "/GAMLSS_Yeo", Yeoresolution,".TDtraining.All_SigmaRE.rds"))
}

## Compare Models
# 1) sigma formula without site RE
mod.noRE <- readRDS(paste0(interfileFolder, "/GAMLSS_Yeo", Yeoresolution,".TDtraining.All.rds"))
mod.RE <- readRDS(paste0(interfileFolder, "/GAMLSS_Yeo", Yeoresolution,".TDtraining.All_SigmaRE.rds"))

pf.dfnoRE <- do.call(rbind, lapply(1:120, function(x) mod.noRE[[x]][["performance.tb"]]))
pf.dfRE <- do.call(rbind, lapply(1:120, function(x) mod.RE[[x]][["performance.tb"]]))

selectres <- data.frame(parcel = paste0("SC.", 1:element_num), mod=rep(NA, element_num))
for (i in 1:element_num){
  r.BIC = pf.dfRE$BIC[pf.dfRE$SClabel==paste0("SC.", i)]
  n.BIC = pf.dfnoRE$BIC[pf.dfnoRE$SClabel==paste0("SC.", i)]
  if (r.BIC > n.BIC){
    selectres$mod[i] <- "σ_without_site_RE"
  }else{
    selectres$mod[i] <- "σ_with_site_RE"
  }
}

selectres <- selectres %>% group_by(mod) %>% summarise(bestnum = n())
selectres$mod <- factor(selectres$mod, levels=c("σ_without_site_RE", "σ_with_site_RE"))
ggplot(data=selectres)+
  geom_bar(aes(x=mod, y=bestnum),stat="identity", fill="#B4D3E7")+
  labs(x=NULL, y="Frequency")+theme_classic()+
  theme(panel.background = element_rect(fill="white"),
        plot.background = element_rect(fill = "white",colour = NA),aspect.ratio = 0.7,
        plot.title = element_text(color = "black", size = 14, hjust = 0.5),
        axis.title = element_text(color = "black", size = 14),axis.line = element_line(linewidth = 0.4),
        axis.ticks = element_line(linewidth = 0.4),
        axis.text.y = element_text(color = "black",size = 14),
        axis.text.x = element_text(color = "black",angle = 45, hjust = 1, size = 14),
        legend.position = "none")

ggsave(paste0(FigureFolder, "/Selectparameter/RandSigma_AlledgesSC.tiff"), width=12, height=10, units = "cm", create.dir = TRUE)


