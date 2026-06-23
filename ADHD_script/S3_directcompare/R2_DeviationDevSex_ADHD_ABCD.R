
rm(list=ls())
library(mgcv);
library(ggplot2)
library(ggpattern)
library(parallel)
library(tidyverse)
library(patchwork)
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

source(paste0(functionFolder.SCDev, "/gammsmooth.R"))
source(paste0(functionFolder.SCDev, "/plotdata_generate.R"))
source(paste0(functionFolder, "/index2network.R"))
source(paste0(functionFolder.SCDev, "/SCrankcorr.R"))
source(paste0(functionFolder.SCDev, '/gamderivatives.R'))
source(paste0(functionFolder, "/plotmatrix.R"))
# Load data
SCdata.sum75.merge.ADHDTD <- readRDS(paste0(interfileFolder, '/SCdata_Yeo',Yeoresolution, '_CV75_sumSCinvnode.deviations_TDtest_ADHD.rds'))
SCdata.sum75.merge.ADHDTD$sex <- as.factor(SCdata.sum75.merge.ADHDTD$sex)
SCdata.sum75.merge.ADHDTD$meanFD <- as.numeric(SCdata.sum75.merge.ADHDTD$meanFD)
SCdata.sum75.merge.ADHDTD$if_TD <- factor(SCdata.sum75.merge.ADHDTD$if_TD, levels = c("TD", "ADHD"))
Behavior <- read.csv(paste0(demopath, "/demo_sublist7.csv"))
SCdata.ADHD <- SCdata.sum75.merge.ADHDTD %>% filter(if_TD=="ADHD")
SCdata.ADHD.M <- SCdata.ADHD %>% filter(sex == 1)
SCdata.ADHD.F <- SCdata.ADHD %>% filter(sex == 2)
ROI.primary <- read.csv(paste0(resultFolder, "/SCDeviationChange_gamresults_ADHD_sig.csv"))

# Fit GAMM within male and female separately.
dataname.list <- c("SCdata.ADHD.M", "SCdata.ADHD.F")

for (dataname in dataname.list){
  if (! file.exists(paste0(interfileFolder, '/gammodelAllSCDeviation_Age_Yeo', Yeoresolution,'_CV75_',str_split_i(dataname, "SCdata.", 2),'.rds'))){
    resultsum <- list()
    smooth_var <- "age"
    for (x in 1:element_num){
      region<-paste0("SC.", x, "_deviationZ")
      covariates<-"meanFD"
      gamresult<-gamm.fit.smooth(region, dataname, smooth_var, covariates, knots=3, 
                                 set_fx=TRUE, stats_only = TRUE, mod_only=TRUE, niter=10000)
      resultsum[[x]] <- gamresult
    }
    saveRDS(resultsum, paste0(interfileFolder, '/gammodelAllSCDeviation_Age_Yeo', Yeoresolution,'_CV75_',str_split_i(dataname, "SCdata.", 2),'.rds'))
  }
}

gammod.F <- readRDS(paste0(interfileFolder, '/gammodelAllSCDeviation_Age_Yeo', Yeoresolution,'_CV75_ADHD.F.rds'))
gammod.M <- readRDS(paste0(interfileFolder, '/gammodelAllSCDeviation_Age_Yeo', Yeoresolution,'_CV75_ADHD.M.rds'))

## Plot data
agevector <- seq(min(SCdata.ADHD$age), max(SCdata.ADHD$age), length.out=1000)

# ADHD Female
if (file.exists(paste0(interfileFolder, 
                       '/plotdatasum.df_Yeo', Yeoresolution, '_sumSCdeviation_CV75_ADHD.F.rds')) == F){
  plotdatasum.ADHD.F <- list()
  for (x in 1:element_num){
    modobj <- gammod.F[[x]]
    plotdata<- plotdata_generate(modobj, "SCdata.ADHD", "age", agevector)
    plotdata$SC_label <- names(plotdata)[ncol(plotdata)]
    plotdata[,(ncol(plotdata)-1)] <- NULL
    plotdatasum.ADHD.F[[x]] <- plotdata
  }
  plotdatasum.ADHD.df.F <- do.call(rbind, lapply(plotdatasum.ADHD.F, function(x) data.frame(x)))
  saveRDS(plotdatasum.ADHD.df.F, 
          paste0(interfileFolder, '/plotdatasum.df_Yeo', Yeoresolution, '_sumSCdeviation_CV75_ADHD.F.rds'))
  
}else{
  plotdatasum.ADHD.df.F <- readRDS(paste0(interfileFolder, 
                                          '/plotdatasum.df_Yeo', Yeoresolution, '_sumSCdeviation_CV75_ADHD.F.rds'))
}

# ADHD Male
if (file.exists(paste0(interfileFolder, 
                       '/plotdatasum.df_Yeo', Yeoresolution, '_sumSCdeviation_CV75_ADHD.M.rds')) == F){
  plotdatasum.ADHD.M <- list()
  for (x in 1:element_num){
    modobj <- gammod.M[[x]]
    plotdata<- plotdata_generate(modobj, "SCdata.ADHD", "age", agevector)
    plotdata$SC_label <- names(plotdata)[ncol(plotdata)]
    plotdata[,(ncol(plotdata)-1)] <- NULL
    plotdatasum.ADHD.M[[x]] <- plotdata
  }
  plotdatasum.ADHD.df.M <- do.call(rbind, lapply(plotdatasum.ADHD.M, function(x) data.frame(x)))
  saveRDS(plotdatasum.ADHD.df.M, 
          paste0(interfileFolder, '/plotdatasum.df_Yeo', Yeoresolution, '_sumSCdeviation_CV75_ADHD.M.rds'))
  
}else{
  plotdatasum.ADHD.df.M <- readRDS(paste0(interfileFolder, 
                                          '/plotdatasum.df_Yeo', Yeoresolution, '_sumSCdeviation_CV75_ADHD.M.rds'))
}

## Derivative
# ADHD Female
if (file.exists(paste0(interfileFolder, 
                       '/Avgderv_Yeo', Yeoresolution, '_deviation_ADHD.F.rds')) == F){
  derivsum.ADHD.F <- list()
  for (x in 1:element_num){
    modobj <- gammod.F[[x]]
    derivdata.p<- gam.derivatives(modobj,smooth_var="age", smoothvector=agevector, draws=1000, 
                                increments=1000, return_posterior_derivatives = T)
    derivdata<- gam.derivatives(modobj,smooth_var="age", smoothvector=agevector, draws=1000, 
                                increments=1000, return_posterior_derivatives = F)
    
    avgderiv = mean(derivdata$derivative)
    avgderiv.p = derivdata.p %>% group_by(draw) %>% summarise(mean(posterior.derivative))
    se = sd(avgderiv.p$`mean(posterior.derivative)`)
    
    SC_label <- paste0("SC.", x, "_deviationZ")
    derivsum.ADHD.F[[x]] <- data.frame(SC_label, avgderiv, se)
  }
  derivsum.ADHD.df.F <- do.call(rbind, lapply(derivsum.ADHD.F, function(x) data.frame(x)))
  saveRDS(derivsum.ADHD.df.F, 
          paste0(interfileFolder, '/Avgderv_Yeo', Yeoresolution, '_deviation_ADHD.F.rds'))
  
}else{
  derivsum.ADHD.df.F <- readRDS(paste0(interfileFolder, 
                                          '/Avgderv_Yeo', Yeoresolution, '_deviation_ADHD.F.rds'))
}

# ADHD Male
if (file.exists(paste0(interfileFolder, 
                       '/Avgderv_Yeo', Yeoresolution, '_deviation_ADHD.M.rds')) == F){
  derivsum.ADHD.M <- list()
  for (x in 1:element_num){
    modobj <- gammod.M[[x]]
    derivdata.p<- gam.derivatives(modobj,smooth_var="age", smoothvector=agevector, draws=1000, 
                                  increments=1000, return_posterior_derivatives = T)
    derivdata<- gam.derivatives(modobj,smooth_var="age", smoothvector=agevector, draws=1000, 
                                increments=1000, return_posterior_derivatives = F)
    
    avgderiv = mean(derivdata$derivative)
    avgderiv.p = derivdata.p %>% group_by(draw) %>% summarise(mean(posterior.derivative))
    se = sd(avgderiv.p$`mean(posterior.derivative)`)
    
    SC_label <- paste0("SC.", x, "_deviationZ")
    derivsum.ADHD.M[[x]] <- data.frame(SC_label, avgderiv, se)
  }
  derivsum.ADHD.df.M <- do.call(rbind, lapply(derivsum.ADHD.M, function(x) data.frame(x)))
  saveRDS(derivsum.ADHD.df.M, 
          paste0(interfileFolder, '/Avgderv_Yeo', Yeoresolution, '_deviation_ADHD.M.rds'))
  
}else{
  derivsum.ADHD.df.M <- readRDS(paste0(interfileFolder, 
                                       '/Avgderv_Yeo', Yeoresolution, '_deviation_ADHD.M.rds'))
}

# Average derivatives
derivsum.ADHD.df.F.avg <- derivsum.ADHD.df.F %>% mutate(sex="Female")
derivsum.ADHD.df.M.avg <- derivsum.ADHD.df.M %>% mutate(sex="Male")

derivsum.ADHD.df <- rbind(derivsum.ADHD.df.F.avg, derivsum.ADHD.df.M.avg)

derivsum.ADHD.df$sex <- factor(derivsum.ADHD.df$sex, levels = c("Male", "Female"))
derivsum.ADHD.df$SClabel <- rep(NA, nrow(derivsum.ADHD.df))
for (i in 1:nrow(derivsum.ADHD.df)){
  parcel.tmp <- derivsum.ADHD.df$SC_label[i]
  parcel.tmp <- gsub("_deviationZ", "", parcel.tmp)
  parcel.tmp <- as.numeric(gsub("SC.", "", parcel.tmp))
  
  derivsum.ADHD.df$SClabel[i] <- paste0(index2network(parcel.tmp)[2], "–", index2network(parcel.tmp)[1])
}

derivsum.ADHD.df <- derivsum.ADHD.df %>% 
  left_join(dplyr::select(SCrank.df, parcel, SCrank), join_by(SC_label==parcel))

derivsum.ADHD.df$SClabel <- factor(derivsum.ADHD.df$SClabel, 
                                  levels = unique(derivsum.ADHD.df$SClabel[order(derivsum.ADHD.df$SCrank)]))
derivsum.ADHD.df <- derivsum.ADHD.df %>% filter(SC_label %in% ROI.primary$parcel)
ggplot(data = derivsum.ADHD.df)+
  geom_bar_pattern(aes(x=SClabel, y=avgderiv, pattern=sex, fill=SCrank), stat = "identity", position = position_dodge(width = 0.8),
                   width = 0.7, colour = "black",pattern_fill = "black",
                   pattern_colour = "black",pattern_density = 0.05,pattern_spacing = 0.02,
                   pattern_angle = 45)+
  geom_errorbar(aes(x=SClabel, ymin=avgderiv-se, ymax=avgderiv+se,
                    group=sex),
                width = 0.2,position = position_dodge(width = 0.9),color = "black")+
  scale_fill_distiller(type="seq", palette = "RdBu", limits=c(1, element_num), direction = -1)+
  scale_pattern_manual(values = c("none", "stripe")) +
  labs(x = NULL, y = "Average slope", pattern = "Sex") +
  theme_classic()+
  theme(axis.text=element_text(size=18, color="black"), 
        axis.text.x =element_text(angle = 45, hjust=1, vjust=1), 
        axis.title =element_text(size=18, color="black"),aspect.ratio = 0.5,
        plot.background=element_rect(fill="white"),
        panel.background=element_rect(fill="white"),
        plot.title = element_text(size=16, hjust = 0.5),
        legend.text = element_text(size=18, color="black"), legend.title = element_text(size=20, color="black"))
ggsave(paste0(FigureFolder, "/SCstrength_Age/DeviationSex/AvgSlope_By_Sex.tiff"), width=25, height =16, units = "cm")


