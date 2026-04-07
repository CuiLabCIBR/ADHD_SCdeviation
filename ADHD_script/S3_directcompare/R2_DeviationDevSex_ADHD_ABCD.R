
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

if (str_detect(wd, "ibmgpfs")){
  for (dataname in dataname.list){
    print(dataname)
    smooth_var <- "age"
    resultsum <- mclapply(1:element_num, function(x){
      region<-paste0("SC.", x, "_deviationZ")
      
      covariates<-"meanFD"
      
      gamresult<-gamm.fit.smooth(region, dataname, smooth_var, covariates, knots=3, set_fx=TRUE, 
                                 stats_only = T, mod_only=FALSE, niter=10000)
      gamresult<-as.data.frame(gamresult)
      
      return(gamresult)
    }, mc.cores = 40)
    
    gamresultsum.df <- do.call(rbind, lapply(resultsum, function(x) data.frame(x)))
    gamresultsum.df[,c(2:10)]<-lapply(gamresultsum.df[,c(2:10)], as.numeric)
    
    saveRDS(gamresultsum.df, paste0(interfileFolder, '/AllSCDeviation_NormSymptom_Age_Yeo', Yeoresolution,'_CV75_',str_split_i(dataname, "SCdata.", 2), '.rds'))
  }
}else{
  gamresultsum.df.F <- readRDS(paste0(interfileFolder, '/AllSCDeviation_NormSymptom_Age_Yeo', Yeoresolution,'_CV75_ADHD.F.rds'))
  gamresultsum.df.M <- readRDS(paste0(interfileFolder, '/AllSCDeviation_NormSymptom_Age_Yeo', Yeoresolution,'_CV75_ADHD.M.rds'))
}


gamresultsum.df.F.ROI <- gamresultsum.df.F %>% filter(parcel %in% ROI.primary$parcel)
gamresultsum.df.M.ROI <- gamresultsum.df.M %>% filter(parcel %in% ROI.primary$parcel)
SCrank.df <- SCrankcorr(gamresultsum.df.M, "partialRsq", 15, T)
SCrank.df$parcel <- paste0("SC.", 1:element_num, "_deviationZ")
## Bar plot
gamresultsum.df.F.ROI$sex <- "F"
gamresultsum.df.M.ROI$sex <- "M"

gamresultsum.df <- rbind(gamresultsum.df.F.ROI, gamresultsum.df.M.ROI)
gamresultsum.df$SClabel <- rep(NA, nrow(gamresultsum.df))
for (i in 1:nrow(gamresultsum.df)){
  parcel.tmp <- gamresultsum.df$parcel[i]
  parcel.tmp <- gsub("_deviationZ", "", parcel.tmp)
  parcel.tmp <- as.numeric(gsub("SC.", "", parcel.tmp))
  
  gamresultsum.df$SClabel[i] <- paste0(index2network(parcel.tmp)[2], "-", index2network(parcel.tmp)[1])
}

gamresultsum.df <- gamresultsum.df %>% 
  left_join(dplyr::select(SCrank.df, parcel, SCrank), by="parcel")

gamresultsum.df$SClabel <- factor(gamresultsum.df$SClabel, 
                                  levels = unique(gamresultsum.df$SClabel[order(gamresultsum.df$SCrank)]))
gamresultsum.df$sex <- factor(gamresultsum.df$sex, levels = c("M", "F"), labels = c("Male", "Female"))
ggplot(data = gamresultsum.df, aes(x=SClabel, y=partialRsq, pattern=sex, fill=SCrank))+
  geom_bar_pattern(stat = "identity", position = position_dodge(width = 0.8),
                   width = 0.7, colour = "black",pattern_fill = "black",
                   pattern_colour = "black",pattern_density = 0.05,pattern_spacing = 0.02,
                   pattern_angle = 45)+
  scale_fill_distiller(type="seq", palette = "RdBu", limits=c(1, element_num), direction = -1)+
  scale_pattern_manual(values = c("none", "stripe")) +
  labs(x = NULL, y = expression("partial "*italic(R)^2), pattern = "Sex") +
  theme_classic()+
  theme(axis.text=element_text(size=18, color="black"), 
        axis.text.x =element_text(angle = 45, hjust=1, vjust=1), 
        axis.title =element_text(size=18, color="black"),aspect.ratio = 0.5,
        plot.background=element_rect(fill="white"),
        panel.background=element_rect(fill="white"),
        plot.title = element_text(size=16, hjust = 0.5),
        legend.text = element_text(size=18, color="black"), legend.title = element_text(size=20, color="black"))
ggsave(paste0(FigureFolder, "/SCstrength_Age/DeviationSex/AgePartialRsq_By_Sex.tiff"), width=25, height =16, units = "cm", create.dir = TRUE)


## Fit models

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
  
  derivsum.ADHD.df$SClabel[i] <- paste0(index2network(parcel.tmp)[2], "-", index2network(parcel.tmp)[1])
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
ggsave(paste0(FigureFolder, "/SCstrength_Age/DeviationSex/AvgSlope_By_Sex.tiff"), width=25, height =16, units = "cm", create.dir = TRUE)


## Plot trajectories
Yeo_10 <- SCrankcorr(data.frame(rand=rnorm(element_num, 0, 1)), "rand", Yeoresolution.delLM, T)
Yeo_10$SClabel <- paste0("SC.", 1:element_num)
lmthr <- max(abs(c(gamresultsum.df.F$partialRsq, gamresultsum.df.M$partialRsq)))

## Female
plotdatasum.ADHD.df.F <- plotdatasum.ADHD.df.F %>% left_join(gamresultsum.df.F, join_by(SC_label==parcel))
SClabellevel <- Yeo_10$SClabel[order(Yeo_10$SCrank, decreasing = F)]
plotdatasum.ADHD.df.F$SC_label <- factor(plotdatasum.ADHD.df.F$SC_label, levels=paste0(SClabellevel, "_deviationZ"))

plotdatasum.ADHD.df.F.ROI <- plotdatasum.ADHD.df.F %>% filter(SC_label %in% ROI.primary$parcel)
figall <- ggplot(data=plotdatasum.ADHD.df.F.ROI)+
  geom_line(aes(x=age, y=fit, color=partialRsq, group=SC_label), linewidth=1)+
  scale_color_distiller(type="seq", palette = "RdBu",limit=c(-lmthr, lmthr), direction = -1)+
  labs(x="Age (years)", y="SC deviation", color=NULL)+
  theme_classic()+
  theme(axis.text=element_text(size=23, color="black"), 
        axis.title =element_text(size=23, color="black"),aspect.ratio = 1.05,
        plot.background=element_rect(fill="white"),
        panel.background=element_rect(fill="white"),
        plot.title = element_text(size=16, hjust = 0.5), legend.position = "none")
figall
ggsave(paste0(FigureFolder, '/SCstrength_Age/DeviationSex/Deviation_development_F_ROI.tiff'),figall, width=15, height =15, units = "cm", create.dir = TRUE)

## Male
plotdatasum.ADHD.df.M <- plotdatasum.ADHD.df.M %>% left_join(gamresultsum.df.M, join_by(SC_label==parcel))
SClabellevel <- Yeo_10$SClabel[order(Yeo_10$SCrank, decreasing = F)]
plotdatasum.ADHD.df.M$SC_label <- factor(plotdatasum.ADHD.df.M$SC_label, levels=paste0(SClabellevel, "_deviationZ"))
plotdatasum.ADHD.df.M.ROI <- plotdatasum.ADHD.df.M %>% filter(SC_label %in% ROI.primary$parcel)
figall <- ggplot(data=plotdatasum.ADHD.df.M.ROI)+
  geom_line(aes(x=age, y=fit, color=partialRsq, group=SC_label), linewidth=1)+
  scale_color_distiller(type="seq", palette = "RdBu",limit=c(-lmthr, lmthr), direction = -1)+
  labs(x="Age (years)", y="SC deviation", color=NULL)+
  theme_classic()+
  theme(axis.text=element_text(size=23, color="black"), 
        axis.title =element_text(size=23, color="black"),aspect.ratio = 1.05,
        plot.background=element_rect(fill="white"),
        panel.background=element_rect(fill="white"),
        plot.title = element_text(size=16, hjust = 0.5), legend.position = "none")
figall
ggsave(paste0(FigureFolder, '/SCstrength_Age/DeviationSex/Deviation_development_M.tiff'),figall, width=15, height =15, units = "cm", create.dir = TRUE)


## For single edges
SCdata.ADHD$sex <- factor(SCdata.ADHD$sex, levels = c(1,2), labels=c("Male", "Female"))
for (i in 1:nrow(ROI.primary)){
  parcel.tmp <- ROI.primary$parcel[i]
  plotdf.M <- plotdatasum.ADHD.df.M.ROI %>% filter(SC_label==parcel.tmp) %>% 
    mutate(sex="Male")
  plotdf.F <- plotdatasum.ADHD.df.F.ROI %>% filter(SC_label==parcel.tmp) %>% 
    mutate(sex="Female")
  plotdf <- rbind(plotdf.M, plotdf.F)
  plotdf$sex <- factor(plotdf$sex, levels = c("Male", "Female"))
  
  SCdata.ADHD$Deviation <- SCdata.ADHD[[parcel.tmp]]
  PointFig <- ggplot()+
    geom_line(data=SCdata.ADHD, aes(x=age, y=Deviation, group=subID), color="gray", alpha=0.3)+
    geom_point(data=SCdata.ADHD, aes(x=age, y=Deviation, color=sex), alpha=0.3)+
    geom_ribbon(data=plotdf, aes(x=age, ymin=selo, ymax=sehi, fill=sex), alpha=0.3)+
    geom_line(data=plotdf, aes(x=age, y=fit, color=sex), linewidth=1)+
    scale_fill_manual(values=c("#B2182B", "#2166AC"))+
    scale_color_manual(values=c("#B2182B", "#2166AC"))+
    labs(x="Age (years)", y="SC deviation")+
    theme_classic()+
    theme(axis.text=element_text(size=20, color="black"), 
          axis.title =element_text(size=20, color="black"),aspect.ratio = 0.9,
          plot.title = element_text(size=20.5, hjust=0.5, color="black"),
          plot.background=element_rect(fill="transparent"),
          panel.background=element_rect(fill="transparent"),
          legend.position = 'none')
  PointFig
  ggsave(paste0(FigureFolder, "/SCstrength_Age/DeviationSex/DeviationChange/ADHD_", parcel.tmp, "_Point.tiff"), PointFig, width=13.5, height = 13.5, units = "cm", create.dir = TRUE)

}




