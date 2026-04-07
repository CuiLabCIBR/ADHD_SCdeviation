
rm(list=ls())
library(mgcv);
library(parallel)
library(tidyverse)
library(psych)
#library(chorddiag)
#library(circlize)
#library(RColorBrewer)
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
source(paste0(functionFolder, "/gamm_association_includeSite.R"))
source(paste0(functionFolder.SCDev, "/SCrankcorr.R"))
source(paste0(functionFolder.SCDev, "/plotdata_generate.R"))
#
source(paste0(functionFolder, "/plotmatrix.R"))
source(paste0(functionFolder, "/index2network.R"))
# Load data
SCdata.sum75.merge.ADHDTD <- readRDS(paste0(interfileFolder, '/SCdata_Yeo',Yeoresolution, '_CV75_sumSCinvnode.deviations_TDtest_ADHD.rds'))
SCdata.sum75.merge.ADHDTD$sex <- as.factor(SCdata.sum75.merge.ADHDTD$sex)
SCdata.sum75.merge.ADHDTD$meanFD <- as.numeric(SCdata.sum75.merge.ADHDTD$meanFD)
SCdata.sum75.merge.ADHDTD$if_TD <- factor(SCdata.sum75.merge.ADHDTD$if_TD, levels = c("TD", "ADHD"))

Behavior <- read.csv(paste0(demopath, "/demo_sublist7.csv"))
#SCdata.sum75.merge.ADHDTD <- SCdata.sum75.merge.ADHDTD %>% left_join(select(Behavior, scanID, GENERAL.norm, EXT.norm, ADHD.norm, INT.norm, ATT.norm, HI.norm), by="scanID")
SCdata.ADHD <- SCdata.sum75.merge.ADHDTD %>% filter(if_TD=="ADHD")
SCdata.TD <- SCdata.sum75.merge.ADHDTD %>% filter(if_TD=="TD")

sigedge.all.ABCD <- read.csv(paste0(resultFolder, "/SCDeviationChange_gamresults_ADHD_sig.csv"))
sigedge.all.ABCD <- sigedge.all.ABCD$parcel

symptomvar <- c("cbcl_scr_dsm5_adhd_t","cbcl_scr_syn_attention_t")
smooth_var <- "age"
covariates <- "sex + meanFD"
dataname <- "SCdata.ADHD"
SCdata.ADHD$siteID <- as.factor(SCdata.ADHD$siteID)
SCdata.ADHD$sex <- as.factor(SCdata.ADHD$sex)
for (VOI in symptomvar){
  if (!file.exists(paste0(interfileFolder, '/SCDeviation_', VOI,'_Age_CV75_ROI_ADHDall_controlAgeSex_ControlSite.rds'))){
    print(VOI)
    resultsum <- mclapply(sigedge.all.ABCD, function(x){
      region<-x
      gamresult<-gamm.covariate.site(region, dataname, smooth_var, cog_var=VOI, 
                                     covariates, knots=3, set_fx = T, 
                                     if_residual=FALSE)
      gamresult<-as.data.frame(gamresult)
      
      return(gamresult)
    }, mc.cores = 40)
    
    resultsum.df <- do.call(rbind, lapply(resultsum, function(x) data.frame(x)))
    resultsum.df[,c(3:9)]<-lapply(resultsum.df[,c(3:9)], as.numeric)
    
    saveRDS(resultsum.df, paste0(interfileFolder, '/SCDeviation_', VOI,'_Age_CV75_ROI_ADHDall_controlAgeSex_ControlSite.rds'))
  }
}

SC_symptom.list <- list()

for (i in 1:2){
  VOI <- symptomvar[i]
  resultsum.df <- readRDS(paste0(interfileFolder, '/SCDeviation_', VOI,'_Age_CV75_ROI_ADHDall_controlAgeSex_ControlSite.rds'))
  SC_symptom.list[[i]] <- resultsum.df
}

SC_symptom.df <- do.call(rbind, SC_symptom.list)

SC_symptom.df$bootstrap.P.fdr <- p.adjust(SC_symptom.df$bootstrap.P.disease, method="fdr")

## Plot
# chord diagram
Yeo17_SAtab <- read.csv(paste0(resultFolder, '/Yeo17S400_SArank.csv'))
Yeo17_SAtab$X[1] <- 0
Yeo17_SAtab <- Yeo17_SAtab[order(Yeo17_SAtab$X), ]
Yeo17_SAtab$index <- c(0:17)
limbicindex <- Yeo17_SAtab$index[str_detect(Yeo17_SAtab$NetworkLabel, "Limbic")]
Yeo17_SAtab <- Yeo17_SAtab %>% filter(! index %in% limbicindex)
Yeo17_SAtab$RGB <- c("white", "#771183", "#FF0200", "#4680B3", "#2ACCA5", "#499C3D", "#007512", "#C334F4", 
                            "#F997D8", "#778CB3", "#E89321", "#8A314B", "#0D28FD", "#000083", "#F9FF04", "#D13F52")
                            
Yeo17_SAtab$NetworkLabe.short <- c("None", "VS.C", "VS.P", "SM.A", "SM.B", "DA.A", "DA.B", "VA.A", "VA.B", "FP.C", "FP.A", "FP.B", "TP", "DM.C", "DM.A", "DM.B")      
Yeo17_SAtab <- Yeo17_SAtab[order(Yeo17_SAtab$MedianSA),]

# Extend the tab to 120 lines
SC_symptom.df.NULL <- data.frame(matrix(NA, 120, 10))
names(SC_symptom.df.NULL) <- names(SC_symptom.df)
SC_symptom.df.NULL$region <- paste0("SC.", 1:120, "_deviationZ")
for (i in 1:14) {
  for (j in 1:120){
    if (SC_symptom.df.NULL$region[j]==SC_symptom.df$region[i]){
      SC_symptom.df.NULL[j, ] <- SC_symptom.df[i, ]
    }}}
SC_symptom.list[["cbcl_scr_dsm5_adhd_t"]] <- SC_symptom.df.NULL

for (i in 15:28) {
  for (j in 1:120){
    if (SC_symptom.df.NULL$region[j]==SC_symptom.df$region[i]){
      SC_symptom.df.NULL[j, ] <- SC_symptom.df[i, ]
    }}}
SC_symptom.list[["cbcl_scr_syn_attention_t"]] <- SC_symptom.df.NULL

axeslabels=c("VS.P", "SM.A", "VS.C", "SM.B", "DA.A", "DA.B", "FP.C", "DM.C", "VA.A", "TP", "FP.A", "VA.B", "DM.A", "FP.B", "DM.B") 

for (VOI in c("cbcl_scr_dsm5_adhd_t", "cbcl_scr_syn_attention_t")){
  symass.tmp <- SC_symptom.list[[VOI]]
  
  symass.tmp <- symass.tmp %>% mutate(
    correstimate2 = correstimate)
  CorrMat <- matrix(NA, Yeoresolution.delLM, Yeoresolution.delLM)
  
  CorrMat[lower.tri(CorrMat, diag=T)] <- symass.tmp$correstimate2
  CorrMat[upper.tri(CorrMat)] <- t(CorrMat)[upper.tri(CorrMat)]
  delidx.row <- which(rowSums(is.na(CorrMat))==Yeoresolution.delLM)
  CorrMat <- CorrMat[-delidx.row, -delidx.row]
  
  rownames(CorrMat) <- colnames(CorrMat) <- axeslabels[setdiff(1:Yeoresolution.delLM, delidx.row)]
  CorrMat[upper.tri(CorrMat)] <- NA
  grid.col <- setNames(Yeo17_SAtab$RGB[Yeo17_SAtab$NetworkLabe.short %in% rownames(CorrMat)], rownames(CorrMat))
  col_fun <- colorRamp2(seq(from=min(SC_symptom.df$correstimate, na.rm=T), to=max(SC_symptom.df$correstimate, na.rm=T), length.out=7), brewer.pal(9, "Purples")[2:8])
  
  CorrMat2 <- CorrMat
  CorrMat2[!is.na(CorrMat2)] <- 1
  
  ColMat <- col_fun(CorrMat)
  
  tiff(paste0(FigureFolder, "/SCDeviation_Symptom/ChordPlot_Corr_", VOI,"_RandSite.tiff"), width = 15, height = 14, units = "cm", res = 300)
  circos.clear()
  circos.par(start.degree = 75)
  chordDiagram(x=CorrMat2, grid.col = grid.col, grid.border=NULL, col=ColMat, order=rownames(CorrMat),transparency = 0.5, directional = 0, self.link=1, link.lwd = 2, annotationTrack = "grid", preAllocateTracks = list(track.height = 0.12), big.gap=T)
  circos.track(track.index = 1, panel.fun = function(x, y) {
    sector.name <- CELL_META$sector.index
    if (sector.name %in% c("SM.B", "VS.P", "DM.A")) {
      
      circos.text(CELL_META$xcenter, CELL_META$ylim[1] + mm_y(8), sector.name,
                  facing = "clockwise", niceFacing = TRUE, cex = 1.5)
    } else {
      circos.text(CELL_META$xcenter, CELL_META$ylim[1] + mm_y(2), sector.name,
                  facing = "outside", niceFacing = TRUE, cex = 1.5)
    }
  }, bg.border = NA)
  
  dev.off()
  
}


# Development effect on symptom
#############
source(paste0(functionFolder, "/gammsmooth_randsite.R"))
dataname <- "SCdata.ADHD"
smooth_var <- "age" 
covariates <- "sex"
knots = 3 
set_fx = T
stats_only = FALSE
mod_only = FALSE
resdata = FALSE
bootstrap=TRUE

resultsum <- list()
n = 0
for (VOI in symptomvar){
  n = n +1
  resultsum[[n]] <- gamm.fit.smooth(VOI, dataname, smooth_var, covariates, knots, set_fx, stats_only = FALSE, 
                                    mod_only = FALSE, resdata = FALSE, bootstrap=TRUE, niter=10000)
}

result.df <- do.call(rbind, lapply(resultsum, as.data.frame))

write.csv(result.df, paste0(interfileFolder, "/Symptom_dev_ADHD_randsite.csv"), row.names = F)

## Plot
modsum <- list()
n = 0
for (VOI in symptomvar){
  n = n +1
  modsum[[n]] <- gamm.fit.smooth(VOI, dataname, smooth_var, covariates, knots, set_fx, stats_only = FALSE, 
                                    mod_only = T, resdata = FALSE, bootstrap=TRUE, niter=10000)
}

saveRDS(modsum, paste0(interfileFolder, "/Symptom_dev_ADHD_randsite_mod.rds"))

plotdatasum.ADHD <- list()
for (x in 1:length(symptomvar)){
  modobj <- modsum[[x]]
  plotdata<- plotdata_generate(modobj, "SCdata.ADHD", "age")
  plotdata$SC_label <- names(plotdata)[ncol(plotdata)]
  plotdata[,(ncol(plotdata)-1)] <- NULL
  if (! str_detect(symptomvar[x], "cbcl_")){
    plotdata[["meanFD"]] <- NULL
  }
  plotdatasum.ADHD[[x]] <- plotdata
}

saveRDS(plotdatasum.ADHD, paste0(interfileFolder, '/plotdatasum.df_Symptom_RandSite_ADHD.rds'))

for (x in 1:length(symptomvar)){
  region<-symptomvar[x]
  
  if (str_detect(region, "adhd")){
    label <- "ADHD symptom scores"
  }else if (str_detect(region, "attention")){
    label <- "Attention symptom scores"
  }
  
  data.ADHD <- plotdatasum.ADHD[[x]]
  
  # Within ADHD
  SCdata.ADHD$Symp <- SCdata.ADHD[[region]]
  
  PointFig <- ggplot()+
    geom_line(data=SCdata.ADHD, aes(x=age, y=Symp, group=subID), color="gray", alpha=0.3)+
    geom_point(data=SCdata.ADHD, aes(x=age, y=Symp), color= "#810F7C", alpha=0.3)+
    geom_ribbon(data=data.ADHD, aes(x=age, ymin=selo, ymax=sehi), fill="#810F7C", alpha=0.3)+
    geom_line(data=data.ADHD, aes(x=age, y=fit), linewidth=1)+
    scale_x_continuous(breaks = c(9, 11, 13, 15))+
    labs(x="Age (years)", y=label)+
    theme_classic()+
    theme(axis.text=element_text(size=20, color="black"), 
          axis.title =element_text(size=20, color="black"),aspect.ratio = 0.9,
          plot.title = element_text(size=20.5, hjust=0.5, color="black"),
          plot.background=element_rect(fill="transparent"),
          panel.background=element_rect(fill="transparent"),
          legend.position = 'none')
  ggsave(paste0(FigureFolder, "/SCstrength_Age/Deviationcompare/DeviationChange/ADHD_", 
                region, "_Point_RandSite.tiff"), PointFig, width=15, height = 15, units = "cm", create.dir = TRUE)
  
}







