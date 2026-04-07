rm(list=ls())
library(ggplot2)
library(ggpattern)
library(corrplot)
library(RColorBrewer)
library(tidyverse)
library(mgcv)
library(lme4)
library(openxlsx)
library(parallel)
library(scales)
library(psych)
library(reshape)
library(patchwork)
library(ecostats)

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
source(paste0(functionFolder.SCDev, "/SCrankcorr.R"))
source(paste0(functionFolder.SCDev, "/gammsmooth.R"))
source(paste0(functionFolder.SCDev, "/plotdata_generate.R"))
source(paste0(functionFolder.SCDev, "/gamm_factor_interaction.R"))
source(paste0(functionFolder, "/index2network.R"))
# load data
SCdata.sum75.merge.ADHDTD <- readRDS(paste0(interfileFolder, '/SCdata_Yeo',Yeoresolution, '_CV75_sumSCinvnode.deviations_TDtest_ADHD.rds'))
SCdata.sum75.merge.ADHDTD$sex <- as.factor(SCdata.sum75.merge.ADHDTD$sex)
SCdata.sum75.merge.ADHDTD$meanFD <- as.numeric(SCdata.sum75.merge.ADHDTD$meanFD)
SCdata.sum75.merge.ADHDTD$if_TD <- factor(SCdata.sum75.merge.ADHDTD$if_TD, levels = c("TD", "ADHD"))
SCdata.sum75.merge.ADHD <- SCdata.sum75.merge.ADHDTD %>% filter(if_TD == "ADHD")
# Read csv containing 14 edges discovered in Fig. 4A
ROI.primary <- read.csv(paste0(resultFolder, "/SCDeviationChange_gamresults_ADHD_sig.csv"))

## Interaction effect
# SCdeviation ~ s(age, by=sex) + sex + meanFD, random = ~(1|ID)

if (str_detect(wd, "ibmgpfs")){
  set.seed(925)
  knots = 3
  int_var <- "sex"
  Int.results <- mclapply(1:element_num, function(i){
    dependentvar <- paste0("SC.", i, "_deviationZ")
    region <- dependentvar
    dataname <- "SCdata.sum75.merge.ADHD"
    smooth_var <- "age"
    covariates <- "meanFD"
    print(paste("Dependent var is", region, ", independent var is", smooth_var, ", interaction var is", int_var))
    gam.res <- gamm.smooth.predict.interaction(region, dataname, smooth_var, int_var, covariates=covariates, knots, set_fx = T)
    gam.res <- as.data.frame(gam.res)
    gam.res$SClabel <- dependentvar
    
    return(gam.res)
  }, mc.cores=50)
  
  Int.results.df <- do.call(rbind, Int.results)
  saveRDS(Int.results.df, paste0(interfileFolder, "/Deviation_BySex-ADHDall_SC", element_num,".rds"))
}else{
  Int.results.df <- readRDS(paste0(interfileFolder, "/Deviation_BySex-ADHDall_SC", element_num,".rds"))
}

Int.results.df_final <- Int.results.df[seq(from=2, to=2*element_num, by = 2),]
Int.results.df_final$bootstrap_pvalue.fdr <- p.adjust(Int.results.df_final$bootstrap_pvalue, method = "fdr")
Int.results.df_final$bootstrap.P.disease.fdr <- p.adjust(Int.results.df_final$bootstrap.P.disease, method = "fdr")
Int.results.df_final[,3:10] <- lapply(Int.results.df_final[,3:10], as.numeric)
summary(Int.results.df_final)
df.tmp <- SCrankcorr(Int.results.df_final, "bootstrap_chisq", 15, T)

# Constrain edges in ROI

Int.results.df.ROI <- Int.results.df_final %>% filter(parcel %in% ROI.primary$parcel)

# Plot Interaction Chisq
lmthr <- max(Int.results.df_final$bootstrap_chisq) # 8.78121
axeslabels=c("VS.P", "SM.A", "VS.C", "SM.B", "DA.A", "DA.B", "FP.C", "DM.C", "VA.A", "TP", "FP.A", "VA.B", "DM.A", "FP.B", "DM.B") 
axeslabelsGap=T
PaletteSet <- list(Name="RdBu", drirection=-1, lmmin = -lmthr, lmmax = lmthr, 
                   anglex=0, angley=0,hjustx = 1, hjusty = 1, vjustx = 1, vjusty=0.5)

Figint <- plotmatrix(dataname="Int.results.df_final", "bootstrap_chisq", 
                     ds.resolution=Yeoresolution.delLM, Pvar="bootstrap_pvalue.fdr", 
                     NAcol="white", lmthr=lmthr, axeslabels, axeslabelsGap=F, linerange_frame=NA, PaletteSet=PaletteSet, Pvar.noFDR=NA)
print(Figint)

ggsave(paste0(FigureFolder, "/SCstrength_Age/DeviationSex/Matrix", Yeoresolution.delLM,"_AgeBySex_Chisq_ADHD.tiff"),
       Figint, height=14, width=16, units = "cm", create.dir = TRUE)

lmthr <- max(Int.results.df_final$T.disease) # 3.479215
PaletteSet <- list(Name="RdBu", drirection=-1, lmmin = -lmthr, lmmax = lmthr, 
                   anglex=0, angley=0,hjustx = 1, hjusty = 1, vjustx = 1, vjusty=0.5)
FigT <- plotmatrix(dataname="Int.results.df_final", "T.disease", 
                     ds.resolution=Yeoresolution.delLM, Pvar="bootstrap.P.disease.fdr", 
                     NAcol="white", lmthr=lmthr, axeslabels, axeslabelsGap=F, linerange_frame=NA, PaletteSet=PaletteSet, Pvar.noFDR=NA)
print(FigT)

ggsave(paste0(FigureFolder, "/SCstrength_Age/DeviationSex/Matrix", Yeoresolution.delLM,"_DeviationBySex_T_ADHD.tiff"),
       FigT, height=14, width=16, units = "cm", create.dir = TRUE)

# Compare deviation between males and females
Stats.Sex.ROI <- describeBy(SCdata.sum75.merge.ADHD[,ROI.primary$parcel], 
                            group=SCdata.sum75.merge.ADHD$sex, mat=T)

# Box plot
SCdata.ROI <- SCdata.sum75.merge.ADHD %>% dplyr::select(all_of(c(ROI.primary$parcel, "sex"))) %>% 
  pivot_longer(cols=starts_with("SC."), values_to = "SCdeviation")
SCdata.ROI$edge <- NA
SCdata.ROI$SCrank <- NA
for (i in 1:nrow(SCdata.ROI)){
  parceltmp <- SCdata.ROI$name[i]
  parceltmp <- gsub("SC.","", parceltmp)
  parceltmp <- as.numeric(str_split_i(parceltmp, "_", 1))
  
  SClabel <- paste0(index2network(parceltmp)[2], "-", index2network(parceltmp)[1])
  SCdata.ROI$edge[i] <- SClabel
  SCdata.ROI$SCrank[i] <- df.tmp$SCrank[parceltmp]
}
SCdata.ROI$sex <- factor(SCdata.ROI$sex, levels=c(1, 2), labels = c("Male", "Female"))
SCdata.ROI$edge <- factor(SCdata.ROI$edge, levels=unique(SCdata.ROI$edge[order(SCdata.ROI$SCrank)]))

boxplot <- ggplot(SCdata.ROI, aes(x = edge, y = SCdeviation, fill = SCrank, pattern=sex)) +
  geom_boxplot_pattern(position = position_dodge2(width = 0.8, preserve = "single"),
                   colour = "black",width = 0.7,
                   pattern_fill = "black", pattern_colour = "black", pattern_density = 0.05,
                   pattern_spacing = 0.02, pattern_angle = 45) +
  labs(x = "ADHD-related connections", y = "SC deviation", fill = NULL) +
  scale_fill_distiller(type="seq", palette = "RdBu", limits=c(1, element_num), direction = -1)+
  scale_pattern_manual(values = c("none", "stripe")) +
  theme_classic()+
  theme(axis.text=element_text(size=18, color="black"), 
        axis.text.x =element_text(angle = 45, hjust=1, vjust=1), 
        axis.title =element_text(size=18, color="black"),aspect.ratio = 0.5,
        plot.background=element_rect(fill="white"),
        panel.background=element_rect(fill="white"),
        plot.title = element_text(size=16, hjust = 0.5),
        legend.text = element_text(size=18, color="black"), legend.title = element_text(size=20, color="black"))

boxplot
ggsave(paste0(FigureFolder, "/SCstrength_Age/DeviationSex/Deviation_By_Sex.tiff"), boxplot, width=25, height =16, units = "cm", create.dir = TRUE)


## T test
Compare.df <- data.frame(parcel=ROI.primary$parcel, tvalue=rep(NA, nrow(ROI.primary)), 
                         Cohend=rep(NA, nrow(ROI.primary)), Pvalue=rep(NA, nrow(ROI.primary)))
n = 0
for (R in ROI.primary$parcel){
  SCdata.sum75.merge.ADHD$tmp <- SCdata.sum75.merge.ADHD[[R]]
  
  test.res <- t.test(tmp ~ sex, data = SCdata.sum75.merge.ADHD)
  n = n+1
  Compare.df$tvalue[n] <- test.res$statistic
  
  d <- cohen.d(SCdata.sum75.merge.ADHD$tmp, group=SCdata.sum75.merge.ADHD$sex)
  Compare.df$Cohend[n] <- d$cohen.d[2]
  Compare.df$Pvalue[n] <- test.res$p.value
}
Compare.df$P.fdr <- p.adjust(Compare.df$Pvalue, method = "fdr")
describe(Compare.df$Cohend)
# mean=-0.01, sd=0.09



