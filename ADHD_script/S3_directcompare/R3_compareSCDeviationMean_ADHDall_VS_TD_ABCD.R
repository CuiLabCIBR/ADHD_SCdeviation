rm(list=ls())
library(ggplot2)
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
library(gamm4)
library(pbkrtest)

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
source(paste0(functionFolder, "/index2network.R"))
# load data
SCdata.sum75.merge.ADHDTD <- readRDS(paste0(interfileFolder, '/SCdata_Yeo',Yeoresolution, '_CV75_sumSCinvnode.deviations_TDtest_ADHD.rds'))
SCdata.sum75.merge.ADHDTD$sex <- as.factor(SCdata.sum75.merge.ADHDTD$sex)
SCdata.sum75.merge.ADHDTD$meanFD <- as.numeric(SCdata.sum75.merge.ADHDTD$meanFD)
SCdata.sum75.merge.ADHDTD$if_TD <- factor(SCdata.sum75.merge.ADHDTD$if_TD, levels = c("TD", "ADHD"))
ROI <- read.csv(paste0(resultFolder, "/SCDeviationChange_gamresults_ADHD_sig.csv"))
ROI <- ROI$parcel
# Separate data into different age stages
SCdata.child <- SCdata.sum75.merge.ADHDTD %>% filter(age <= 10)
#           baselineYear1Arm1
# TD                 547
# ADHD               350
SCdata.adoles <- SCdata.sum75.merge.ADHDTD %>% filter(age > 10)
#        2YearFollowUpYArm1 4YearFollowUpYArm1 baselineYear1Arm1
# TD                  894                216               431
# ADHD                401                116               247

#### Define function
Compare_cross <- function(dataname, groupvar = "if_TD", region){
  gam.data <- get(dataname)
  
  formula.full <- as.formula(sprintf("%1$s ~ %2$s + s(age,k=3)+ sex+meanFD", region, groupvar))
  formula.null <- as.formula(sprintf("%1$s ~ s(age,k=3)+ sex+meanFD", region))
  
  mod.full <- gam(formula.full, method="REML", data = gam.data)
  mod.null <- gam(formula.null, method="REML", data = gam.data)
  
  anova.res <- anovaPB(mod.null, mod.full, n.sim = 10000, test="Chisq", ncpus=1)
  anova.F <- anova.res$Deviance[2]
  anova.P <- anova.res$`Pr(>Chi)`[2]
  
  # cohen's d
  gam.data$residual <- mod.null$residuals
  cohend.tmp <- cohen.d(gam.data$residual, gam.data[[groupvar]])
  
  return(data.frame(region, anova.F, anova.P, cohend.tmp$cohen.d))
}

pbootint <- function(modelobj){
  numsims <- 10000
  set.seed(925)
  df <- modelobj$gam$model
  thisResp <- as.character(modelobj$gam$terms[[2]])
  f1 <- modelobj$gam$formula
  theseVars <- attr(terms(f1),"term.labels")
  
  if (sum(str_detect(theseVars, ":"))==1){
    intindx <- which(str_detect(theseVars, ":"))
    f2 <- reformulate(theseVars[-intindx],response = thisResp)
  }else{
    f2 <- reformulate(theseVars[2:(length(theseVars))],response = thisResp)
  }
  
  g1 <- gam(f1,data = df)
  g2 <- gam(f2,data = df)
  
  mat1 <- model.matrix(g1)
  mat2 <- model.matrix(g2)
  
  colnames(mat1)[c(ncol(mat1)-1, ncol(mat1))] <- c("sage_1", "sage_2")
  colnames(mat2)[c(ncol(mat2)-1, ncol(mat2))] <- c("sage_1", "sage_2")
  
  subID<-df$subID
  y <- df[,thisResp]
  
  df1 <- cbind(data.frame(y=y, subID=subID), mat1)
  df2 <- cbind(data.frame(y=y, subID=subID), mat2)
  formula.1 <- as.formula(sprintf("y ~ %s + (1|subID)", paste(colnames(mat1)[-1], collapse = "+")))
  formula.2 <- as.formula(sprintf("y ~ %s + (1|subID)", paste(colnames(mat2)[-1], collapse = "+")))
  
  m1 <- lme4::lmer(formula.1, data=df1)
  m2 <- lme4::lmer(formula.2, data=df2)
  refdist <- PBrefdist(m1, m2, nsim=numsims)
  pb <- PBmodcomp(m1, m2, ref = refdist, details = 1)
  int_pval <- pb$test["PBtest","p.value"]
  int_chisq <- pb$test["PBtest","stat"]
  
  return(c(int_pval, int_chisq))
}

Compare_long <- function(dataname, groupvar = "if_TD", region){
  gam.data <- get(dataname)
  
  formula.full <- as.formula(sprintf("%1$s ~ %2$s + s(age,k=3,fx=T)+ sex+meanFD", region, groupvar))
  formula.null <- as.formula(sprintf("%1$s ~ s(age,k=3,fx=T)+ sex+meanFD", region))
  
  mod.full <- gamm4(formula.full, random=~(1|subID), REML=TRUE, data = gam.data)
  mod.null <- gamm4(formula.null, random=~(1|subID), REML=TRUE, data = gam.data)
  
  boot.res <- pbootint(mod.full)
  boot.F <- boot.res[2]
  boot.P <- boot.res[1]
  
  # cohen's d
  gam.data$residual <- mod.null$gam$residuals
  cohend.tmp <- cohen.d(gam.data$residual, gam.data[[groupvar]])
  
  return(data.frame(region, boot.F, boot.P, cohend.tmp$cohen.d))
}



if (str_detect(wd, "cuizaixu_lab")){
  # child
  dataname <- "SCdata.child"
  groupres_child <- mclapply(ROI, function(x){
    res.tmp <- Compare_cross(dataname, groupvar = "if_TD", region=x)
    return(res.tmp)
  }, mc.cores = 20)
  saveRDS(groupres_child, paste0(interfileFolder, "/DeviationCompare_ByDiagnose_child10.rds"))
  
  # adolescence
  dataname <- "SCdata.adoles"
  groupres_adoles <- mclapply(ROI, function(x){
    res.tmp <- Compare_long(dataname, groupvar = "if_TD", region=x)
    return(res.tmp)
  }, mc.cores = 20)
  saveRDS(groupres_adoles, paste0(interfileFolder, "/DeviationCompare_ByDiagnose_adolesc10.rds"))

}else{
  groupres_child <- readRDS(paste0(interfileFolder, "/DeviationCompare_ByDiagnose_child10.rds"))
  groupres_adoles <- readRDS(paste0(interfileFolder, "/DeviationCompare_ByDiagnose_adolesc10.rds"))
}

groupres_child <- do.call(rbind, groupres_child)
groupres_adoles <- do.call(rbind, groupres_adoles)

groupres_child$anova.P.fdr <- p.adjust(c(groupres_child$anova.P, groupres_adoles$boot.P), method="fdr")[1:14]
groupres_adoles$boot.P.fdr <- p.adjust(c(groupres_child$anova.P, groupres_adoles$boot.P), method="fdr")[15:28]

### Plot bar
SCrank.df <- SCrankcorr(data.frame(r=rnorm(120)), "r", 15, T)
groupres_child$SClabel <- groupres_adoles$SClabel <- NA
groupres_child$SCrank <- groupres_adoles$SCrank <- NA
for (i in 1:nrow(groupres_child)){
  parcel <- groupres_child$region[i]
  parcel <- gsub("SC.", "", parcel)
  parcel <- as.numeric(gsub("_deviationZ", "", parcel))
  
  SClabel <- paste0(index2network(parcel)[2], "–", index2network(parcel)[1])
  groupres_child$SClabel[i] <- groupres_adoles$SClabel[i] <- SClabel
  groupres_child$SCrank[i] <- groupres_adoles$SCrank[i] <- SCrank.df$SCrank[parcel]
}

groupres_child$SClabel <- factor(groupres_child$SClabel, levels=groupres_child$SClabel[order(groupres_child$SCrank)])
groupres_adoles$SClabel <- factor(groupres_adoles$SClabel, levels=groupres_adoles$SClabel[order(groupres_adoles$SCrank)])

groupres_child$period <- "Children"
groupres_adoles$period <- "Adolescents"

write.csv(groupres_child, paste0(resultFolder, "/SCdeviation_ADHDvsTD_child.csv"), row.names = F)
write.csv(groupres_adoles, paste0(resultFolder, "/SCdeviation_ADHDvsTD_adoles.csv"), row.names = F)

groupres <- rbind(groupres_child[,c("SClabel", "effect", "lower", "upper", "period")],
                  groupres_adoles[,c("SClabel", "effect", "lower", "upper", "period")])
groupres$period <- factor(groupres$period, levels = c("Children", "Adolescents"))

ggplot(groupres, aes(x = SClabel, y = effect, fill=period, group=period)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_col(stat ="identity", position=position_dodge(width=0.8), width = 0.7) +
  geom_errorbar(aes(ymin = lower, ymax = upper), position = position_dodge(width = 0.8), width = 0.2) +
  scale_fill_manual(values = c("#F4A582", "#A6DBA0"))+
  labs(x = NULL, y = "Cohen's d", fill=NULL) +
  theme_classic()+
  theme(axis.text=element_text(size=18, color='black'),
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title = element_text(size = 18),aspect.ratio = 0.6,
        plot.title=element_text(size=18, color='black', hjust=0.5),
        legend.text = element_text(size=18, color='black'),
        legend.position = c(0.01, 1.04),
        legend.justification = c(0, 1),
        legend.background = element_blank(),
        legend.key = element_blank()
        )
ggsave(paste0(FigureFolder, '/SCstrength_Age/Deviationcompare/CohenD_ADHD_vs_TD.tiff'), 
       width=22, height =17, units = "cm")

