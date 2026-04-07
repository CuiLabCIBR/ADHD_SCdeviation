rm(list=ls())
library(ggplot2)
library(tidyverse)
library(openxlsx)
library(parallel)
library(gamlss)
library(scales)
library(tableone)
#library(MatchIt)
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

# Load data
SCdata <- readRDS(paste0(interfileFolder, '/SCdata_Yeo',Yeoresolution, '_CV75_sumSCinvnode.sum.msmtcsd.merge.rds'))
SCdata$sex <- as.factor(SCdata$demo_sex_v2)

# data clean
SCdata <- SCdata %>% mutate(WB_SCmean = rowMeans(dplyr::select(.,starts_with("SC."))))
SCdata.TD <- SCdata %>% filter(if_TD==1)
SCdata.ADHD <- SCdata %>% filter(if_TD==0)

# source function
source(paste0(functionFolder, "/Construct_gamlss_set.R"))
source(paste0(functionFolder, "/index2network.R"))
source(paste0(functionFolder.SCDev, "/SCrankcorr.R"))
SCdata.TD.trainset <- readRDS(paste0(interfileFolder, "/SCdata.TD.trainset_SCYeo", element_num, ".rds"))
SCdata.TD.testset <- readRDS(paste0(interfileFolder, "/SCdata.TD.testset_SCYeo", element_num, ".rds"))

mod.TD.sum <- readRDS(paste0(interfileFolder, "/GAMLSS_Yeo", Yeoresolution,".TDtraining.sum.rds"))
mod.ADHD.sum <- readRDS(paste0(interfileFolder, "/GAMLSS_Yeo", Yeoresolution,".ADHD.sum.rds"))
ROI <- read.csv(paste0(resultFolder, "/SCDeviationChange_gamresults_ADHD_sig.csv"))
ROI <- ROI$parcel

## 1st. Plot sigma trajectory
gam.data2 <- SCdata.TD.trainset
n_points <- 1000
eps <- 1e-07
x.tmp0 <- seq(min(gam.data2$age), max(gam.data2$age), length.out = n_points)
x.tmp1 <- x.tmp0 + eps
FDvalue <- mean(gam.data2$meanFD)
siteID <- levels(gam.data2$siteID)[which.max(table(gam.data2$siteID))]
newdata_male0 <- data.frame(age = x.tmp0, sex = factor(1, levels = c(1, 2)), meanFD=FDvalue, siteID=siteID)
newdata_male1 <- data.frame(age = x.tmp1, sex = factor(1, levels = c(1, 2)), meanFD=FDvalue, siteID=siteID)
newdata_female0 <- data.frame(age = x.tmp0, sex = factor(2, levels = c(1, 2)), meanFD=FDvalue, siteID=siteID)
newdata_female1 <- data.frame(age = x.tmp1, sex = factor(2, levels = c(1, 2)), meanFD=FDvalue, siteID=siteID)

sigma.sum <- list()
for (i in 1:element_num){
  mod.tmp <- mod.TD.sum[[i]]$mod.tmp
  sigma_male0 <- predict(mod.tmp, newdata = newdata_male0, what = "sigma", type = "response")
  sigma_male1 <- predict(mod.tmp, newdata = newdata_male1, what = "sigma", type = "response")
  sigma_female0 <- predict(mod.tmp, newdata = newdata_female0, what = "sigma", type = "response")
  sigma_female1 <- predict(mod.tmp, newdata = newdata_female1, what = "sigma", type = "response")
  
  sigma_derivative_male <- (sigma_male1 - sigma_male0) / eps
  sigma_derivative_female <- (sigma_female1 - sigma_female0) / eps
  sigma_derivative <- (sigma_derivative_male + sigma_derivative_female) / 2
  
  sigma.result <- list(var=var, sigma_female=sigma_female0, sigma_male=sigma_male0, 
                          sigma_derivative = sigma_derivative,
                          boostrap_time=n, converged=mod.tmp$converged)
  sigma.sum[[i]] <- sigma.result
}

for (r in 1:length(ROI)){
  parcel <- ROI[r]
  parcel <- gsub("SC.", "", parcel)
  parcel <- as.numeric(gsub("_deviationZ", "", parcel))
  SClabel <- paste0(index2network(parcel)[2], "-", index2network(parcel)[1])
  
  sigma.result <- sigma.sum[[parcel]]
  sigma.traject <- (sigma.result$sigma_female+sigma.result$sigma_male) / 2
  sigma.deriv.o <- sigma.result$sigma_derivative
  ## Boot
  sigma.traject.boot.sum <- list()
  sigma.deriv <- list()
  for (b in 1:1000){
    if (file.exists(paste0(interfileFolder, "/bootstrap_sigma/SC.", parcel, 
                           "/sigma_bootstrap_", b, ".rds"))){
      sigma_boot <- readRDS(paste0(interfileFolder, "/bootstrap_sigma/SC.", parcel, 
                                   "/sigma_bootstrap_", b, ".rds"))
      sigma.traject.boot <- (sigma_boot$sigma_female+sigma_boot$sigma_male) / 2
      sigma.traject.boot.sum[[b]] <- sigma.traject.boot
      sigma.deriv[[b]] <- sigma_boot$sigma_derivative
    }
  }
  sigma.traject.boot.sum <- Filter(Negate(is.null), sigma.traject.boot.sum)
  sigma.traject.bootdf <- do.call(cbind, sigma.traject.boot.sum)
  sigma.traject.95CI <- t(apply(sigma.traject.bootdf, 1, quantile, probs = c(0.025, 0.975), na.rm = TRUE))
  sigma.traject.95CI <- as.data.frame(sigma.traject.95CI)
  names(sigma.traject.95CI) <- c("P2.5", "P97.5")
  
  sigma.deriv <- Filter(Negate(is.null), sigma.deriv)
  sigma.deriv <- do.call(cbind, sigma.deriv)
  sigma.deriv.95CI <- t(apply(sigma.deriv, 1, quantile, probs = c(0.025, 0.975), na.rm = TRUE))
  sigma.deriv.95CI <- as.data.frame(sigma.deriv.95CI)
  names(sigma.deriv.95CI) <- c("P2.5", "P97.5")
  sigma.deriv.o[which(sigma.deriv.95CI$P2.5*sigma.deriv.95CI$P97.5 < 0)] <- NA
  
  ## Plot
  figsigma <- ggplot()+
    geom_ribbon(data=sigma.traject.95CI, aes(x=x.tmp0, ymin=P2.5, ymax=P97.5), fill="gray", alpha=0.3)+
    geom_line(aes(x=x.tmp0, y=sigma.traject), linewidth=1, color="black")+
    labs(x=NULL, y=expression(italic("σ")), subtitle=SClabel)+
    theme_classic()+
    theme(axis.text=element_text(size=18.5, color="black"), 
          axis.title =element_text(size=18.5),
          plot.subtitle = element_text(size=18.5, hjust = 0.05, vjust=-5),
          aspect.ratio = 0.95,axis.line = element_line(linewidth = 0.4),
          axis.ticks = element_line(linewidth = 0.4),
          plot.background=element_rect(fill="transparent"),
          panel.background=element_rect(fill="transparent"),
          legend.title=element_text(size=20),
          legend.text=element_text(size=20))
  
  linerange_frame<-data.frame(y=c(0, 1), xmin=rep(min(x.tmp0), 2), xmax=rep(max(x.tmp0), 2))
  linerange_frame2<-data.frame(x=c(min(x.tmp0), max(x.tmp0)), ymin =rep(0, 2), ymax =rep(1, 2))
  derivbar <- ggplot() + 
    geom_bar(aes(x=x.tmp0, y=1, fill=sigma.deriv.o, color=sigma.deriv.o),
             stat = "identity", position = "stack")+
    scale_color_distiller(type="seq", palette = "RdBu",
                          limits=c(-max(abs(sigma.deriv.o), na.rm = T), max(abs(sigma.deriv.o), na.rm = T)), 
                          na.value = "white", direction = -1)+
    scale_fill_distiller(type="seq", palette = "RdBu",
                          limits=c(-max(abs(sigma.deriv.o), na.rm = T), max(abs(sigma.deriv.o), na.rm = T)), 
                          na.value = "white", direction = -1)+
    geom_linerange(data=linerange_frame, aes(y=y, xmin =xmin, xmax =xmax), color="black", linewidth=0.5)+
    geom_linerange(data=linerange_frame2, aes(x=x, ymin =ymin, ymax =ymax), color="black", linewidth=0.5)+
    scale_y_continuous(breaks = NULL)+
    ylab(NULL)+xlab("Age (years)")+
    scale_x_continuous(breaks = NULL)+
    theme_classic()+
    theme(axis.text=element_text(size=18.5, color='black'),
          axis.title = element_text(size = 18.5),
          axis.line.y=element_line(size=0),
          axis.line.x=element_line(size=0),aspect.ratio = 0.05,
          legend.position = 'none')
    
  combined_plot <- figsigma / derivbar + plot_layout(ncol=1, nrow=2)
  print(combined_plot)
  
  ggsave(paste0(FigureFolder, "/Normative_Trajectory/Sigma_trajectory_ROI/Sigma_trajectory_SC", parcel,".tiff"),
         combined_plot, width=13, height=13, units = "cm", create.dir = TRUE)
  
}



## 2nd. Plot trajectories for the 14 connections
#######################################
# define function compute mu
compute.mu <- function(mod.sum, site.levels){
  mu.sum <- list()
  for (i in 1:element_num){
    mod.tmp <- mod.sum[[i]]$mod.tmp
    
    mu.tmp <- list()
    for (s in site.levels){
      newdata_male <- data.frame(age = x.tmp0, sex = factor(1, levels = c(1, 2)), meanFD=FDvalue, siteID=s)
      newdata_female <- data.frame(age = x.tmp0, sex = factor(2, levels = c(1, 2)), meanFD=FDvalue, siteID=s)
      
      mu_male <- predict(mod.tmp, newdata = newdata_male, what = "mu", type = "response")
      mu_female <- predict(mod.tmp, newdata = newdata_female, what = "mu", type = "response")
      
      mu.tmp[[s]] <- list(mu_male=mu_male, mu_female=mu_female)
    }
    
    mu.male <- do.call(cbind, lapply(mu.tmp, function(x) x$mu_male))
    mu.male <- rowMeans(mu.male)
    mu.female <- do.call(cbind, lapply(mu.tmp, function(x) x$mu_female))
    mu.female <- rowMeans(mu.female)
    
    mu.sum[[i]] <- list(parcel = paste0("SC.", i, "_deviationZ"), mu.male=mu.male, mu.female=mu.female)
  }
  
  return(mu.sum)
}

### TD train set
SCdata.ADHD <- SCdata.ADHD %>% mutate(WB_SCmean = rowMeans(dplyr::select(.,starts_with("SC."))))
SCdata.ADHD <- SCdata.ADHD %>% filter(WB_SCmean>mean(WB_SCmean)-3*sd(WB_SCmean), 
                                      WB_SCmean<mean(WB_SCmean)+3*sd(WB_SCmean), 
                                      siteID %in% unique(SCdata.TD.trainset$siteID))
SCdata.ADHD <- SCdata.ADHD %>% group_by(siteID) %>%
  filter(n() > 30) %>%
  ungroup()
SCdata.ADHD$siteID <- droplevels(SCdata.ADHD$siteID)
gam.data2 <- SCdata.TD.trainset
gam.data2$siteID <- droplevels(gam.data2$siteID)
site.levels <- levels(SCdata.ADHD$siteID)
TD.mu.sum <- compute.mu(mod.TD.sum, site.levels)

## ADHD
gam.data2 <- SCdata.ADHD
gam.data2$siteID <- droplevels(gam.data2$siteID)
site.levels <- levels(gam.data2$siteID)
ADHD.mu.sum <- compute.mu(mod.ADHD.sum, site.levels)

## Plot Mu trajectories
R <- gsub("SC.", "", ROI)
R <- as.numeric(gsub("_deviationZ", "", R))
diff.sum <- list(); n=0
for (r in R){
  TD.mu.tmp <- TD.mu.sum[[r]]
  TD.mu.avg <- rowMeans(cbind(TD.mu.tmp$mu.male, TD.mu.tmp$mu.female))
  ADHD.mu.tmp <- ADHD.mu.sum[[r]]
  ADHD.mu.avg <- rowMeans(cbind(ADHD.mu.tmp$mu.male, ADHD.mu.tmp$mu.female))
  
  diff <- (ADHD.mu.avg - TD.mu.avg) / mean(TD.mu.avg)
  n = n+1
  diff.sum[[n]] <- diff
  df <- data.frame(avg=c(TD.mu.avg, ADHD.mu.avg), diagnosis = c(rep("TD",1000), rep("ADHD",1000)),
                   age=c(x.tmp0, x.tmp0))
  
  # plot scatter
  scat.fig <- ggplot(data=df)+
    geom_line(aes(x=age, y=avg, color=diagnosis), linewidth=1)+
    scale_color_manual(values = c("#B2182B", "black"))+
    theme_classic()+
    labs(x="Age (years)", y="SC strength")+
    theme(axis.text=element_text(size=18.5, color="black"), 
          axis.title =element_text(size=18.5, color="black"),aspect.ratio = 0.95,
          plot.background=element_rect(fill="white"),
          panel.background=element_rect(fill="white"),
          plot.title = element_text(size=16, hjust = 0.5),
          legend.text = element_text(size=18.5, color="black"), legend.title = element_text(size=20, color="black"))
  
  ggsave(paste0(FigureFolder, "/Normative_Trajectory/Mu_trajectory_ROI/Mu_by_diagnosis_trajectory_SC", r,".tiff"),
         width=17, height=16, units = "cm", create.dir = TRUE)
}


