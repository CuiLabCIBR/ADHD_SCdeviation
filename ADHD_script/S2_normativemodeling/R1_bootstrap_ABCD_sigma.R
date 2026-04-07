
library(tidyverse)
library(mgcv)
library(openxlsx)
library(parallel)
library(gamlss)
library(scales)


execute_boot <- function(n, var){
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
  SCdataTD <- readRDS(paste0(interfileFolder, "/SCdata.TD.trainset_SCYeo", element_num, ".rds"))
  
  source(paste0(functionFolder, "/Compare_distributions_gamlss.R"))
  
  set.seed(925)
  mu.df <- sigma.df <- degree <- 2
  mod.mu.formula <- as.formula(sprintf("%s ~ bs(%s, df = %s, degree = %s) + %s + random(as.factor(%s))", var, "age", 
                                       mu.df, degree, "sex+meanFD", "siteID"))
  con<-gamlss.control(n.cyc=200)
  SCdata.sum75.merge.TD <- SCdataTD %>% dplyr::select(all_of(c(var, "age", "sex", "meanFD", "siteID", "scanID")))
  model.var <- gamlss(mod.mu.formula, sigma.formula =~ bs(age, df = 2, degree =2)+sex+meanFD, nu.formula = ~1, family=GG, 
                            data=SCdata.sum75.merge.TD, control=con)
  
  
  # get input
  n <- as.numeric(n)
  # run bootstrap
  SCdata.sum75.merge.TD$sex <- factor(SCdata.sum75.merge.TD$sex, levels=c(1,2), labels=c("M", "F"))
  SCdata.sum75.merge.TD$siteID <- as.factor(SCdata.sum75.merge.TD$siteID)
  print(n)
  Base.Seed <- 925
  dataname <- "SCdata.sum75.merge.TD"
  smoothvar <- "age"
  model_obj <- model.var
  stratify <- c("sex", "siteID")
  randomvar <- "siteID"
  
  bootstrap.out <- Boot.Function(n, Base.Seed, dataname,smoothvar,randomvar , model_obj, stratify)
  mod.tmp <- bootstrap.out$mod.tmp
  gam.data.subset <- bootstrap.out$gam.data.subset
  gam.data.subset <- as.data.frame(gam.data.subset)
  assign("gam.data.subset", gam.data.subset, envir = .GlobalEnv)
  # estimate sigma
  n_points <- 1000
  eps <- 1e-07
  x.tmp0 <- seq(min(SCdata.sum75.merge.TD[[smoothvar]]), max(SCdata.sum75.merge.TD[[smoothvar]]), 
                  length.out = n_points)
  x.tmp1 <- x.tmp0 + eps
  FDvalue <- mean(SCdata.sum75.merge.TD$meanFD)
  siteID <- levels(SCdata.sum75.merge.TD$siteID)[which.max(table(SCdata.sum75.merge.TD$siteID))]
  newdata_male0 <- data.frame(age = x.tmp0, sex = factor('M', levels = c('M', 'F')), meanFD=FDvalue, siteID=siteID)
  newdata_male1 <- data.frame(age = x.tmp1, sex = factor('M', levels = c('M', 'F')), meanFD=FDvalue, siteID=siteID)
  newdata_female0 <- data.frame(age = x.tmp0, sex = factor('F', levels = c('M', 'F')), meanFD=FDvalue, siteID=siteID)
  newdata_female1 <- data.frame(age = x.tmp1, sex = factor('F', levels = c('M', 'F')), meanFD=FDvalue, siteID=siteID)
  
  sigma_male0 <- predict(mod.tmp, newdata = newdata_male0, what = "sigma", type = "response")
  sigma_male1 <- predict(mod.tmp, newdata = newdata_male1, what = "sigma", type = "response")
  sigma_female0 <- predict(mod.tmp, newdata = newdata_female0, what = "sigma", type = "response")
  sigma_female1 <- predict(mod.tmp, newdata = newdata_female1, what = "sigma", type = "response")
  
  sigma_derivative_male <- (sigma_male1 - sigma_male0) / eps
  sigma_derivative_female <- (sigma_female1 - sigma_female0) / eps
  sigma_derivative <- (sigma_derivative_male + sigma_derivative_female) / 2
  
  bootstrap_sigma <- list(var=var, sigma_female=sigma_female0, sigma_male=sigma_male0, 
                          sigma_derivative = sigma_derivative,
                          boostrap_time=n, converged=mod.tmp$converged)
  
  # save out
  if (! dir.exists(paste0(interfileFolder, "/bootstrap_sigma/", var))){
    dir.create(paste0(interfileFolder, "/bootstrap_sigma/", var))
  }
  
  saveRDS(bootstrap_sigma, paste0(interfileFolder, "/bootstrap_sigma/", var,"/sigma_bootstrap_", n, ".rds"))
  
  print(paste("Bootsrap", n, "finished!"))
}

