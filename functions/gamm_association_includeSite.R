library(tidyr)
library(mgcv)
library(gratia)
library(tidyverse)
library(lme4)
library(gamm4)
library(pbkrtest)
set.seed(925)
pboot <- function(modelobj, int_var=NA){
  numsims <- 10000
  
  df <- modelobj$gam$model
  thisResp <- as.character(modelobj$gam$terms[[2]])
  f1 <- modelobj$gam$formula
  theseVars <- attr(terms(f1),"term.labels")
  if (!is.na(int_var)){theseVars <-  c(theseVars, int_var)}
  f2 <- reformulate(theseVars[2:(length(theseVars))],response = thisResp)
  
  g1 <- gam(f1,data = df)
  g2 <- gam(f2,data = df)
  
  mat1 <- model.matrix(g1)
  mat2 <- model.matrix(g2)
  
  colnames(mat1) <- c("Intercept", "deviation", "sex2", "meanFD", "s_age1", "s_age2")
  colnames(mat2) <- c("Intercept", "sex2", "meanFD", "s_age1", "s_age2")
  
  dat1 <- data.frame(
    y = df[[thisResp]],
    subID = factor(df$subID),
    siteID = factor(df$siteID),
    mat1
  )
  dat1$Intercept <- NULL
  
  dat2 <- data.frame(
    y = df[[thisResp]],
    subID = factor(df$subID),
    siteID = factor(df$siteID),
    mat2
  )
  dat2$Intercept <- NULL
  
  m1 <- lme4::lmer(y ~ deviation + sex2 + meanFD + s_age1+ s_age2+ (1 | subID) + (1 | siteID), data = dat1)
  m2 <- lme4::lmer(y ~ sex2 + meanFD + s_age1+ s_age2 + (1 | subID) + (1 | siteID), data = dat2)
  refdist <- PBrefdist(m1, m2, nsim=numsims)#, cl=cl)
  pb <- PBmodcomp(m1, m2, ref = refdist)
  int_pval <- pb$test["PBtest","p.value"]
  int_chisq <- pb$test["PBtest","stat"]
  
  return(c(int_pval, int_chisq))
}

#### PREDICT GAM SMOOTH FITTED VALUES FOR A SPECIFIED VALUE OF AN INTERACTING COVARIATE ####
## continuous interaction covariate
##Function to predict fitted values of a region for a given value of a covariate, using a varying coefficients smooth-by-linear covariate interaction
gamm.covariate.site <- function(region, dataname, smooth_var, cog_var, 
                                covariates, knots, set_fx = FALSE, 
                                if_residual=FALSE){
  #clean data
  gam.data <- get(dataname)
  minsmooth <- min(gam.data[,smooth_var])
  maxsmooth <- max(gam.data[,smooth_var])
  int<-gam.data[ ,cog_var]
  outlierindx1<-which(int<mean(int,na.rm = T)-3*sd(int,na.rm = T) | 
                        int>mean(int,na.rm = T)+3*sd(int,na.rm = T))
  gam.data[outlierindx1 ,cog_var]<-NA
  NonNANIndex <- which(!is.na(gam.data[ ,cog_var]) & !is.na(gam.data[ ,region]))
  gam.data <- gam.data[NonNANIndex,]

  # tmp<-gam.data[,region]
  # outlierindx<-which(tmp<mean(tmp)-3*sd(tmp) | tmp>mean(tmp)+3*sd(tmp))
  # if (length(outlierindx)>0){
  #   gam.data<-gam.data[-outlierindx, ]
  # }
  # parcel <- region
  
  #Fit the gam
  if (is.na(covariates)){
    modelformula <- as.formula(sprintf("%1$s ~ %5$s+s(%2$s, k=%3$s, fx=%4$s)", cog_var, smooth_var, knots, set_fx, region))
    modelformula.null <- as.formula(sprintf("%1$s ~ s(%2$s, k=%3$s, fx=%4$s)", cog_var, smooth_var, knots, set_fx))
  }else{
    modelformula <- as.formula(sprintf("%1$s ~ %5$s+s(%2$s, k=%3$s, fx=%4$s)+ %6$s", cog_var, smooth_var, knots, set_fx, region, covariates))
    modelformula.null <- as.formula(sprintf("%1$s ~ s(%2$s, k=%3$s, fx=%4$s)+ %5$s", cog_var, smooth_var, knots, set_fx, covariates))
  }
  gamm.model <- gamm4(modelformula, random=~(1|subID)+(1|siteID), REML=TRUE, data = gam.data)
  gamm.results <- summary(gamm.model$gam)
  
  gamm.model.null <- gamm4(modelformula.null, random=~(1|subID)+(1|siteID), REML=TRUE, data = gam.data)
  gamm.null.results <- summary(gamm.model.null$gam)
  
  T.disease <- gamm.results$p.table[2,3]
  P.disease <- gamm.results$p.table[2,4]
  
  ##Full versus reduced model bootstrap p-value
  bootstrap.result.disease <- pboot(gamm.model)
  bootstrap.P.disease <- bootstrap.result.disease[1]
  bootstrap.chisq.disease <- bootstrap.result.disease[2]
  
  sse.model <- sum((gamm.model$gam$y - gamm.model$gam$fitted.values)^2)
  sse.nullmodel <- sum((gamm.model.null$gam$y - gamm.model.null$gam$fitted.values)^2)
  partialRsq <- (sse.nullmodel - sse.model)/sse.nullmodel
  if(T.disease < 0){ #if the gam t-value for covariate of interest is less than 0, make the partialRsq negative
    partialRsq <- partialRsq*-1}
  
  # residuals of cog_var & region
  if (is.na(covariates)){
    modelformula.cog <- as.formula(sprintf("%1$s ~ s(%2$s, k=%3$s, fx=%4$s)", cog_var, smooth_var, knots, set_fx))
    model1 <- gamm4(modelformula.cog, random=~(1|subID)+(1|siteID), REML=TRUE, data = gam.data)
    res.cog_var <- residuals(model1$gam)
    modelformula.region <- as.formula(sprintf("%1$s ~ s(%2$s, k=%3$s, fx=%4$s)", region, smooth_var, knots, set_fx))
    model2 <- gamm4(modelformula.region, random=~(1|subID)+(1|siteID), REML=TRUE, data = gam.data)
    res.region <- residuals(model2$gam)
  }else{
    modelformula.cog <- as.formula(sprintf("%1$s ~ s(%2$s, k=%3$s, fx=%4$s)+ %5$s", cog_var, smooth_var, knots, set_fx, covariates))
    model1 <- gamm4(modelformula.cog, random=~(1|subID), REML=TRUE, data = gam.data)
    res.cog_var <- residuals(model1$gam)
    modelformula.region <- as.formula(sprintf("%1$s ~ s(%2$s, k=%3$s, fx=%4$s)+ %5$s", region, smooth_var, knots, set_fx, covariates))
    model2 <- gamm4(modelformula.region, random=~(1|subID), REML=TRUE, data = gam.data)
    res.region <- residuals(model2$gam)
  }
  
  # Correlation coefficients
  PCorr_Test <- corr.test(res.region, res.cog_var, method="pearson")
  correstimate<-as.numeric(PCorr_Test$r)
  corrp <- as.numeric(PCorr_Test$p)

  stats.reults<-cbind(region, cog_var, partialRsq, 
                      T.disease, P.disease, bootstrap.P.disease, bootstrap.chisq.disease, 
                      correstimate, corrp)

  if(if_residual == TRUE){
    return(data.frame(region.res=res.region, cog_var.res=res.cog_var, scanID=gam.data$scanID))
  }else{
    return(stats.reults)
  }
 
}



