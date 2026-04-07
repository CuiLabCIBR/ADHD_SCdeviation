library(ggplot2)
library(tidyverse)
library(mgcv)
library(readxl)
library(openxlsx)
library(parallel)
library(gamlss)
library(scales)
library(corrplot)

rm(list=ls())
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
# load data
SCdata <- readRDS(paste0(interfileFolder, '/SCdata_Yeo',Yeoresolution, '_CV75_sumSCinvnode.sum.msmtcsd.merge.rds'))
SCdata$sex <- as.factor(SCdata$demo_sex_v2)
SCdata <- SCdata %>% mutate(WB_SCmean = rowMeans(dplyr::select(.,starts_with("SC."))))

SCdata.TD.trainset <- readRDS(paste0(interfileFolder, "/SCdata.TD.trainset_SCYeo", element_num, ".rds"))

mod.TD.sum <- readRDS(paste0(interfileFolder, "/GAMLSS_Yeo", Yeoresolution,".TDtraining.sum.rds"))
sex_levels <- c(1,2)
site_levels <- levels(SCdata.TD.trainset$siteID)
gam.data2 <- SCdata.TD.trainset

# Function 1 extract contribution of random effects
extract_random_contrib <- function(mod_tmp, newdata, param = c("mu", "sigma", "nu"), site_var = "siteID") {
  param <- match.arg(param)
  coef_name <- paste0(param, ".coefficients")
  coef_smo_name <- paste0(param, ".coefSmo")
  
  coef_vec <- mod_tmp[[coef_name]]
  if (is.null(coef_vec)) return(rep(0, nrow(newdata)))
  has_random <- any(grepl("^random\\(", names(coef_vec)))
  if (!has_random) return(rep(0, nrow(newdata)))
  
  coef_smo <- mod_tmp[[coef_smo_name]]
  if (is.null(coef_smo) || length(coef_smo) == 0) {
    warning("Random term detected but ", coef_smo_name, " is empty.")
    return(rep(NA_real_, nrow(newdata)))
  }
  
  random_idx <- which(vapply(coef_smo, function(x) inherits(x, "random"), logical(1)))
  if (length(random_idx) == 0) {
    warning("Random term detected but no random smoother object found in ", coef_smo_name, ".")
    return(rep(NA_real_, nrow(newdata)))
  }
  
  site_chr <- as.character(newdata[[site_var]])
  selected_coef <- NULL
  for (idx in random_idx) {
    coef_candidate <- coef_smo[[idx]]$coef
    if (is.null(coef_candidate)) next
    if (all(site_chr %in% names(coef_candidate))) {
      selected_coef <- coef_candidate
      break
    }
    if (is.null(selected_coef)) selected_coef <- coef_candidate
  }
  if (is.null(selected_coef)) {
    warning("Random smoother found but site coefficients are unavailable for ", param, ".")
    return(rep(NA_real_, nrow(newdata)))
  }
  
  contrib <- as.numeric(selected_coef[site_chr])
  missing_levels <- unique(site_chr[is.na(contrib)])
  if (length(missing_levels) > 0) {
    warning(
      "Unknown site levels for random contribution (", param, "): ",
      paste(missing_levels, collapse = ", ")
    )
  }
  contrib
}

link_inverse <- function(eta, link_name) {
  if (is.null(link_name) || length(link_name) == 0) return(eta)
  if (link_name == "identity") return(eta)
  if (link_name == "log") return(exp(eta))
  if (link_name == "logit") return(plogis(eta))
  if (link_name == "inverse") return(1 / eta)
  stop("Unsupported link for inverse transform: ", link_name)
}


out_df <- SCdata.TD.trainset

for (i in seq_len(element_num)) {
  edge_col <- paste0("SC.", i)
  centile_col <- paste0(edge_col, "_centile")
  z_col <- paste0(edge_col, "_deviationZ")
  norm_col <- paste0(edge_col, "_normalised")
  
  if (!(centile_col %in% names(out_df))) out_df[[centile_col]] <- NA_real_
  if (!(z_col %in% names(out_df))) out_df[[z_col]] <- NA_real_
  if (!(norm_col %in% names(out_df))) out_df[[norm_col]] <- NA_real_
}

edge_apply <- function(X, FUN, mc_cores) {
  if (.Platform$OS.type == "windows" || mc_cores <= 1L) {
    return(lapply(X, FUN))
  }
  parallel::mclapply(X, FUN, mc.cores = mc_cores, mc.preschedule = TRUE)
}

edge_results <- edge_apply(seq_len(element_num), function(i) {
  edge_col <- paste0("SC.", i)
  centile_col <- paste0(edge_col, "_centile")
  z_col <- paste0(edge_col, "_deviationZ")
  norm_col <- paste0(edge_col, "_normalised")
  
  mod.tmp <- mod.TD.sum[[i]]$mod.tmp
  
  valid_idx <- which(
    !is.na(out_df[[edge_col]]) &
      !is.na(out_df$age) &
      !is.na(out_df$sex) &
      !is.na(out_df$meanFD) &
      !is.na(out_df$siteID)
  )
  
  if (length(valid_idx) == 0) {
    return(list(
      i = i,
      centile_col = centile_col,
      z_col = z_col,
      norm_col = norm_col,
      valid_idx = integer(0),
      centile = NULL,
      deviationZ = NULL,
      normalised = NULL
    ))
  }
  
  eval_df <- out_df[valid_idx, c("age", "sex", "meanFD", "siteID", edge_col), drop = FALSE]
  eval_df$sex <- factor(as.character(eval_df$sex), levels = sex_levels)
  eval_df$siteID <- factor(as.character(eval_df$siteID), levels = site_levels)
  
  edge_res <- tryCatch({
    # wre: fixed effects + subject-specific site random effect
    eta_mu_wre <- predict(mod.tmp, newdata = eval_df, what = "mu", type = "link")
    eta_sigma_wre <- predict(mod.tmp, newdata = eval_df, what = "sigma", type = "link")
    eta_nu_wre <- predict(mod.tmp, newdata = eval_df, what = "nu", type = "link")
    
    mu_wre <- predict(mod.tmp, newdata = eval_df, what = "mu", type = "response")
    sigma_wre <- predict(mod.tmp, newdata = eval_df, what = "sigma", type = "response")
    nu_wre <- predict(mod.tmp, newdata = eval_df, what = "nu", type = "response")
    
    centile_wre <- pGG(eval_df[[edge_col]], mu = mu_wre, sigma = sigma_wre, nu = nu_wre)
    centile_wre <- pmin(pmax(centile_wre, 1e-05), 1 - 1e-05)
    
    # pop: fixed effects only (remove site random contribution on link scale)
    re_mu <- extract_random_contrib(mod.tmp, eval_df, param = "mu", site_var = "siteID")
    re_sigma <- extract_random_contrib(mod.tmp, eval_df, param = "sigma", site_var = "siteID")
    re_nu <- extract_random_contrib(mod.tmp, eval_df, param = "nu", site_var = "siteID")
    
    eta_mu_pop <- eta_mu_wre - re_mu
    eta_sigma_pop <- eta_sigma_wre - re_sigma
    eta_nu_pop <- eta_nu_wre - re_nu
    
    mu_pop <- link_inverse(eta_mu_pop, mod.tmp$mu.link)
    sigma_pop <- link_inverse(eta_sigma_pop, mod.tmp$sigma.link)
    nu_pop <- link_inverse(eta_nu_pop, mod.tmp$nu.link)
    
    y_normalised <- qGG(centile_wre, mu = mu_pop, sigma = sigma_pop, nu = nu_pop)
    list(centile = centile_wre, deviationZ = qnorm(centile_wre), normalised = y_normalised)
  }, error = function(e) {
    warning("Failed to compute Y.normalised for ", edge_col, ": ", conditionMessage(e))
    NULL
  })
  
  if (is.null(edge_res)) {
    return(list(
      i = i,
      centile_col = centile_col,
      z_col = z_col,
      norm_col = norm_col,
      valid_idx = valid_idx,
      centile = NULL,
      deviationZ = NULL,
      normalised = rep(NA_real_, length(valid_idx))
    ))}

  list(i = i,
    centile_col = centile_col,
    z_col = z_col,
    norm_col = norm_col,
    valid_idx = valid_idx,
    centile = edge_res$centile,
    deviationZ = edge_res$deviationZ,
    normalised = edge_res$normalised)
  
}, mc_cores = 40)

for (res in edge_results) {
  if (length(res$valid_idx) == 0) next
  if (!is.null(res$centile)) out_df[[res$centile_col]][res$valid_idx] <- res$centile
  if (!is.null(res$deviationZ)) out_df[[res$z_col]][res$valid_idx] <- res$deviationZ
  if (!is.null(res$normalised)) out_df[[res$norm_col]][res$valid_idx] <- res$normalised
}

saveRDS(out_df, paste0(interfileFolder, "/SCdata.TD.trainset_SCYeo", element_num, "_normalized.rds"))


out_df <- readRDS(paste0(interfileFolder, "/SCdata.TD.trainset_SCYeo", element_num, "_normalized.rds"))

ICC.TD <- data.frame(SClabel=paste0("SC.", 1:element_num, "_normalised"), 
                     ICC_site=rep(NA, element_num), failcoverged=rep(NA, element_num))

for (i in 1:element_num){
  region <- paste0("SC.", i, "_normalised")
  formula.lm <- as.formula(sprintf("%s ~ age + meanFD + sex + (1|siteID) + (1|subID)", region))
  m <- lmer(formula.lm, data=out_df,
            control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
  
  vc <- as.data.frame(VarCorr(m))
  var_site <- vc$vcov[vc$grp == "siteID"]
  var_sub <- vc$vcov[vc$grp == "subID"]
  var_res  <- attr(VarCorr(m), "sc")^2
  
  ICC_site <- var_site / (var_site + var_sub + var_res)
  ICC.TD$ICC_site[i] = ICC_site
  if (! is.null(m@optinfo$conv$lme4$messages)){
    ICC.TD$failcoverged[i] = str_detect(m@optinfo$conv$lme4$messages, "fail")
  }else{
    ICC.TD$failcoverged[i] = 0
  }
}

summary(ICC.TD)
# SClabel             ICC_site          failcoverged
# Length:120         Min.   :0.0000000   Min.   :0    
# Class :character   1st Qu.:0.0000000   1st Qu.:0    
# Mode  :character   Median :0.0000000   Median :0    
#                    Mean   :0.0005522   Mean   :0    
#                    3rd Qu.:0.0000000   3rd Qu.:0    
#                    Max.   :0.0235582   Max.   :0  
sd(ICC.TD$ICC_site)
# 0.00273806
write.csv(ICC.TD, paste0(resultFolder, "/ICC_site_TD_tain.csv"), row.names = F)

## Plot
lmthr <- 0.05192592
axeslabels=c("VS.P", "SM.A", "VS.C", "SM.B", "DA.A", "DA.B", "FP.C", "DM.C", "VA.A", "TP", "FP.A", "VA.B", "DM.A", "FP.B", "DM.B") 
axeslabelsGap=T
PaletteSet <- list(Name="RdBu", drirection=-1, lmmin = -lmthr, lmmax = lmthr, anglex=0, angley=0,
                   hjustx = 1, hjusty = 1, vjustx = 1, vjusty=0.5)
ICCTD <- plotmatrix(dataname="ICC.TD", variable="ICC_site", 
                    ds.resolution=Yeoresolution.delLM, Pvar=NA, 
                    NAcol="white", lmthr=NA, axeslabels=axeslabels, 
                    axeslabelsGap=F, linerange_frame=NA, PaletteSet=PaletteSet, Pvar.noFDR=NA)
ICCTD

ggsave(paste0(FigureFolder, "/SiteEffects/Site_ICC_TDtrain.tiff"), ICCTD, height = 14, width = 16.5, units = "cm")

