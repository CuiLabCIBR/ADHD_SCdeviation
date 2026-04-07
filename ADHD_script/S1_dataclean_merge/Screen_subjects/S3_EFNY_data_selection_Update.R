rm(list = ls())
library(tidyverse)
library(psych)
library(MplusAutomation)
library(openxlsx)
library(rjson)
library(dplyr)
library(readxl)
library(stringr)

wdpath <- getwd()
homepath <- str_split_i(wdpath, "Normative_model", 1)

demo_path <- "D:/xuxiaoyu/project_files/BP_youth_data/demography"
qc_path <- "D:/xuxiaoyu/project_files/BP_youth_data/qc"
result_path <- paste0(homepath, '/Normative_model/demography')

## 1) read data, merge demography
basic_demo <- read.xlsx(paste0(demo_path, "/EFNY_demography.xlsx"), detectDates=T)
basic_demo_latest <- read.xlsx(paste0(demo_path, "/EFNY_demography20260330.xlsx"), detectDates=T)
MRItable <- read.xlsx(paste0(demo_path, "/MRItable20260330.xlsx"), detectDates=T)
basic_demo_APBN <- read.xlsx(paste0(demo_path, "/APBN_MRI_info.xlsx"), detectDates=T)
child_base_info1 <- read.xlsx(paste0(demo_path, "/child_base_information_1.xlsx"), detectDates = T)
child_base_info2 <- read.xlsx(paste0(demo_path, "/child_base_information_2.xlsx"), detectDates = T)
Diagnosis <- read.xlsx(paste0(demo_path, "/Diagnosis.xlsx"), detectDates = T)
Diagnosis_latest <- read.csv(paste0(demo_path, "/Diagnosis20260330.csv"))
Diagnosis_latest.all <- Diagnosis_latest
Diagnosis_latest <- Diagnosis_latest %>% drop_na(KSADS)
Diagnosis_latest <- Diagnosis_latest %>% filter( ! Name %in% basic_demo_APBN$Name)

## EFNY
basic_demo_latest$MRI_ID <- ifelse(is.na(basic_demo_latest$MRIID), NA, paste0("sub-THU", gsub("[^0-9A-Za-z]", "", sub("^.*THU", "", basic_demo_latest$MRIID))))
basic_demo_latest$Sex <- factor(basic_demo_latest$Sex, levels = c("男", "女"), labels=c(1,2))
summary(basic_demo_latest$Sex)
basic_demo_latest$Test_day  <- as.Date(basic_demo_latest$Test_day, format = "%m/%d/%y")
basic_demo_latest$Birthday <- as.Date(basic_demo_latest$Birthday, format = "%Y.%m.%d")
basic_demo_latest$age <- as.numeric(basic_demo_latest$Test_day - basic_demo_latest$Birthday) / 365

### Check the demographic information using the MRI table
MRItable$MRIID <- paste0("sub-", gsub("_", "", MRItable$MRIID))
MRItable$Sex <- factor(MRItable$Sex, levels = c("男", "女"), labels=c(1,2))
summary(MRItable$Sex)
MRItable$Test_day  <- as.Date(MRItable$Test_day, format = "%m/%d/%y")
MRItable$Birthday2  <- as.Date(MRItable$Birthday, format = "%y/%m/%d")
MRItable$age <- as.numeric(MRItable$Test_day - MRItable$Birthday2) / 365

CheckTab <- basic_demo_latest %>% dplyr::select(ID, Name, Test_day, Birthday, age, MRIID, Sex) %>%
  left_join(dplyr::select(MRItable, ID, Name, Test_day,Birthday2, MRIID, age, Sex), by="MRIID")
CheckTab <- CheckTab %>% drop_na(MRIID)

## APBN
basic_demo_APBN$Age <- as.numeric(basic_demo_APBN$Age)
basic_demo_APBN$Sex <- factor(basic_demo_APBN$Sex, levels = c("男", "女"), labels=c(1,2))
summary(basic_demo_APBN$Sex)
basic_demo_APBN <- basic_demo_APBN %>% dplyr::rename(MRI_ID = data_ID) %>% mutate(MRI_ID = paste0("sub-", MRI_ID))

basic_demo_APBN$Test_day  <- as.Date(basic_demo_APBN$Test_day, format = "%m/%d/%y")
basic_demo_APBN$Birth_day <- as.Date(basic_demo_APBN$Birth_day, format = "%Y.%m.%d")

basic_demo_APBN$age <- as.numeric(basic_demo_APBN$Test_day - basic_demo_APBN$Birth_day) / 365
basic_demo_APBN$Raven_Score <- NA
diff_df_APBN <- basic_demo_APBN[is.na(basic_demo_APBN$Age) | is.na(basic_demo_APBN$age) | abs(basic_demo_APBN$Age - basic_demo_APBN$age) > 1e-6, 
                      c("Age", "age")]
diff_df_APBN

## Remove duplicated participants 
basic_demo_APBN <- basic_demo_APBN %>% filter(Name != "张梓晏") # drop out
basic_demo_over <- basic_demo_latest %>% filter(Name %in% basic_demo_APBN$Name)
basic_demo_latest <- basic_demo_latest %>% filter(! Name %in% basic_demo_APBN$Name)

## merge demo
table_basic <- basic_demo_latest[, c("ID", "Name", "Test_day", "MRI_ID", "Birthday", "Sex", "age", "Raven_Score")]
table_basic$group <- NA

missing_cols <- setdiff(colnames(basic_demo_APBN), colnames(table_basic))
for (col in missing_cols) {
  table_basic[[col]] <- NA
}

table_basic <- table_basic[, colnames(basic_demo_APBN)]
demo_all <- rbind(basic_demo_APBN, table_basic) # N=776

## 2) merge base information
base_all <- bind_rows(
  child_base_info1 %>% mutate(across(everything(), as.character), Name = str_squish(Name), source = "child1"),
  child_base_info2 %>% mutate(across(everything(), as.character), Name = str_squish(Name), source = "child2")
)

demo_all <- demo_all %>% mutate(Name = str_squish(Name), ID = as.character(ID))
base_all <- base_all %>% mutate(Name = str_squish(Name), ID  = as.character(ID))
#check base_all NA
base_all_scored <- base_all %>%
  mutate(
    complete_score = rowSums(across(
      -any_of(c("Name", "ID", "source")),
      ~ !is.na(.) & . != ""
    ))
  )

base_all_scored <- base_all_scored %>% mutate(mergeID = paste0(Name, ID))
base_all_scored <- base_all_scored %>% distinct(mergeID, .keep_all = T)

base_all_scored$ID[base_all_scored$Name=="刘雨萱"] <- 206
base_all_scored$ID[base_all_scored$Name=="李轩昂"] <- 266
which(duplicated(base_all_scored$ID))
# 90

#check basic_demo ID
which(duplicated(demo_all$ID)) # integer(0)

#merge demo_all and base information
basic_merge <- demo_all %>% left_join(base_all_scored, join_by(ID, Name))       # all information:776
which(duplicated(basic_merge$ID)) # integer(0)

## 3) have have BIDS and fmap
MRI_sublist <- read.csv(paste0(demo_path, "/brainproject_subinfo_2026.csv"))
MRI_sublist <- MRI_sublist %>% dplyr::rename(MRI_ID = sub_id)

data_ok_thu <- MRI_sublist %>%
  filter(if_dwi == 1 & if_dwifmap == 1) %>%
  filter(str_detect(MRI_ID, "^sub-THU")) %>%
  mutate(date_yyyymmdd = as.integer(str_extract(MRI_ID, "(?<=sub-THU)\\d{8}"))) %>%
  filter(!is.na(date_yyyymmdd) & date_yyyymmdd >= 20231118) %>%
  distinct(MRI_ID) %>%
  pull(MRI_ID)

data_ok_apbn <- MRI_sublist %>%
  filter(str_detect(MRI_ID, "^sub-APBN")) %>%
  filter(if_dwi == 1 & if_dwifmap == 1) %>%
  distinct(MRI_ID) %>%
  pull(MRI_ID)

data_ok <- union(data_ok_thu, data_ok_apbn)

basic_merge$MRI_ID[which(str_detect(basic_merge$MRI_ID, "OYML"))] <- "sub-APBN20251025104OYML"
basic_merge$MRI_ID[which(basic_merge$ID == 714)] <- "sub-THU20250814714HY"

missing_in_basic <- setdiff(data_ok, basic_merge$MRI_ID)
length(missing_in_basic)
missing_in_basic

basic_merge_data <- basic_merge %>%
  filter(MRI_ID %in% data_ok)

MRI_sublist_merge <- MRI_sublist %>%
  distinct(MRI_ID, .keep_all = TRUE)

allnum1 <- nrow(basic_merge_data)
print(paste(allnum1, "subjects have data."))

##"626 subjects have data."


## 3) Keep participants with diagnosis & Age  6.5--15.5
Diagnosis_latest.all$ID <- paste0("sub-", gsub("_", "", Diagnosis_latest.all$ID))
Diagnosis_latest.all <- Diagnosis_latest.all %>% dplyr::rename(MRI_ID = ID)
Diagnosis_latest$ID <- paste0("sub-", gsub("_", "", Diagnosis_latest$ID))
Diagnosis_latest <- Diagnosis_latest %>% dplyr::rename(MRI_ID = ID)

basic_merge_data2 <- basic_merge_data %>%
  left_join(dplyr::select(Diagnosis_latest, MRI_ID, Diagnosis), by="MRI_ID") %>% 
  mutate(group=case_when(is.na(group)~Diagnosis,
                         .default = group))

# subID without KSADS
sub_noK <- Diagnosis_latest.all$MRI_ID[is.na(Diagnosis_latest.all$KSADS)]
basic_merge_data2 <- basic_merge_data2 %>% filter(! MRI_ID %in% sub_noK)

demo_info <- basic_merge_data2 %>% filter(age >= 6.5, age <= 15.5) %>%
  dplyr::rename(Sex=Sex.x) %>% dplyr::select(-Sex.y, -Diagnosis)
summary(demo_info[, c("age", "Sex")])
#          age      Sex    
# Min.   : 6.510   1:185  
# 1st Qu.: 8.299   2:144  
# Median :10.200          
# Mean   :10.329          
# 3rd Qu.:12.258          
# Max.   :15.441    

demo_info <- demo_info %>% mutate(diagnosis = case_when(str_detect(group, "ADHD")~"ADHD",
                                                        .default = "TD"))

allnum <- nrow(demo_info)
print(paste((allnum), "participants are under 15.5 years old."))
# "329 participants are under 15.5 years old."
table(demo_info$diagnosis)
# ADHD   TD 
# 48     281 

## 4) Sensory issues, delete Colour_blindness / Hear_problems == 1 / severe commorbidity (ASD)
basic_merge_sensory <- demo_info %>%
  dplyr::filter(
    (is.na(Colour_blindness) | Colour_blindness != "是") &
      (is.na(Hear_problems)    | Hear_problems != "是") &
      (is.na(group)    | ! str_detect(group, "ASD"))
  )
basic_merge_sensory <- basic_merge_sensory %>% dplyr::select(-group)
allnum2 <- nrow(basic_merge_sensory)
print(paste((allnum - allnum2), "participants were excluded due to sensory issues.", allnum2, "left."))
##"4 participants were excluded due to sensory issues. 325 left."

## 5）Intellectual disability
basic_merge_IQ <- basic_merge_sensory
basic_merge_IQ$Raven_Score <- as.numeric(as.character(basic_merge_IQ$Raven_Score))
basic_merge_IQ <- basic_merge_IQ %>%
  dplyr::filter((is.na(Raven_Score) | Raven_Score >= 80) &
                  (is.na(WISC) | WISC >= 80))
allnum3 <- nrow(basic_merge_IQ)
print(paste((allnum2 - allnum3), "participants were excluded due to IQ < 80", allnum3, "left."))
## [1] "1 participants were excluded due to IQ < 80. 324 left."

## 6）Major medical or neurological conditions
dat_med <- basic_merge_IQ %>%
  mutate(
    Name         = str_squish(as.character(Name)),
    disease      = str_squish(as.character(disease)),
    disease_type = str_squish(as.character(disease_type))
  ) %>%
  mutate(
    flag_remove_med =
      grepl("有", disease) &
      (
        grepl("B\\.", disease_type) |
          grepl("J\\.", disease_type)
      )
  )

remove_med_subj <- dat_med %>%
  filter(flag_remove_med) %>%
  dplyr::select(Name, ID, MRI_ID, disease, disease_type)

cat("subjects with medical exclusion conditions(disease contains "有" and disease_type contains "B." or "J.") are as list:\n")
print(remove_med_subj)
# Name  ID                MRI_ID               disease
# 1 李泓萱 278 sub-THU20240526278LHX (2)有，请选择具体疾病
# 2 李佳嫒 832 sub-THU20260128832LJA (2)有，请选择具体疾病
# disease_type
# 1 A. 注意缺陷多动障碍┋B. 中/重度抑郁症┋C. 焦虑障碍┋F. 学习障碍(阅读或计算障碍)
# 2             A. 注意缺陷多动障碍┋B. 中/重度抑郁症┋F. 学习障碍(阅读或计算障碍)

basic_merge_med <- dat_med %>% filter(!(flag_remove_med==T & diagnosis=="TD"))
allnum4 <- nrow(basic_merge_med)
print(paste((allnum3 - allnum4), "participants were excluded due to severe commorbidity", allnum4, "left."))
## [1] "1 participants were excluded due to severe commorbidity 323 left."
# ADHD   TD 
#   46  277 

##7) qsirecon OK
basic_merge_med <- basic_merge_med %>%
  left_join(dplyr::select(MRI_sublist, MRI_ID, qsirecon_success), by="MRI_ID")
qsirecon_ok <- basic_merge_med %>% filter(qsirecon_success ==1)
allnum5 <- nrow(qsirecon_ok)
print(paste((allnum4 - allnum5), "participants were excluded due to fail reconstruction", allnum5, "left."))
## "7 participants were excluded due to fail reconstruction 316 left."


## 8) MRI_QC: excessive head motion
basic_merge_motion <- qsirecon_ok
for (i in 1:nrow(basic_merge_motion)){
  subIDtmp <- basic_merge_motion$MRI_ID[i]
  filename <- paste0(qc_path, "/",subIDtmp, ".json" )
  if (file.exists(filename)){
    qcjson <- rjson::fromJSON(file=filename)
    basic_merge_motion$mean_fd[i] <- qcjson$subjects[[1]]$mean_fd
  }
}

basic_merge_motion <- basic_merge_motion %>% filter(mean_fd < mean(mean_fd)+3*sd(mean_fd))
allnum6 <- nrow(basic_merge_motion)
print(paste((allnum5-allnum6), "participants were excluded due to excessive head motion.", allnum6, "left."))
## "6 participants were excluded due to excessive head motion. 310 left."
# ADHD   TD 
#   46  264 

### Merge ICV
ICV_BP <- read.csv(paste0(demo_path, "/ICV_BP.txt"), header = F)
ICV_BP$V3 <- NULL
names(ICV_BP) <- c("MRI_ID", "ICV")
basic_merge_motion <- merge(basic_merge_motion, ICV_BP, by="MRI_ID")
openxlsx::write.xlsx(basic_merge_motion, file = paste0(result_path, "/basic_demo_merge_screen202602.xlsx"))


summary(basic_merge_motion)
demo_EFNY <- basic_merge_motion %>%dplyr::select(MRI_ID, Name, age, Sex, diagnosis, mean_fd, ICV) %>%
  dplyr::rename(
    ID = MRI_ID,
    sex = Sex
  ) 


demo_EFNY$Name <- stringr::str_squish(as.character(demo_EFNY$Name))

demo_EFNY$ADHD <- ifelse(!is.na(demo_EFNY$diagnosis) & demo_EFNY$diagnosis == "ADHD", 1, 0)

table(demo_EFNY$ADHD)
# 0   1 
# 264  46
data_all <- read.csv(paste0(result_path, "/ALL_SITES_basic_demo.csv"))
data_PKU6 <- data_all %>% filter(site == "PKU6")

demo_EFNY <- demo_EFNY %>% mutate(site = "EFNY")

common_cols <- intersect(colnames(data_PKU6), colnames(demo_EFNY))

demo_PKU6_EFNY <- bind_rows(
  data_PKU6 %>% dplyr::select(all_of(common_cols)),
  demo_EFNY %>% dplyr::select(all_of(common_cols))
)

table(demo_PKU6_EFNY$ADHD, demo_PKU6_EFNY$site)

# EFNY PKU6
# 0  264  100
# 1   46  434

write.csv(demo_PKU6_EFNY, paste0(result_path, "/demo_PKU6_EFNY202602.csv"),row.names = FALSE)
