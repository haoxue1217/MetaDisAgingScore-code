data1<-read.csv(file.path(ORIGINAL_DATA_ROOT, "data_participant.csv"))
colnames(data1) <- str_replace(colnames(data1), "^X(\\d+)\\.0\\.0$", "p\\1_i0")
colnames(data1) <- str_replace(colnames(data1), "^X(\\d+)\\.1\\.0$", "p\\1_i1")
data2<-read.csv(file.path(ORIGINAL_DATA_ROOT, "results_field_columns.csv"))
data3<-read.csv(file.path(ORIGINAL_DATA_ROOT, "biological_age/PhenoAge/Results.csv"))
colnames(data3) <- c("eid", "p30180_i0", "p30180_i1", "p30180_i2", 
                     "p30040_i0", "p30040_i1", "p30040_i2",
                     "p30070_i0", "p30070_i1", "p30070_i2")
data <- data %>%
  left_join(data1, by = "eid") %>%
  left_join(data2, by = "eid") %>%
  left_join(data3, by = "eid")
data <- data %>%

  select(-ends_with(".y")) %>%

  rename_with(~ gsub("\\.x$", "", .), ends_with(".x"))
grep("3063",names(data),value = T)
data$p3063_i0 <- (data$p3063_i0_a0 + data$p3063_i0_a1 + data$p3063_i0_a2) / 3
grep("4080",names(data),value = T)
data$p4080_i0 <- (data$p4080_i0_a0 + data$p4080_i0_a1 ) / 2
##p30710_i0:CRP,p30750_i0:HbA1c;p30600_i0:Albumin;p23007_i0:CMV;p30610_i0:Alkaline phosphatase;p3063_i0:FEV1;p4080_i0:SBP ;p23400_i0:Total Cholesterol;p30670_i0:Urea;p23478_i0:Creatinine
calculate_phenoage <- function(data) {

  phenoage_data <- data %>%
    dplyr::select(
      eid,
      Age,
      Sex = p31,
      albumin = p30600_i0,
      creatinine = p23478_i0,
      glucose = p23470_i0,
      crp = p30710_i0,
      lymphocyte_pct = p30180_i0,
      mcv = p30040_i0,
      rdw = p30070_i0,
      alp = p30610_i0,
      wbc = p30120_i0
    ) %>%

    mutate(

      creatinine_umol = creatinine * 1000,

      crp_mg_dl = crp / 10,

      lncrp = log(crp_mg_dl)
    )

  phenoage_data <- phenoage_data %>%
    mutate(
      xb = -19.907 - 0.0336 * albumin + 0.0095 * creatinine_umol + 
           0.1953 * glucose + 0.0954 * lncrp - 
           0.0120 * lymphocyte_pct + 0.0268 * mcv + 
           0.3306 * rdw + 0.00188 * alp + 
           0.0554 * wbc + 0.0804 * Age
    )

  phenoage_data <- phenoage_data %>%
    mutate(
      MortalityRisk = 1 - exp(-(1.51714 * exp(xb)) / 0.0076927)
    )

  phenoage_data <- phenoage_data %>%
    mutate(
      PhenoAge = 141.50225 + log(-0.00553 * log(1 - MortalityRisk)) / 0.090165
    )
  
  return(phenoage_data)
}

result_data <- calculate_phenoage(data)

head(result_data %>% dplyr::select(eid, Age, PhenoAge, MortalityRisk, xb))

summary(result_data$PhenoAge)
result_data_clean <- result_data %>%
  filter(!is.na(PhenoAge))

result_data_clean <- merge(result_data_clean, 
                                       data[, c("eid", "category")], 
                                       by = "eid", 
                                       all.x = TRUE)
summary(result_data_clean$PhenoAge)
result_data_clean <- result_data_clean %>%
  filter(!is.na(category))
