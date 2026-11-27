knitr::opts_knit$set(root.dir = ORIGINAL_DATA_ROOT)

data <- fread(Sys.getenv("MDAS_BASELINE_FILE"))
data$BMI <- data$p21001_i0

data$sys_bp <- (data$p4080_i0_a0 + data$p4080_i0_a1) / 2
data$dia_bp <- (data$p4079_i0_a0 + data$p4079_i0_a1) / 2

data$hypertension <- with(data,ifelse(
  sys_bp >= 140 | dia_bp >= 90,
  1, NA
))
# Correcting hypertension logic   
data$hypertension <- with(data,ifelse(
  (sys_bp < 140 & !is.na(sys_bp) & sys_bp > 0) &
    (dia_bp < 90 & !is.na(dia_bp) & dia_bp >0),
  0, hypertension
))
table(data$hypertension, useNA = "always")

##1.2.2 FBG-p30740_i0
data$diabetes <- with(data,ifelse(
  p30750_i0 >= 42 | p30740_i0 >= 5.6,
  1, 0
))
table(data$diabetes, useNA = "always") 

##1.3.1 TG-p30870_i0≥1.7mmol/L
data$TG <- with(data,ifelse(
  p30870_i0 >= 1.7,
  1, 0
))
table(data$TG, useNA = "always") 

data$HDL <- with(data, ifelse(
  (p31 == 1 & p30760_i0 < 1.03) | (p31 == 0 & p30760_i0 < 1.29),
  1, 0
))
table(data$HDL, useNA = "always") 

data$meta_health <- ifelse(

  rowSums(cbind(data$hypertension == 1, 
                data$diabetes == 1, 
                data$TG == 1, 
                data$HDL == 1), 
          na.rm = TRUE) >= 2,
  1,
  0
)

all_na <- is.na(data$hypertension) & 
          is.na(data$diabetes) & 
          is.na(data$lipid) & 
          is.na(data$HDL)

data$meta_health[all_na] <- NA

table(data$meta_health, useNA = "always")

data$category <- ifelse(

  data$BMI<25 & data$BMI>= 18.5 & data$meta_health == 0, "NWMH",
  ifelse(

    data$BMI >= 25 & data$meta_health == 0, "MHO",
    ifelse(

      data$BMI<25 & data$BMI>= 18.5 & data$meta_health == 1, "NWMO",
      ifelse(

        data$BMI >= 25 & data$meta_health == 1, "MUO",

        NA
      )
    )
  )
)

table(data$category, useNA = "always")
##MHO-195722,MUO-138561,NWMH-136141,NWMO-26209
