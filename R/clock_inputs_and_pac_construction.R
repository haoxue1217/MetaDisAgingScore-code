data$Age<-data$p21003_i0

protein<-fread(Sys.getenv("MDAS_PROTEOMIC_FILE"))

colnames(protein) <- gsub("olink_instance_0.", "", colnames(protein))
head(colnames(protein), 10)  

protein_cols <- c(
  "eid", "ada2", "adamts13", "adamts16", "adgrg2", "adm", "ager", "agr2", 
  "apoe", "areg", "art3", "bag3", "bcam", "bcan", "brk1", "c7", "ca14", 
  "ca4", "calca", "cblif", "cd248", "cd34", "cdcp1", "ceacam5", "ceacam6", 
  "cela2a", "chad", "cndp1", "col24a1", "cpa2", "crh", "crisp3", "crtac1", 
  "cthrc1", "ctrc", "dcxr", "ddc", "dkk4", "dsg4", "eda2r", "egfr", "epha4", 
  "fap", "faslg", "fcrl1", "fgfbp1", "fgfbp2", "flt3", "fut3_fut5", "galnt5", 
  "galnt7", "gdf15", "gfap", "gp2", "gzma", "havcr1", "hgf", "hpgds", "icam3", 
  "icam5", "igfbp3", "igfbp7", "il1rl1", "il22", "il6", "itga2", "itgam", 
  "itgav", "izumo1", "kit", "klk3", "klk4", "krt19", "lcp1", "lrrn1", "lrtm2", 
  "ltbp2", "lto1", "mep1b", "mepe", "met", "mmp10", "mmp12", "mmp9", "ncan", 
  "nefl", "nppb", "ntf4", "ntprobnp", "ocln", "odam", "optc", "pepd", "prg3", 
  "prss8", "ptgr1", "ptn", "rbfox3", "reg3g", "ren", "scg2", "scg3", "scgb1a1", 
  "scgb3a1", "sdc4", "selenop", "sell", "sez6l", "sfrp1", "sftpd", "skap1", 
  "slitrk1", "slitrk2", "sost", "spock1", "spon1", "spp1", "tff3", "tnc", 
  "tnfrsf10b", "tnfrsf6b", "tnn", "tnr", "tpk1", "ttr", "txndc15", "vgf", 
  "wfdc2", "xg"
)
pro_selected <- protein[, ..protein_cols]
data_selected <- data[, .(eid, Age, category)]

pro_PAC <- merge(pro_selected, data_selected, by = "eid", all.x = TRUE)

head(pro_PAC)
dim(pro_PAC)

predictors <- c(
  "age", "ada2", "adamts13", "adamts16", "adgrg2", "adm", "ager", "agr2", 
  "apoe", "areg", "art3", "bag3", "bcam", "bcan", "brk1", "c7", "ca14", 
  "ca4", "calca", "cblif", "cd248", "cd34", "cdcp1", "ceacam5", "ceacam6", 
  "cela2a", "chad", "cndp1", "col24a1", "cpa2", "crh", "crisp3", "crtac1", 
  "cthrc1", "ctrc", "dcxr", "ddc", "dkk4", "dsg4", "eda2r", "egfr", "epha4", 
  "fap", "faslg", "fcrl1", "fgfbp1", "fgfbp2", "flt3", "fut3_fut5", "galnt5", 
  "galnt7", "gdf15", "gfap", "gp2", "gzma", "havcr1", "hgf", "hpgds", "icam3", 
  "icam5", "igfbp3", "igfbp7", "il1rl1", "il22", "il6", "itga2", "itgam", 
  "itgav", "izumo1", "kit", "klk3", "klk4", "krt19", "lcp1", "lrrn1", "lrtm2", 
  "ltbp2", "lto1", "mep1b", "mepe", "met", "mmp10", "mmp12", "mmp9", "ncan", 
  "nefl", "nppb", "ntf4", "ntprobnp", "ocln", "odam", "optc", "pepd", "prg3", 
  "prss8", "ptgr1", "ptn", "rbfox3", "reg3g", "ren", "scg2", "scg3", "scgb1a1", 
  "scgb3a1", "sdc4", "selenop", "sell", "sez6l", "sfrp1", "sftpd", "skap1", 
  "slitrk1", "slitrk2", "sost", "spock1", "spon1", "spp1", "tff3", "tnc", 
  "tnfrsf10b", "tnfrsf6b", "tnn", "tnr", "tpk1", "ttr", "txndc15", "vgf", 
  "wfdc2", "xg"
)

calculate_pac_age <- function(individual_data) {
  shape <- 0.148766187078631
  rate <- 0.000231560557596016
  shape0 <- 0.1200806
  rate0 <- 0.000004885383
  beta_age <- 0.1087932
  
  betas <- c(
    0.029353964, 0.099491261, -0.128153586, 0.097070584, -0.005514185, 0.191335791, 
    -0.276924813, 0.034399365, -0.075457263, -0.005805245, -0.215725117, -0.064391821, 
    0.194400347, -0.014944780, 0.099807081, 0.050241198, -0.029057558, -0.103814564, 
    0.070480748, -0.034660872, -0.155752380, -0.001621645, -0.015657010, 0.119829451, 
    0.071034581, -0.050333113, -0.055156094, -0.078615313, 0.098018235, -0.006973108, 
    -0.045531367, -0.227985467, -0.137532908, 0.090923928, -0.037373094, -0.108456609, 
    -0.062976739, -0.084424204, -0.048030320, 0.167737797, 0.005878648, -0.007561524, 
    -0.137882529, -0.016749283, -0.018107792, -0.068519646, -0.027362969, -0.125079859, 
    0.026829529, 0.138523985, -0.126913742, 0.107668152, 0.209132471, 0.096307256, 
    -0.152706324, 0.053938526, 0.110094224, -0.012193783, 0.288576126, 0.043023223, 
    -0.030544583, 0.111604776, -0.001024753, 0.028680301, -0.013744572, -0.013033678, 
    -0.139848216, 0.006030185, -0.159282896, -0.047343343, 0.029428855, 0.015070364, 
    0.068816751, -0.085180823, 0.052069065, -0.208651159, 0.457163801, -0.136903943, 
    -0.019177778, -0.083227652, -0.080694831, -0.113440341, 0.147377640, 0.058012728, 
    -0.126449842, 0.325071818, 0.023575072, -0.132356723, 0.018121720, 0.046941782, 
    -0.048970791, -0.083726604, -0.096547934, -0.071408718, 0.111906716, -0.062176138, 
    0.027498932, 0.116975605, 0.123769062, 0.068896784, -0.137662829, -0.047219443, 
    -0.056378508, 0.265602762, -0.115249658, -0.080153962, 0.014768758, -0.045588135, 
    0.069474034, 0.037816669, -0.055014204, 0.067015239, -0.104542859, -0.123590138, 
    0.164663205, 0.130347786, 0.123681499, 0.118673810, 0.031169845, 0.063336979, 
    0.034805482, -0.098905845, -0.144461235, -0.127344390, -0.020352303, 0.079187131, 
    -0.305091894, 0.118800770, -0.089338440
  )

  if("Age" %in% names(individual_data)) {
    individual_data$age <- individual_data$Age
  }

  available_predictors <- predictors[predictors %in% names(individual_data)]
  
  if (length(available_predictors) == length(predictors)) {

    x <- as.matrix(individual_data[, available_predictors, with = FALSE])

    beta <- betas[match(available_predictors, predictors)]

    b_x <- x %*% beta

    rate_new <- rate * exp(b_x)

    cdf_10_year <- 1 - exp(-(rate_new / shape) * (exp(shape * 10) - 1))

    proteomic_age <- (1 / beta_age) * log(shape0 * log(1 - cdf_10_year) / (rate0 * (1 - exp(10 * shape0))))
    return(as.numeric(proteomic_age))
  } else {
    missing <- predictors[!predictors %in% names(individual_data)]
    warning(paste("Missing predictors:", paste(missing, collapse = ", ")))
    return(NA_real_)
  }
}

setDT(pro_PAC)

required_cols <- c("eid", "Age", predictors[predictors != "age"])
required_cols <- required_cols[required_cols %in% names(pro_PAC)]

pro_PAC[, PAC_proteomic_age := calculate_pac_age(.SD), 
       by = eid, 
       .SDcols = required_cols]

pro_PAC[, age_gap := PAC_proteomic_age - Age]

head(pro_PAC[, .(eid, Age, category, PAC_proteomic_age, age_gap)])

group_colors <- c(
  "NWMH" = "#FFF3CA",  
  "MHO" = "#8C9FCA",   
  "NWMO" = "#F58383",  
  "MUO" = "#FB8C62"    
)

p <- ggplot(pro_PAC_data, aes(x = category, y = age_gap, fill = category)) +

  geom_boxplot(
    width = 0.6, 
    alpha = 0.8, 
    outlier.shape = NA,
    coef = 1.5
  ) +

  geom_jitter(
    width = 0.15,
    size = 1.5,
    alpha = 0.4,
    color = "gray30"
  ) +

  scale_fill_manual(values = group_colors) +

  scale_y_continuous(
    limits = c(-10, 30),
    breaks = seq(-10, 30, by = 5)
  ) +

  geom_hline(
    yintercept = 0, 
    linetype = "dashed", 
    color = "red", 
    linewidth = 0.8
  ) +

  labs(
    title = "",
    subtitle = "",
    x = "Metabolic Groups",
    y = "Age Gap(PAC_predict- Age)",
    caption = paste("total sample size：", format(nrow(pro_PAC_data), big.mark = ","))
  ) +

  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    plot.subtitle = element_text(hjust = 0.5, size = 12),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    legend.position = "none",
    panel.grid.major.x = element_blank()
  ) +

  stat_compare_means(
    comparisons = list(
      c("NWMH", "MHO"),
      c("NWMH", "NWMO"),
      c("NWMH", "MUO"),
      c("MHO", "NWMO"),
      c("MHO", "MUO"),
      c("NWMO", "MUO")
    ),
    method = "t.test",
    label = "p.signif",
    tip.length = 0.01,
    size = 5,
    step.increase = 0.08
  )

print(p)

data$`21000_all` <- apply(
  data[, c("p21000_i0", "p21000_i1", "p21000_i2", "p21000_i3")], 
  1, 
  function(row) {

    first_non_na <- na.omit(row)[1]

    if (!is.na(first_non_na)) {
      return(first_non_na)
    } else {
      return("unknown")
    }
  }
)

Covatiate <- data %>%
  dplyr::select(eid, starts_with("Age"),starts_with("p31"),starts_with("21000_all"),starts_with("p54_i0"),starts_with("p6138_i0"),starts_with("p22032_i0"),starts_with("p20116_i0"),starts_with("p20117_i0"))

Covatiate$ethnicity <- ifelse(Covatiate$`21000_all` %in% c(-1, -3), NA, Covatiate$`21000_all`)
table(Covatiate$ethnicity, useNA = "ifany")

Covatiate$ethnicity <- with(Covatiate, ifelse(is.na(ethnicity), NA, ifelse(ethnicity %in% c(1, 1001, 1002, 1003), 1, 2)))
table(Covatiate$ethnicity, useNA = "ifany")

#table(Covatiate$education, useNA = "ifany")
Covatiate$education <- Covatiate$`p6138_i0`
Covatiate <- Covatiate %>%
  mutate(education = case_when(
    !is.na(education) & education %in% c("[3]", "[2]", "[4]", "[3, 4]", "[2, 3]", "[2, 3, 4]", "[2, 4]",
                                         "[2, 5]","[5]","[3, 4, 5]","[3, 5]","[4, 5]","[2, 3, 5]",
                                         "[2, 3, 4, 5]","[2, 3, 4, 5, 6]","[2, 3, 4, 6]", "[2, 3, 5, 6]","[2,3,6]",
                                         "[2, 4, 5, 6]","[2, 4, 6]","[2,5,6]","[2, 6]","[3, 4, 5, 6]","[3, 4, 6]",
                                         "[3, 5, 6]","[3, 6]","[4, 5, 6]","[4, 6]","[5,6]","[6]",
                                         "[2, 4, 5]"   ) ~ 0L,
    !is.na(education) & education %in% c("[-3]", "[-7]") ~ NA_real_,
    is.na(education) ~ NA_real_,  
    TRUE ~ 1L
  ))
table(Covatiate$education, useNA = "ifany")

Covatiate$Smoke <- ifelse(Covatiate$`p20116_i0` %in% c(-1, -3), NA, Covatiate$`p20116_i0`)
table(Covatiate$Smoke, useNA = "ifany")
Covatiate$Alcohol <- ifelse(Covatiate$`p20117_i0` %in% c(-1, -3), NA, Covatiate$`p20117_i0`)
table(Covatiate$Alcohol, useNA = "ifany")

Covatiate$Gender <- ifelse(Covatiate$p31 == 1, "Male", "Female")

covariate_cols <- c("eid", "ethnicity", "education", "Smoke", "Alcohol", "Gender")
covariate_subset <- Covatiate[, ..covariate_cols]

pro_PAC_data <- merge(pro_PAC_data, 
                     covariate_subset, 
                     by = "eid", 
                     all.x = TRUE) 

pro_PAC_data[, `:=`(
  ethnicity = factor(ethnicity),
  education = factor(education),
  Smoke = factor(Smoke),
  Alcohol = factor(Alcohol),
  Gender = factor(Gender)
)]

pro_PAC_data[, category := relevel(factor(category), ref = "NWMH")]
model <- lm(PAC_proteomic_age ~ category + Age + Gender + ethnicity + education + Smoke + Alcohol,
            data = pro_PAC_data)
tidy_results <- tidy(model, conf.int = TRUE)
tidy_results

pro_PAC_data[, category := relevel(factor(category), ref = "MHO")]
model <- lm(PAC_proteomic_age ~ category + Age + Gender + ethnicity + education + Smoke + Alcohol,
            data = pro_PAC_data)
tidy_results <- tidy(model, conf.int = TRUE)
tidy_results

write.csv(pro_PAC_data,Sys.getenv("MDAS_PAC_OUTPUT"),row.names = FALSE)
