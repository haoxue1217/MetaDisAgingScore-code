data <- read_xlsx(file.path(ORIGINAL_DATA_ROOT, "bcams/genotype_phenotype_data.xlsx"), sheet = "Sheet1")
data$Group <- factor(data[[5]], levels = c(1, 2, 3, 4), 
                     labels = c("NWMH", "MHO", "NWMO", "MUO"))
analyze_snp_clean <- function(data, snp_col) {

  clean_df <- data[!is.na(data[[snp_col]]) & !is.na(data$Group), ]

  valid_rows <- grepl("^[CG]+$", clean_df[[snp_col]])
  clean_df <- clean_df[valid_rows, ]

  alleles_list <- strsplit(as.character(clean_df[[snp_col]]), "")
  all_alleles <- unlist(alleles_list)

  all_groups <- rep(clean_df$Group, each = 2)

  con_table <- table(Allele = all_alleles, Group = all_groups)
  print(con_table)
  
  suppressWarnings({
    chi_res <- chisq.test(con_table)
    
    if(any(chi_res$expected < 5)) {
      fisher_res <- fisher.test(con_table, simulate.p.value = TRUE, B = 2000)
    }
  })
  
  return(con_table)
}

table_rs174548 <- analyze_snp_clean(data, "rs174548-G")
table_rs964184 <- analyze_snp_clean(data, "rs964184-C")

g_counts <- table_rs964184["C", ]

total_counts <- colSums(table_rs964184)

pairwise_res <- pairwise.prop.test(x = g_counts, n = total_counts, 
                                   p.adjust.method = "none")
print(pairwise_res)

freq_table <- prop.table(table_rs964184, margin = 2) * 100
print(round(freq_table, 2))

g_counts <- table_rs174548["G", ]

total_counts <- colSums(table_rs174548)

pairwise_res <- pairwise.prop.test(x = g_counts, n = total_counts, 
                                   p.adjust.method = "none")
print(pairwise_res)

freq_table <- prop.table(table_rs174548, margin = 2) * 100
print(round(freq_table, 2))

plot_data <- data.frame(
  Group = factor(c("NWMH", "MHO", "NWMO", "MUO"), 
                 levels = c("NWMH", "MHO", "NWMO", "MUO")),
  C_Freq = c(76.77, 79.10, 74.61, 77.91)
)

group_colors <- c(
  "NWMH" = "#FFF3CA88",  
  "MHO" = "#8C9FCA88",   
  "NWMO" = "#F5838388",  
  "MUO" = "#FB8C62"    
)
p <- ggplot(plot_data, aes(x = Group, y = C_Freq, fill = Group)) +
  geom_bar(stat = "identity", width = 0.6, color = "black", alpha = 0.8) +
  coord_cartesian(ylim = c(60, 90)) + 
  scale_fill_manual(values = group_colors) +

  geom_text(aes(label = paste0(round(C_Freq, 1), "%")), vjust = 1.5, color = "black", fontface = "bold") +

  labs(title = "C-Allele Frequency of rs964184 across Groups",
       subtitle = "",
       x = "Group", 
       y = "C-Allele Frequency (%)") +
  theme_classic() +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        plot.subtitle = element_text(hjust = 0.5, size = 10))

p_final <- p + 
  # MHO vs NWMO (P = 0.016)
  annotate("segment", x = 2, xend = 3, y = 83, yend = 83, colour = "black", size = 0.6) +
  annotate("text", x = 2.5, y = 84, label = "P = 0.016", size = 3.5, fontface = "italic") +
  # NWMO vs MUO (P = 0.041)
  annotate("segment", x = 3, xend = 4, y = 86, yend = 86, colour = "black", size = 0.6) +
  annotate("text", x = 3.5, y = 87, label = "P = 0.041", size = 3.5, fontface = "italic")

print(p_final)
ggsave(analysis_output("bcams/wGRS_Circular_Correlation.pdf"), plot = p_final, width = 5, height = 8)

plot_data <- data.frame(
  Group = factor(c("NWMH", "MHO", "NWMO", "MUO"), 
                 levels = c("NWMH", "MHO", "NWMO", "MUO")),
  G_Freq = c(33.00, 30.32, 32.43, 31.55)
)

group_colors <- c(
  "NWMH" = "#FFF3CA88",  
  "MHO" = "#8C9FCA88",   
  "NWMO" = "#F5838388",  
  "MUO" = "#FB8C62"    
)
p <- ggplot(plot_data, aes(x = Group, y = G_Freq, fill = Group)) +
  geom_bar(stat = "identity", width = 0.6, color = "black", alpha = 0.8) +
  coord_cartesian(ylim = c(10, 40)) + 
  scale_fill_manual(values = group_colors) +

  geom_text(aes(label = paste0(round(G_Freq, 1), "%")), vjust = 1.5, color = "black", fontface = "bold") +

  labs(title = "G-Allele Frequency of rs174548 across Groups",
       subtitle = "",
       x = "Group", 
       y = "G-Allele Frequency (%)") +
  theme_classic() +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        plot.subtitle = element_text(hjust = 0.5, size = 10))

print(p)
ggsave(analysis_output("bcams/rs174548.pdf"), plot = p, width = 5, height = 8)

genotype_to_numeric <- function(vec, target_allele) {
  vec[!grepl("^[ACGTacgt]+$", vec)] <- NA

  sapply(vec, function(x) {
    if (is.na(x)) return(NA)
    chars <- unlist(strsplit(as.character(x), ""))
    sum(chars == target_allele)
  })
}

data$snp1_num <- genotype_to_numeric(data$`rs174548-G`, "G")
data$snp2_num <- genotype_to_numeric(data$`rs964184-C`, "C")
df_mho_muo <- data[data$UKBB %in% c(2, 4), ]

# MHO(2)-1, MUO(4)-0
df_mho_muo$outcome <- ifelse(df_mho_muo$UKBB == 2, 1, 0)
model1 <- glm(outcome ~ snp2_num, data = df_mho_muo, family = binomial)

res1 <- summary(model1)$coefficients
or1 <- exp(coef(model1))
ci1 <- exp(confint(model1))
cat("--- MHO vs MUO (rs964184-C) ---\n")
print(cbind(OR = or1, CI = ci1, P = res1[,4]))

df_nwmo_nwmh <- data[data$UKBB %in% c(1, 3), ]
#NWMO(3) -> 1, NWMH(1) -> 0
df_nwmo_nwmh$outcome <- ifelse(df_nwmo_nwmh$UKBB == 3, 1, 0)
model2 <- glm(outcome ~ snp1_num, data = df_nwmo_nwmh, family = binomial)

res2 <- summary(model2)$coefficients
or2 <- exp(coef(model2))
ci2 <- exp(confint(model2))
cat("\n--- NWMO vs NWMH (rs174548-G) ---\n")
print(cbind(OR = or2, CI = ci2, P = res2[,4]))
run_logit_fixed <- function(df, snp_col, target_group, control_group) {
  sub_df <- df[df$Group %in% c(target_group, control_group), ]
  sub_df$outcome <- ifelse(sub_df$Group == target_group, 1, 0)
  formula <- as.formula(paste("outcome ~", snp_col))
  model <- glm(formula, data = sub_df, family = binomial)
  res <- summary(model)$coefficients
  ci <- exp(confint.default(model))
  cat("\n---", target_group, "vs", control_group, "(", snp_col, ") ---\n")
  print(data.frame(
    OR = exp(res[2,1]),
    LCI = ci[2,1],
    UCI = ci[2,2],
    P = res[2,4]
  ))
}

run_logit_fixed(data, "snp1_num", "NWMO", "MHO") # rs174548-G
run_logit_fixed(data, "snp2_num", "NWMO", "MHO") # rs964184-C

run_logit_fixed(data, "snp1_num", "NWMO", "MUO") # rs174548-G
run_logit_fixed(data, "snp2_num", "NWMO", "MUO") # rs964184-C
comparisons <- list(
  c("MHO", "NWMH"),
  c("NWMO", "NWMH"),
  c("MUO", "NWMH"),
  c("NWMO", "MHO"),
  c("MUO", "MHO"),
  c("NWMO", "MUO")
)

snps <- list(
  c("snp1_num", "rs174548-G"),
  c("snp2_num", "rs964184-C")
)

res_list <- list()
for (s in snps) {
  for (comp in comparisons) {
    target <- comp[1]
    ref <- comp[2]
    sub_df <- data[data$Group %in% c(target, ref), ]
    sub_df$outcome <- ifelse(sub_df$Group == target, 1, 0)

    formula <- as.formula(paste("outcome ~", s[1]))
    model <- glm(formula, data = sub_df, family = binomial)
    res <- summary(model)$coefficients
    ci <- exp(confint.default(model))
    res_list[[length(res_list) + 1]] <- data.frame(
      SNP = s[2],
      Comparison = paste(target, "vs", ref),
      OR = exp(res[2,1]),
      LCI = ci[2,1],
      UCI = ci[2,2],
      P = res[2,4]
    )
  }
}

res_df <- do.call(rbind, res_list)
res_df <- res_df %>%
  mutate(
    P_label = ifelse(P < 0.05, paste0("P = ", sprintf("%.3f", P), " *"), paste0("P = ", sprintf("%.3f", P))),
    OR_CI_label = paste0(sprintf("%.2f", OR), " (", sprintf("%.2f", LCI), "-", sprintf("%.2f", UCI), ")"),
    Comparison = factor(Comparison, levels = rev(unique(Comparison)))
  )

forest_p <- ggplot(res_df, aes(x = OR, y = Comparison, color = SNP)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "darkred", size = 0.5) +
  geom_pointrange(aes(xmin = LCI, xmax = UCI), 
                  size = 0.8, fatten = 3.5, position = position_dodge(width = 0.6)) +
  facet_grid(SNP ~ ., scales = "free_y", space = "free_y") +
  geom_text(aes(x = 1.6, label = OR_CI_label), 
            hjust = 0, size = 3.2, color = "black", fontface = "plain") +
  geom_text(aes(x = 2.1, label = P_label), 
            hjust = 0, size = 3.2, color = "black", fontface = "italic") +
  scale_color_manual(values = c("rs174548-G" = "#2C3E50", "rs964184-C" = "#D35400")) +
  scale_x_continuous(limits = c(0.4, 2.6), breaks = seq(0.5, 1.5, 0.25)) +
  labs(title = "Association between SNPs and Metabolic Phenotypes in BCAMS",
       subtitle = "",
       x = "Odds Ratio (OR)", y = "") +
  theme_bw() +
  theme(
    strip.background = element_rect(fill = "#f2f2f2"),
    strip.text = element_text(face = "bold", size = 10),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(size = 9, face = "bold"),
    axis.title.x = element_text(size = 11),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 9),
    legend.position = "none"
  )

print(forest_p)
ggsave(analysis_output("bcams/SNP_Forest_Plot_BCAMS.pdf"), forest_p, width = 10, height = 7)
