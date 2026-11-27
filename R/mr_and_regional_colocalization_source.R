options(stringsAsFactors = FALSE, timeout = 300)
theme_set(theme_classic(base_size = 11))

gwas_dir <- file.path(ORIGINAL_DATA_ROOT, "gwas")
base_dir <- file.path(OUTPUT_ROOT, "MR_coloc")
coloc_dir <- file.path(base_dir, "colocalization")
overlay_dir <- file.path(coloc_dir, "coloc_overlay_per_trait_pdf")
for (p in c(base_dir, coloc_dir, overlay_dir)) dir.create(p, recursive = TRUE, showWarnings = FALSE)
gwas_file <- file.path(gwas_dir, "results.linear")
clump_file <- file.path(gwas_dir, "MetaboAging_Clumped.clumped")
outcome_id_file <- file.path(CODE_ROOT, "source_data/MR_outcome_ids.csv")
for (f in list.files(file.path(CODE_ROOT, "source_data/MR"), full.names = TRUE))
  file.copy(f, base_dir, overwrite = TRUE)
for (f in list.files(file.path(CODE_ROOT, "source_data/coloc"), full.names = TRUE))
  file.copy(f, coloc_dir, overwrite = TRUE)
params <- list(estimate_mr = identical(Sys.getenv("MDAS_estimate_MR"), "1"),
               estimate_coloc = identical(Sys.getenv("MDAS_estimate_COLOC"), "1"))
API_BASE <- "https://api.opengwas.io/api"
MR_P_THRESHOLD <- 0.05
COLOC_PPH4_THRESHOLD <- 0.80
COLOC_LEAD_SNP <- "rs964184"
COLOC_WINDOW_BP <- 500000

bh_fdr <- function(p) {
  ans <- rep(NA_real_, length(p))
  ok <- is.finite(p)
  ans[ok] <- p.adjust(p[ok], method = "BH")
  ans
}

safe_name <- function(x) {
  x %>%
    str_replace_all("[\\\\/:*?\"<>| ]+", "_") %>%
    str_replace_all("_+", "_") %>%
    str_remove("_$")
}

request_assoc <- function(outcome_id, variants, jwt,
                          chunk_size = 60, retries = 10,
                          proxies = 1, verbose = FALSE) {
  if (!nzchar(jwt)) stop("Set OPENGWAS_JWT to query OpenGWAS.")
  variants <- unique(as.character(variants))
  chunks <- split(variants, ceiling(seq_along(variants) / chunk_size))
  all_rows <- vector("list", length(chunks))

  for (i in seq_along(chunks)) {
    payload <- list(
      variant = unname(chunks[[i]]), id = list(outcome_id),
      proxies = proxies, r2 = 0.8, align_alleles = 1,
      palindromes = 1, maf_threshold = 0.3
    )
    success <- FALSE
    last_note <- ""

    for (attempt in seq_len(retries)) {
      response <- tryCatch(
        POST(
          paste0(API_BASE, "/associations"),
          add_headers(Authorization = paste("Bearer", jwt)),
          content_type_json(),
          body = toJSON(payload, auto_unbox = TRUE),
          timeout(90)
        ),
        error = identity
      )

      if (inherits(response, "error")) {
        last_note <- conditionMessage(response)
        Sys.sleep(min(120, 4 + 4 * (attempt - 1)))
        next
      }

      status <- status_code(response)
      if (status == 429) {
        reset <- suppressWarnings(as.numeric(headers(response)[["x-allowance-reset"]]))
        wait_s <- if (is.finite(reset)) max(6, reset - as.numeric(Sys.time()) + 5) else min(180, 8 + 4 * (attempt - 1))
        Sys.sleep(wait_s)
        next
      }
      if (status >= 500) {
        last_note <- paste(status, "server error")
        Sys.sleep(min(120, 4 + 4 * (attempt - 1)))
        next
      }
      if (status >= 400) {
        last_note <- paste(status, content(response, as = "text", encoding = "UTF-8"))
        Sys.sleep(min(60, 3 + 2 * (attempt - 1)))
        next
      }

      parsed <- tryCatch(content(response, as = "parsed", simplifyVector = TRUE), error = function(e) NULL)
      if (!is.null(parsed)) {
        all_rows[[i]] <- as_tibble(parsed)
        success <- TRUE
        break
      }
      last_note <- "The OpenGWAS response could not be parsed"
    }

    if (!success) {
      empty_result <- tibble()
      attr(empty_result, "note") <- paste0("chunk ", i, " failed: ", last_note)
      return(empty_result)
    }
    if (verbose) message("OpenGWAS chunk ", i, "/", length(chunks))
    Sys.sleep(0.05)
  }
  bind_rows(all_rows)
}

harmonise_assoc <- function(exposure, association) {
  if (is.null(association) || nrow(association) == 0) return(tibble())
  required <- c("target_snp", "rsid", "ea", "nea", "beta", "se", "p",
                "trait", "id", "proxy", "proxy_snp", "n", "eaf")
  for (nm in setdiff(required, names(association))) association[[nm]] <- NA

  outcome <- association %>%
    mutate(SNP = coalesce(as.character(target_snp), as.character(rsid))) %>%
    transmute(
      SNP,
      effect_allele.outcome = toupper(as.character(ea)),
      other_allele.outcome = toupper(as.character(nea)),
      beta.outcome = as.numeric(beta),
      se.outcome = as.numeric(se),
      pval.outcome = as.numeric(p),
      outcome_label = as.character(trait),
      id.outcome = as.character(id),
      is_proxy = as.logical(proxy),
      proxy_snp = as.character(proxy_snp),
      samplesize.outcome = as.numeric(n),
      eaf.outcome = as.numeric(eaf)
    ) %>%
    distinct(SNP, .keep_all = TRUE)

  dat <- exposure %>%
    inner_join(outcome, by = "SNP") %>%
    filter(
      is.finite(beta.exposure), is.finite(se.exposure),
      is.finite(beta.outcome), is.finite(se.outcome),
      se.exposure > 0, se.outcome > 0, beta.exposure != 0
    )
  if (nrow(dat) == 0) return(tibble())

  eae <- toupper(dat$effect_allele.exposure)
  oae <- toupper(dat$other_allele.exposure)
  same <- eae == dat$effect_allele.outcome & oae == dat$other_allele.outcome
  flip <- eae == dat$other_allele.outcome & oae == dat$effect_allele.outcome
  keep <- same | flip
  dat <- dat[keep, , drop = FALSE]
  dat$beta.outcome[flip[keep]] <- -dat$beta.outcome[flip[keep]]
  dat
}

wald_ratio_stats <- function(dat) {
  ratio <- dat$beta.outcome / dat$beta.exposure
  ratio_se <- sqrt(
    dat$se.outcome^2 / dat$beta.exposure^2 +
      dat$beta.outcome^2 * dat$se.exposure^2 / dat$beta.exposure^4
  )
  keep <- is.finite(ratio) & is.finite(ratio_se) & ratio_se > 0
  tibble(ratio = ratio[keep], ratio_se = ratio_se[keep])
}

ivw_main_and_q <- function(dat) {
  ratios <- wald_ratio_stats(dat)
  if (nrow(ratios) == 0) return(tibble())
  weight <- 1 / ratios$ratio_se^2
  beta <- sum(weight * ratios$ratio) / sum(weight)
  se <- sqrt(1 / sum(weight))
  pval <- 2 * pnorm(abs(beta / se), lower.tail = FALSE)
  q <- q_df <- q_p <- NA_real_
  if (nrow(ratios) >= 2) {
    q <- sum(weight * (ratios$ratio - beta)^2)
    q_df <- nrow(ratios) - 1
    q_p <- pchisq(q, df = q_df, lower.tail = FALSE)
  }
  tibble(
    ivw_beta_sensitivity = beta, ivw_se_sensitivity = se,
    ivw_p_sensitivity = pval, cochran_Q = q,
    cochran_Q_df = q_df, cochran_Q_pval = q_p
  )
}

mr_egger <- function(dat) {
  dat <- dat %>%
    distinct(SNP, .keep_all = TRUE) %>%
    filter(is.finite(beta.exposure), is.finite(beta.outcome),
           is.finite(se.outcome), se.outcome > 0)
  if (nrow(dat) < 3) {
    return(tibble(
      egger_intercept = NA_real_, egger_intercept_se = NA_real_,
      egger_intercept_pval = NA_real_, egger_slope = NA_real_,
      egger_slope_se = NA_real_, egger_slope_pval = NA_real_
    ))
  }

  x <- cbind(1, dat$beta.exposure)
  y <- dat$beta.outcome
  w <- 1 / dat$se.outcome^2
  xtwx <- crossprod(x, x * w)
  coef <- tryCatch(solve(xtwx, crossprod(x, y * w)), error = function(e) NULL)
  if (is.null(coef)) return(mr_egger(dat[0, ]))

  df <- nrow(dat) - 2
  residual <- y - drop(x %*% coef)
  sigma2 <- sum(w * residual^2) / df
  covariance <- sigma2 * solve(xtwx)
  coef_se <- sqrt(diag(covariance))
  tibble(
    egger_intercept = coef[1], egger_intercept_se = coef_se[1],
    egger_intercept_pval = 2 * pt(abs(coef[1] / coef_se[1]), df, lower.tail = FALSE),
    egger_slope = coef[2], egger_slope_se = coef_se[2],
    egger_slope_pval = 2 * pt(abs(coef[2] / coef_se[2]), df, lower.tail = FALSE)
  )
}

instrument_strength <- function(dat) {
  r2 <- sum(2 * dat$eaf.exposure * (1 - dat$eaf.exposure) * dat$beta.exposure^2, na.rm = TRUE)
  n <- suppressWarnings(max(dat$samplesize.exposure, na.rm = TRUE))
  f_stat <- if (is.finite(r2) && r2 < 1 && is.finite(n)) r2 * (n - 2) / (1 - r2) else NA_real_
  tibble(R2 = r2, F = f_stat)
}

if (params$estimate_mr) {
gwas <- fread(gwas_file)
clump <- fread(clump_file)

required_gwas <- c("#CHROM", "POS", "ID", "BETA", "SE", "P", "A1", "OMITTED", "A1_FREQ", "OBS_CT")
stopifnot(all(required_gwas %in% names(gwas)), "SNP" %in% names(clump))

exp_iv <- gwas %>%
  as_tibble() %>%
  filter(ID %in% clump$SNP) %>%
  transmute(
    SNP = as.character(ID),
    effect_allele.exposure = toupper(as.character(A1)),
    other_allele.exposure = toupper(as.character(OMITTED)),
    beta.exposure = as.numeric(BETA), se.exposure = as.numeric(SE),
    pval.exposure = as.numeric(P), samplesize.exposure = as.numeric(OBS_CT),
    eaf.exposure = as.numeric(A1_FREQ)
  ) %>%
  distinct(SNP, .keep_all = TRUE) %>%
  filter(is.finite(beta.exposure), is.finite(se.exposure), is.finite(pval.exposure))

exp_region <- gwas %>%
  as_tibble() %>%
  filter(str_starts(as.character(ID), "rs")) %>%
  transmute(
    SNP = as.character(ID), chr.exposure = as.character(`#CHROM`),
    pos.exposure = as.numeric(POS),
    effect_allele.exposure = toupper(as.character(A1)),
    other_allele.exposure = toupper(as.character(OMITTED)),
    beta.exposure = as.numeric(BETA), se.exposure = as.numeric(SE),
    pval.exposure = as.numeric(P), samplesize.exposure = as.numeric(OBS_CT),
    eaf.exposure = as.numeric(A1_FREQ)
  ) %>%
  distinct(SNP, .keep_all = TRUE) %>%
  filter(is.finite(beta.exposure), is.finite(se.exposure))

write_excel_csv(exp_iv, file.path(base_dir, "MDAS_exposure_clumped_for_MR.csv"))
write_excel_csv(exp_region, file.path(base_dir, "MDAS_exposure_region_for_coloc.csv"))
}

if (params$estimate_mr) {
jwt <- Sys.getenv("OPENGWAS_JWT")
if (!nzchar(jwt)) stop("Set OPENGWAS_JWT before estimating MR from OpenGWAS.")

outcomes <- read_csv(outcome_id_file, show_col_types = FALSE) %>%
  distinct(disease, outcome_id)

mr_rows <- list()
harm_rows <- list()
skip_rows <- list()

for (i in seq_len(nrow(outcomes))) {
  disease_i <- as.character(outcomes$disease[i])
  outcome_i <- as.character(outcomes$outcome_id[i])
  assoc <- request_assoc(outcome_i, exp_iv$SNP, jwt, chunk_size = 60, retries = 10)

  if (nrow(assoc) == 0) {
    failure_note <- attr(assoc, "note")
    if (is.null(failure_note)) failure_note <- "OpenGWAS returned no association records"
    skip_rows[[length(skip_rows) + 1]] <- tibble(
      disease = disease_i, outcome = outcome_i,
      note = failure_note
    )
    next
  }
  dat <- harmonise_assoc(exp_iv, assoc)
  if (nrow(dat) == 0) {
    skip_rows[[length(skip_rows) + 1]] <- tibble(
      disease = disease_i, outcome = outcome_i, note = "no harmonised overlap"
    )
    next
  }

  ratios <- wald_ratio_stats(dat)
  main <- ivw_main_and_q(dat)
  method <- if (nrow(dat) == 1) "Wald ratio" else "Inverse variance weighted"
  strength <- instrument_strength(dat)
  label <- dat$outcome_label[which(!is.na(dat$outcome_label))[1]]
  if (length(label) == 0 || is.na(label)) label <- outcome_i

  mr_rows[[length(mr_rows) + 1]] <- tibble(
    disease = disease_i, outcome = outcome_i, outcome_label = label,
    method_main = method, nsnp = nrow(dat),
    b_main = main$ivw_beta_sensitivity,
    se_main = main$ivw_se_sensitivity,
    p_main = main$ivw_p_sensitivity,
    OR_main = exp(b_main), LWCI_main = exp(b_main - 1.96 * se_main),
    UPCI_main = exp(b_main + 1.96 * se_main),
    R2 = strength$R2, F = strength$F,
    n_proxy = sum(dat$is_proxy %in% TRUE, na.rm = TRUE),
    n_total_assoc_rows = nrow(assoc)
  )
  harm_rows[[length(harm_rows) + 1]] <- dat %>%
    mutate(disease = disease_i, outcome = outcome_i)
  if (i %% 30 == 0) message("MR progress: ", i, "/", nrow(outcomes))
}

mr_main <- bind_rows(mr_rows) %>%
  mutate(p_fdr = bh_fdr(p_main)) %>%
  arrange(p_main)
mr_positive <- mr_main %>% filter(p_main < MR_P_THRESHOLD)
harmonised <- bind_rows(harm_rows)
mr_skipped <- bind_rows(skip_rows)

write_excel_csv(mr_main, file.path(base_dir, "MDAS_age_related_MR_main_results.csv"))
write_excel_csv(mr_positive, file.path(base_dir, "MDAS_age_related_MR_positive_results.csv"))
write_excel_csv(harmonised, file.path(base_dir, "MDAS_age_related_MR_harmonised_rows.csv"))
write_excel_csv(mr_skipped, file.path(base_dir, "MDAS_age_related_MR_skipped.csv"))
}

mr_main <- read_csv(file.path(base_dir, "MDAS_age_related_MR_main_results.csv"), show_col_types = FALSE)
harmonised <- read_csv(file.path(base_dir, "MDAS_age_related_MR_harmonised_rows.csv"), show_col_types = FALSE)

mr_for_sensitivity <- mr_main %>% distinct(outcome, .keep_all = TRUE)
sensitivity <- map_dfr(seq_len(nrow(mr_for_sensitivity)), function(i) {
  outcome_i <- as.character(mr_for_sensitivity$outcome[i])
  dat <- harmonised %>%
    filter(as.character(outcome) == outcome_i) %>%
    distinct(SNP, .keep_all = TRUE) %>%
    filter(
      is.finite(beta.exposure), is.finite(se.exposure),
      is.finite(beta.outcome), is.finite(se.outcome),
      se.exposure > 0, se.outcome > 0, beta.exposure != 0
    )
  q_res <- ivw_main_and_q(dat)
  egger_res <- mr_egger(dat)
  tibble(
    disease = mr_for_sensitivity$disease[i], outcome = outcome_i,
    outcome_label = mr_for_sensitivity$outcome_label[i], nsnp_sensitivity = nrow(dat)
  ) %>%
    bind_cols(q_res, egger_res) %>%
    mutate(
      heterogeneity_note = if_else(nrow(dat) >= 2, "ok", "Cochran Q requires >=2 SNPs"),
      pleiotropy_note = if_else(nrow(dat) >= 3, "ok", "MR-Egger intercept requires >=3 SNPs")
    )
})

mr_with_sensitivity <- mr_main %>%
  left_join(sensitivity %>% select(-disease, -outcome_label), by = "outcome")
mr_positive_with_sensitivity <- mr_with_sensitivity %>% filter(p_main < MR_P_THRESHOLD)

write_excel_csv(sensitivity, file.path(base_dir, "MDAS_age_related_MR_sensitivity_all_results.csv"))
write_excel_csv(mr_with_sensitivity, file.path(base_dir, "MDAS_age_related_MR_main_results_with_sensitivity.csv"))
write_excel_csv(mr_positive_with_sensitivity, file.path(base_dir, "MDAS_age_related_MR_positive_results_with_sensitivity.csv"))

sensitivity %>%
  summarise(
    total_outcomes = n(),
    cochran_q_available = sum(!is.na(cochran_Q_pval)),
    egger_available = sum(!is.na(egger_intercept_pval)),
    heterogeneity_p_lt_0.05 = sum(cochran_Q_pval < 0.05, na.rm = TRUE),
    pleiotropy_p_lt_0.05 = sum(egger_intercept_pval < 0.05, na.rm = TRUE)
  )

mr_positive <- read_csv(file.path(base_dir, "MDAS_age_related_MR_positive_results.csv"), show_col_types = FALSE)

forest_dat <- mr_positive %>%
  mutate(
    label = paste(disease, outcome, sep = " | "),
    label = factor(label, levels = rev(label[order(OR_main)]))
  )

p_forest <- ggplot(forest_dat, aes(x = OR_main, y = label)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey55") +
  geom_errorbarh(aes(xmin = LWCI_main, xmax = UPCI_main), height = 0.18,
                 linewidth = 0.65, colour = "#34495E") +
  geom_point(size = 2.8, colour = "#E74C3C") +
  scale_x_log10() +
  labs(x = "Odds ratio (log scale)", y = NULL,
       title = "MDAS Mendelian randomization results") +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))

ggsave(file.path(base_dir, "MDAS_MR_positive_forest_Rmd.pdf"), p_forest,
       width = 10, height = max(4.5, 0.48 * nrow(forest_dat) + 2), device = cairo_pdf)

p_volcano <- mr_main %>%
  mutate(significant = p_main < MR_P_THRESHOLD) %>%
  ggplot(aes(b_main, -log10(pmax(p_main, 1e-300)), colour = significant)) +
  geom_point(size = 1.8, alpha = 0.82) +
  geom_hline(yintercept = -log10(MR_P_THRESHOLD), linetype = 2, colour = "grey55") +
  scale_colour_manual(values = c(`FALSE` = "#9AA0A6", `TRUE` = "#C0392B"), guide = "none") +
  labs(x = "MR beta", y = expression(-log[10](P)),
       title = "MDAS MR results for age-related diseases") +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))

ggsave(file.path(base_dir, "MDAS_MR_volcano_Rmd.pdf"), p_volcano,
       width = 8, height = 5.5, device = cairo_pdf)

log_sum_exp <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(-Inf)
  m <- max(x)
  m + log(sum(exp(x - m)))
}

log_abf <- function(beta, se, prior_var) {
  variance <- se^2
  z2 <- (beta / se)^2
  r <- prior_var / (variance + prior_var)
  0.5 * (log(1 - r) + r * z2)
}

coloc_abf_fixed <- function(beta1, se1, beta2, se2,
                            p1 = 1e-4, p2 = 1e-4, p12 = 1e-5) {
  l1 <- log_abf(beta1, se1, 0.15^2)
  l2 <- log_abf(beta2, se2, 0.20^2)
  l12 <- l1 + l2
  ls1 <- log_sum_exp(l1)
  ls2 <- log_sum_exp(l2)
  ls12 <- log_sum_exp(l12)

  a <- ls1 + ls2
  log_h3_sum <- if (!is.finite(a) || ls12 >= a) -Inf else a + log1p(-exp(ls12 - a))
  log_h <- c(
    H0 = 0,
    H1 = log(p1) + ls1,
    H2 = log(p2) + ls2,
    H3 = log(p1) + log(p2) + log_h3_sum,
    H4 = log(p12) + ls12
  )
  denominator <- log_sum_exp(log_h)
  pp <- exp(log_h - denominator)
  list(
    summary = setNames(pp, paste0("PP.H", 0:4)),
    snp_pp_h4 = exp(l12 - ls12)
  )
}

if (params$estimate_coloc) {
jwt <- Sys.getenv("OPENGWAS_JWT")
if (!nzchar(jwt)) stop("Set OPENGWAS_JWT before querying regional outcome statistics.")

mr_positive <- read_csv(file.path(base_dir, "MDAS_age_related_MR_positive_results.csv"), show_col_types = FALSE) %>%
  distinct(outcome, .keep_all = TRUE)
exp_region_all <- read_csv(file.path(base_dir, "MDAS_exposure_region_for_coloc.csv"), show_col_types = FALSE)

lead_row <- exp_region_all %>% filter(SNP == COLOC_LEAD_SNP)
stopifnot(nrow(lead_row) == 1)
lead_chr <- as.character(lead_row$chr.exposure[1])
lead_position <- as.numeric(lead_row$pos.exposure[1])

exp_locus <- exp_region_all %>%
  filter(
    as.character(chr.exposure) == lead_chr,
    between(pos.exposure, lead_position - COLOC_WINDOW_BP, lead_position + COLOC_WINDOW_BP)
  ) %>%
  distinct(SNP, .keep_all = TRUE) %>%
  filter(is.finite(beta.exposure), is.finite(se.exposure))

coloc_summary_list <- list()
coloc_detail_list <- list()

for (i in seq_len(nrow(mr_positive))) {
  disease_i <- mr_positive$disease[i]
  outcome_i <- mr_positive$outcome[i]
  message("Coloc: ", i, "/", nrow(mr_positive), "  ", outcome_i)

  assoc <- request_assoc(
    outcome_i, exp_locus$SNP, jwt,
    chunk_size = 20, retries = 20, proxies = 1, verbose = FALSE
  )
  dat <- harmonise_assoc(exp_locus, assoc)
  if (nrow(dat) < 2) {
    coloc_summary_list[[length(coloc_summary_list) + 1]] <- tibble(
      disease = disease_i, outcome = outcome_i,
      nsnp_region = nrow(exp_locus), nsnp_coloc = nrow(dat),
      PP.H0 = NA_real_, PP.H1 = NA_real_, PP.H2 = NA_real_,
      PP.H3 = NA_real_, PP.H4 = NA_real_, top_snp_pph4 = NA_character_,
      top_snp_pph4_value = NA_real_, note = "insufficient overlap",
      status = "done_insufficient"
    )
    next
  }

  cc <- coloc_abf_fixed(
    dat$beta.exposure, dat$se.exposure,
    dat$beta.outcome, dat$se.outcome
  )
  dat$snp_pp_h4 <- cc$snp_pp_h4
  top <- dat %>% slice_max(snp_pp_h4, n = 1, with_ties = FALSE)

  coloc_summary_list[[length(coloc_summary_list) + 1]] <- tibble(
    disease = disease_i, outcome = outcome_i,
    nsnp_region = nrow(exp_locus), nsnp_coloc = nrow(dat),
    PP.H0 = cc$summary["PP.H0"], PP.H1 = cc$summary["PP.H1"],
    PP.H2 = cc$summary["PP.H2"], PP.H3 = cc$summary["PP.H3"],
    PP.H4 = cc$summary["PP.H4"], top_snp_pph4 = top$SNP,
    top_snp_pph4_value = top$snp_pp_h4, note = "ok", status = "done_ok"
  )
  coloc_detail_list[[length(coloc_detail_list) + 1]] <- dat %>%
    transmute(
      disease = disease_i, outcome = outcome_i, SNP,
      pos.exposure, pval.exposure, pval.outcome, snp_pp_h4
    )
}

coloc_summary <- bind_rows(coloc_summary_list) %>% arrange(desc(PP.H4))
coloc_details <- bind_rows(coloc_detail_list)
write_excel_csv(coloc_summary, file.path(coloc_dir, "MDAS_current_positive_coloc_summary.csv"))
write_excel_csv(coloc_details, file.path(coloc_dir, "MDAS_current_positive_coloc_details.csv"))
}

coloc_summary <- read_csv(file.path(coloc_dir, "MDAS_current_positive_coloc_summary.csv"), show_col_types = FALSE)
coloc_details <- read_csv(file.path(coloc_dir, "MDAS_current_positive_coloc_details.csv"), show_col_types = FALSE)

p_pph4 <- coloc_summary %>%
  filter(is.finite(PP.H4)) %>%
  mutate(
    label = paste(disease, outcome, sep = " | "),
    label = reorder(label, PP.H4),
    supported = PP.H4 >= COLOC_PPH4_THRESHOLD
  ) %>%
  ggplot(aes(PP.H4, label, fill = supported)) +
  geom_col(width = 0.72) +
  geom_vline(xintercept = COLOC_PPH4_THRESHOLD, linetype = 2, colour = "#B71C1C") +
  scale_fill_manual(values = c(`FALSE` = "#78909C", `TRUE` = "#2E7D32"), guide = "none") +
  scale_x_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Posterior probability of a shared causal variant (PP.H4)", y = NULL,
       title = "Colocalization of MR-positive outcomes") +
  theme_classic(base_size = 11)

ggsave(file.path(coloc_dir, "MDAS_current_positive_coloc_PPH4_barplot_Rmd.pdf"),
       p_pph4, width = 9, height = max(4.5, 0.5 * nrow(coloc_summary) + 1.5), device = cairo_pdf)

make_coloc_plots <- function(summary_row, detail_dat) {
  detail_dat <- detail_dat %>%
    mutate(
      position_kb = pos.exposure / 1000,
      exposure_logp = -log10(pmax(pval.exposure, 1e-300)),
      outcome_logp = -log10(pmax(pval.outcome, 1e-300))
    )
  top_snp <- as.character(summary_row$top_snp_pph4)
  top_dat <- detail_dat %>% filter(SNP == top_snp) %>% slice(1)
  title_text <- paste0(summary_row$disease, " (", summary_row$outcome, ")")
  subtitle_text <- sprintf("PP.H4 = %.3f; top SNP = %s", summary_row$PP.H4, top_snp)

  long_dat <- detail_dat %>%
    select(SNP, position_kb, exposure_logp, outcome_logp) %>%
    pivot_longer(c(exposure_logp, outcome_logp), names_to = "dataset", values_to = "minus_log10_p") %>%
    mutate(dataset = recode(dataset, exposure_logp = "MDAS exposure", outcome_logp = "Disease outcome"))

  overlay <- ggplot(long_dat, aes(position_kb, minus_log10_p, colour = dataset)) +
    geom_point(size = 1.55, alpha = 0.72) +
    geom_vline(xintercept = top_dat$position_kb, linetype = 3, colour = "grey45") +
    annotate("text", x = top_dat$position_kb, y = Inf, label = top_snp,
             vjust = 1.4, hjust = -0.05, size = 3.2) +
    scale_colour_manual(values = c("MDAS exposure" = "#2166AC", "Disease outcome" = "#B2182B")) +
    labs(x = "Genomic position (kb)", y = expression(-log[10](P)),
         colour = NULL, title = title_text, subtitle = subtitle_text) +
    theme_classic(base_size = 11) +
    theme(legend.position = "top", plot.title = element_text(face = "bold"))

  exposure_panel <- ggplot(detail_dat, aes(position_kb, exposure_logp)) +
    geom_point(colour = "#2166AC", size = 1.6, alpha = 0.78) +
    geom_vline(xintercept = top_dat$position_kb, linetype = 3, colour = "grey45") +
    labs(x = NULL, y = expression(-log[10](P)[MDAS]), title = title_text,
         subtitle = subtitle_text) +
    theme_classic(base_size = 10) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          plot.title = element_text(face = "bold"))

  outcome_panel <- ggplot(detail_dat, aes(position_kb, outcome_logp)) +
    geom_point(colour = "#B2182B", size = 1.6, alpha = 0.78) +
    geom_vline(xintercept = top_dat$position_kb, linetype = 3, colour = "grey45") +
    annotate("text", x = top_dat$position_kb, y = Inf, label = top_snp,
             vjust = 1.4, hjust = -0.05, size = 3.1) +
    labs(x = "Genomic position (kb)", y = expression(-log[10](P)[outcome])) +
    theme_classic(base_size = 10)

  list(overlay = overlay, exposure = exposure_panel, outcome = outcome_panel)
}

ok_summary <- coloc_summary %>% filter(status == "done_ok", is.finite(PP.H4))
overlay_plots <- list()

pdf(file.path(coloc_dir, "MDAS_current_positive_coloc_locus_style_all_Rmd.pdf"), width = 7, height = 8, onefile = TRUE)
for (i in seq_len(nrow(ok_summary))) {
  one_summary <- ok_summary[i, ]
  one_detail <- coloc_details %>% filter(as.character(outcome) == as.character(one_summary$outcome))
  if (nrow(one_detail) == 0) next
  plots <- make_coloc_plots(one_summary, one_detail)

  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 1)))
  print(plots$exposure, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(plots$outcome, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))

  safe_id <- safe_name(paste(one_summary$disease, one_summary$outcome, sep = "_"))
  ggsave(file.path(overlay_dir, paste0(safe_id, "_coloc_overlay.pdf")),
         plots$overlay, width = 7.4, height = 5.5, device = cairo_pdf)
  overlay_plots[[length(overlay_plots) + 1]] <- plots$overlay
}
dev.off()

pdf(file.path(overlay_dir, "MDAS_current_positive_coloc_overlay_all_traits.pdf"),
    width = 7.4, height = 5.5, onefile = TRUE)
walk(overlay_plots, print)
dev.off()

mr_summary <- mr_with_sensitivity %>%
  summarise(
    outcomes_tested = n(),
    nominal_mr_positive = sum(p_main < MR_P_THRESHOLD, na.rm = TRUE),
    fdr_positive = sum(p_fdr < 0.05, na.rm = TRUE),
    cochran_q_positive = sum(cochran_Q_pval < 0.05, na.rm = TRUE),
    egger_intercept_positive = sum(egger_intercept_pval < 0.05, na.rm = TRUE)
  )

coloc_result_summary <- coloc_summary %>%
  summarise(
    outcomes_colocalized = sum(status == "done_ok"),
    pph4_over_0.8 = sum(PP.H4 > COLOC_PPH4_THRESHOLD, na.rm = TRUE)
  )

mr_summary
coloc_result_summary

capture.output(sessionInfo(), file = file.path(base_dir, "MR_coloc_Rmd_sessionInfo.txt"))
sessionInfo()
