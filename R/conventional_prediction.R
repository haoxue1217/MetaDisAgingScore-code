# Configure the outcome definitions and baseline covariates before fitting.
if (!exists("cfg")) stop("Source 00_config_helpers.R first")
if (!isTRUE(cfg$endpoint_definition_verified) || !isTRUE(cfg$time_unit_is_years) ||
    !isTRUE(cfg$score_version_verified)) {
  stop("Confirm baseline exclusion, event dates, death/administrative censoring and years before running.")
}
out <- file.path(output_root, "01_longitudinal"); dir.create(out, showWarnings = FALSE)
d <- get_df(cfg$survival_data_object)
if (is.null(cfg$ethnicity_term)) cfg$ethnicity_term <- "ethnicity"
if (identical(cfg$ethnicity_term,"ethnicity_adjust")) {
  if (!exists("recode_ethnicity_adjustment")) stop("Source 00e_ethnicity_adjustment.R first")
  d$ethnicity_adjust <- recode_ethnicity_adjustment(d$ethnicity)
}
risk <- get_df(cfg$risk_data_object)
need_cols(d, c("eid", "Age", "Sex", "ethnicity", "education", "Smoke", "Alcohol",
               "MDAS_v2_INT", "MDAS_clean_INT"))
need_cols(risk, c("eid", unname(cfg$risk_map), cfg$additional_risk_terms))
stopifnot(!anyNA(d$eid), !anyNA(risk$eid), !anyDuplicated(d$eid), !anyDuplicated(risk$eid))
risk <- risk[, c("eid", unname(cfg$risk_map), cfg$additional_risk_terms), drop = FALSE]
names(risk)[match(unname(cfg$risk_map), names(risk))] <- names(cfg$risk_map)
if (any(names(cfg$risk_map) %in% names(d))) {
  stop("Risk columns already present: select/rename explicitly rather than silently replacing them")
}
d <- merge(d, risk, by = "eid", all.x = TRUE, sort = FALSE)
for (v in unique(c("Sex", cfg$ethnicity_term, "education", "Smoke", "Alcohol"))) d[[v]] <- factor(d[[v]])
for (v in names(cfg$risk_map)) {
  if (!is.numeric(d[[v]])) stop("Risk measurement must be numeric: ", v)
  if (any(!is.finite(d[[v]]) & !is.na(d[[v]]))) stop("Nonfinite risk values: ", v)
}
demo <- c("splines::ns(Age, df = 3)", "Sex", cfg$ethnicity_term, "education", "Smoke", "Alcohol")
risk_terms <- c(names(cfg$risk_map), cfg$additional_risk_terms)
rhs <- list(Demographic = demo, Traditional = c(demo, risk_terms),
            Traditional_MDAS = c(demo, risk_terms, "MDAS_v2_INT"),
            Traditional_Clean = c(demo, risk_terms, "MDAS_clean_INT"))

fit_checked <- function(formula, dat, label) {
  warnings <- character()
  obj <- withCallingHandlers(
    coxph(formula,data=dat,x=TRUE,y=TRUE,model=TRUE),
    warning=function(w) {
      warnings <<- c(warnings,conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  invalid <- anyNA(coef(obj)) || any(!is.finite(coef(obj))) ||
    any(grepl("infinite|converg|iterations",warnings,ignore.case=TRUE))
  if (length(warnings)) writeLines(warnings,file.path(out,paste0(label,"_warnings.txt")))
  if (invalid) {
    assign("last_failed_fit",obj,envir=.GlobalEnv)
    tab <- data.frame(Index=seq_along(coef(obj)),Coefficient=names(coef(obj)),
                      Beta=as.numeric(coef(obj)),SE=sqrt(diag(vcov(obj))))
    write_table(tab,file.path(out,paste0(label,"_failed_coefficients.csv")))
    print(tab)
    stop("Unstable/singular Cox fit: ",label,
         ". Run 00d_diagnose_Cox_failure.R; inspect last_failed_fit. No automatic category merging.")
  }
  obj
}

# Cox OOF absolute risks: training-fold baseline hazard + training-fold coefficients.
predict_risk <- function(fit, nd, tau) {
  bh <- basehaz(fit, centered = TRUE)
  h <- if (any(bh$time <= tau)) tail(bh$hazard[bh$time <= tau], 1) else 0
  lp <- as.numeric(predict(fit, newdata = nd, type = "lp", reference = "sample"))
  1 - exp(-h * exp(lp))
}
# IPCW cumulative/dynamic AUC and Brier score at tau, marginal censoring KM.
# For disease outcomes this is net risk under censoring of competing deaths,
# Competing deaths are treated as censoring in the net-risk estimand.
metrics <- function(t, e, risk, tau) {
  gf <- survfit(Surv(t, 1 - e) ~ 1)
  G <- function(x, left = FALSE) {
    index <- findInterval(x - if (left) 1e-10 else 0, gf$time)
    c(1, gf$surv)[index + 1L]
  }
  cas <- e == 1 & t <= tau; ctl <- t > tau
  if (!any(cas) || !any(ctl) || G(tau) <= 0) return(c(C_tau=NA, AUC_tau=NA, Brier=NA))
  wc <- 1 / G(t[cas], left = TRUE)
  wt <- rep(1 / G(tau), sum(ctl))
  if (any(!is.finite(wc))) return(c(C_tau=NA, AUC_tau=NA, Brier=NA))
  # Weighted control-score CDF, half-credit for ties.
  u <- sort(unique(risk[ctl])); w <- as.numeric(rowsum(wt, match(risk[ctl], u), reorder = TRUE))
  # rowsum orders numeric groups, matching sorted u.
  cum <- c(0, cumsum(w))
  idx <- findInterval(risk[cas], u)
  below_equal <- cum[idx + 1L]
  equal_idx <- match(risk[cas], u)
  tie <- ifelse(is.na(equal_idx), 0, w[equal_idx])
  auc <- sum(wc * (below_equal - .5 * tie)) / (sum(wc) * sum(wt))
  brier <- (sum(wc * (1 - risk[cas])^2) + sum(wt * risk[ctl]^2)) / length(t)
  cval <- concordance(Surv(pmin(t, tau), as.integer(e == 1 & t <= tau)) ~ risk,
                      reverse = TRUE)$concordance
  c(C_tau = cval, AUC_tau = auc, Brier = brier)
}

performance <- effects <- increments <- flows <- performance_ci <- list()
for (j in seq_len(nrow(outcomes))) {
  o <- outcomes[j, ]; message("Outcome: ", o$Outcome)
  need_cols(d, c(o$time, o$event, if (!is.na(o$prevalent)) o$prevalent))
  a <- d; n0 <- nrow(a)
  if (!is.na(o$prevalent)) {
    stopifnot(all(a[[o$prevalent]] %in% c(0, 1, NA)))
    a <- a[!is.na(a[[o$prevalent]]) & a[[o$prevalent]] == 0, , drop = FALSE]
  }
  n_risk <- nrow(a)
  vars <- c("Age", "Sex", cfg$ethnicity_term, "education", "Smoke", "Alcohol", risk_terms,
            "MDAS_v2_INT", "MDAS_clean_INT", o$time, o$event)
  a <- a[complete.cases(a[, vars, drop = FALSE]), , drop = FALSE]
  a$.time <- a[[o$time]]; a$.event <- a[[o$event]]
  stopifnot(all(is.finite(a$.time)), all(a$.time > 0), all(a$.event %in% c(0,1)))
  if (sum(a$.event) < 50) stop("Fewer than 50 events: revise model complexity before analysis")
  flows[[j]] <- data.frame(Outcome=o$Outcome, N_start=n0, N_at_risk=n_risk,
                           N_complete=nrow(a), Events=sum(a$.event),
                           Events_by_tau=sum(a$.event == 1 & a$.time <= cfg$horizon))
  fold <- make_folds(a$.event, cfg$folds, cfg$seed + j)
  predictions <- matrix(NA_real_, nrow(a), length(rhs), dimnames=list(NULL,names(rhs)))
  fitted <- list()
  for (m in names(rhs)) {
    message("  Fitting ",m," and generating out-of-fold predictions")
    f <- as.formula(paste("Surv(.time,.event) ~", paste(rhs[[m]], collapse=" + ")))
    fit <- fit_checked(f,a,paste(o$Outcome,m,"full",sep="_"))
    if (anyNA(coef(fit)) || any(!is.finite(coef(fit)))) stop("Singular Cox model: ", o$Outcome, "/", m)
    fitted[[m]] <- fit
    zph <- try(cox.zph(fit), silent=TRUE)
    capture.output(zph, file=file.path(out,paste0(o$Outcome,"_",m,"_PH.txt")))
    for (k in seq_len(cfg$folds)) {
      tr <- a[fold != k, ]; te <- a[fold == k, ]
      fold_fit <- fit_checked(f,tr,paste(o$Outcome,m,"fold",k,sep="_"))
      if (anyNA(coef(fold_fit))) stop("Singular training-fold model; inspect sparse factor levels")
      predictions[fold == k,m] <- predict_risk(fold_fit, te, cfg$horizon)
    }
    value <- metrics(a$.time,a$.event,predictions[,m],cfg$horizon)
    performance[[paste(j,m)]] <- data.frame(Outcome=o$Outcome, Model=m, t(value))
    if (m %in% c("Traditional_MDAS","Traditional_Clean")) {
      score <- if (m == "Traditional_MDAS") "MDAS_v2_INT" else "MDAS_clean_INT"
      s <- summary(fit)$coefficients[score, ]
      effects[[paste(j,m)]] <- data.frame(Outcome=o$Outcome, Model=m,
        HR=exp(s["coef"]), Lower=exp(s["coef"]-1.96*s["se(coef)"]),
        Upper=exp(s["coef"]+1.96*s["se(coef)"]), P=s["Pr(>|z|)"],
        LRT_P=anova(fitted$Traditional,fit,test="LRT")[2,"Pr(>|Chi|)"])
    }
    # Decile calibration of OOF risk, net observed risk via KM.
    group <- pmin(10L, ceiling(rank(predictions[,m],ties.method="first")/nrow(a)*10))
    cal <- do.call(rbind,lapply(sort(unique(group)),function(g) {
      ix <- group==g; sf <- survfit(Surv(.time,.event)~1,data=a[ix,])
      if (max(a$.time[ix]) < cfg$horizon) return(NULL)
      sm <- summary(sf,times=cfg$horizon)
      data.frame(Group=g,N=sum(ix),Predicted=mean(predictions[ix,m]),
                 Observed=1-sm$surv,Lower=1-sm$upper,Upper=1-sm$lower)
    }))
    write_table(cal,file.path(out,paste0(o$Outcome,"_",m,"_calibration.csv")))
    open_pdf(file.path(out,paste0(o$Outcome,"_",m,"_calibration.pdf")))
    plot(NA,xlim=c(0,1),ylim=c(0,1),axes=FALSE,xlab="Predicted net risk",ylab="Observed net risk",
         main=paste(o$Outcome,m),cex.main=.9)
    abline(0,1,col="grey75",lty=2);segments(cal$Predicted,cal$Lower,cal$Predicted,cal$Upper,col="#6F8FAF")
    points(cal$Predicted,cal$Observed,pch=21,bg="#C3D5DD",col="#6F8FAF",cex=1.2)
    bold_axis(1,seq(0,1,.2));bold_axis(2,seq(0,1,.2));dev.off()
  }
  stopifnot(all(is.finite(predictions)))
  # It does not refit score development or Cox models within each bootstrap sample.
  set.seed(cfg$seed + 1000L + j)
  boot <- array(NA_real_,c(cfg$bootstrap,3,length(rhs)),dimnames=list(NULL,c("C_tau","AUC_tau","Brier"),names(rhs)))
  for (b in seq_len(cfg$bootstrap)) {
    if(b %% 50L == 0L) message("  Bootstrap ",b,"/",cfg$bootstrap," for ",o$Outcome)
    ix <- sample.int(nrow(a),replace=TRUE)
    for (m in names(rhs)) boot[b,,m] <- metrics(a$.time[ix],a$.event[ix],predictions[ix,m],cfg$horizon)
  }
  for (m in names(rhs)) for (metric in dimnames(boot)[[2]]) {
    ci <- ci95(boot[,metric,m])
    performance_ci[[paste(j,m,metric)]] <- data.frame(Outcome=o$Outcome,Model=m,Metric=metric,
      Lower=ci[1],Upper=ci[2],Valid_bootstrap=sum(is.finite(boot[,metric,m])))
  }
  for (m in c("Traditional_MDAS","Traditional_Clean")) for (metric in dimnames(boot)[[2]]) {
    delta <- boot[,metric,m]-boot[,metric,"Traditional"]
    ci <- ci95(delta)
    new <- metrics(a$.time,a$.event,predictions[,m],cfg$horizon)[metric]
    old <- metrics(a$.time,a$.event,predictions[,"Traditional"],cfg$horizon)[metric]
    increments[[paste(j,m,metric)]] <- data.frame(Outcome=o$Outcome,Model=m,Metric=metric,
       Delta=unname(new-old),Lower=ci[1],Upper=ci[2],Valid_bootstrap=sum(is.finite(delta)))
  }
  saveRDS(list(fits=fitted,fold=fold,predictions=predictions,eid=a$eid,bootstrap=boot),
          file.path(out,paste0(o$Outcome,"_models_predictions.rds")))
}
effects <- do.call(rbind,effects)
effects$P_BH <- p.adjust(effects$P,"BH")
effects$LRT_P_BH <- p.adjust(effects$LRT_P,"BH")
write_table(do.call(rbind,flows),file.path(out,"sample_flow.csv"))
write_table(do.call(rbind,performance),file.path(out,"OOF_performance.csv"))
write_table(do.call(rbind,performance_ci),file.path(out,"OOF_performance_CI.csv"))
write_table(do.call(rbind,increments),file.path(out,"OOF_incremental_performance.csv"))
write_table(effects,file.path(out,"adjusted_HR_LRT.csv"))
saveRDS(list(cfg=cfg,outcomes=outcomes),file.path(out,"final_config.rds"))
writeLines(c(cfg$score_validation_note,
 "Cox OOF validation is conditional on existing score definitions and preprocessing.",
 "Bootstrap intervals resample fixed OOF predictions; not full-pipeline uncertainty.",
 "Complete cases shared by all four models within each outcome; report exclusions.",
 "Disease risks/calibration are net risks with competing deaths censored, not CIF.",
 "Age modeled using a 3-df natural spline; continuous metabolic terms are linear.",
 "Hazard ratios describe associations per unit of the inverse-normal-transformed score.",
 "BH family: all score HR tests, and separately all nested-model LRTs in this run."),
 file.path(out,"analysis_notes.txt"))
message("Completed: ",out)
