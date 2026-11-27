# Six-factor incremental prognostic evaluation
# Run: Rscript 01_six_factor_prediction.R analysis_inputs.rds results
# Restricted participant-level inputs are not included in the public package.
library(survival)
args <- commandArgs(trailingOnly=TRUE)
if(length(args)<2L) stop("Provide an input RDS and a results directory")
inputs <- readRDS(args[1]); out <- args[2]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
tau <- 10; B <- 500L
risk_vars <- c("BMI","SBP","DBP","HDL","TG","Glucose")
models <- list(Six_factor=risk_vars,
 Six_factor_MDAS=c(risk_vars,"MDAS_v2_INT"),
 Six_factor_Clean=c(risk_vars,"MDAS_clean_INT"))
ci <- function(x) {
 if(sum(is.finite(x)) < .95*B) stop("Insufficient valid bootstrap replicates")
 unname(quantile(x[is.finite(x)],c(.025,.975)))
}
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

performance <- increments <- flows <- list()
for(j in seq_along(inputs)) {
 o <- names(inputs)[j]; message("Outcome: ",o)
 a <- inputs[[j]]$data; fold <- inputs[[j]]$fold
 required <- c("eid",risk_vars,"MDAS_v2_INT","MDAS_clean_INT",".time",".event")
 if(!all(required %in% names(a))) stop("Missing required columns for ",o)
 if(anyDuplicated(a$eid)||anyNA(a$eid)||!all(complete.cases(a[,required]))) stop("Invalid participant input")
 if(!all(vapply(a[,setdiff(required,"eid")],is.numeric,logical(1)))) stop("Numeric measurements required")
 if(!all(is.finite(as.matrix(a[,setdiff(required,"eid")])))) stop("Nonfinite values")
 if(!all(a$.event %in% c(0,1))||any(a$.time<=0)) stop("Invalid survival endpoint")
 if(length(fold)!=nrow(a)||anyNA(fold)||!setequal(unique(fold),1:5)) stop("Exactly five prespecified folds required")
 pred <- matrix(NA_real_,nrow(a),length(models),dimnames=list(NULL,names(models)))
 fitted <- list()
 for(m in names(models)) {
  f <- as.formula(paste("Surv(.time,.event) ~",paste(models[[m]],collapse=" + ")))
  fitted[[m]] <- fit_checked(f,a,paste(o,m,"full",sep="_"))
  capture.output(cox.zph(fitted[[m]]),file=file.path(out,paste0(o,"_",m,"_PH.txt")))
  for(k in 1:5) {
   ft <- fit_checked(f,a[fold!=k,],paste(o,m,"fold",k,sep="_"))
   pred[fold==k,m] <- predict_risk(ft,a[fold==k,],tau)
  }
 }
 if(!all(is.finite(pred))||any(pred<0|pred>1))stop("Invalid risk predictions")
 est <- sapply(names(models),function(m)metrics(a$.time,a$.event,pred[,m],tau))
 boot <- array(NA_real_,c(B,3,3),dimnames=list(NULL,rownames(est),names(models)))
 set.seed(20261119L+j)
 for(b in seq_len(B)) {
  ix <- sample.int(nrow(a),replace=TRUE)
  for(m in names(models))boot[b,,m] <- metrics(a$.time[ix],a$.event[ix],pred[ix,m],tau)
 }
 for(m in names(models))for(q in rownames(est)) {
  cc <- ci(boot[,q,m])
  performance[[length(performance)+1L]] <- data.frame(Outcome=o,Model=m,Metric=q,Estimate=est[q,m],Lower=cc[1],Upper=cc[2])
  if(m!="Six_factor") {
   cc <- ci(boot[,q,m]-boot[,q,"Six_factor"])
   increments[[length(increments)+1L]] <- data.frame(Outcome=o,Model=m,Metric=q,Delta=est[q,m]-est[q,"Six_factor"],Lower=cc[1],Upper=cc[2])
  }
 }
 flows[[j]] <- data.frame(Outcome=o,N=nrow(a),Events=sum(a$.event),Events_by_10y=sum(a$.event==1&a$.time<=tau))
 # Contains participant IDs and predictions: restricted, not a public supplement.
 saveRDS(list(eid=a$eid,fold=fold,fits=fitted,predictions=pred,bootstrap=boot),file.path(out,paste0(o,".rds")))
}
write.csv(do.call(rbind,performance),file.path(out,"Six_factor_performance_95CI.csv"),row.names=FALSE)
write.csv(do.call(rbind,increments),file.path(out,"Six_factor_incremental_95CI.csv"),row.names=FALSE)
write.csv(do.call(rbind,flows),file.path(out,"Sample_flow.csv"),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
