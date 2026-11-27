# Descriptive cross-sectional age relationships; not longitudinal aging trajectories.
if (!exists("cfg")) stop("Source 00_config_helpers.R first")
out <- file.path(output_root,"03_age");dir.create(out,showWarnings=FALSE)
d <- get_df("cox_analysis")
need_cols(d,c("eid","Age","Sex","category","MDAS_v2_INT","MDAS_clean_INT",
               "ethnicity","education","Smoke","Alcohol"))
stopifnot(!anyDuplicated(d$eid),is.numeric(d$Age))
for (v in c("Sex","category","ethnicity","education","Smoke","Alcohol")) d[[v]] <- factor(d[[v]])
age_summary <- function(x,label) data.frame(Group=label,N=sum(is.finite(x)),
  Minimum=min(x,na.rm=TRUE),Q1=unname(quantile(x,.25,na.rm=TRUE)),Median=median(x,na.rm=TRUE),
  Q3=unname(quantile(x,.75,na.rm=TRUE)),Maximum=max(x,na.rm=TRUE),Mean=mean(x,na.rm=TRUE),SD=sd(x,na.rm=TRUE))
summaries <- list(age_summary(d$Age,"Overall"))
for (v in c("Sex","category")) for (g in levels(d[[v]])) {
  x <- d$Age[!is.na(d[[v]]) & d[[v]]==g]
  if (any(is.finite(x))) summaries[[paste(v,g)]] <- age_summary(x,paste(v,g,sep=":"))
}
write_table(do.call(rbind,summaries),file.path(out,"observed_age_distributions.csv"))
scores <- intersect(c("mdas_v2","MDAS_v2_INT","MDAS_clean","MDAS_clean_INT"),names(d))
results <- correlations <- list()
for (score in scores) {
  vars <- c(score,"Age","Sex","ethnicity","education","Smoke","Alcohol")
  a <- d[complete.cases(d[,vars]),vars,drop=FALSE]
  a$.score <- a[[score]]
  adj <- "Sex + ethnicity + education + Smoke + Alcohol"
  null <- lm(as.formula(paste(".score ~",adj)),a)
  linear <- lm(as.formula(paste(".score ~ Age +",adj)),a)
  spline <- lm(as.formula(paste(".score ~ splines::ns(Age,df=3) +",adj)),a)
  results[[score]] <- data.frame(Score=score,N=nrow(a),
    Age_overall_P=anova(null,spline)$`Pr(>F)`[2],
    Age_nonlinearity_P=anova(linear,spline)$`Pr(>F)`[2],
    Linear_age_beta=coef(linear)["Age"],Adjusted_R2=summary(spline)$adj.r.squared)
  for (group in c("Overall",paste0("category:",levels(d$category)),paste0("Sex:",levels(d$Sex)))) {
    ix <- rep(TRUE,nrow(d))
    if (group!="Overall") {
      parts <- strsplit(group,":",fixed=TRUE)[[1]]
      ix <- !is.na(d[[parts[1]]]) & d[[parts[1]]]==parts[2]
    }
    x <- d[ix,c("Age",score),drop=FALSE];x <- x[complete.cases(x),]
    if (nrow(x)<10) next
    ct <- cor.test(x$Age,x[[score]],method="spearman",exact=FALSE)
    correlations[[paste(score,group)]] <- data.frame(Score=score,Group=group,N=nrow(x),
                                                   Spearman_rho=unname(ct$estimate),P=ct$p.value)
  }
  # Display unadjusted association; spline is a cross-sectional descriptive curve.
  aplot <- d[is.finite(d$Age)&is.finite(d[[score]]),c("Age",score)]
  names(aplot)[2] <- "score"
  fit <- lm(score~splines::ns(Age,df=3),aplot)
  xx <- seq(min(aplot$Age),max(aplot$Age),length.out=200)
  pred <- predict(fit,newdata=data.frame(Age=xx),interval="confidence")
  write_table(data.frame(Age=xx,pred),file.path(out,paste0(score,"_age_curve.csv")))
  open_pdf(file.path(out,paste0(score,"_vs_age.pdf")),width=5.5,height=5)
  plot(NA,xlim=range(aplot$Age),ylim=range(c(aplot$score,pred)),axes=FALSE,
       xlab="Chronological age (years)",ylab=score,main="Cross-sectional age relationship")
  points(aplot$Age,aplot$score,pch=16,cex=.18,col=adjustcolor("#6F8FAF",alpha.f=.16))
  polygon(c(xx,rev(xx)),c(pred[,"lwr"],rev(pred[,"upr"])),
          col=adjustcolor("#C96F7D",alpha.f=.2),border=NA)
  lines(xx,pred[,"fit"],col="#C96F7D",lwd=2.5)
  bold_axis(1,pretty(range(aplot$Age)));bold_axis(2,pretty(range(c(aplot$score,pred))))
  rho <- cor(aplot$Age,aplot$score,method="spearman")
  legend("topleft",legend=sprintf("Spearman rho = %.3f; n = %s",rho,nrow(aplot)),
         bty="n",text.font=2,cex=.9);dev.off()
}
results <- do.call(rbind,results);correlations <- do.call(rbind,correlations)
results$Age_overall_P_BH <- p.adjust(results$Age_overall_P,"BH")
results$Age_nonlinearity_P_BH <- p.adjust(results$Age_nonlinearity_P,"BH")
correlations$P_BH <- p.adjust(correlations$P,"BH")
write_table(results,file.path(out,"age_association_models.csv"))
write_table(correlations,file.path(out,"age_correlations_overall_and_subgroups.csv"))
writeLines(c("Chronological age association is cross-sectional, not within-person aging rate.",
 "Plotted curves: unadjusted 3-df natural spline with 95% CI for the mean, not prediction intervals.",
 "Adjusted age tests: Sex, ethnicity, education, Smoke and Alcohol; reported separately from curves.",
 "Strong or weak age correlation alone does not establish biological-aging validity.",
 "Absence of Age from named features does not exclude age information in imputation or feature selection.",
 "Do not subtract chronological age from dimensionless MDAS scores.",
 "Age-domain inference is limited to observed cohort ages, including age-restricted recruitment."),
 file.path(out,"analysis_notes.txt"))
print(results)
