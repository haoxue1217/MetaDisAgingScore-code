Sys.setlocale("LC_ALL","English_United States.utf8")

root<-PROJECT_ROOT
run<-analysis_folder("cox_models")
out<-file.path(OUTPUT_ROOT,"survival_associations")
d<-readRDS(file.path(run,"analytic_cohort.rds"));d<-d[,nzchar(names(d)),drop=FALSE]
map<-read.csv(file.path(run,"config/outcome_definitions.csv"))
# Reuse the explicitly agreed coarse ethnicity adjustment; retain raw codes.
z<-trimws(as.character(d$ethnicity));wh<-z%in%c("1","1001","1002","1003")
missing<-is.na(z)|tolower(z)%in%c("unknown","-1","-3","","na")
d$ethnicity_adjust<-factor(ifelse(missing,NA,ifelse(wh,"White","Other_reported_backgrounds")),levels=c("White","Other_reported_backgrounds"))
for(v in c("Sex","education","Smoke","Alcohol"))d[[v]]<-factor(d[[v]])
results<-list();phs<-list()
fit_score<-function(a,o,score,population){
 a$.t<-a[[o$time]];a$.e<-a[[o$event]]
 v<-c(".t",".e",score,"Age","Sex","ethnicity_adjust","education","Smoke","Alcohol")
 a<-a[complete.cases(a[,v]),]
 f<-as.formula(paste("Surv(.t,.e)~",score,"+Age+Sex+ethnicity_adjust+education+Smoke+Alcohol"))
 warning_text<-character()
 fit<-withCallingHandlers(coxph(f,data=a,x=TRUE),warning=function(w){warning_text<<-c(warning_text,conditionMessage(w));invokeRestart("muffleWarning")})
 s<-summary(fit)$coefficients[score,];ci<-exp(s["coef"]+c(-1,1)*1.96*s["se(coef)"])
 ph<-try(cox.zph(fit),silent=TRUE)
 capture.output(ph,file=file.path(out,paste0("Primary_",population,"_",o$Outcome,"_",score,"_PH.txt")))
 data.frame(Outcome=o$Outcome,Population=population,Score=score,N=nrow(a),Events=sum(a$.e),
 HR=exp(s["coef"]),Lower=ci[1],Upper=ci[2],P=s["Pr(>|z|)"],Warnings=paste(warning_text,collapse=";"))
}
for(j in seq_len(nrow(map))){
 o<-map[j,];a<-d
 if(!is.na(o$prevalent))a<-a[a[[o$prevalent]]==0,]
 for(score in c("MDAS_v2_INT","MDAS_clean_INT"))results[[paste(j,score)]]<-fit_score(a,o,score,"Disease_specific_risk_set")
}
results<-do.call(rbind,results)
results$FDR<-ave(results$P,results$Score,FUN=function(x)p.adjust(x,"BH"))
write.csv(results,file.path(out,"Primary_demographic_HR_corrected_GROUPED_ETHNICITY.csv"),row.names=FALSE)

# Score-risk strata for the corrected mortality KM graph, matching original unadjusted group comparisons.
d$MDAS_group<-factor(ifelse(d$MDAS_v2_INT>1,"High",ifelse(d$MDAS_v2_INT< -1,"Low","Medium")),levels=c("Low","Medium","High"))
gr<-coxph(Surv(time_cox,status_death)~MDAS_group,data=d)
ss<-summary(gr)$coefficients;cc<-exp(confint(gr))
tab<-data.frame(Comparison=rownames(ss),HR=exp(ss[,"coef"]),Lower=cc[,1],Upper=cc[,2],P=ss[,"Pr(>|z|)"])
d$MDAS_group<-relevel(d$MDAS_group,ref="Medium")
gr2<-coxph(Surv(time_cox,status_death)~MDAS_group,data=d)
s<-summary(gr2)$coefficients["MDAS_groupHigh",];c<-exp(confint(gr2)["MDAS_groupHigh",])
tab<-rbind(tab,data.frame(Comparison="High_vs_Medium",HR=exp(s["coef"]),Lower=c[1],Upper=c[2],P=s["Pr(>|z|)"]))
write.csv(tab,file.path(out,"Mortality_risk_strata_HR_corrected_unadjusted.csv"),row.names=FALSE)
print(results[results$Outcome=="Mortality",]);print(tab)
writeLines(c("Primary association candidate: linear Age, Sex, grouped ethnicity, education, Smoke and Alcohol.",
 "Original paper used granular ethnicity; this candidate uses agreed White/other-known adjustment to avoid sparse strata.",
 "Unknown ethnicity is missing, so complete-case N differs slightly from raw at-risk N. Update Methods if using these estimates.",
 "These estimates are distinct from the traditional-risk-adjusted incremental-prediction models.",
 "Hazard-ratio interpretation accounts for ethnicity adjustment and proportional-hazards diagnostics."),
 file.path(out,"Primary_association_model_notes.txt"))
