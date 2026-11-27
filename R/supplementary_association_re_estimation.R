Sys.setlocale("LC_ALL","English_United States.utf8")

root<-PROJECT_ROOT
out<-file.path(OUTPUT_ROOT,"survival_associations");dir.create(out,showWarnings=FALSE)
run<-analysis_folder("cox_models")
d<-readRDS(file.path(run,"analytic_cohort.rds"));d<-d[,nzchar(names(d)),drop=FALSE]
old<-readRDS(file.path(analysis_folder("survival_associations"),"reference_scores.rds"))
stopifnot(nrow(d)==24919,!anyDuplicated(d$eid),sum(d$status_death)==2739)
idx<-match(d$eid,old$cox_analysis$eid);stopifnot(!anyNA(idx))
stopifnot(max(abs(d$MDAS_v2_INT-old$cox_analysis$MDAS_v2_INT[idx]))<1e-12)
d$baseline_healthy<-as.character(old$cox_analysis$pre_burden_group[idx])=="0"
stopifnot(sum(d$baseline_healthy)==21206)
# Independently reconstruct the original 122-code inpatient chronic-record definition.
rec<-fread(file.path(ORIGINAL_DATA_ROOT, "clinical_endpoints/ICD10_date_inpatient_record_250307.csv"),select=c("ID","ICD10_record","diagnosis_time"))
rec<-rec[ID%in%d$eid & substr(ICD10_record,1,3)%in%old$chronic_dict]
rec[,base:=as.Date(d$assessment_date[match(ID,d$eid)])]
rec[,diag:=as.Date(diagnosis_time)]
preids<-unique(rec[!is.na(diag)&diag<base,ID])
reconstructed<-!d$eid%in%preids
stopifnot(identical(reconstructed,d$baseline_healthy))
writeLines(old$chronic_dict,file.path(out,"Baseline_healthy_original_ICD3_dictionary.txt"))
writeLines(c("21206 original baseline-healthy memberships recovered from saved workspace and independently reproduced from inpatient records.",
 "Healthy means no pre-baseline record in the original 122-code dictionary; it does not mean absence of all possible chronic diseases.",
 "The original dictionary does not contain all nine endpoint definitions. Disease-specific baseline exclusions are therefore ALSO applied within this subgroup.",
 "Original healthy membership is frozen; no participant is removed because of a future death."),file.path(out,"Baseline_healthy_membership_verification.txt"))
z<-trimws(as.character(d$ethnicity));missing<-is.na(z)|tolower(z)%in%c("unknown","-1","-3","","na")
d$ethnicity_adjust<-factor(ifelse(missing,NA,ifelse(z%in%c("1","1001","1002","1003"),"White","Other_reported_backgrounds")),levels=c("White","Other_reported_backgrounds"))
for(v in c("Sex","education","Smoke","Alcohol"))d[[v]]<-factor(d[[v]])
d$MDAS_group<-factor(ifelse(d$MDAS_v2_INT>1,"High",ifelse(d$MDAS_v2_INT> -1,"Medium","Low")),levels=c("Low","Medium","High"))
d$age_group<-factor(ifelse(d$Age<45,"Young (<45)",ifelse(d$Age<60,"Middle age (45-59)","Older (>=60)")),levels=c("Young (<45)","Middle age (45-59)","Older (>=60)"))
# Reproduce age-by-phenotype within-stratum z scores, rather than replacing them with global thresholds.
d$local_z<-ave(d$MDAS_v2_INT,interaction(d$category,d$age_group,drop=TRUE),FUN=function(x)as.numeric(scale(x)))
d$local_risk<-factor(ifelse(d$local_z>1,"High",ifelse(d$local_z> -1,"Medium","Low")),levels=c("Low","Medium","High"))
reference_local<-as.character(old$cox_analysis$risk_level_group[idx])
stopifnot(all(as.character(d$local_risk)==reference_local))
map<-read.csv(file.path(run,"config/outcome_definitions.csv"))
adj<-c("Age","Sex","ethnicity_adjust","Smoke","Alcohol","education")
fitlog<-list();phlog<-list();fits<-list()
fit_model<-function(a,terms,label,adjust=TRUE){
 av<-if(adjust)adj else character();a<-a[complete.cases(a[,unique(c(".t",".e",terms,av)),drop=FALSE])&a$.t>0, ,drop=FALSE]
 a<-droplevels(a);omit<-av[vapply(a[,av,drop=FALSE],function(x)is.factor(x)&&nlevels(x)<2,logical(1))];av<-setdiff(av,omit)
 form<-as.formula(paste("Surv(.t,.e)~",paste(c(terms,av),collapse="+")))
 warn<-character();f<-withCallingHandlers(coxph(form,data=a,x=TRUE,y=TRUE,model=TRUE),warning=function(w){warn<<-c(warn,conditionMessage(w));invokeRestart("muffleWarning")})
 fitlog[[label]]<<-data.frame(Model=label,N=nrow(a),Events=sum(a$.e),Warnings=paste(warn,collapse="; "),Omitted_constant_covariates=paste(omit,collapse=";"))
 ph<-try(cox.zph(f),silent=TRUE)
 if(!inherits(ph,"try-error")){p<-as.data.frame(ph$table);p$Term<-rownames(p);p$Model<-label;phlog[[label]]<<-p}
 fits[[label]]<<-f
 list(fit=f,data=a,warnings=paste(warn,collapse="; "))
}
extract_term<-function(obj,term){
 s<-summary(obj$fit)$coefficients
 if(!term%in%rownames(s))return(data.frame(Beta=NA,SE=NA,HR=NA,Lower=NA,Upper=NA,P=NA,Status="Not estimable: absent term"))
 b<-s[term,"coef"];se<-s[term,"se(coef)"];bad<-!is.finite(b)||!is.finite(se)||se>10||is.na(b)
 if(bad)return(data.frame(Beta=b,SE=se,HR=NA,Lower=NA,Upper=NA,P=NA,Status="Not estimable: sparse/zero-event level"))
 data.frame(Beta=b,SE=se,HR=exp(b),Lower=exp(b-1.95996398454*se),Upper=exp(b+1.95996398454*se),P=s[term,"Pr(>|z|)"],Status="Estimated")
}
eligible<-function(o,base=d){if(!is.na(o$prevalent))base<-base[base[[o$prevalent]]==0,];base$.t<-base[[o$time]];base$.e<-base[[o$event]];base}
healthy<-list();flow<-list();early<-list();combined<-list();strata<-list();km<-list()
for(j in seq_len(nrow(map))){
 o<-map[j,];cat("Association outcome:",o$Outcome,"\n");flush.console();a<-eligible(o)
 # S11A/S20: preserve original healthy membership, then enforce endpoint-specific disease-free baseline.
 h<-a[a$baseline_healthy,];f<-fit_model(h,"MDAS_v2_INT",paste0("S20_",o$Outcome))
 healthy[[j]]<-cbind(data.frame(Outcome=o$Outcome,N_healthy_original=sum(d$baseline_healthy),Baseline_cases_excluded=sum(d$baseline_healthy)-nrow(h),N_at_risk=nrow(h),N=f$fit$n,Events=f$fit$nevent),extract_term(f,"MDAS_v2_INT"))
 if(j==1)next
 onset<-a$Age+a$.t;threshold<-median(onset[a$.e==1])
 for(type in c("Early_onset","Late_onset")){
  target<-if(type=="Early_onset")onset<=threshold else onset>threshold
  b<-a;b$.e<-as.integer(a$.e==1 & target)
  f<-fit_model(b,"MDAS_v2_INT",paste0("S16_",o$Outcome,"_",type))
  early[[paste(j,type)]]<-cbind(data.frame(Outcome=o$Outcome,Onset_type=type,Incident_median_onset_age=threshold,N_at_risk=nrow(b),N=f$fit$n,Events=f$fit$nevent,Other_subtype_cases_censored=sum(f$data[[o$event]]==1 & f$data$.e==0),Other_subtype_cases_at_risk=sum(a$.e==1&!target)),extract_term(f,"MDAS_v2_INT"))
 }
 # S18/S19: the SAME global score thresholds as the original combined-phenotype models.
 for(pop in c("NW","OB")){
  cats<-if(pop=="NW")c("NWMH","NWMO")else c("MHO","MUO")
  b<-a[a$category%in%cats,];lev<-as.vector(t(outer(cats,c("Low","Medium","High"),paste,sep="_")))
  b$combined_group<-factor(paste(b$category,b$MDAS_group,sep="_"),levels=lev)
  f<-fit_model(b,"combined_group",paste0(if(pop=="NW")"S18_"else"S19_",o$Outcome))
  for(g in lev[-1]){
   nb<-f$data$combined_group==g;ref<-f$data$combined_group==lev[1]
   combined[[paste(j,pop,g)]]<-cbind(data.frame(Table=if(pop=="NW")"S18"else"S19",Outcome=o$Outcome,Group=g,Reference=lev[1],N_model=f$fit$n,Events_model=f$fit$nevent,N_group=sum(nb),Events_group=sum(f$data$.e[nb]),N_reference=sum(ref),Events_reference=sum(f$data$.e[ref])),extract_term(f,paste0("combined_group",g)))
  }
 }
 # S17 / Figure4J: all three unadjusted contrasts come from one model and its covariance matrix.
 for(adjust in c(FALSE,TRUE)){
  f<-fit_model(a,"MDAS_group",paste0("S17_",o$Outcome,if(adjust)"_adjusted"else"_unadjusted"),adjust)
  ss<-coef(f$fit);vv<-vcov(f$fit);nms<-names(ss)
  for(pair in list(c("Medium","Low"),c("High","Low"),c("High","Medium"))){
   l<-setNames(rep(0,length(ss)),nms)
   if(pair[1]!="Low")l[paste0("MDAS_group",pair[1])]<-1
   if(pair[2]!="Low")l[paste0("MDAS_group",pair[2])]<- -1
   beta<-sum(l*ss);se<-sqrt(as.numeric(t(l)%*%vv%*%l));p<-2*pnorm(-abs(beta/se))
   strata[[paste(j,adjust,pair[1],pair[2])]]<-data.frame(Outcome=o$Outcome,Model=if(adjust)"Demographic_adjusted"else"Unadjusted",Comparison=paste(pair,collapse="_vs_"),N=f$fit$n,Events=f$fit$nevent,HR=exp(beta),Lower=exp(beta-1.95996398454*se),Upper=exp(beta+1.95996398454*se),P=p)
  }
 }
 sf<-survfit(Surv(.t,.e)~MDAS_group,data=a);sm<-summary(sf,times=14,extend=FALSE)
 km[[j]]<-data.frame(Outcome=o$Outcome,Group=sub("MDAS_group=","",as.character(sm$strata)),Risk14=1-sm$surv,Lower=1-sm$upper,Upper=1-sm$lower,N_at_risk14=sm$n.risk)
 flow[[j]]<-data.frame(Outcome=o$Outcome,N_at_risk=nrow(a),Baseline_excluded=nrow(d)-nrow(a),Events=sum(a$.e))
}
healthy<-do.call(rbind,healthy);healthy$FDR<-p.adjust(healthy$P,"BH");write.csv(healthy,file.path(out,"TableS20_baseline_healthy_corrected.csv"),row.names=FALSE)
early<-do.call(rbind,early);early$FDR<-p.adjust(early$P,"BH");write.csv(early,file.path(out,"TableS16_early_late_cause_specific_corrected.csv"),row.names=FALSE)
combined<-do.call(rbind,combined);combined$FDR<-ave(combined$P,combined$Table,FUN=function(x)p.adjust(x,"BH"))
for(t in c("S18","S19"))write.csv(combined[combined$Table==t,],file.path(out,paste0("Table",t,"_combined_phenotype_corrected.csv")),row.names=FALSE)
strata<-do.call(rbind,strata);strata$FDR<-ave(strata$P,strata$Model,FUN=function(x)p.adjust(x,"BH"))
write.csv(strata,file.path(out,"TableS17_group_HR_consistent_models.csv"),row.names=FALSE)
write.csv(do.call(rbind,km),file.path(out,"TableS17_14year_KM_risks_corrected.csv"),row.names=FALSE)
write.csv(do.call(rbind,flow),file.path(out,"Disease_specific_riskset_flow.csv"),row.names=FALSE)
rate<-list();counter<-0L
for(pop in c("NW","OB"))for(age in levels(d$age_group))for(cat in if(pop=="NW")c("NWMH","NWMO")else c("MHO","MUO"))for(g in levels(d$local_risk)){
 a<-d[d$age_group==age&d$category==cat&d$local_risk==g,];n<-nrow(a);ev<-sum(a$status_death);p<-if(n)ev/n else NA_real_;zz<-qnorm(.975)
 center<-(p+zz^2/(2*n))/(1+zz^2/n);half<-zz*sqrt(p*(1-p)/n+zz^2/(4*n^2))/(1+zz^2/n)
 counter<-counter+1;rate[[counter]]<-data.frame(Panel=if(pop=="NW")"S10C"else"S10E",Age_group=age,Phenotype=cat,Risk=g,N=n,Deaths=ev,Death_proportion=p,Lower=center-half,Upper=center+half,Person_years=sum(a$time_cox),Incidence_per1000PY=1000*ev/sum(a$time_cox))
}
write.csv(do.call(rbind,rate),file.path(out,"FigureS10CE_observed_death_proportions_corrected.csv"),row.names=FALSE)
write.csv(do.call(rbind,fitlog),file.path(out,"Cox_model_diagnostics.csv"),row.names=FALSE)
write.csv(do.call(rbind,phlog),file.path(out,"Cox_PH_diagnostics.csv"),row.names=FALSE)
saveRDS(list(data=d,map=map,models=fits),file.path(out,"Supplementary_association_models.rds"))
writeLines(c("All adjusted association models: linear Age + Sex + White/other-known ethnicity + smoking + alcohol + education. Unknown ethnicity is missing.",
 "Risk groups for S17/S18/S19: global MDAS INT <= -1, (-1,1], >1. S10C/E: z score within age-by-phenotype strata using the original frozen grouping.",
 "S16 primary estimate censors the other onset subtype at diagnosis, rather than excluding that future case. Threshold is the unrounded median incident onset age per disease in its baseline-free risk set; both subtypes share the same threshold.",
 "S17 KM estimates treat death as censoring; these are net disease risks, not competing-risk cumulative incidence.",
 "S10 death proportions have Wilson binomial 95%CI, not the previous Wald CI, and are not rates or standardized-horizon risks.",
 "S18/S19 unstable/zero-event contrasts are NA, never clamped to 0.1 or 20; remaining rows should be interpreted with sparsity and PH diagnostics.",
 "Analyses use outcome-specific risk sets."),file.path(out,"association_methods.txt"))
writeLines("Complete",file.path(out,"ASSOCIATIONS_COMPLETE.txt"));cat("ASSOCIATIONS_COMPLETE\n")
