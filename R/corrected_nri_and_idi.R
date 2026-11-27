Sys.setlocale("LC_ALL","English_United States.utf8")

root<-PROJECT_ROOT
original_nricens_risk<-getFromNamespace("get.risk.coxph","nricens")
run_analysis("reclassification_helpers", environment())
out<-file.path(OUTPUT_ROOT,"survival_associations");dir.create(out,showWarnings=FALSE)
run<-analysis_folder("cox_models")
d<-readRDS(file.path(run,"analytic_cohort.rds"));d<-d[,nzchar(names(d)),drop=FALSE]
old<-readRDS(file.path(analysis_folder("survival_associations"),"reference_scores.rds"))$cox_incremental
idx<-match(d$eid,old$eid);stopifnot(!anyNA(idx),!anyDuplicated(old$eid),max(abs(old$MDAS_v2_INT[idx]-d$MDAS_v2_INT))<1e-12)
scores<-c("score_clinical","score_protein","score_metabo")
for(v in scores){d[[v]]<-old[[v]][idx];stopifnot(all(is.finite(d[[v]])))}
map<-read.csv(file.path(run,"config/outcome_definitions.csv"))
B<-500L;results<-list();allwarnings<-list()
selected_comparator<-Sys.getenv("MDAS_NRI_COMPARATOR","")
comparators<-if(nzchar(selected_comparator))intersect(scores,selected_comparator)else scores
if(length(comparators)==0)stop("Invalid comparator selection")
start_outcome<-as.integer(Sys.getenv("MDAS_NRI_START_OUTCOME","1"))
end_outcome<-as.integer(Sys.getenv("MDAS_NRI_END_OUTCOME",as.character(nrow(map))))
for(j in seq.int(start_outcome,end_outcome)){
 o<-map[j,];a<-d
 if(!is.na(o$prevalent))a<-a[a[[o$prevalent]]==0,]
 a$.t<-a[[o$time]];a$.e<-a[[o$event]]
 # All three comparisons share exactly the same rows within an outcome.
 a<-a[complete.cases(a[,c("Age","Sex","MDAS_v2_INT",scores,".t",".e")])&a$.t>0,]
 a$Sex<-factor(a$Sex);stopifnot(nlevels(a$Sex)==2)
 for(v in comparators){
  key<-paste(o$Outcome,v,sep="_");check<-file.path(out,paste0("NRI_IDI_",key,".rds"))
  cat("START",key,"N",nrow(a),"events",sum(a$.e),"\n");flush.console()
  if(file.exists(check)){res<-readRDS(check);results[[key]]<-res$row;cat("Checkpoint reused\n");next}
  f0<-as.formula(paste("Surv(.t,.e)~Age+Sex+",v));f1<-Surv(.t,.e)~Age+Sex+MDAS_v2_INT
  warns<-character();capturewarn<-function(w){warns<<-c(warns,conditionMessage(w));invokeRestart("muffleWarning")}
  m0<-withCallingHandlers(coxph(f0,data=a,x=TRUE,y=TRUE),warning=capturewarn)
  m1<-withCallingHandlers(coxph(f1,data=a,x=TRUE,y=TRUE),warning=capturewarn)
  if(anyNA(coef(m0))||anyNA(coef(m1))||any(grepl("infinite|converg",warns,ignore.case=TRUE)))stop("Unstable original-comparator model ",key)
  set.seed(260509+j*10+match(v,scores))
  nri_cache<-file.path(out,paste0("NRI_BOOTSTRAP_",key,".rds"))
  if(file.exists(nri_cache)){
   nri<-readRDS(nri_cache);stopifnot(nrow(nri$bootstrapsample)==B)
  }else{
   nri<-withCallingHandlers(fast_nri_refit(m0,m1,t0=10,niter=B),warning=capturewarn)
   saveRDS(nri,nri_cache)
  }
  cat("NRI finished",key,"\n");flush.console()
  # Use the same model columns as Cox: numeric age, binary-sex contrast and frozen score.
  xx0<-model.matrix(m0)[,c("Age",grep("^Sex",colnames(model.matrix(m0)),value=TRUE),v),drop=FALSE]
  xx1<-model.matrix(m1)[,c("Age",grep("^Sex",colnames(model.matrix(m1)),value=TRUE),"MDAS_v2_INT"),drop=FALSE]
  set.seed(260522+j*10+match(v,scores))
  idi<-withCallingHandlers(IDI.INF(as.matrix(a[,c(".t",".e")]),unname(xx0),unname(xx1),t0=10,npert=B,seed1=260522+j*10+match(v,scores)),warning=capturewarn)
  # Keep package P exactly, but use a finite Monte Carlo correction for tabular P/FDR.
  rawp<-unname(idi$m1[4]);pmc<-min(1,2*(round(rawp*B/2)+1)/(B+1))
  row<-data.frame(Outcome=o$Outcome,Comparator=v,N=nrow(a),Events=sum(a$.e),Events_by10=sum(a$.e==1&a$.t<=10),NRI=unname(nri$nri[1,1]),NRI_Lower=unname(nri$nri[1,2]),NRI_Upper=unname(nri$nri[1,3]),IDI=unname(idi$m1[1]),IDI_Lower=unname(idi$m1[2]),IDI_Upper=unname(idi$m1[3]),IDI_P_package=rawp,IDI_P_MC=pmc,Resamples=B,Warnings=paste(unique(warns),collapse="; "))
  saveRDS(list(row=row,nri=nri,idi=idi,formulas=c(deparse(f0),deparse(f1))),check)
  results[[key]]<-row
  write.csv(do.call(rbind,results),file.path(out,paste0("TableS12_NRI_IDI_corrected_partial",if(nzchar(selected_comparator))paste0("_",selected_comparator)else"",".csv")),row.names=FALSE)
  cat("DONE",key,"NRI",row$NRI,"IDI",row$IDI,"\n");flush.console()
 }
}
if(nzchar(selected_comparator)){writeLines("Complete",file.path(out,paste0("NRI_IDI_",selected_comparator,"_COMPLETE.txt")));cat("COMPARATOR_COMPLETE",selected_comparator,"\n");quit(save="no")}
tab<-do.call(rbind,results);tab$IDI_FDR<-p.adjust(tab$IDI_P_MC,"BH")
write.csv(tab,file.path(out,"TableS12_NRI_IDI_corrected.csv"),row.names=FALSE)
writeLines(c("Original comparison preserved: Age + Sex + single-layer score versus Age + Sex + frozen MDAS INT. These are replacement/non-nested comparisons, not adding MDAS to a conventional model.",
 "Original single-layer scores recovered by eid from saved cox_incremental; none retrained. Outcome-specific baseline cases excluded. Mortality administratively censored at 2022-11-30.",
 "10-year category-free NRI: nricens KM estimator, updown='diff', cut=0, 500 paired subject bootstrap replicates, refitting Efron Cox models. Direct survival::coxph.fit risk-set implementation validated against unmodified nricens with identical random draws (mortality, T2D, stroke; maximum difference zero); completed original-package checkpoints are retained.",
 "10-year IDI: survIDINRI::IDI.INF, 500 perturbations. Package P retained in IDI_P_package; zero is not a literal zero probability. IDI_P_MC uses min(1,2*(k+1)/(B+1)) where k=round(package_P*B/2); BH FDR across 30 IDI tests uses IDI_P_MC.",
 "These original-comparator estimates use apparent fitted survival predictions. Resampling inference does not make them external or fully out-of-sample validation, and does not retrain the original omics scores.",
 "Disease risks treat competing death as censoring. Scores are frozen; any overlap with their original training cohort remains a limitation.",
 paste("R",getRversion(),"nricens",packageVersion("nricens"),"survIDINRI",packageVersion("survIDINRI"))),file.path(out,"NRI_IDI_methods_and_boundaries.txt"))
writeLines("Complete",file.path(out,"NRI_IDI_COMPLETE.txt"));cat("NRI_IDI_COMPLETE\n")
