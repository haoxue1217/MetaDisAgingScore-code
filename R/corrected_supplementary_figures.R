Sys.setlocale("LC_ALL","English_United States.utf8")
root<-analysis_folder("survival_associations")
out<-file.path(OUTPUT_ROOT,"figures");dir.create(out,recursive=TRUE,showWarnings=FALSE)
rd<-function(n)read.csv(file.path(root,n),stringsAsFactors=FALSE)
labs<-c(Mortality="All-cause mortality",Heart_failure="Heart failure",MI="Myocardial infarction",Hypertension="Hypertension",T2D="Type 2 diabetes",Stroke="Stroke/TIA",COPD="COPD",Dementia="Dementia",Cancer="Cancer",CKD="CKD/kidney failure")
ord<-names(labs)
openpdf<-function(n,w=8.27,h=6){cairo_pdf(file.path(out,paste0(n,".pdf")),width=w,height=h,family="Times New Roman");par(family="Times New Roman",font.axis=2,font.lab=2,las=1,bty="n",xaxs="i",yaxs="i")}
ax<-function(side,at,labels=format(at,trim=TRUE),line=.6){axis(side,at=at,labels=FALSE,lwd=0,lwd.ticks=1.4);for(i in seq_along(at))mtext(labels[i],side=side,at=at[i],line=line,font=2,cex=.85)}
rate<-rd("FigureS10CE_observed_death_proportions_corrected.csv")
for(panel in c("S10C","S10E")){
 x<-rate[rate$Panel==panel,];cats<-unique(x$Phenotype);ages<-unique(x$Age_group)
 openpdf(paste0("Figure",panel,"_mortality_corrected"),9,4.6)
 par(mfrow=c(1,3),mar=c(4.5,4.6,3.5,.7),oma=c(1.6,0,1.1,0))
 ymax<-max(x$Upper)*1.35
 for(age in ages){
  z<-x[x$Age_group==age,];plot(NA,xlim=c(.3,6.7),ylim=c(0,ymax),axes=FALSE,xlab="MDAS stratum",ylab=if(age==ages[1])"Observed death proportion"else"",main=age,cex.main=1.05)
  for(g in 1:3)for(k in 1:2){
   a<-z[z$Risk==c("Low","Medium","High")[g]&z$Phenotype==cats[k],];xp<-2*g-.5+(k-1)*.68
   co<-if(panel=="S10C")c("#DCC572","#D78283")[k]else c("#8EA5C5","#D99C78")[k]
   rect(xp-.29,0,xp+.29,a$Death_proportion,col=co,border="white")
   segments(xp,a$Lower,xp,a$Upper,lwd=1.2);segments(xp-.1,a$Upper,xp+.1,a$Upper,lwd=1.2);segments(xp-.1,a$Lower,xp+.1,a$Lower,lwd=1.2)
   text(xp,a$Upper+ymax*.03,sprintf("%.1f%%",100*a$Death_proportion),cex=.7,font=2)
  }
  segments(.3,0,6.7,0,lwd=1.7);segments(.3,0,.3,ymax,lwd=1.7)
  ax(1,c(1.84,3.84,5.84),c("Low","Medium","High"));at<-pretty(c(0,ymax),4);at<-at[at>=0&at<=ymax];ax(2,at,paste0(round(at*100),"%"))
  legend("topleft",legend=cats,fill=if(panel=="S10C")c("#DCC572","#D78283")else c("#8EA5C5","#D99C78"),bty="n",cex=.75)
 }
 mtext("Wilson 95% CI; follow-up through 30 November 2022. Strata standardized within age-by-phenotype groups.",side=1,outer=TRUE,line=.1,cex=.7)
 dev.off()
}
forest<-function(z,filename,title,col="#7394AD",xlab="Hazard ratio (95% CI)"){
 z<-z[order(match(z$Outcome,ord)),];n<-nrow(z)
 openpdf(filename,8.27,max(4.5,n*.42+1.5));par(mar=c(4.4,11,3.5,10),xpd=NA)
 limits<-range(c(1,z$Lower,z$Upper),na.rm=TRUE);limits<-c(max(.1,limits[1]*.9),limits[2]*1.1)
 plot(NA,xlim=log(limits),ylim=c(.4,n+.8),axes=FALSE,xlab=xlab,ylab="",main=title)
 segments(0,.4,0,n+.8,lty=2,col="grey70")
 for(i in 1:n){y<-n+1-i;segments(log(z$Lower[i]),y,log(z$Upper[i]),y,col=col,lwd=1.8);points(log(z$HR[i]),y,pch=16,col=col,cex=1.1);text(log(limits[1])-.05,y,labs[z$Outcome[i]],adj=1,cex=.92,font=2);text(log(limits[2])+.06,y,sprintf("%.2f (%.2f-%.2f)",z$HR[i],z$Lower[i],z$Upper[i]),adj=0,cex=.86)}
 ticks<-c(.5,.75,1,1.25,1.5,2,3,4,5);ticks<-ticks[ticks>=limits[1]&ticks<=limits[2]];ax(1,log(ticks),ticks);segments(log(limits[1]),.4,log(limits[2]),.4,lwd=1.7)
 mtext("Linear age and demographic covariates; grouped ethnicity. HR per unit of MDAS INT.",side=3,line=.2,cex=.75)
 dev.off()
}
forest(rd("TableS20_baseline_healthy_corrected.csv"),"FigureS11A_baseline_healthy_corrected","Baseline-healthy subgroup")
z<-rd("TableS16_early_late_cause_specific_corrected.csv")
openpdf("Figure4G_early_late_corrected",8.27,6.5);par(mar=c(4.8,10,4,2),xpd=NA)
plot(NA,xlim=c(.8,max(z$Upper)*1.08),ylim=c(.5,9.6),axes=FALSE,xlab="Hazard ratio per unit of MDAS INT (95% CI)",ylab="",main="Early- and late-onset disease associations")
segments(1,.5,1,9.6,col="grey70",lty=2)
for(i in 1:9){o<-ord[-1][i];for(k in 1:2){a<-z[z$Outcome==o&z$Onset_type==c("Early_onset","Late_onset")[k],];y<-10-i+c(.12,-.12)[k];co<-c("#CB7C77","#7394AD")[k];segments(a$Lower,y,a$Upper,y,lwd=1.8,col=co);points(a$HR,y,pch=c(16,17)[k],col=co)};text(.78,10-i,labs[o],adj=1,font=2,cex=.85)}
at<-pretty(c(.8,max(z$Upper)*1.08));at<-at[at>=.8&at<=max(z$Upper)*1.08];ax(1,at);segments(.8,.5,max(z$Upper)*1.08,.5,lwd=1.7)
legend("topright",c("Early onset","Late onset"),col=c("#CB7C77","#7394AD"),pch=c(16,17),bty="n",cex=.85)
mtext("Disease-specific median incident onset age; other onset subtype censored at diagnosis.",side=3,line=.25,cex=.75);dev.off()
for(tab in c("S18","S19")){
 z<-rd(paste0("Table",tab,"_combined_phenotype_corrected.csv"));groups<-unique(z$Group)
 openpdf(paste0("FigureS10",if(tab=="S18")"D"else"F","_combined_phenotype_corrected"),9.5,8.5)
 par(mfrow=c(3,3),mar=c(2.7,7,2.4,.7),oma=c(3,0,1,0),xpd=NA)
 for(o in ord[-1]){
  a<-z[z$Outcome==o,];lims<-c(.1,50)
  plot(NA,xlim=log(lims),ylim=c(.5,5.7),axes=FALSE,xlab="",ylab="",main=labs[o],cex.main=1)
  segments(0,.5,0,5.7,col="grey75",lty=2)
  for(i in 1:5){b<-a[a$Group==groups[i],];y<-6-i;text(log(.095),y,gsub("_"," ",groups[i]),adj=1,cex=.7,font=2)
   if(is.na(b$HR)){text(log(1),y,"Not estimable",cex=.7,col="grey35");next}
   segments(log(max(lims[1],b$Lower)),y,log(min(lims[2],b$Upper)),y,col="#7394AD",lwd=1.5)
   points(log(min(max(lims[1],b$HR),lims[2])),y,col="#7394AD",pch=16,cex=.9)
   if(b$Upper>lims[2])arrows(log(35),y,log(50),y,length=.05,col="#7394AD")
   if(b$Lower<lims[1])arrows(log(.15),y,log(.1),y,length=.05,col="#7394AD")
  }
  ax(1,log(c(.1,1,10,50)),c("0.1","1","10","50"));segments(log(.1),.5,log(50),.5,lwd=1.6)
 }
 mtext("Hazard ratio (95% CI), log scale",side=1,outer=TRUE,line=.2,cex=.8,font=2)
 mtext(paste("Reference:",unique(z$Reference),"; estimates are not numerically capped. Arrows indicate intervals beyond the plotting range."),side=1,outer=TRUE,line=1.5,cex=.7)
 dev.off()
}
# Compact replacement panel for 4J, with consistent unadjusted contrasts and absolute net risks.
r<-rd("TableS17_14year_KM_risks_corrected.csv");h<-rd("TableS17_group_HR_consistent_models.csv");h<-h[h$Model=="Unadjusted",]
openpdf("Figure4J_risks_and_HR_corrected",10,5.6);par(mar=c(1,1,2.8,1))
plot.new();plot.window(xlim=c(0,1),ylim=c(0,1));title("14-year net disease risk and MDAS-stratum hazard ratios",cex.main=1.05)
xs<-c(.01,.27,.38,.49,.64,.80,.95)
heads<-c("Outcome","Low","Medium","High","Medium / Low","High / Low","High / Medium")
for(k in 1:7)text(xs[k],.94,heads[k],adj=if(k==1)0 else .5,font=2,cex=.8)
for(i in 1:9){o<-ord[-1][i];y<-.88-(i-1)*.085;text(xs[1],y,labs[o],adj=0,font=2,cex=.8)
 for(k in 1:3){a<-r[r$Outcome==o&r$Group==c("Low","Medium","High")[k],];text(xs[k+1],y,sprintf("%.2f%%",100*a$Risk14),cex=.8)}
 for(k in 1:3){a<-h[h$Outcome==o&h$Comparison==c("Medium_vs_Low","High_vs_Low","High_vs_Medium")[k],];text(xs[k+4],y,sprintf("%.2f\n(%.2f-%.2f)",a$HR,a$Lower,a$Upper),cex=.67)}
}
text(.01,.04,"KM estimates censor competing deaths; all three HR contrasts use the same unadjusted Cox model per disease.",adj=0,cex=.7);dev.off()
f<-file.path(root,"TableS12_NRI_IDI_corrected.csv")
if(file.exists(f)){
 z<-rd("TableS12_NRI_IDI_corrected.csv")
 for(metric in c("NRI","IDI")){
  openpdf(paste0("FigureS8",if(metric=="NRI")"B"else"C","_",metric,"_corrected"),8.27,7)
  par(mar=c(4.8,10,4,2));lo<-paste0(metric,"_Lower");hi<-paste0(metric,"_Upper");rng<-range(c(0,z[[lo]],z[[hi]]));span<-diff(rng);rng<-rng+c(-1,1)*span*.06
  plot(NA,xlim=rng,ylim=c(.5,10.8),axes=FALSE,xlab=paste0("10-year ",metric," (95% CI)"),ylab="",main=paste("MDAS versus single-layer scores:",metric));abline(v=0,lty=2,col="grey70")
  for(i in 1:10){o<-ord[i];for(k in 1:3){a<-z[z$Outcome==o&z$Comparator==c("score_clinical","score_protein","score_metabo")[k],];y<-11-i+c(.2,0,-.2)[k];co<-c("#7394AD","#84AA99","#C1878F")[k];segments(a[[lo]],y,a[[hi]],y,col=co,lwd=1.5);points(a[[metric]],y,pch=c(16,17,15)[k],col=co,cex=.85)};text(rng[1]-.015*span,11-i,labs[o],adj=1,font=2,cex=.85,xpd=NA)}
  at<-pretty(rng,5);at<-at[at>=rng[1]&at<=rng[2]];ax(1,at);segments(rng[1],.5,rng[2],.5,lwd=1.7)
  legend("top",legend=c("vs Clinical","vs Protein","vs Metabolic"),col=c("#7394AD","#84AA99","#C1878F"),pch=c(16,17,15),bty="n",cex=.75,horiz=TRUE)
  mtext("Age + sex + single-layer score versus age + sex + MDAS; apparent fitted survival predictions.",side=3,line=.25,cex=.72);dev.off()
 }
}
cat("Plots complete\n")
