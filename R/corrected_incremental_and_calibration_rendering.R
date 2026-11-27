Sys.setlocale("LC_ALL","English_United States.utf8")

root <- PROJECT_ROOT
run <- analysis_folder("cox_models")
if(!file.exists(file.path(run,"RUN_COMPLETE.txt"))) stop("Reanalysis not complete")
stage <- file.path(root,"survival_associations/new_figures")
dir.create(stage,recursive=TRUE,showWarnings=FALSE)
options(MDAS.mortality_source_dir=file.path(run,"01_longitudinal"),MDAS.figure_output_dir=stage)
run_analysis("mortality_performance_plot", environment())
inc <- read.csv(file.path(run,"01_longitudinal/OOF_incremental_performance.csv"))
order <- c("Mortality","CKD","Heart_failure","T2D","COPD","Stroke","MI","Dementia","Hypertension","Cancer")
labs <- c(Mortality="All-cause mortality",CKD="CKD",Heart_failure="Heart failure",T2D="T2D",COPD="COPD",Stroke="Stroke",MI="MI",Dementia="Dementia",Hypertension="Hypertension",Cancer="Cancer")
colors <- c(Mortality="#C96F7D",CKD="#806653",Heart_failure="#E36D75",T2D="#80C5B6",COPD="#8393B1",Stroke="#DF9C8D",MI="#516A8B",Dementia="#6EA79C",Hypertension="#5BADCA",Cancer="#D58E78")
text <- function(label,x,y,size=7,bold=FALSE,just="centre")grid.text(label,x=x,y=y,just=just,
 gp=gpar(fontfamily="Times New Roman",fontface=if(bold)"bold" else "plain",fontsize=size))
cairo_pdf(file.path(stage,"FigureS1_disease_panel_corrected.pdf"),width=595.276/72,height=(646.507-272)/72,family="Times New Roman")
grid.newpage();text("(C)",.012,.975,size=10,bold=TRUE,just="left")
grid.points(unit(.45,"npc"),unit(.865,"npc"),pch=16,size=unit(1.6,"mm"));text("+ MDAS",.47,.865,size=7,just="left")
grid.points(unit(.57,"npc"),unit(.865,"npc"),pch=17,size=unit(1.7,"mm"));text("+ Clean MDAS",.59,.865,size=7,just="left")
for(j in 1:3){
 metric<-c("AUC_tau","C_tau","Brier")[j]
 z<-inc[inc$Outcome%in%order & inc$Metric==metric,]
 stopifnot(nrow(z)==2*length(order))
 pushViewport(viewport(x=(j-.5)/3,y=.5,width=1/3,height=1))
 text(c("Increment in 10-year AUC","Additional C-index","Reduction in Brier score")[j],.57,.955,size=8.5,bold=TRUE)
 pushViewport(viewport(x=.65,y=.49,width=.64,height=.68,clip="off"))
 lower<-min(c(z$Lower,0));upper<-max(c(z$Upper,0));span<-upper-lower
 lim<-c(lower-.08*span,upper+.08*span);xx<-function(x)(x-lim[1])/diff(lim)
 grid.lines(rep(xx(0),2),c(0,1),gp=gpar(col="#AAB2B7",lty="dashed",lwd=1))
 grid.lines(c(0,1),c(0,0),gp=gpar(lwd=1.4))
 ticks<-pretty(lim,n=3);ticks<-ticks[ticks>=lim[1]&ticks<=lim[2]]
 for(i in seq_along(ticks)){
  xp<-xx(ticks[i]);grid.lines(c(xp,xp),c(0,-.02),gp=gpar(lwd=1))
  text(if(j==3)sprintf("%.4f",ticks[i])else sprintf("%.2f",ticks[i]),xp,-.06,size=6.5,bold=TRUE)
 }
 text(c("ΔAUC","ΔC-index","ΔBrier")[j],.5,-.12,size=7.5,bold=TRUE)
 ys<-seq(.95,.07,length.out=length(order))
 for(i in seq_along(order)){
  o<-order[i];y<-ys[i]
  grid.lines(c(0,1),c(y,y),gp=gpar(col="#E7E7E7",lty="dotted",lwd=.6))
  text(labs[[o]],-.055,y,size=6.7,bold=TRUE,just="right")
  for(m in c("Traditional_MDAS","Traditional_Clean")){
   r<-z[z$Outcome==o&z$Model==m,];stopifnot(nrow(r)==1)
   yy<-y+if(m=="Traditional_MDAS")-.014 else .014
   grid.lines(xx(c(r$Lower,r$Upper)),rep(yy,2),gp=gpar(col=colors[[o]],lwd=1.5))
   grid.points(xx(r$Delta),yy,pch=if(m=="Traditional_MDAS")16 else 17,
               size=unit(1.5,"mm"),gp=gpar(col=colors[[o]],fill=colors[[o]]))
  }
 }
 popViewport(2)
}
text("Disease-specific baseline cases excluded; follow-up censored at 30 November 2022.",.52,.008,size=6.3)
dev.off()

# Corrected calibration: four models on a common range within each outcome.
flow<-read.csv(file.path(run,"01_longitudinal/sample_flow.csv"))
for(o in flow$Outcome){
 cc<-lapply(c("Demographic","Traditional","Traditional_MDAS","Traditional_Clean"),function(m)
  read.csv(file.path(run,"01_longitudinal",paste0(o,"_",m,"_calibration.csv"))))
 maxval<-max(unlist(lapply(cc,function(x)c(x$Predicted,x$Upper))),na.rm=TRUE)
 upper<-max(.05,ceiling(maxval/.05)*.05)
 models<-c("Demographic","Traditional","Traditional_MDAS","Traditional_Clean")
 for(i in seq_along(models)){
  m<-models[i];cal<-cc[[i]]
  cairo_pdf(file.path(stage,paste0(o,"_",m,"_calibration_zoom.pdf")),width=5.5,height=5.5,family="Times New Roman")
  par(family="Times New Roman",font.axis=2,font.lab=2,mar=c(5,5,3,2),xaxs="i",yaxs="i",bty="n",las=1)
  plot(NA,xlim=c(0,upper),ylim=c(0,upper),axes=FALSE,asp=1,
   xlab=paste("Predicted 10-year",if(o=="Mortality")"mortality risk"else"net disease risk"),
   ylab=paste("Observed 10-year",if(o=="Mortality")"mortality risk"else"net disease risk"),main=gsub("_"," + ",m))
  abline(0,1,col="grey75",lty=2)
  co<-c("#87959D","#6F8FAF","#C96F7D","#CD9E83")[i]
  segments(cal$Predicted,cal$Lower,cal$Predicted,cal$Upper,col=co,lwd=1.3)
  points(cal$Predicted,cal$Observed,pch=21,col=co,bg="white",lwd=1.5)
  segments(c(0,0),c(0,0),c(upper,0),c(0,upper),lwd=1.8)
  at<-pretty(c(0,upper),n=5);at<-at[at>=0&at<=upper]
  for(side in 1:2){axis(side,at=at,labels=FALSE,lwd=0,lwd.ticks=1.5);for(v in at)mtext(format(v,trim=TRUE),side=side,at=v,line=.7,font=2)}
  dev.off()
 }
}
write.csv(inc,file.path(stage,"FigureS1_and_mortality_corrected_source_data.csv"),row.names=FALSE)
cat("Corrected figure components saved:",stage,"\n")
