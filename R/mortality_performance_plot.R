Sys.setlocale("LC_ALL","English_United States.utf8")

source_dir <- getOption("MDAS.mortality_source_dir", file.path(PROJECT_ROOT, "reference_models/01_longitudinal"))
out <- getOption("MDAS.figure_output_dir", file.path(PROJECT_ROOT, "figures"))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
p <- read.csv(file.path(source_dir,"OOF_performance.csv"))
ci <- read.csv(file.path(source_dir,"OOF_performance_CI.csv"))
inc <- read.csv(file.path(source_dir,"OOF_incremental_performance.csv"))
p <- p[p$Outcome=="Mortality",];ci<-ci[ci$Outcome=="Mortality",];inc<-inc[inc$Outcome=="Mortality",]
models <- c("Traditional","Traditional_MDAS","Traditional_Clean")
cols <- c(Traditional="#87959D",Traditional_MDAS="#C96F7D",Traditional_Clean="#6F8FAF")
A <- p[match(models,p$Model),c("Model","AUC_tau")]
names(A)[2]<-"Estimate"
cc<-ci[ci$Metric=="AUC_tau",];cc<-cc[match(models,cc$Model),]
A$Lower<-cc$Lower;A$Upper<-cc$Upper
A$Label<-c("Conventional","+ MDAS","+ Clean")
get_delta <- function(metric) {
  x<-inc[inc$Metric==metric,]
  x<-x[match(models[-1],x$Model),]
  names(x)[names(x)=="Delta"]<-"Estimate"
  x$Label<-c("MDAS","Clean")
  x
}
B<-get_delta("AUC_tau");C1<-get_delta("C_tau");C2<-get_delta("Brier")
for (x in list(A,B,C1,C2)) stopifnot(all(is.finite(x$Estimate)),all(x$Lower<=x$Estimate),all(x$Estimate<=x$Upper))
stopifnot(all(file.exists(file.path(Sys.getenv("WINDIR",Sys.getenv("MDAS_WINDOWS_DIR")),"Fonts",c("times.ttf","timesbd.ttf")))),capabilities("cairo"))
if("showtext" %in% loadedNamespaces()) showtext::showtext_auto(FALSE)
txt<-function(label,x,y,size=9,bold=FALSE,just="centre",colour="#202020",name=NULL) {
  grid.text(label,x=x,y=y,just=just,name=name,
            gp=gpar(fontfamily="Times New Roman",fontface=if(bold)"bold" else "plain",fontsize=size,col=colour))
}
forest<-function(dat,xlim,ticks,tick_labels,y=.52,height=.60,digits=4,axis_label,small=FALSE) {
  pushViewport(viewport(x=.65,y=y,width=.62,height=height,clip="off"))
  xx<-function(x)(x-xlim[1])/diff(xlim)
  ys<-if(nrow(dat)==3)c(.79,.50,.21) else c(.72,.29)
  if(xlim[1]<0 && xlim[2]>0) grid.lines(rep(xx(0),2),c(0,1),gp=gpar(col="#B9C1C5",lty="dashed",lwd=1))
  grid.lines(c(0,1),c(0,0),gp=gpar(col="#202020",lwd=1.8))
  for(i in seq_along(ticks)) {
    vx<-xx(ticks[i])
    grid.lines(c(vx,vx),c(0,-.035),gp=gpar(lwd=1.4))
    txt(tick_labels[i],vx,-.105,size=if(small)7 else 8,bold=TRUE,
        name=paste0("tick_",axis_label,"_",i))
  }
  txt(axis_label,.5,if(small)-.30 else -.22,size=8.5,bold=TRUE)
  for(i in seq_len(nrow(dat))) {
    co<-cols[[dat$Model[i]]];yi<-ys[i]
    grid.lines(xx(c(dat$Lower[i],dat$Upper[i])),c(yi,yi),gp=gpar(col=co,lwd=2))
    grid.points(xx(dat$Estimate[i]),yi,pch=21,size=unit(2.5,"mm"),gp=gpar(col=co,fill=co))
    txt(dat$Label[i],-.075,yi,size=if(small)7.7 else 8.5,bold=TRUE,just="right")
    label<-sprintf(paste0("%.",digits,"f (%.",digits,"f, %.",digits,"f)"),dat$Estimate[i],dat$Lower[i],dat$Upper[i])
    txt(label,.5,yi+if(small).19 else .105,size=if(small)6.7 else 7.7)
  }
  popViewport()
}
file <- file.path(out,"Mortality_incremental_prediction_triptych.pdf")
cairo_pdf(file,width=8.27,height=4.6,family="Times New Roman")
grid.newpage()
for(i in 1:3) {
  pushViewport(viewport(x=(i-.5)/3,y=.53,width=1/3,height=.87))
  txt(LETTERS[i],.035,.98,size=13,bold=TRUE,just="left")
  txt(c("10-year mortality AUC","Increment in 10-year AUC","Additional performance")[i],.55,.98,size=10,bold=TRUE)
  if(i==1) {
    txt("Estimate (95% CI)",.60,.91,size=8)
    forest(A,c(.73,.79),c(.73,.75,.77,.79),c("0.73","0.75","0.77","0.79"),
           y=.53,height=.65,digits=3,axis_label="10-year AUC")
  }
  if(i==2) {
    txt("Versus conventional risk factors",.60,.91,size=8)
    forest(B,c(-.005,.035),c(0,.01,.02,.03),c("0.00","0.01","0.02","0.03"),
           y=.53,height=.65,axis_label="ΔAUC (higher is better)")
  }
  if(i==3) {
    txt("ΔC-index: higher is better",.62,.91,size=8.5,bold=TRUE)
    forest(C1,c(-.005,.035),c(0,.01,.02,.03),c("0.00","0.01","0.02","0.03"),
           y=.715,height=.25,axis_label="ΔC-index",small=TRUE)
    txt("ΔBrier: lower is better",.62,.46,size=8.5,bold=TRUE)
    forest(C2,c(-.0025,.0005),c(-.002,-.001,0),c("-0.002","-0.001","0.000"),
           y=.265,height=.25,axis_label="ΔBrier score",small=TRUE)
  }
  popViewport()
}
txt("5-fold out-of-fold prediction; paired bootstrap, 500 resamples. Δ = augmented model minus conventional model.",
    .5,.025,size=7.5)
dev.off()
write.csv(rbind(data.frame(Panel="A",Metric="AUC_tau",A),
                data.frame(Panel="B",Metric="AUC_tau",B[,c("Model","Estimate","Lower","Upper","Label")]),
                data.frame(Panel="C_top",Metric="C_tau",C1[,c("Model","Estimate","Lower","Upper","Label")]),
                data.frame(Panel="C_bottom",Metric="Brier",C2[,c("Model","Estimate","Lower","Upper","Label")])),
          file.path(out,"Mortality_incremental_prediction_triptych_data.csv"),row.names=FALSE)
writeLines(c(
 "Figure legend: Internal incremental prediction of 10-year all-cause mortality.",
 "A, AUC for conventional risk factors alone and with MDAS or MDAS_clean.",
 "B, change in AUC relative to conventional risk factors.",
 "C, changes in the 10-year-restricted Harrell C-index (top) and Brier score (bottom), on separate axes.",
 "Points are estimates; horizontal lines are 95% paired-bootstrap percentile intervals (500 resamples).",
 "Five-fold out-of-fold Cox predictions; sample counts are in the corresponding sample_flow.csv.",
 "The same resampled participants were used across models. Bootstrap intervals condition on fitted OOF predictions.",
 "Conventional model: age spline, sex, grouped self-reported ethnic background, education, smoking, alcohol, BMI, SBP, DBP, HDL, TG and glucose.",
 "MDAS_clean is labelled Clean for space. Δ>0 favours augmented models for AUC/C; Δ<0 favours them for Brier.",
 "These results describe internal performance for the constructed scores."
),file.path(out,"Mortality_incremental_prediction_triptych_legend.txt"))
cat(file,"\n")
