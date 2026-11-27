# Run: Rscript 02_figures.R results
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1)stop("Provide the analysis results directory")
out <- args[1]
outcomes <- c('Mortality','CKD','Heart_failure','T2D','COPD','Stroke','MI','Dementia','Hypertension','Cancer')
labels <- c('All-cause mortality','CKD','Heart failure','T2D','COPD','Stroke','MI','Dementia','Hypertension','Cancer')
models <- list(Six_factor=NULL,Six_factor_MDAS=NULL,Six_factor_Clean=NULL)
# Quantitative forest plots; points are estimates and lines are 95% confidence intervals.
p <- read.csv(file.path(out,'Six_factor_performance_95CI.csv'))
d <- read.csv(file.path(out,'Six_factor_incremental_95CI.csv'))
cols <- c('#E69F00','#C96F7D','#6F8FAF')
export_plot <- function(name,w,h,fun) {
  cairo_pdf(file.path(out,paste0(name,'.pdf')),width=w,height=h,family='Times New Roman'); fun(); dev.off()
  png(file.path(out,paste0(name,'.png')),width=w,height=h,units='in',res=300,type='cairo',family='Times New Roman');fun();dev.off()
  tiff(file.path(out,paste0(name,'.tiff')),width=w,height=h,units='in',res=600,compression='lzw',type='cairo',family='Times New Roman');fun();dev.off()
}
base_auc <- p[p$Model=='Six_factor'&p$Metric=='AUC_tau',]
base_auc <- base_auc[match(outcomes,base_auc$Outcome),]
write.csv(base_auc,file.path(out,'Six_factor_only_10y_AUC_95CI.csv'),row.names=FALSE)
export_plot('Six_factor_only_10y_AUC',7.4,5.7,function(){
 par(mar=c(4.3,9,3.5,1),mgp=c(2.5,.6,0),las=1,cex=.85)
 y<-10:1
 plot(NA,xlim=c(.45,1.14),ylim=c(.5,10.8),axes=FALSE,xlab='10-year AUC',ylab='')
 abline(v=.5,lty=2,col='grey75');abline(h=y,col='grey94')
 segments(base_auc$Lower,y,base_auc$Upper,y,col=cols[1],lwd=2)
 points(base_auc$Estimate,y,pch=16,col=cols[1],cex=1.2)
 axis(1,at=seq(.5,1,.1));axis(2,at=y,labels=labels,tick=FALSE)
 text(1.01,y,sprintf('%.3f (%.3f–%.3f)',base_auc$Estimate,base_auc$Lower,base_auc$Upper),adj=0,cex=.76)
 mtext('AUC (95% CI)',side=3,at=1.065,line=.2,cex=.8)
 title('Six-factor metabolic model',line=2,cex.main=1.1)
 mtext('BMI, SBP, DBP, HDL-C, triglycerides and glucose',side=3,line=.8,cex=.8)
})
export_plot('Six_factor_incremental_triptych',12,6.2,function(){
 par(mfrow=c(1,3),mar=c(4.5,8,3.7,.7),mgp=c(2.5,.6,0),las=1,cex=.77)
 for(q in c('AUC_tau','C_tau','Brier')) {
   dd<-d[d$Metric==q,]; rr<-range(c(0,dd$Lower,dd$Upper));pad<-diff(rr)*.14
   plot(NA,xlim=rr+c(-pad,pad),ylim=c(.5,11.1),axes=FALSE,xlab=switch(q,AUC_tau='Delta AUC',C_tau='Delta C-index',Brier='Delta Brier'),ylab='')
   abline(v=0,lty=2,col='grey70');abline(h=10:1,col='grey94')
   for(m in c('Six_factor_MDAS','Six_factor_Clean')) {
     # Explicitly match within the selected model.
     z<-dd[dd$Model==m,];z<-z[match(outcomes,z$Outcome),]
     y<-10:1+if(m=='Six_factor_MDAS')-.12 else .12;cl<-if(m=='Six_factor_MDAS')cols[2] else cols[3]
     segments(z$Lower,y,z$Upper,y,col=cl,lwd=2);points(z$Delta,y,pch=if(m=='Six_factor_MDAS')16 else 17,col=cl,cex=1.05)
   }
   axis(1);axis(2,at=10:1,labels=labels,tick=FALSE)
   title(switch(q,AUC_tau='Increment in 10-year AUC',C_tau='Increment in restricted C-index',Brier='Change in 10-year Brier score'),cex.main=.95,line=2.3)
   mtext(if(q=='Brier')'Lower is better' else 'Higher is better',side=3,line=1,cex=.8)
   legend('top',legend=c('+ MDAS','+ Clean MDAS'),col=cols[2:3],pch=c(16,17),bty='n',horiz=TRUE,cex=.8)
 }
})
export_plot('Three_models_10y_AUC',8,6,function(){
 par(mar=c(4.4,9,3.5,1),mgp=c(2.5,.6,0),las=1,cex=.85)
 z<-p[p$Metric=='AUC_tau',]; rr<-range(c(.5,z$Lower,z$Upper))
 plot(NA,xlim=rr+c(-.02,.02),ylim=c(.4,11.3),axes=FALSE,xlab='10-year AUC',ylab='')
 abline(v=.5,lty=2,col='grey75');abline(h=10:1,col='grey94')
 for(k in 1:3){a<-z[z$Model==names(models)[k],];a<-a[match(outcomes,a$Outcome),];y<-10:1+c(.2,0,-.2)[k]
 segments(a$Lower,y,a$Upper,y,col=cols[k],lwd=1.7);points(a$Estimate,y,col=cols[k],pch=c(15,16,17)[k])}
 axis(1);axis(2,at=10:1,labels=labels,tick=FALSE)
 title('10-year discrimination across outcomes',line=1.8,cex.main=1.1)
 legend('top',legend=c('Six factors','+ MDAS','+ Clean MDAS'),col=cols,pch=c(15,16,17),bty='n',horiz=TRUE,cex=.82)
})
