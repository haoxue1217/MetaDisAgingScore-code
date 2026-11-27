# Cross-sectional chronological age regressed separately on each INT score.
Sys.setlocale('LC_ALL','English_United States.utf8')
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2)stop('Provide a verified cohort RDS and output directory')
out <- args[2]
dir.create(out,showWarnings=FALSE)
d <- readRDS(args[1])
stopifnot(!anyDuplicated(d$eid))
scores <- c(MDAS='MDAS_v2_INT',MDAS_clean='MDAS_clean_INT')
results <- fits <- curves <- list()
for(label in names(scores)) {
 v <- scores[[label]]; ix <- is.finite(d$Age)&is.finite(d[[v]])
 a <- data.frame(Age=d$Age[ix],Score=d[[v]][ix])
 f <- lm(Age~Score,data=a); sm<-summary(f); cc<-confint(f,'Score')
 rho<-cor.test(a$Age,a$Score,method='spearman',exact=FALSE)
 # Per-SD coefficient is separate from the original INT-unit coefficient.
 results[[label]] <- data.frame(Score=label,Input=v,N=nrow(a),Excluded=sum(!ix),
 Age_min=min(a$Age),Age_max=max(a$Age),Score_SD=sd(a$Score),
 Intercept=unname(coef(f)[1]),Beta_years_per_INT_unit=unname(coef(f)[2]),
 Lower=cc[1],Upper=cc[2],P=sm$coefficients['Score','Pr(>|t|)'],
 Minus_log10_P=-(log(2)+pt(abs(sm$coefficients['Score','t value']),df=f$df.residual,lower.tail=FALSE,log.p=TRUE))/log(10),
 R2=sm$r.squared,Adjusted_R2=sm$adj.r.squared,
 Beta_years_per_SD=unname(coef(f)[2])*sd(a$Score),
 Spearman_rho=unname(rho$estimate),Spearman_P=rho$p.value)
 xx<-seq(min(a$Score),max(a$Score),length.out=250)
 pr<-predict(f,newdata=data.frame(Score=xx),interval='confidence')
 curves[[label]]<-data.frame(Score_name=label,Score=xx,pr)
 fits[[label]]<-list(data=a,fit=f)
}
res<-do.call(rbind,results);rownames(res)<-NULL
res$P_BH<-p.adjust(res$P,method='BH')
res$P_display<-ifelse(res$P<1e-300,'<1e-300',format(res$P,scientific=TRUE))
# Numeric zero denotes floating-point underflow, not an exact probability of zero.
res$P[res$P==0]<-NA_real_;res$P_BH[res$P_BH==0]<-NA_real_
write.csv(res,file.path(out,'Age_on_scores_linear_regression.csv'),row.names=FALSE)
write.csv(do.call(rbind,curves),file.path(out,'Age_regression_curve_95CI.csv'),row.names=FALSE)
draw<-function(){
 par(mfrow=c(1,2),mar=c(4.6,4.5,3.2,.9),mgp=c(2.7,.7,0),las=1,cex=.9)
 for(k in seq_along(scores)) {
  label<-names(scores)[k];a<-fits[[label]]$data;z<-curves[[label]];r<-res[k,]
  plot(a$Score,a$Age,pch=16,cex=.28,col=adjustcolor('#6F8FAF',alpha.f=.12),
       xlab=if(k==1)'MDAS (INT)' else 'MDAS clean (INT)',ylab='Chronological age (years)',
       ylim=c(35,79),axes=FALSE)
  polygon(c(z$Score,rev(z$Score)),c(z$lwr,rev(z$upr)),border=NA,col=adjustcolor('#C96F7D',alpha.f=.25))
  lines(z$Score,z$fit,col='#C96F7D',lwd=2)
  axis(1);axis(2,at=seq(40,70,10));box(bty='l')
  title(paste0(LETTERS[k], '  Age versus ',if(k==1)'MDAS' else 'MDAS clean'),cex.main=1.05)
  ptxt<-if(r$P_display=='<1e-300')'P < 1e-300' else paste0('P = ',r$P_display)
  legend('topleft',legend=c(sprintf('Beta = %.2f years per INT unit (95%% CI %.2f to %.2f)',r$Beta_years_per_INT_unit,r$Lower,r$Upper),
     sprintf('R-squared = %.3f; %s; n = %s',r$R2,ptxt,format(r$N,big.mark=','))),
     bty='n',cex=.72)
 }
}
cairo_pdf(file.path(out,'Chronological_age_linear_regression.pdf'),width=10,height=4.8,family='Times New Roman');draw();dev.off()
png(file.path(out,'Chronological_age_linear_regression.png'),width=10,height=4.8,units='in',res=300,type='cairo',family='Times New Roman');draw();dev.off()
tiff(file.path(out,'Chronological_age_linear_regression.tiff'),width=10,height=4.8,units='in',res=600,type='cairo',compression='lzw',family='Times New Roman');draw();dev.off()
writeLines(c('Chronological age (years) was regressed separately on MDAS and MDAS_clean using unadjusted ordinary least squares.',
 'Scores used the existing inverse-normal-transformed (INT) values. Slopes are years per one INT unit.',
 'Bands are model-based 95% confidence intervals for the mean, not individual prediction intervals.',
 'Only non-finite age/score values excluded; counts reported. All participants plotted, with transparency.',
 'The age regressions estimate cross-sectional associations in the study cohort.',
 'Original figure reports Spearman correlations and uses a 3-df natural-spline curve with score as Y and age as X.',
 'This additional figure reverses the regression outcome and uses a linear fit. It does not duplicate the original regression.',
 'R-squared is descriptive in-sample fit, not held-out age-prediction performance.'),file.path(out,'Methods_and_legend.txt'))
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
print(res)
