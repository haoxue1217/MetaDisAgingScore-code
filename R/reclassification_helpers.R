# Same centered Efron/Breslow cumulative baseline hazard and approx interpolation
# used by nricens::get.risk.coxph, calculated from risk sets without reconstructing
# the full survfit object. No package files are edited.
fast_cox_risk<-function(mdl,t0){
 if(!is.null(mdl$weights)||ncol(mdl$y)!=2L||!mdl$method%in%c("efron","breslow"))return(original_nricens_risk(mdl,t0))
 tt<-as.numeric(mdl$y[,1]);ev<-as.numeric(mdl$y[,2]);r<-exp(mdl$linear.predictors)
 u<-sort(unique(tt));ix<-match(tt,u)
 total<-as.numeric(rowsum(r,ix,reorder=TRUE));eventrisk<-as.numeric(rowsum(r*ev,ix,reorder=TRUE))
 at_risk<-rev(cumsum(rev(total)));deaths<-tabulate(ix[ev==1],nbins=length(u))
 dh<-deaths/at_risk
 if(mdl$method=="efron")for(k in which(deaths>1L))dh[k]<-sum(1/(at_risk[k]-(seq_len(deaths[k])-1)/deaths[k]*eventrisk[k]))
 hazard<-cumsum(dh);h<-approx(u,hazard,t0)$y
 1-exp(-h*r)
}
fast_nri_refit<-function(m0,m1,t0=10,niter=500L){
 stopifnot(ncol(m0$y)==2,ncol(m1$y)==2,is.null(m0$weights),is.null(m1$weights),m0$method=="efron",m1$method=="efron")
 tt<-as.numeric(m0$y[,1]);ev<-as.numeric(m0$y[,2]);n<-length(tt)
 p0<-fast_cox_risk(m0,t0);p1<-fast_cox_risk(m1,t0)
 km<-getFromNamespace("nricens.km.main","nricens")
 point<-km(tt,ev,p1>p0,p0>p1,t0)
 boot<-matrix(NA_real_,niter,7)
 for(b in seq_len(niter)){
  f<-as.integer(runif(n,0,n))+1L;y<-m0$y[f,,drop=FALSE]
  fit<-function(x){z<-survival::coxph.fit(x[f,,drop=FALSE],y,strata=NULL,offset=NULL,init=NULL,control=survival::coxph.control(),method="efron",rownames=NULL);z$y<-y;z$method<-"efron";z}
  p0<-fast_cox_risk(fit(m0$x),t0);p1<-fast_cox_risk(fit(m1$x),t0)
  boot[b,]<-km(tt[f],ev[f],p1>p0,p0>p1,t0)
 }
 ci<-t(apply(boot,2,quantile,c(.025,.975),na.rm=TRUE,type=2))
 names<-c("NRI","NRI+","NRI-","Pr(Up|Case)","Pr(Down|Case)","Pr(Down|Ctrl)","Pr(Up|Ctrl)")
 tab<-data.frame(Estimate=point,Lower=ci[,1],Upper=ci[,2],row.names=names)
 list(nri=tab,bootstrapsample=boot,Implementation="Same nricens KM estimator and paired row bootstrap, direct survival::coxph.fit Efron refits; equivalence benchmark archived")
}
