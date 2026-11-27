Sys.setlocale("LC_ALL", "English_United States.utf8")

root <- file.path(PROJECT_ROOT, "omics_validation")
make_plots <- function(folder, label) {
  r <- read.csv(file.path(folder,"All_repeat_model_results.csv"))
  d <- read.csv(file.path(folder,"All_repeat_paired_differences.csv"))
  s <- read.csv(file.path(folder,"Repeated_AUC_summary.csv"))
  z <- read.csv(file.path(folder,"Repeated_difference_summary.csv"))
  pr <- read.csv(file.path(folder,"All_repeat_pairwise_AUC.csv"))
  stopifnot(length(unique(r$Seed)) == 10, all(table(r$Model) == 10))
  levels <- c("Clinical","Protein","Metabolic","Clinical_Protein","Clinical_Metabolic","Protein_Metabolic","Full")
  labs <- c("Clinical","Protein","Metabolic","Clinical + Protein","Clinical + Metabolic","Protein + Metabolic","Full")
  r$Y <- match(r$Model,rev(levels));s$Y <- match(s$Model,rev(levels))
  r$Offset <- (match(r$Seed,sort(unique(r$Seed)))-5.5)*.035
  r$Yj <- r$Y+r$Offset
  s$Colour <- ifelse(s$Model=="Full","#C56D7D","#7897B0")
  theme_pub <- theme_classic(base_size=9,base_family="Times New Roman") +
    theme(plot.title=element_text(face="bold",size=10),axis.title=element_text(size=9),
          legend.position="none",plot.margin=margin(10,12,10,10))
  a <- ggplot() +
    geom_point(data=r,aes(HandTill_AUC,Yj),shape=16,size=1.3,colour="#A6ADB2",alpha=.65) +
    geom_segment(data=s,aes(x=Mean_AUC-SD_AUC,xend=Mean_AUC+SD_AUC,y=Y,yend=Y),linewidth=.8,colour=s$Colour) +
    geom_point(data=s,aes(Mean_AUC,Y),shape=21,size=3,fill=s$Colour,colour=s$Colour) +
    scale_y_continuous(breaks=seq_along(levels),labels=rev(labs),expand=expansion(add=.5)) +
    theme_pub + labs(x="Hand–Till multiclass AUC",y=NULL,title="A  Repeated model comparisons")
  keep <- c("Full minus Clinical_Metabolic","Full minus Clinical_Protein","Full minus Protein_Metabolic")
  dlabs <- c("Add Protein to Clinical + Metabolic","Add Metabolic to Clinical + Protein","Add Clinical to Protein + Metabolic")
  d<-d[d$Comparison%in%keep,];z<-z[z$Comparison%in%keep,]
  d$Y<-match(d$Comparison,rev(keep));z$Y<-match(z$Comparison,rev(keep))
  d$Yj<-d$Y+(match(d$Seed,sort(unique(d$Seed)))-5.5)*.035
  b<-ggplot()+geom_vline(xintercept=0,linetype="dashed",colour="#9EA8AF",linewidth=.45)+
    geom_point(data=d,aes(Delta_AUC,Yj),colour="#A6ADB2",size=1.3,alpha=.65)+
    geom_segment(data=z,aes(x=Mean_delta-SD_delta,xend=Mean_delta+SD_delta,y=Y,yend=Y),colour="#C56D7D",linewidth=.8)+
    geom_point(data=z,aes(Mean_delta,Y),colour="#C56D7D",size=3)+
    scale_y_continuous(breaks=1:3,labels=rev(dlabs),expand=expansion(add=.6))+
    theme_pub+labs(x="Difference in multiclass AUC",y=NULL,title="B  Conditional feature-block contributions")
  fig<-a+b+plot_layout(widths=c(1,1.35))+plot_annotation(
    title=label,caption="Ten fixed participant-level splits. Small points: individual splits; large points and bars: mean ± SD. These bars are not 95% confidence intervals.",
    theme=theme(plot.title=element_text(family="Times New Roman",face="bold",size=11),plot.caption=element_text(family="Times New Roman",size=8)))
  save_fig<-function(p,name,w,h){
    cairo_pdf(file.path(folder,paste0(name,".pdf")),width=w,height=h,family="Times New Roman");print(p);dev.off()
    svglite::svglite(file.path(folder,paste0(name,".svg")),width=w,height=h);print(p);dev.off()
    ggsave(file.path(folder,paste0(name,".png")),p,width=w,height=h,dpi=400,bg="white")
  }
  save_fig(fig,"Repeated_omics_AUC_and_conditional_contributions",12,5.5)
  rr<-r[r$Model%in%c("Clinical","Protein","Metabolic","Full"),]
  ss<-s[s$Model%in%c("Clinical","Protein","Metabolic","Full"),]
  order4<-c("Clinical","Protein","Metabolic","Full")
  rr$Y<-match(rr$Model,rev(order4));rr$Yj<-rr$Y+rr$Offset;ss$Y<-match(ss$Model,rev(order4))
  p4<-ggplot()+geom_point(data=rr,aes(HandTill_AUC,Yj),size=1.4,colour="#A6ADB2",alpha=.65)+
    geom_segment(data=ss,aes(x=Mean_AUC-SD_AUC,xend=Mean_AUC+SD_AUC,y=Y,yend=Y),colour=ss$Colour,linewidth=.8)+
    geom_point(data=ss,aes(Mean_AUC,Y),colour=ss$Colour,size=3)+
    scale_y_continuous(breaks=1:4,labels=rev(order4),expand=expansion(add=.5))+theme_pub+
    labs(x="Hand–Till multiclass AUC",y=NULL,title="Single-block and full classifiers",
         subtitle="Ten participant-level splits; mean ± SD")
  save_fig(p4,"Four_models_repeated_comparison",7.2,3.7)
  hm<-aggregate(pr$Pair_AUC,pr[,c("Model","Class1","Class2")],mean);names(hm)[4]<-"Mean_pair_AUC"
  hm$Model<-factor(hm$Model,levels=rev(levels),labels=rev(labs))
  hm$Pair<-paste(hm$Class1,hm$Class2,sep=" vs\n")
  write.csv(hm,file.path(folder,"Pairwise_AUC_means.csv"),row.names=FALSE)
  heat<-ggplot(hm,aes(Pair,Model,fill=Mean_pair_AUC))+geom_tile(colour="white",linewidth=.8)+
    geom_text(aes(label=sprintf("%.3f",Mean_pair_AUC)),family="Times New Roman",size=3)+
    scale_fill_gradient(low="#F5F7F8",high="#7295AE",limits=c(.5,1),name="Mean AUC")+
    theme_pub+theme(axis.line=element_blank(),axis.ticks=element_blank(),legend.position="right")+
    labs(x=NULL,y=NULL,title="Pairwise phenotype discrimination",subtitle="Mean across ten participant-level splits")
  save_fig(heat,"Six_pairwise_discriminations",8.2,4.8)
}
for (variant in c("imputed_exact","native_missing")) {
  folder<-if(variant=="imputed_exact")root else file.path(root,"native_missing")
  if(file.exists(file.path(folder,"Repeated_AUC_summary.csv")))make_plots(folder,
    if(variant=="imputed_exact")"Existing imputed matrix: conditional internal stability" else "Observed input values: native missing-value handling")
}
