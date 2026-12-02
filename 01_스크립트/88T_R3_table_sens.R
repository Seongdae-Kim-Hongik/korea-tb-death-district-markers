# Part of the public analysis code for district markers of respiratory tuberculosis deaths in the Republic of Korea, 2011-2024 (MIT licence). See README.md.
source(file.path(dirname(sub("--file=","",grep("--file=",commandArgs(),value=TRUE))),"_R3_prelude.R"))
suppressPackageStartupMessages({library(INLA);library(sf);library(jsonlite)})
TAG<-"TBD";ROOT<-normalizePath(file.path(dirname(sub("--file=","",grep("--file=",commandArgs(),value=TRUE))),".."))
OUTD<-file.path(ROOT,"04_분석",TAG);RES<-file.path(OUTD,"results_std3");dir.create(RES,showWarnings=FALSE)
inla.setOption(num.threads="1:1")
rd<-function(v){d<-read.csv(file.path(OUTD,sprintf("panel_TBD_%s.csv",v)),fileEncoding="UTF-8-BOM",stringsAsFactors=FALSE);d$fbd_region<-enc2utf8(d$fbd_region);d}
cf<-function(v)fromJSON(file.path(OUTD,sprintf("config_TBD_%s.json",v)),simplifyVector=TRUE)
mv<-function(v){S<-cf(v);unique(c(as.character(S$sets_after_vif$S1_narrative_full),as.character(S$forced)))}
G<-st_read(Sys.getenv("ST_SHP",unset=file.path(ROOT,"00_shp","final.shp")),quiet=TRUE);G$region<-enc2utf8(G$region)
g<-inla.read.graph(file.path(OUTD,"graph_593.graph"));stopifnot(g$n==229,nrow(G)==229,identical(cf("std3")$main_family_fixed,"nbinomial"))
pc<-list(prec=list(prior="pc.prec",param=c(0.5,0.01)),phi=list(prior="pc",param=c(0.5,2/3)));pcp<-list(prec=list(prior="pc.prec",param=c(0.5,0.01)))
CF<-list(mean=0,prec=4,mean.intercept=0,prec.intercept=0.001)
M<-mv("std3");DD<-rd("std3");SEDU<-"university_graduate_share"
A<-list(
 T3_excl_gongju2011=list(M,quote(!(fbd_region=="충청남도공주시"&year==2011)),3199L),
 T4_S1b_excl2019=list(c(M,"obesity_rate"),quote(year!=2019),2971L),
 T5_public_health_11yr=list(c(M,"ext__public_health_use_rate"),quote(!is.na(ext__public_health_use_rate)),2513L),
 T7_sedu_2015_2020=list(c(M,SEDU),quote(year%in%2015:2020),1374L),
 T7_sedu_fixed2015=list(c(M,"university_graduate_share_fixed2015"),quote(TRUE),3200L),
 T7_sedu_incl_enrolled=list(c(M,"university_level_share_incl_enrolled"),quote(TRUE),3200L),
 T7_sedu_each=list(c(M,"university_graduate_share_each"),quote(TRUE),3200L),
 T7_sedu_excl_sejong1314=list(c(M,SEDU),quote(!(fbd_region=="세종시세종시"&year%in%2013:2014)),3198L),
 T8_s2_2015_2024=list(mv("s2"),quote(year>=2015),2290L),
 T13_total_recipient_2013_2024=list(c(M,"total_recipient_rate_2013_2024"),quote(!is.na(total_recipient_rate_2013_2024)),2746L),
 T13_general_recipient_2016_2024=list(c(M,"general_recipient_rate"),quote(year>=2016),2061L),
 H1_excl_ltch=list(setdiff(M,"ext__ltc_hosp_per100k_65"),quote(TRUE),3200L),
 H2_2011_2020=list(M,quote(year<=2020),2284L))
stopifnot(length(A)==13,length(A$H1_excl_ltch[[1]])==11,length(A$H2_2011_2020[[1]])==12)
for(an in names(A)){fo<-file.path(RES,sprintf("S62_table_%s.csv",an));if(file.exists(fo))next
  vars<-A[[an]][[1]];k<-eval(A[[an]][[2]],DD);d<-DD[rep_len(k,nrow(DD)),];d$area<-match(d$fbd_region,G$region);d$time<-d$year-2010L;d$yiid<-d$time
  stopifnot(nrow(d)==A[[an]][[3]],!anyNA(d[,c("cases","E","area","time",vars)]),all(d$E>0),!anyDuplicated(vars),length(unique(d$area))==229)
  f<-as.formula(paste("cases ~ 1 +",paste(sprintf("`%s`",vars),collapse="+"),"+ f(area,model='bym2',graph=g,scale.model=TRUE,constr=TRUE,hyper=pc) + f(time,model='rw1',scale.model=TRUE,hyper=pcp,values=1:14) + f(yiid,model='iid',hyper=pcp,values=1:14)"))
  m<-WL(an,inla(f,family="nbinomial",data=d,E=d$E,control.fixed=CF,control.compute=list(waic=TRUE,dic=TRUE),control.inla=list(control.vb=list(emergency=50))))
  r<-m$summary.fixed[vars,,drop=FALSE]
  write.csv(data.frame(analysis=an,cov=vars,IRR=exp(r$mean),lo=exp(r$`0.025quant`),hi=exp(r$`0.975quant`),cred=(r$`0.025quant`>0|r$`0.975quant`<0),WAIC=m$waic$waic,n_obs=nrow(d),years=sprintf("%d-%d",min(d$year),max(d$year)),counted_as_alternative=FALSE),fo,row.names=FALSE)
  cat(format(Sys.time(),"%H:%M:%S"),an,nrow(d),"행 완료\n")}
