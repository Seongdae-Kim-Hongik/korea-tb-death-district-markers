# Part of the public analysis code for district markers of respiratory tuberculosis deaths in the Republic of Korea, 2011-2024 (MIT licence). See README.md.
source(file.path(dirname(sub("--file=","",grep("--file=",commandArgs(),value=TRUE))),"_R3_prelude.R"))
suppressPackageStartupMessages({library(sf);library(jsonlite)})
OUT<-file.path(.R3L,"첫적합");if(file.exists(file.path(OUT,"첫주모형_상태.csv"))||file.exists(file.path(OUT,"첫주모형.rds")))stop("첫 적합 결과가 이미 있음(덮어쓰지 않음)");dir.create(OUT,showWarnings=FALSE)
stopifnot(.R3V=="std3");inla.setOption(num.threads="1:1")
S<-fromJSON(file.path(.R3L,"config_TBD_std3.json"),simplifyVector=TRUE);MAINFAM<-S$main_family_fixed;stopifnot(identical(MAINFAM,"nbinomial"))
DD<-read.csv(file.path(.R3L,"panel_TBD_std3.csv"),fileEncoding="UTF-8-BOM",stringsAsFactors=FALSE);DD$fbd_region<-enc2utf8(DD$fbd_region)
G<-st_read(file.path(.R3ROOT,"00_shp","final.shp"),quiet=TRUE);G$region<-enc2utf8(G$region)
g<-inla.read.graph(Sys.getenv("ST_GRAPH"));stopifnot(g$n==229,nrow(G)==229)
DD$area<-match(DD$fbd_region,G$region);DD$time<-DD$year-2010L;DD$yiid<-DD$time
MAINV<-unique(c(as.character(S$sets_after_vif$S1_narrative_full),as.character(S$forced)));stopifnot(length(MAINV)==12)
pc<-list(prec=list(prior="pc.prec",param=c(0.5,0.01)),phi=list(prior="pc",param=c(0.5,2/3)));pcp<-list(prec=list(prior="pc.prec",param=c(0.5,0.01)))
CF<-list(mean=0,prec=4,mean.intercept=0,prec.intercept=0.001);TV<-1:14
form<-as.formula(paste("cases ~",paste(c("1",sprintf("`%s`",MAINV),"f(area,model='bym2',graph=g,scale.model=TRUE,constr=TRUE,hyper=pc)","f(time,model='rw1',scale.model=TRUE,hyper=pcp,values=TV)","f(yiid,model='iid',hyper=pcp,values=TV)"),collapse="+")))
m<-WL("first_main",inla(form,family=MAINFAM,data=DD,E=DD[["E"]],control.fixed=CF,control.compute=list(dic=TRUE,waic=TRUE,cpo=TRUE,config=FALSE),control.inla=list(control.vb=list(emergency=50)),verbose=FALSE))
saveRDS(m,file.path(OUT,"첫주모형.rds"))
R<-m$.args$data;gv<-function(v)if(is.null(R[[v]]))NULL else as.numeric(R[[v]]);eq<-function(a,b)!is.null(a)&&!is.null(b)&&length(a)==length(b)&&identical(is.na(a),is.na(b))&&all(abs(a-b)<1e-12,na.rm=TRUE)
st<-data.frame(항목=c("INLA가 받은 행 = 3,200","결과가 패널과 같음","공변량 12개가 패널과 같음","E가 패널과 같음","지역·연도 번호가 패널과 같음","결과·공변량·색인의 NA 없음","적합값 수 = 3,200","ok","모드 상태"),
 값=c(NROW(gv("cases"))==3200,eq(gv("cases"),as.numeric(DD$cases)),all(sapply(MAINV,function(v)eq(gv(v),as.numeric(DD[[v]])))),eq(as.numeric(m$.args$E),as.numeric(DD$E)),all(sapply(c("area","time","yiid"),function(v)eq(gv(v),as.numeric(DD[[v]])))),
 all(sapply(c("cases",MAINV,"area","time","yiid"),function(v)!is.null(gv(v))&&!anyNA(gv(v)))),NROW(m$summary.fitted.values)==3200,as.character(m$ok),as.character(m$mode$mode.status)))
write.csv(st,file.path(OUT,"첫주모형_상태.csv"),row.names=FALSE,fileEncoding="UTF-8");print(st);if(!all(st$값[1:7]=="TRUE"))r3_die("첫 적합: INLA가 받은 자료가 패널과 다름")
cat("첫 주모형 실행 끝. 상태만 보고하고 멈춤\n")
