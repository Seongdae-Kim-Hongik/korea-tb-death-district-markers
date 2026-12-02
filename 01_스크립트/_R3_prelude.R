# Part of the public analysis code for district markers of respiratory tuberculosis deaths in the Republic of Korea, 2011-2024 (MIT licence). See README.md.
.R3S<-dirname(normalizePath(sub("--file=","",grep("--file=",commandArgs(),value=TRUE))));.R3ROOT<-dirname(.R3S);.R3L<-file.path(.R3ROOT,"04_분석","TBD")
.R3MOCK<-identical(Sys.getenv("R3_MOCK"),"1")
if(.R3MOCK){if(nzchar(Sys.getenv("R3_PROTECT_DIR"))&&startsWith(.R3ROOT,Sys.getenv("R3_PROTECT_DIR")))stop("시험(R3_MOCK=1)은 R3 폴더에서 할 수 없음. 임시 사본에서만 실행")} else if(!identical(Sys.getenv("R3_FIT_APPROVED"),"YES"))stop("R3_FIT_APPROVED=YES is required")
.R3FAIL1<-"81R|std3|S1c_betabinomial";.R3REFIT<-paste0("81R|std3|S1c_",c("poisson","nbinomial","zeroinflatednbinomial1","binomial","binomial_olre"))
.r3p<-function(f)file.path(.R3L,"실행상태",f);.R3RESUME<-file.exists(.r3p("재개시작.txt"))
if(file.exists(.r3p("적합중.txt"))||(!.R3RESUME&&file.exists(.r3p("실패기록.csv"))))stop("앞선 실행의 실패 기록이나 끝나지 않은 적합 표시가 있어 시작하지 않음")
if(!.R3RESUME&&file.exists(.r3p("적합상태.csv"))&&any(read.csv(.r3p("적합상태.csv"))$result_is_inla%in%FALSE))stop("실패한 적합이 상태 기록에 있는데 실패 기록이 없어 시작하지 않음")
if(.R3RESUME){
  if(file.exists(.r3p("재개종료.txt")))stop("재개: 이미 끝났거나 멈춘 재개라 다시 시작하지 않음")
  if(!file.exists(.r3p("실패기록.csv"))||unname(tools::sha256sum(.r3p("실패기록.csv")))!="692b1100776a782a89ab304e8aff50ddefb2f778d4c054e4804c36190619b0bf")stop("재개: 실패 기록이 없거나 기록된 1건과 다름")
  .ra<-file.path(dirname(dirname(.R3ROOT)),"resume_approval.md");.rm<-readLines(.r3p("재개시작.txt"),encoding="UTF-8",warn=FALSE)
  if(!file.exists(.ra)||!paste0("approval_file_SHA: ",unname(tools::sha256sum(.ra)))%in%.rm)stop("재개: 확인 파일이 없거나 시작할 때와 다름")
  .rs<-.r3p("적합상태.csv");if(!file.exists(.rs)||file.size(.rs)<33390||unname(tools::sha256sum(bytes=readBin(.rs,"raw",33390)))!="38ce75b90deb5fc96cca58ba9431f84d538c6d253968d6b3dde3be18d8df3726")stop("재개: 멈출 때까지의 적합상태 기록이 달라짐")}
.R3V<-Sys.getenv("ST_VER");if(!.R3V%in%c("std3","s577","s2","sc","sage","sexE","x2021","sbl","sedu"))stop("ST_VER가 확정한 9판이 아님: ",.R3V)
if(nzchar(Sys.getenv("ST_SHP")))stop("ST_SHP는 비워야 함(R3 지도만 사용)")
.R3G<-file.path(.R3L,"graph_593.graph")
if(.R3V=="s577"){if(nzchar(Sys.getenv("ST_GRAPH")))stop("s577은 ST_GRAPH를 비워야 함")} else if(!nzchar(Sys.getenv("ST_GRAPH"))||normalizePath(Sys.getenv("ST_GRAPH"))!=normalizePath(.R3G))stop("ST_GRAPH가 R3의 graph_593.graph가 아님")
suppressPackageStartupMessages(library(INLA))
if(!isTRUE(inla.getOption("safe")))stop("INLA safe 기본 설정이 TRUE가 아님")
if(.R3MOCK){stopifnot(nzchar(Sys.getenv("R3_MOCK_FILE")));source(Sys.getenv("R3_MOCK_FILE"))} else if(!is.null(getOption("guard.engine")))stop("실제 실행에 시험용 엔진이 지정됨")
.R3GF<-file.path(.R3S,"inla_guard_v1.R")
if(unname(tools::sha256sum(.R3GF))!="d0e58e43fcafc556cd2482b4e544467a982b86891a296db899ca3c379a3d7f9e")stop("공용 검사 함수의 SHA가 다름")
Sys.setenv(GUARD_EXPECT=file.path(.R3L,"expected_rows_R3.csv"));source(.R3GF,encoding="UTF-8")
if(any(grepl("^VER_",.GX$tab$label))||anyDuplicated(.GX$tab$label))guard_die("예상 행 파일에 VER_ 행이 있거나 이름이 겹침")
.R3T<-sub("_.*","",basename(sub("--file=","",grep("--file=",commandArgs(),value=TRUE))))
WL<-function(name,expr)with_label(paste(.R3T,.R3V,name,sep="|"),expr)
.R3D<-file.path(.R3L,"실행상태");dir.create(.R3D,showWarnings=FALSE);.R3SF<-file.path(.R3D,"적합상태.csv");.R3FF<-file.path(.R3D,"실패기록.csv");.R3RUN<-file.path(.R3D,"적합중.txt")
.R3X<-new.env();.R3X$defer<-FALSE;.R3X$nfail<-0L
r3_note<-function(lab,msg)write.table(data.frame(시각=format(Sys.time(),"%F %T"),label=lab,사유=gsub("\\s+"," ",substr(msg,1,300))),.R3FF,append=file.exists(.R3FF),col.names=!file.exists(.R3FF),row.names=FALSE,sep=",",fileEncoding="UTF-8")
r3_die<-function(...){msg<-sprintf(...);r3_note(.GX$label,msg);message("[R3 추가 검사] 중단: ",msg);flush.console();quit(save="no",status=92L,runLast=FALSE)}
r3_fail<-function(lab,msg){if(!.R3X$defer)r3_die("%s: %s",lab,msg);stop(sprintf("%s: %s",lab,msg),call.=FALSE)}
r3_lik<-function(name,expr){.R3X$defer<-TRUE;on.exit(.R3X$defer<-FALSE);tryCatch(expr,error=function(e){.R3X$nfail<-.R3X$nfail+1L;r3_note(name,conditionMessage(e));message("[R3 추가 검사] 우도 비교용 모형 실패(나머지를 시도한 뒤 멈춤): ",conditionMessage(e));NULL})}
r3_lik_end<-function()if(.R3X$nfail>0L)r3_die("우도 비교용 모형 %d개가 실패해 멈춤",.R3X$nfail)
.R3VARS<-read.csv(file.path(.R3L,"expected_vars_R3.csv"),stringsAsFactors=FALSE)
if(anyDuplicated(.R3VARS$label)||!all(.R3VARS$label%in%.GX$tab$label)||!all(grep("^(88T|88F)\\||\\|S3_main$",.GX$tab$label,value=TRUE)%in%.R3VARS$label))guard_die("변수 목록 파일의 이름이 겹치거나 빠졌거나 예상 행 파일에 없음")
.inla_guard<-inla
inla<-function(...){cl<-sys.call();pf<-parent.frame();lab<-.GX$label
  a<-as.list(match.call(.inla_guard,cl))[-1];d<-tryCatch(eval(a$data,pf),error=function(e)r3_die("data를 계산하지 못함"))
  x<-.GX$tab[.GX$tab$label%in%lab,]
  if(nrow(x)==1&&is.data.frame(d)&&!is.null(d$area)&&!is.null(d$year)){
    if(is.null(d$time)||is.null(d$yiid)||anyNA(d$time)||anyNA(d$yiid)||any(d$time!=d$year-2010)||any(d$yiid!=d$time))r3_die("%s: 연도 번호가 원래 번호(연도-2010)가 아님",lab)
    k<-paste(sprintf("%d",as.integer(sort(d$area*10000+d$year))),collapse=",")
    if(unname(tools::sha256sum(bytes=charToRaw(k)))!=x$key_sha)r3_die("%s: 지역-연도 목록이 예상과 다름(행 %d)",lab,nrow(d))}
  fx<-tryCatch({tl<-gsub("`","",attr(terms(as.formula(eval(a$formula,pf)),keep.order=TRUE),"term.labels"));tl[!grepl("^f\\(",tl)]},error=function(e)r3_die("%s: 식을 읽지 못함",lab))
  w<-.R3VARS$vars[.R3VARS$label%in%lab];if(length(w)==1&&!identical(fx,strsplit(w,";",fixed=TRUE)[[1]]))r3_die("%s: 고정효과 변수 목록이 예상과 다름(%d개, 예상 %d개)",lab,length(fx),length(strsplit(w,";",fixed=TRUE)[[1]]))
  th<-if(is.null(a$num.threads))inla.getOption("num.threads") else eval(a$num.threads,pf)
  if(!identical(as.character(th),"1:1"))r3_die("%s: 스레드가 1:1이 아님(%s)",lab,paste(th,collapse="/"))
  if(.R3RESUME){if(identical(lab,.R3FAIL1))r3_die("%s: 재개에서는 다시 적합하지 않음",lab)
    nd<-sum(read.csv(.R3SF)$label==lab);cap<-if(lab%in%.R3REFIT)2L else if(lab=="81|std3|S7")127L else 1L
    if(nd>=cap)r3_die("%s: 이미 %d번 적합해 더 적합하지 않음(상한 %d번)",lab,nd,cap)}
  writeLines(paste(format(Sys.time(),"%F %T"),lab),.R3RUN)
  cl[[1]]<-quote(.inla_guard);t0<-Sys.time();out<-character(0);tc<-textConnection("out","w",local=TRUE);ns<-sink.number();sink(tc,split=TRUE);nw<-0L;err<-"";open<-TRUE
  rel<-function()if(open){while(sink.number()>ns)sink();close(tc);open<<-FALSE}
  on.exit(rel(),add=TRUE)
  m<-tryCatch(withCallingHandlers(eval(cl,pf),warning=function(w){nw<<-nw+1L}),error=function(e){err<<-conditionMessage(e);e})
  rel();sf<-grep("inla.core.safe",out,fixed=TRUE,value=TRUE);good<-inherits(m,"inla")
  g1<-function(v)if(is.null(v)||!length(v))NA else v[[1]]
  okv<-if(good)g1(m$ok) else NA;ms<-if(good)suppressWarnings(as.numeric(g1(m$mode$mode.status))) else NA;tu<-if(good)as.character(g1(m$.args$num.threads)) else NA
  fe<-if(good)m$summary.fixed else NULL;need<-c("mean","sd","0.025quant","0.975quant")
  fmiss<-if(is.null(fe))NA else length(setdiff(c("(Intercept)",fx),rownames(fe)));fbad<-if(is.null(fe)||!all(need%in%colnames(fe)))NA else sum(!is.finite(as.matrix(fe[,need])))
  st<-data.frame(시각=format(Sys.time(),"%F %T"),label=lab,family=tryCatch(as.character(eval(a$family,pf)),error=function(e)NA_character_),n_rows=nrow(d),n_fixed=length(fx),vars_checked=length(w)==1,threads_option=as.character(th),threads_used=tu,result_is_inla=good,ok=as.character(okv),mode_status=ms,fixed_missing=fmiss,fixed_nonfinite=fbad,
    n_fitted=if(good)NROW(m$summary.fitted.values) else NA,safe_messages=length(sf),safe_text=gsub("\\s+"," ",paste(trimws(sf),collapse=" / ")),safe_refit=length(sf)>0,n_warnings=nw,error=nzchar(err),minutes=round(as.numeric(difftime(Sys.time(),t0,units="mins")),3),stringsAsFactors=FALSE)
  write.table(st,.R3SF,append=file.exists(.R3SF),col.names=!file.exists(.R3SF),row.names=FALSE,sep=",",fileEncoding="UTF-8");unlink(.R3RUN)
  if(length(sf))message(sprintf("[R3 safe] %s: inla.core.safe 메시지 %d개",lab,length(sf)))
  if(!good)r3_fail(lab,paste("결과가 inla 객체가 아님(오류 또는 시간 초과):",if(nzchar(err))err else tryCatch(conditionMessage(m),error=function(e)class(m)[1])))
  if(!isTRUE(as.logical(okv)))r3_fail(lab,"ok가 TRUE가 아니거나 없음")
  if(is.na(ms)||ms!=0)r3_fail(lab,sprintf("모드 상태가 없거나 0이 아님(%s)",ms))
  if(!identical(tu,"1:1"))r3_fail(lab,sprintf("적합에 쓴 스레드가 1:1이 아니거나 기록이 없음(%s)",tu))
  if(is.na(fmiss)||is.na(fbad)||fmiss>0||fbad>0)r3_fail(lab,sprintf("고정효과가 빠졌거나 유한하지 않음(빠짐 %s, 유한하지 않음 %s)",fmiss,fbad))
  m}
