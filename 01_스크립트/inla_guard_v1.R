# Part of the public analysis code for district markers of respiratory tuberculosis deaths in the Republic of Korea, 2011-2024 (MIT licence). See README.md.
.GX<-new.env();.GX$label<-NA_character_;.GX$n<-0L
.GX$file<-Sys.getenv("GUARD_EXPECT")
guard_die<-function(...){message("[GUARD] 중단: ",sprintf(...));flush.console();quit(save="no",status=91L,runLast=FALSE)}
if(!nzchar(.GX$file))guard_die("GUARD_EXPECT를 지정해야 함")
guard_engine_ok<-function(){if(!is.null(getOption("guard.engine"))){if(Sys.getenv("R3_MOCK")!="1")guard_die("시험용 엔진은 R3_MOCK=1일 때만");return(invisible())}
  mock<-exists(".MOCK_INLA",envir=asNamespace("INLA"),inherits=FALSE)
  if(Sys.getenv("R3_MOCK")=="1"){if(!mock)guard_die("시험(R3_MOCK=1)인데 진짜 INLA가 잡힘");return(invisible())}
  if(mock)guard_die("가짜 INLA가 잡힘");if(Sys.getenv("R3_FIT_OK")!="1")guard_die("적합 확인 전 적합 금지(R3_FIT_OK=1 필요)")}
if(!file.exists(.GX$file))guard_die("예상 행 수 파일이 없음: %s",.GX$file)
.GX$tab<-read.csv(.GX$file,stringsAsFactors=FALSE)
guard_label<-function(x)assign("label",x,envir=.GX)
with_label<-function(label,expr){old<-.GX$label;guard_label(label);on.exit(guard_label(old),add=TRUE);force(expr)}
guard_terms<-function(form){rhs<-form[[length(form)]];out<-character(0)
  walk<-function(e){if(is.call(e)&&identical(e[[1]],as.name("+"))){for(k in as.list(e)[-1])walk(k);return(invisible())}
    if(is.call(e)&&identical(e[[1]],as.name("("))){walk(e[[2]]);return(invisible())}
    if(is.numeric(e))return(invisible())
    if(is.call(e)&&identical(e[[1]],as.name("f"))){out<<-c(out,as.character(e[[2]]));return(invisible())}
    out<<-c(out,all.vars(e))}
  walk(rhs);unique(out)}
guard_check<-function(form,data,E=NULL,Nt=NULL){
  if(!is.data.frame(data))guard_die("data가 data.frame이 아님")
  lab<-.GX$label;if(is.na(lab)||!lab%in%.GX$tab$label)lab<-paste0("VER_",Sys.getenv("ST_VER"))
  x<-.GX$tab[.GX$tab$label==lab,];if(nrow(x)!=1)guard_die("예상 행 수에 없는 이름: %s",lab)
  for(v in guard_terms(form)){if(!v%in%names(data))guard_die("%s: 데이터에 없는 변수 %s",lab,v)
    z<-data[[v]];b<-if(is.numeric(z))sum(!is.finite(z)) else sum(is.na(z));if(b>0)guard_die("%s: 변수 %s에 NA 또는 유한하지 않은 값 %d개",lab,v,b)}
  if(!is.null(E)&&(length(E)!=nrow(data)||any(!is.finite(E))||any(E<=0)))guard_die("%s: E에 NA·0 이하 값이 있거나 길이가 다름",lab)
  if(!is.null(Nt)&&(!length(Nt)%in%c(1L,nrow(data))||any(!is.finite(Nt))||any(Nt<=0)||any(data$cases>Nt,na.rm=TRUE)))guard_die("%s: Ntrials에 NA·0 이하 값이 있거나, 길이가 다르거나, 결과보다 작음",lab)
  if(is.null(data$year)||is.null(data$area))guard_die("%s: year 또는 area 열이 없음",lab)
  if(anyDuplicated(paste(data$year,data$area)))guard_die("%s: 지역-연도 행이 중복됨",lab)
  got<-c(nrow(data),sum(is.na(data$cases)),sum(data$year),sum(data$area));want<-unlist(x[,c("n_rows","n_case_na","sum_year","sum_area")])
  if(any(is.na(got))||any(got!=want))guard_die("%s: 행 구성이 다름. 실제(행·결과 NA·연도 합·지역번호 합) %s, 예상 %s",lab,paste(got,collapse="/"),paste(want,collapse="/"))
  .GX$n<-.GX$n+1L;.GX$last<-lab;message(sprintf("[GUARD] 통과 %s: 행 %d, 변수·색인 %d개에 NA 0",lab,nrow(data),length(guard_terms(form))));invisible(TRUE)}
inla<-function(formula,...,data,E,Ntrials){cl<-sys.call();pf<-parent.frame()
  ev<-tryCatch(if(missing(E))NULL else eval(substitute(E),data,pf),error=function(e)guard_die("E를 계산하지 못함: %s",conditionMessage(e)))
  nt<-tryCatch(if(missing(Ntrials))NULL else eval(substitute(Ntrials),data,pf),error=function(e)guard_die("Ntrials를 계산하지 못함: %s",conditionMessage(e)))
  fm<-tryCatch(as.formula(formula),error=function(e)guard_die("formula를 읽지 못함"))
  ok<-tryCatch(guard_check(fm,data,ev,nt),error=function(e)guard_die("검사 자체가 실패함: %s",conditionMessage(e)))
  if(!isTRUE(ok))guard_die("검사가 끝나지 않음")
  guard_engine_ok()
  cl[[1]]<-if(is.null(getOption("guard.engine")))quote(INLA::inla) else getOption("guard.engine");eval(cl,pf)}
