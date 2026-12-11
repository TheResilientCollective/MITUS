library(MITUS); library(jsonlite)
root <- "/data/sd-calibration-20261211"
od <- file.path(root,"structural"); data_dir <- file.path(root,"inputs")
obs <- read.csv(file.path(od,"observations.csv"))
emit <- function(tag,x){cat(tag,toJSON(x,auto_unbox=TRUE,digits=9,na="null"),"\n");flush.console()}
hook_option <- "mitus.research.input_hook"
hook <- function(f=NULL) options(setNames(list(f),hook_option))
read_ca <- function()readRDS(system.file("CA/CA_Param_all_15_0708.rds",package="MITUS"))[1,]
read_sd <- function()readRDS(file.path(data_dir,"SanDiego","SanDiego_Param_2026-12-09.rds"))[1,]
extract <- function(x) {
  nn <- function(k) x[,k]*1e6
  data.frame(year=seq_len(nrow(x))+1949,cases=nn("NOTIF_ALL")+nn("NOTIF_MORT_ALL"),
    population=nn("N_ALL"),usb=nn("NOTIF_US")+nn("NOTIF_MORT_US"),
    nusb=nn("NOTIF_F1")+nn("NOTIF_F2")+nn("NOTIF_MORT_F1")+nn("NOTIF_MORT_F2"),
    recent=nn("INCID_REC"),incidence=nn("INCID_ALL"),ltbi_starts=nn("TLTBI_INITS"))
}
# Every arm keeps the same output definition. Never change an existing parameter artifact.
sim <- function(p,loc,end=2035,screen=1){
  q <- def_prgchng(p);q["start_yr"]<-2027;q["scrn_cov"]<-screen
  y <- OutputsZint(ParMatrix=p,loc=loc,endyr=end,ttt_list=def_ttt(),prg_chng=q,intv_yr=2027)
  stopifnot(all(is.finite(y[,c("N_ALL","NOTIF_ALL","NOTIF_MORT_ALL")])),all(y[,"N_ALL"]>0),all(y[,"NOTIF_ALL"]>=0))
  y
}
loadloc <- function(loc,cut){
  hook()
  model_load(loc,data_dir=data_dir,last_weight_year=cut,
    input_through=if(loc=="SanDiego"&&cut==2023)c(mortality=2023,immigration=2023,births=2023) else NULL)
}
# Backward compatibility: verify default and time-array modes reproduce the exact archived county outputs.
scope <- Sys.getenv("MITUS_RESEARCH_SCOPE","both")
stopifnot(scope %in% c("both","CA"))
parity_loc <- if(scope=="CA") "CA" else "SanDiego"
loadloc(parity_loc,if(scope=="CA")2019 else 2025)
p <- if(scope=="CA")read_ca()else read_sd(); raw <- sim(p,parity_loc,2035)
archive <- if(scope=="CA")raw else readRDS(file.path(data_dir,"SanDiego","SanDiego_results_1.rds"))[1,,]
hook(function(a,p,l){n<-nrow(a$rDxt);for(k in c("net_mig_usb","net_mig_nusb"))a[[k]]<-rep(a[[k]],n);a})
expanded <- sim(p,parity_loc,2035);hook()
keys <- c("N_ALL","NOTIF_ALL","NOTIF_MORT_ALL","NOTIF_US","NOTIF_F1","NOTIF_F2")
d1 <- max(abs(raw[,keys]-archive[seq_len(nrow(raw)),keys]))
d2 <- max(abs(expanded[,keys]-raw[,keys]))
emit("STRUCTURAL_PARITY",list(archive_max_abs=d1,expanded_vector_max_abs=d2))
stopifnot(d1<1e-8,d2<1e-12)
# The common offset is an empirical demographic residual, not an estimate of
# net domestic migration, which cannot be inferred from total population alone.
# The known rates/age/nativity contrasts are preserved. Effects after the
# calibration cutoff use the mean of the last 3 fitted annual residuals.
make_hook <- function(offset,cut,driver="none",logmult=0) {
  force(offset);force(cut);force(driver);force(logmult)
  function(a,p,loc) {
    n <- nrow(a$rDxt);yy <- 1950+(seq_len(n)-1)%/%12
    if(length(offset)){
      x <- rep(0,n); ii <- yy %in% as.integer(names(offset)); x[ii]<-offset[as.character(yy[ii])]
      x[yy>cut]<-mean(tail(offset,3))
      for(k in c("net_mig_usb","net_mig_nusb"))a[[k]]<-rep(a[[k]],n)+rep(x,each=11)
    }
    # A smooth post-2020 ramp is a hypothesis, not a claim about source data.
    f<-exp(logmult*pmin(1,pmax(0,(yy-2020)/(cut-2020))))
    if(driver=="arrival_volume"){
      for(k in c("ImmNon","ImmLat","ImmAct","ImmFst"))a[[k]]<-a[[k]]*f
    }
    if(driver %in% c("arrival_tb","arrival_ltbi")){
      ks<-if(driver=="arrival_tb")c("ImmAct","ImmFst")else "ImmLat"
      old<-Reduce("+",a[ks]);new<-old*f
      new<-pmin(new,old+a$ImmNon)
      ratio<-ifelse(old>0,new/old,1)
      for(k in ks)a[[k]]<-a[[k]]*ratio
      a$ImmNon<-pmax(a$ImmNon+old-new,0)
    }
    if(driver=="diagnosis")a$rDxt<-pmin(a$rDxt*f,1)
    a
  }
}
# Same initialization scheme, target refresh, bounded optimization and objective
# for both geographies. Start from pre-pandemic California for 2023; the 2025
# analysis starts from each inherited/deployed vector and is descriptive.
fit_base <- function(loc,cut,o){
  loadloc(loc,cut)
  setup<-MITUS:::calib_setup(); targets<-calib_targets(loc,data_dir=data_dir)
  targets$obs<-targets$obs[!is.na(targets$obs$end)&targets$obs$end<=cut,]
  targets$estimates<-targets$estimates[is.na(targets$estimates$end)|targets$estimates$end<=cut,]
  t<-targets$obs[targets$obs$target=="cases_total",][1,,drop=FALSE]
  train<-o[o$year<=cut,];add<-t[rep(1,nrow(train)),,drop=FALSE]
  add$start<-add$end<-train$year;add$value<-train$cases;add$total<-NA_real_
  targets$obs<-rbind(targets$obs[!(targets$obs$target=="cases_total"&targets$obs$start>=2020),],add)
  stopifnot(all(targets$obs$end<=cut))
  prior<-setup$ParamInitZ; nm<-rownames(prior)
  seed<-if(cut==2023||loc=="CA")read_ca()else read_sd()
  z<-setNames(as.numeric(prior[,8]),nm)
  for(i in which(nm %in% names(seed))){
    v<-seed[[nm[i]]]
    u<-if(setup$idZ0[i])pbeta(v,prior[i,6],prior[i,7])else if(setup$idZ1[i])pgamma(v,prior[i,6],rate=prior[i,7])else pnorm(v,prior[i,6],prior[i,7])
    if(is.finite(u))z[i]<-qnorm(pmin(1-1e-8,pmax(1e-8,u)))
  }
  idx<-grep("^(Dx[0-9]+|TunPandemic|TunActTrend|TunLtbiTrend|ImmigVol|TunNetMig)$",nm)
  evaluate<-function(v,details=FALSE){
    a<-z;a[idx]<-v
    tryCatch({
      pp<-MITUS:::calib_params(a,setup)
      s<-MITUS:::simulate_calibration(pp,loc,cut);if(is.null(s))stop("invalid")
      f<-MITUS:::calib_fit(s$out,s$prms,pp,targets)
      terms<-MITUS:::fit_llik_terms(f,loc,targets,setup$wts)
      penalty<-sum(((s$out[train$year-1949,"N_ALL"]*1e6-train$popestimate)/(.01*train$popestimate))^2)/2
      value <- -as.numeric(MITUS:::lprior(a)+sum(terms))+penalty
      if(!is.finite(value))stop("invalid objective")
      if(details)list(p=pp,value=value,terms=terms,penalty=penalty,z=a,targets=targets)else value
    },error=function(e)if(details)stop(e)else 1e12+sum(a^2))
  }
  start<-evaluate(z[idx]);stopifnot(start<1e11)
  f<-optim(z[idx],evaluate,method="Nelder-Mead",control=list(maxit=350,reltol=1e-6))
  a<-evaluate(f$par,TRUE);stopifnot(a$value<=start)
  a$opt<-f;a$initial<-start
  saveRDS(a,file.path(od,paste0(loc,"_",cut,"_basefit.rds")))
  emit("MATCHED_FIT",list(loc=loc,cut=cut,start=start,final=a$value,convergence=f$convergence,terms=as.list(a$terms),penalty=a$penalty,parameters=nm[idx]))
  a$p
}
run <- function(loc,cut){
  o<-obs[obs$loc==loc,]; train<-o[o$year<=cut,]
  p<-fit_base(loc,cut,o);hook()
  baseline<-extract(sim(p,loc))
  offset<-setNames(rep(0,nrow(train)),train$year)
  # Sequential fitting: hold later corrections at zero while solving each
  # observed annual population discrepancy. No TB counts enter this step.
  for(y in train$year){
    target<-train$popestimate[train$year==y]
    fun<-function(a){v<-offset;v[as.character(y)]<-a;hook(make_hook(v,cut));extract(sim(p,loc,y))$population[y-1949]-target}
    lo<-fun(-.025);hi<-fun(.025)
    stopifnot(lo<0,hi>0)
    offset[as.character(y)]<-uniroot(fun,c(-.025,.025),tol=1e-7)$root
  }
  hook(make_hook(offset,cut))
  dem<-extract(sim(p,loc))
  stopifnot(max(abs(dem$population[train$year-1949]/train$popestimate-1))<.001)
  emit("MIGRATION_RESIDUAL",list(loc=loc,cut=cut,monthly_offset=as.list(offset),annual_residual_rate=as.list((1+offset)^12-1)))
  summarize <- function(arm,logmult,x,base_mat=NULL){
    xx<-merge(x,o,by="year");future<-x[x$year>=2027&x$year<=2035,]
    h<-xx[xx$year>cut,]
    # Calculate paired intervention effect, not a policy recommendation.
    z<-extract(sim(p,loc,2035,2))
    stopifnot(max(abs(z$cases[z$year<2027]-x$cases[x$year<2027]))<1e-5)
    res<-list(loc=loc,cut=cut,arm=arm,multiplier=exp(logmult),
      training_mae=NA_real_,
      holdout_mae=if(nrow(h))mean(abs(h$cases.x-h$cases.y))else NA,
      holdout_pop_mape=if(nrow(h))mean(abs(h$population/h$popestimate-1))*100 else NA,
      observed=xx[,c("year","cases.y","popestimate")],
      modeled=xx[,c("year","cases.x","population","usb","nusb")],
      cases2030=x$cases[x$year==2030],pop2030=x$population[x$year==2030],
      baseline_2027_35=sum(future$cases),
      screen_cases_averted=sum(future$cases-z$cases[z$year>=2027&z$year<=2035]),
      screen_additional_starts=sum(z$ltbi_starts[z$year>=2027&z$year<=2035]-future$ltbi_starts))
    res$training_mae<-mean(abs(xx$cases.x[xx$year<=cut]-xx$cases.y[xx$year<=cut]))
    write.csv(x,file.path(od,paste(loc,cut,arm,"annual.csv",sep="_")),row.names=FALSE)
    write.csv(z,file.path(od,paste(loc,cut,arm,"screen2.csv",sep="_")),row.names=FALSE)
    emit("STRUCTURAL_RESULT",res);res
  }
  hook();res<-list(legacy=summarize("no_demographic_forcing",0,baseline))
  hook(make_hook(offset,cut));res$demography<-summarize("demographic_residual",0,dem)
  for(driver in c("arrival_volume","arrival_tb","arrival_ltbi","diagnosis")){
    # Profile a one-dimensional recent driver. Penalize extreme shifts and
    # compare using common annual count discrepancies. Not a likelihood-ratio CI.
    objective<-function(a){
      tryCatch({hook(make_hook(offset,cut,driver,a));s<-extract(sim(p,loc,cut))
        v<-s$cases[train$year-1949];sum(((v-train$cases)/pmax(sqrt(train$cases),.05*train$cases))^2)+a^2
      },error=function(e)1e10)
    }
    opt<-optimize(objective,c(log(.25),log(4)),tol=.015)
    grid<-seq(log(.25),log(4),length.out=13)
    vals<-vapply(grid,objective,numeric(1))
    write.csv(data.frame(multiplier=exp(grid),objective=vals),file.path(od,paste(loc,cut,driver,"profile.csv",sep="_")),row.names=FALSE)
    emit("STRUCTURAL_PROFILE",list(loc=loc,cut=cut,driver=driver,multiplier=exp(opt$minimum),objective=opt$objective,grid=exp(grid),values=vals))
    hook(make_hook(offset,cut,driver,opt$minimum))
    res[[driver]]<-summarize(driver,opt$minimum,extract(sim(p,loc)))
  }
  hook()
  saveRDS(list(p=p,offset=offset,results=res),file.path(od,paste0(loc,"_",cut,"_structural.rds")))
  TRUE
}
jobs<-expand.grid(loc=if(scope=="CA")"CA"else c("CA","SanDiego"),cut=c(2023,2025),stringsAsFactors=FALSE)
res<-parallel::mclapply(seq_len(nrow(jobs)),function(i)tryCatch(run(jobs$loc[i],jobs$cut[i]),error=function(e){emit("STRUCTURAL_ERROR",list(loc=jobs$loc[i],cut=jobs$cut[i],message=conditionMessage(e)));FALSE}),mc.cores=2,mc.preschedule=FALSE)
emit("STRUCTURAL_DONE",res)
if(!all(vapply(res,isTRUE,logical(1))))quit(status=1)
