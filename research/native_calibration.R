# Native calibration study: no namespace monkeypatch, no modified C++.
library(MITUS); library(jsonlite)
source("/app/resilientsims/calibration.R")
root <- "/data/sd-calibration-20261211"
out <- file.path(root,"native_calibration_v1")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
# Exact annual ACS nativity totals recovered from public extraction run 48868553158.
acs <- read.csv(text="loc,year,total,foreign
CA,2021,39237836,10451810
CA,2022,39029342,10428025
CA,2023,38965193,10640017
CA,2024,39431263,10902022
CA,2025,39355309,10687553
SanDiego,2021,3286069,737696
SanDiego,2022,3276208,731450
SanDiego,2023,3269973,756142
SanDiego,2024,3298799,782179
SanDiego,2025,3282248,750843")
cases <- data.frame(loc=rep(c("CA","SanDiego"),each=6),year=rep(2020:2025,2),
 cases=c(1706,1749,1848,2114,2109,2150,193,201,208,241,247,265))
emit <- function(tag,x){cat(tag,toJSON(x,auto_unbox=TRUE,digits=10,na="null"),"\n");flush.console()}
# Append complete rows in the native RDS schema. Refuse unexpected schemas.
replace_cases <- function(x,c){
 stopifnot(all(c("year","cases")%in%colnames(x)),all(is.finite(x[,"year"])))
 keep <- x[,"year"]<2020
 new <- x[rep(1,nrow(c)),,drop=FALSE]
 new[,"year"]<-c$year;new[,"cases"]<-c$cases
 stopifnot(ncol(x)==2L) # avoid borrowing unrecognised metadata
 rbind(x[keep,,drop=FALSE],new)
}
replace_census <- function(x,c,cut){
 stopifnot(all(c("year","usb","pop")%in%colnames(x)),all(is.finite(x[,"year"])))
 # ACS totals are added in the existing nativity population target schema.
 # Do not invent incompatible 10-bin age observations from broad ACS groups.
 stopifnot(ncol(x)==3L)
 n<-nrow(c)
 new<-x[rep(1,2*n),,drop=FALSE]
 new[,"year"]<-rep(c$year,2);new[,"usb"]<-rep(c(1,0),each=n)
 new[,"pop"]<-c(c$total-c$foreign,c$foreign)
 rbind(x[x[,"year"]<=cut & !x[,"year"]%in%c$year,,drop=FALSE],new)
}
stage <- function(loc,cut){
 d<-file.path(out,paste(loc,cut,sep="_"));dir.create(d,showWarnings=FALSE,recursive=TRUE)
 dd<-file.path(d,"inputs");dir.create(file.path(dd,loc),recursive=TRUE,showWarnings=FALSE)
 cc<-cases[cases$loc==loc&cases$year<=cut,]
 aa<-acs[acs$loc==loc&acs$year<=cut,]
 if(loc=="SanDiego"){
   files<-list.files(file.path(root,"inputs","SanDiego"),full.names=TRUE)
   stopifnot(length(files)==7,all(file.copy(files,file.path(dd,loc),overwrite=TRUE)))
   path<-file.path(dd,loc,"SanDiego_CalibDat.rds")
   dat<-readRDS(path)
   dat$cases_yr_st<-replace_cases(dat$cases_yr_st,cc)
   dat$pop_50_10<-replace_census(dat$pop_50_10,aa,cut)
 }else{
   orig<-find_loc_file("CA","CalibDat",fallback_loc="ST")
   dat<-readRDS(orig);st<-resolve_location("CA")$st
   dat$cases_yr_st[[st]]<-replace_cases(dat$cases_yr_st[[st]],cc)
   dat$pop_50_10[[st]]<-replace_census(dat$pop_50_10[[st]],aa,cut)
   path<-file.path(dd,loc,"CA_CalibDat.rds")
 }
 saveRDS(dat,path,version=2)
 # The packaged CA epidemiological inputs retain their native historical cutoff.
 # County 2023 retrospective analysis restricts available contemporary series,
 # but revised historical input sources are not a prospective data snapshot.
 model_load(loc,data_dir=dd,last_weight_year=cut,input_through=if(loc=="SanDiego"&&cut==2023)c(mortality=2023,immigration=2023,births=2023)else NULL)
 tg<-calib_targets(loc)
 MITUS:::check_target_horizon(tg,wts)
 x<-tg$obs[tg$obs$target=="cases_total"&tg$obs$start>=2020,]
 stopifnot(identical(as.integer(x$start),as.integer(cc$year)),all(x$value==cc$cases))
 y<-tg$obs[tg$obs$target=="population_census"&tg$obs$start%in%aa$year,]
 stopifnot(nrow(y)==2*nrow(aa))
 for(i in seq_len(nrow(aa))){
  z<-y[y$start==aa$year[i],]
  stopifnot(sum(z$value)==aa$total[i],z$value[z$nativity=="nusb"]==aa$foreign[i])
 }
 write.csv(tg$obs,file.path(d,"native_targets.csv"),row.names=FALSE)
 saveRDS(tg,file.path(d,"targets.rds"))
 # Native optimizer takes StartVal_st rows. Add a warm start from the existing
 # parameter file on the native prior scale as a diagnostic, not a holdout seed.
 # The 2023 jobs use identical first two package starting rows only.
 setup<-MITUS:::calib_setup()
 seeds<-StartVal_st[1:2,,drop=FALSE]
 stopifnot(ncol(seeds)==nrow(setup$ParamInitZ))
 if(cut==2025){
  prior<-setup$ParamInitZ;nm<-rownames(prior);seed<-Par[1,]
  z<-as.numeric(prior[,8])
  for(i in which(nm%in%names(seed))){
   v<-seed[[nm[i]]]
   u<-if(setup$idZ0[i])pbeta(v,prior[i,6],prior[i,7])else if(setup$idZ1[i])pgamma(v,prior[i,6],rate=prior[i,7])else pnorm(v,prior[i,6],prior[i,7])
   if(is.finite(u))z[i]<-qnorm(pmin(1-1e-8,pmax(1e-8,u)))
  }
  seeds<-rbind(seeds,z)
 }
 StartVal_st<<-seeds
 score<-vapply(seq_len(nrow(seeds)),function(i) -MITUS:::lprior(seeds[i,])-MITUS:::calib_llikelihood(seeds[i,],loc,tg,n_cores=1,calib_end_year=cut),numeric(1))
 stopifnot(any(is.finite(score)&score<1e11))
 emit("NATIVE_PREFLIGHT",list(loc=loc,cut=cut,n_targets=nrow(tg$obs),n_parameters=ncol(seeds),seed_scores=score,acs_targets=y,notifications=x,files=basename(path)))
 list(d=d,dd=dd,tg=tg,n=nrow(seeds))
}
run <- function(loc,cut){
 a<-stage(loc,cut)
 d<-a$d
 emit("NATIVE_STARTED",list(loc=loc,cut=cut,starts=a$n))
 res<-run_calibration(loc=loc,samp_i=1,n_runs=a$n,n_parallel=1,n_cores=1,TB=1,calib_end_year=cut,output_dir=d)
 saveRDS(res,file.path(d,"native_calibration_result.rds"))
 emit("NATIVE_OPTIMIZER",list(loc=loc,cut=cut,runs=res$runs,map=if(is.null(res$map))NULL else res$map[names(res$map)!="par"]))
 if(is.null(res$map))stop("No usable native optimisation")
 fit<-calib_fit_for(res$map$par,loc,a$tg,calib_end_year=cut)
 write.csv(fit,file.path(d,"native_target_fit.csv"),row.names=FALSE)
 plot_calib_fit(fit,file.path(d,"native_target_fit.pdf"),title=paste(loc,cut))
 pp<-MITUS:::calib_params(res$map$par,MITUS:::calib_setup())
 saveRDS(pp,file.path(d,"native_param.rds"))
 sim<-function(screen){
  q<-def_prgchng(pp);q["start_yr"]<-2027;q["scrn_cov"]<-screen
  x<-OutputsZint(ParMatrix=pp,loc=loc,endyr=2035,ttt_list=def_ttt(),prg_chng=q,intv_yr=2027)
  stopifnot(all(is.finite(x[,c("N_ALL","NOTIF_ALL","NOTIF_MORT_ALL")])))
  n<-function(k)x[,k]*1e6
  data.frame(year=1950:2035,cases=n("NOTIF_ALL")+n("NOTIF_MORT_ALL"),population=n("N_ALL"),
    usb=n("NOTIF_US")+n("NOTIF_MORT_US"),
    nusb=n("NOTIF_F1")+n("NOTIF_F2")+n("NOTIF_MORT_F1")+n("NOTIF_MORT_F2"))
 }
 b<-sim(1);z<-sim(2);stopifnot(max(abs(b$cases[b$year<2027]-z$cases[z$year<2027]))<1e-5)
 write.csv(b,file.path(d,"baseline.csv"),row.names=FALSE)
 write.csv(z,file.path(d,"screen2.csv"),row.names=FALSE)
 h<-merge(b,cases[cases$loc==loc,],by="year");hold<-h$year>cut
 emit("NATIVE_RESULT",list(loc=loc,cut=cut,convergence=res$map$convergence,round=res$map$round,
  holdout_mae=if(any(hold))mean(abs(h$cases.x[hold]-h$cases.y[hold]))else NA,
  annual=h,cases2030=b$cases[b$year==2030],screen_cases_averted=sum(b$cases[b$year>=2027]-z$cases[z$year>=2027])))
 TRUE
}
jobs<-expand.grid(loc=c("CA","SanDiego"),cut=c(2023,2025),stringsAsFactors=FALSE)
# Preflight every arm before incurring the full optimisation budget.
checks<-parallel::mclapply(seq_len(nrow(jobs)),function(i)tryCatch({stage(jobs$loc[i],jobs$cut[i]);TRUE},error=function(e){emit("NATIVE_PREFLIGHT_ERROR",list(loc=jobs$loc[i],cut=jobs$cut[i],message=conditionMessage(e)));FALSE}),mc.cores=2,mc.preschedule=FALSE)
if(!all(vapply(checks,isTRUE,logical(1))))quit(status=1)
emit("NATIVE_PREFLIGHT_DONE",checks)
res<-parallel::mclapply(seq_len(nrow(jobs)),function(i)tryCatch(run(jobs$loc[i],jobs$cut[i]),error=function(e){emit("NATIVE_ERROR",list(loc=jobs$loc[i],cut=jobs$cut[i],message=conditionMessage(e)));FALSE}),mc.cores=2,mc.preschedule=FALSE)
emit("NATIVE_DONE",res)
if(!all(vapply(res,isTRUE,logical(1))))quit(status=1)
