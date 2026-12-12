# Paired sensitivity using the native MITUS targets, simulator and term
# functions. Only the specified deaths-with-TB variance changes between arms.
# This is an exploratory matched-budget comparison, not a production fit.
library(MITUS);library(jsonlite)
root <- "/data/sd-calibration-20261211"
out <- file.path(root,"age_mortality_sensitivity_v1");dir.create(out,recursive=TRUE,showWarnings=FALSE)
pums <- read.csv("/app/research/data/acs_pums_age_nativity_2021_2024.csv")
stopifnot(nrow(pums)==160,all(pums$population>0),all(pums$age_group %in% 1:10))
acs2025 <- data.frame(loc=c("CA","SanDiego"),usb=c(28667756,2531405),nusb=c(10687553,750843))
obs <- data.frame(loc=rep(c("CA","SanDiego"),each=6),year=rep(2020:2025,2),cases=c(1706,1749,1848,2114,2109,2150,193,201,208,241,247,265))
emit<-function(tag,x){cat(tag,toJSON(x,auto_unbox=TRUE,na="null",digits=10),"\n");flush.console()}
replace_cases <- function(x,cc){
 stopifnot(ncol(x)==2,all(c("year","cases")%in%colnames(x)))
 add<-x[rep(1,nrow(cc)),,drop=FALSE];add[,"year"]<-cc$year;add[,"cases"]<-cc$cases
 rbind(x[x[,"year"]<2020,,drop=FALSE],add)
}
replace_age <- function(x,aa){
 stopifnot(all(c("age_group","usb")%in%colnames(x)))
 yr<-suppressWarnings(as.integer(colnames(x)));keep<-is.na(yr)|yr<2021
 x<-x[,keep,drop=FALSE]
 key<-paste(x[,"age_group"],ifelse(x[,"usb"]==1,"usb","nusb"))
 for(y in sort(unique(aa$year))){
  b<-aa[aa$year==y,];j<-match(key,paste(b$age_group,b$nativity))
  stopifnot(sum(!is.na(j))==20,all(b$population>0),!anyDuplicated(j[!is.na(j)]))
  v<-b$population[j];v[is.na(v)]<-0 # the unused age group 11 only
  stopifnot(all(x[is.na(j),"age_group"]==11))
  x<-cbind(x,v);colnames(x)[ncol(x)]<-as.character(y)
 }
 x
}
replace_anchors <- function(x,loc,cut){
 stopifnot(ncol(x)==3,all(c("year","usb","pop")%in%colnames(x)))
 x<-x[x[,"year"]<2021,,drop=FALSE]
 if(cut==2025){
  v<-acs2025[acs2025$loc==loc,]
  n<-x[rep(1,2),,drop=FALSE];n[,"year"]<-2025;n[,"usb"]<-c(1,0);n[,"pop"]<-c(v$usb,v$nusb)
  x<-rbind(x,n)
 }
 x
}
stage <- function(loc,cut,d){
 dd<-file.path(d,"inputs");dir.create(file.path(dd,loc),recursive=TRUE,showWarnings=FALSE)
 cc<-obs[obs$loc==loc & obs$year<=cut,];aa<-pums[pums$loc==loc & pums$year<=cut,]
 if(loc=="SanDiego"){
  src<-file.path(root,"inputs","SanDiego")
  files<-list.files(src,full.names=TRUE);stopifnot(length(files)==7,all(file.copy(files,file.path(dd,loc),overwrite=TRUE)))
  f<-file.path(dd,loc,"SanDiego_CalibDat.rds");dat<-readRDS(f)
  dat$cases_yr_st<-replace_cases(dat$cases_yr_st,cc)
  dat$pop_00_19<-replace_age(dat$pop_00_19,aa)
  dat$pop_50_10<-replace_anchors(dat$pop_50_10,loc,cut)
 }else{
  dat<-readRDS(find_loc_file("CA","CalibDat",fallback_loc="ST"));st<-resolve_location("CA")$st
  dat$cases_yr_st[[st]]<-replace_cases(dat$cases_yr_st[[st]],cc)
  dat$pop_00_19[[st]]<-replace_age(dat$pop_00_19[[st]],aa)
  dat$pop_50_10[[st]]<-replace_anchors(dat$pop_50_10[[st]],loc,cut)
  f<-file.path(dd,loc,"CA_CalibDat.rds")
 }
 saveRDS(dat,f,version=2)
 model_load(loc,data_dir=dd,last_weight_year=cut,
   input_through=if(loc=="SanDiego"&&cut==2023)c(mortality=2023,immigration=2023,births=2023)else NULL)
 tg<-calib_targets(loc)
 MITUS:::check_target_horizon(tg,wts)
 # Verify the native target conversion, not merely the source RDS.
 v<-tg$obs[tg$obs$target=="population"&tg$obs$start>=2021,]
 stopifnot(nrow(v)==nrow(aa))
 k<-match(paste(v$start,v$nativity,v$group),paste(aa$year,aa$nativity,aa$age))
 stopifnot(!anyNA(k),!anyDuplicated(k),all(v$value==aa$population[k]))
 z<-tg$obs[tg$obs$target=="cases_total"&tg$obs$start>=2020,]
 stopifnot(all(z$start==cc$year),all(z$value==cc$cases))
 write.csv(tg$obs,file.path(d,"targets.csv"),row.names=FALSE)
 emit("AGE_TARGET_CHECK",list(loc=loc,cut=cut,pums_rows=nrow(v),years=sort(unique(v$start)),n_targets=nrow(tg$obs),population_2025_anchor=cut==2025))
 tg
}
run<-function(loc,cut){
 d<-file.path(out,paste(loc,cut,sep="_"));dir.create(d,recursive=TRUE,showWarnings=FALSE)
 tg<-stage(loc,cut,d);setup<-MITUS:::calib_setup()
 # Same initial vector in both arms. In retrospective fits use the inherited
 # pre-pandemic CA vector for both geographies, not the 2025 county fit.
 seed<-if(cut==2023||loc=="CA")readRDS(system.file("CA/CA_Param_all_15_0708.rds",package="MITUS"))[1,]else Par[1,]
 prior<-setup$ParamInitZ;nm<-rownames(prior);z<-setNames(as.numeric(prior[,8]),nm)
 for(i in which(nm%in%names(seed))){
   v<-seed[[nm[i]]]
   u<-if(setup$idZ0[i])pbeta(v,prior[i,6],prior[i,7])else if(setup$idZ1[i])pgamma(v,prior[i,6],rate=prior[i,7])else pnorm(v,prior[i,6],prior[i,7])
   if(is.finite(u))z[i]<-qnorm(pmin(1-1e-8,pmax(1e-8,u)))
 }
 eval<-function(a,arm="native",details=FALSE){
  tryCatch({
   p<-MITUS:::calib_params(a,setup);sim<-MITUS:::simulate_calibration(p,loc,cut)
   if(is.null(sim))stop("invalid trajectory")
   fit<-MITUS:::calib_fit(sim$out,sim$prms,p,tg)
   terms<-MITUS:::fit_llik_terms(fit,loc,tg,setup$wts)
   f<-fit[fit$target=="tb_deaths_total",]
   f<-MITUS:::weighted_rows(f,setup$wts);f<-f[!is.na(f$observed),]
   stopifnot(all(f$observed>=0),length(f$observed)>0)
   sd0<-MITUS:::sd_from_interval(f$observed,0.1)
   sd1<-pmax(sd0,sqrt(pmax(f$observed,1)))
   w<-MITUS:::year_wts(setup$wts,f$start)
   alt<-MITUS:::llik_normal(f$observed,f$simulated,sd1,w)
   original<-terms[["tb_deaths_total"]]
   if(arm=="floor")terms[["tb_deaths_total"]]<-alt
   val<- -as.numeric(MITUS:::lprior(a)+sum(terms))
   if(!is.finite(val))stop("nonfinite objective")
   if(details)list(value=val,terms=terms,fit=fit,p=p,deaths=data.frame(year=f$start,observed=f$observed,simulated=f$simulated,native_sd=sd0,floor_sd=sd1,weight=w),native_death_term=original,floor_death_term=alt)else val
  },error=function(e)if(details)stop(e)else 1e12+sum(a^2))
 }
 n<-eval(z,"native",TRUE);m<-eval(z,"floor",TRUE)
 native_check<- -MITUS:::lprior(z)-MITUS:::calib_llikelihood(z,loc,tg,n_cores=1,calib_end_year=cut)
 stopifnot(abs(native_check-n$value)<1e-5,abs((n$value-m$value)-(m$floor_death_term-m$native_death_term))<1e-5)
 emit("MORTALITY_FIXED_VECTOR",list(loc=loc,cut=cut,n_parameters=length(z),native_objective=n$value,floor_objective=m$value,native_death_term=n$native_death_term,floor_death_term=n$floor_death_term,deaths=n$deaths[n$deaths$year>=2016,],native_terms=as.list(n$terms)))
 write.csv(n$deaths,file.path(d,"initial_death_weights.csv"),row.names=FALSE)
 for(arm in c("native","floor")){
  start<-eval(z,arm)
  # Matched bounded pilot; no claim that budget-limited estimates converge.
  opt<-optim(z,function(a)eval(a,arm),method="Nelder-Mead",control=list(maxit=1000,reltol=1e-7))
  stopifnot(opt$value<=start)
  e<-eval(opt$par,arm,TRUE)
  saveRDS(list(opt=opt,p=e$p,terms=e$terms,fit=e$fit,targets=tg,initial=z),file.path(d,paste0(arm,"_fit.rds")))
  write.csv(e$fit,file.path(d,paste0(arm,"_target_fit.csv")),row.names=FALSE)
  write.csv(e$deaths,file.path(d,paste0(arm,"_death_fit.csv")),row.names=FALSE)
  # Same paired outcome definition and intervention defaults as other runs.
  sim<-function(mult){
    q<-def_prgchng(e$p);q["start_yr"]<-2027;q["scrn_cov"]<-mult
    y<-OutputsZint(ParMatrix=e$p,loc=loc,endyr=2035,ttt_list=def_ttt(),prg_chng=q,intv_yr=2027)
    a<-function(k)y[,k]*1e6
    data.frame(year=1950:2035,cases=a("NOTIF_ALL")+a("NOTIF_MORT_ALL"),population=a("N_ALL"),
     usb=a("NOTIF_US")+a("NOTIF_MORT_US"),nusb=a("NOTIF_F1")+a("NOTIF_F2")+a("NOTIF_MORT_F1")+a("NOTIF_MORT_F2"))
  }
  b<-sim(1);s<-sim(2);stopifnot(all(is.finite(b$cases)),max(abs(b$cases[b$year<2027]-s$cases[s$year<2027]))<1e-5)
  h<-merge(b,obs[obs$loc==loc,],by="year")
  write.csv(b,file.path(d,paste0(arm,"_baseline.csv")),row.names=FALSE);write.csv(s,file.path(d,paste0(arm,"_screen2.csv")),row.names=FALSE)
  emit("MORTALITY_RESULT",list(loc=loc,cut=cut,arm=arm,start=start,final=e$value,convergence=opt$convergence,evaluations=opt$counts,terms=as.list(e$terms),native_death_term=e$native_death_term,floor_death_term=e$floor_death_term,annual=h,training_mae=mean(abs(h$cases.x[h$year<=cut]-h$cases.y[h$year<=cut])),holdout_mae=if(cut==2023)mean(abs(h$cases.x[h$year>cut]-h$cases.y[h$year>cut]))else NA,cases2030=b$cases[b$year==2030],screen_cases_averted=sum(b$cases[b$year>=2027]-s$cases[s$year>=2027])))
 }
 TRUE
}
jobs<-expand.grid(loc=c("CA","SanDiego"),cut=c(2023,2025),stringsAsFactors=FALSE)
# Run both 2023 and 2025 pairs; output artifacts stay in the private worker.
r<-parallel::mclapply(seq_len(nrow(jobs)),function(i)tryCatch(run(jobs$loc[i],jobs$cut[i]),error=function(e){emit("MORTALITY_ERROR",list(loc=jobs$loc[i],cut=jobs$cut[i],message=conditionMessage(e)));FALSE}),mc.cores=2,mc.preschedule=FALSE)
emit("MORTALITY_DONE",r)
if(!all(vapply(r,isTRUE,logical(1))))quit(status=1)
