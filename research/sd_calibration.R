library(MITUS)
library(jsonlite)
root <- "/data/sd-calibration-20261211"
data_dir <- file.path(root,"inputs")
outdir <- file.path(root,"results")
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
loc <- "SanDiego"
obs <- data.frame(year=2016:2025,cases=c(258,237,226,264,193,201,208,241,247,265),
 population=c(3305462,3319019,3332483,3330459,3301110,3272601,3279089,3279736,3287542,3282248))
write.csv(obs,file.path(outdir,"observed.csv"),row.names=FALSE)
emit <- function(tag,x) {cat(tag, toJSON(x,auto_unbox=TRUE,na="null",digits=10),"\n");flush.console()}
extract <- function(out) {
  data.frame(year=seq_len(nrow(out))+1949,
    cases=(out[,"NOTIF_ALL"]+out[,"NOTIF_MORT_ALL"])*1e6,
    population=out[,"N_ALL"]*1e6,
    usb=(out[,"NOTIF_US"]+out[,"NOTIF_MORT_US"])*1e6)
}
score_years <- function(y) {
  t <- merge(y,obs,by="year",suffixes=c("_model","_observed"))
  t$rate_model <- t$cases_model/t$population_model*1e5
  t$rate_observed <- t$cases_observed/t$population_observed*1e5
  list(annual=t,mae_2024_25=mean(abs(t$cases_model[t$year>=2024]-t$cases_observed[t$year>=2024])),
       pop_mape_2024_25=100*mean(abs(t$population_model[t$year>=2024]/t$population_observed[t$year>=2024]-1)))
}
# First independently replay the immutable deployment. This is an acceptance check,
# not evidence of predictive accuracy.
model_load(loc,data_dir=data_dir,last_weight_year=2025)
archive <- readRDS(file.path(data_dir,loc,"SanDiego_results_1.rds"))
old <- Par[1,]; stopifnot(nrow(Par)==2,all(Par[1,]==Par[2,]))
direct <- OutputsInt(loc,ParMatrix=Par,n_cores=1,endyr=2050,ttt_list=def_ttt(),intv_yr=2027)
stopifnot(all(dim(direct)==dim(archive)))
a <- extract(archive[1,,]); b <- extract(direct[1,,])
keys <- c("N_ALL","NOTIF_ALL","NOTIF_MORT_ALL","NOTIF_US","NOTIF_MORT_US")
key_diff <- sapply(keys,function(k) max(abs(direct[1,,k]-archive[1,,k])))
emit("SD_REPLAY",list(max_difference_model_units=key_diff,max_cases=max(abs(a$cases-b$cases)),max_population=max(abs(a$population-b$population)),archive_2025=a[a$year==2025,],direct_2025=b[b$year==2025,]))
write.csv(b,file.path(outdir,"replay_annual.csv"),row.names=FALSE)
# Verify against archive and persist even if a mismatch warrants further analysis.
saveRDS(list(archive=archive,direct=direct),file.path(outdir,"replay.rds"))
stopifnot(all(is.finite(key_diff)),max(abs(a$cases-b$cases))<1,max(abs(a$population-b$population))<1000)
run_arm <- function(arm,cutoff=2025,refresh=FALSE,pop_penalty=FALSE,full=FALSE) {
  # For the retrospective cutoff, do not initialize from the 2025 county fit.
  # Use only pre-2024 inputs where the format supports a cutoff. Source vintages
  # are retrospective; this is a target holdback, not a prospective validation.
  model_load(loc,data_dir=data_dir,last_weight_year=cutoff,
    input_through=if(cutoff==2023) c(mortality=2023,immigration=2023,births=2023) else NULL)
  setup <- MITUS:::calib_setup()
  targets <- calib_targets(loc,data_dir=data_dir)
  targets$obs <- targets$obs[!is.na(targets$obs$end)&targets$obs$end<=cutoff,]
  targets$estimates <- targets$estimates[is.na(targets$estimates$end)|targets$estimates$end<=cutoff,]
  orig <- targets$obs[targets$obs$target=="cases_total",]
  emit("SD_TARGET_HORIZON",list(arm=arm,annual_case_last=max(orig$end),weighted_year=cutoff))
  if(refresh && cutoff==2025) {
    targets$obs <- targets$obs[!(targets$obs$target=="cases_total" & targets$obs$start>=2024),]
    add <- orig[rep(1,2),,drop=FALSE]; add$start <- add$end <- 2024:2025
    add$value <- c(247,265);add$total <- NA_real_
    targets$obs <- rbind(targets$obs,add)
  }
  stopifnot(all(targets$obs$end<=cutoff))
  prior <- setup$ParamInitZ; nm <- rownames(prior)
  seed <- if(cutoff==2023) readRDS(system.file("CA/CA_Param_all_15_0708.rds",package="MITUS"))[1,] else old
  z <- setNames(as.numeric(prior[,8]),nm)
  for(i in which(nm %in% names(seed))) {
    v <- seed[[nm[i]]]
    u <- if(setup$idZ0[i]) pbeta(v,prior[i,6],prior[i,7]) else if(setup$idZ1[i]) pgamma(v,prior[i,6],rate=prior[i,7]) else pnorm(v,prior[i,6],prior[i,7])
    if(is.finite(u)) z[i] <- qnorm(pmin(1-1e-8,pmax(1e-8,u)))
  }
  stopifnot(all(is.finite(z)))
  # Same objective across refreshed and archived-target arms, apart from the
  # prespecified observed total and population discrepancy sensitivity.
  evaluate <- function(a,keep=FALSE) {
    tryCatch({
      p <- MITUS:::calib_params(a,setup)
      sim <- MITUS:::simulate_calibration(p,loc,cutoff)
      if(is.null(sim)) stop("invalid trajectory")
      f <- MITUS:::calib_fit(sim$out,sim$prms,p,targets)
      ll <- MITUS:::fit_llik_terms(f,loc,targets,setup$wts)
      t <- obs[obs$year>=2020&obs$year<=cutoff,]
      pop <- sim$out[t$year-1949,"N_ALL"]*1e6
      penalty <- if(pop_penalty) sum(((pop-t$population)/(0.01*t$population))^2)/2 else 0
      val <- -as.numeric(MITUS:::lprior(a)+sum(ll))+penalty
      if(!is.finite(val)) stop("invalid objective")
      if(keep) list(value=val,terms=ll,penalty=penalty,fit=f,p=p) else val
    },error=function(e) if(keep) stop(e) else 1e12+sum(a^2))
  }
  idx <- if(cutoff==2023) seq_along(z) else grep("^(Dx[0-9]+|TunPandemic|TunActTrend|TunLtbiTrend|ImmigVol|TunNetMig)$",nm)
  obj <- function(v){a<-z;a[idx]<-v;evaluate(a)}
  before <- obj(z[idx]); emit("SD_START",list(arm=arm,objective=before,n_params=length(idx),parameters=nm[idx]))
  stopifnot(before<1e11)
  opt <- optim(z[idx],obj,method="Nelder-Mead",control=list(maxit=if(cutoff==2023) 550 else 350,reltol=1e-6))
  fitted <- z; fitted[idx] <- opt$par
  stopifnot(opt$value<=before)
  saveRDS(list(start=z,fit=fitted,opt=opt,targets=targets,setup=setup),file.path(outdir,paste0(arm,"_checkpoint.rds")))
  if(full) {
    # Two independent bounded exploratory all-parameter starts; preserve both.
    # Do not label budget exhaustion as convergence.
    set.seed(20261211)
    starts <- list(fitted,fitted+rnorm(length(fitted),0,0.08))
    opts <- lapply(seq_along(starts),function(i){
      res<-optim(starts[[i]],evaluate,method="Nelder-Mead",control=list(maxit=650,reltol=1e-6))
      saveRDS(res,file.path(outdir,paste0(arm,"_full_start",i,".rds")))
      emit("SD_FULL_OPT",list(arm=arm,start=i,objective=res$value,convergence=res$convergence))
      res
    })
    values <- vapply(opts,function(o)o$value,numeric(1))
    if(min(values)<evaluate(fitted)) fitted <- opts[[which.min(values)]]$par
  }
  e <- evaluate(fitted,keep=TRUE)
  proj <- MITUS:::simulate_calibration(e$p,loc,2035)
  stopifnot(!is.null(proj))
  y <- extract(proj$out); stopifnot(all(is.finite(y$cases)),all(y$population>0))
  metrics <- score_years(y)
  saveRDS(list(par=fitted,model_parameters=e$p,terms=e$terms,fit=e$fit,targets=targets,setup=setup,projection=proj$out),file.path(outdir,paste0(arm,"_fit.rds")))
  write.csv(y,file.path(outdir,paste0(arm,"_annual.csv")),row.names=FALSE)
  write.csv(e$fit,file.path(outdir,paste0(arm,"_target_fit.csv")),row.names=FALSE)
  emit("SD_FINISH",list(arm=arm,objective=e$value,initial=before,restricted_convergence=opt$convergence,penalty=e$penalty,metrics=metrics,projection2030=y[y$year==2030,]))
  invisible(TRUE)
}
# Run the county arms in separate R processes (globals are location-specific).
arms <- list(
 list(arm="legacy_2025"),
 list(arm="refresh_2025",refresh=TRUE),
 list(arm="refresh_demography_2025",refresh=TRUE,pop_penalty=TRUE,full=TRUE),
 list(arm="retrospective_2023",cutoff=2023,pop_penalty=TRUE))
status <- parallel::mclapply(arms,function(a)tryCatch(do.call(run_arm,a),error=function(e){emit("SD_ARM_ERROR",list(arm=a$arm,error=conditionMessage(e)));FALSE}),mc.cores=2,mc.preschedule=FALSE)
emit("SD_JOB_END",status)
if(!all(vapply(status,isTRUE,logical(1)))) quit(status=1)
