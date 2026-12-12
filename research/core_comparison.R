# Final comparative readout of existing fits, not a calibration experiment.
# Native export definitions, one parameter vector per model, no model changes.
library(MITUS)
library(jsonlite)
source("/app/resilientsims/tabby2_export.R")
root <- "/data/sd-calibration-20261211"
fitroot <- file.path(root,"age_mortality_sensitivity_v1")
out <- file.path(root,"core_comparison_v1")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
emit <- function(tag,x){cat(tag,toJSON(x,auto_unbox=TRUE,na="null",digits=12),"\n");flush.console()}
specs <- list(
 list(id="CA_inherited",loc="CA",cut=2019,dir=NULL,arm=NULL),
 list(id="SD_deployed",loc="SanDiego",cut=2025,dir=file.path(root,"inputs"),arm=NULL),
 list(id="CA_2025_native",loc="CA",cut=2025,dir=file.path(fitroot,"CA_2025","inputs"),arm="native"),
 list(id="SD_2025_native",loc="SanDiego",cut=2025,dir=file.path(fitroot,"SanDiego_2025","inputs"),arm="native"),
 list(id="CA_2025_floor",loc="CA",cut=2025,dir=file.path(fitroot,"CA_2025","inputs"),arm="floor"),
 list(id="SD_2025_floor",loc="SanDiego",cut=2025,dir=file.path(fitroot,"SanDiego_2025","inputs"),arm="floor"))
ages <- c("0-24","25-64","65+")
nats <- c("usb","nusb")
keys <- c("population","tb_cases","ltbi_count","tb_deaths","ltbi_tests","ltbi_tx_inits","ltbi_tx_comps")
years <- 1950:2035
core_records <- list()
for (sp in specs){
  model_load(sp$loc,data_dir=sp$dir,last_weight_year=sp$cut)
  if(is.null(sp$arm)){
    p<-Par[1,]
    convergence<-NA_integer_
  }else{
    f<-readRDS(file.path(fitroot,paste(sp$loc,sp$cut,sep="_"),paste0(sp$arm,"_fit.rds")))
    p<-f$p
    convergence<-f$opt$convergence
  }
  default<-def_prgchng(p);default["start_yr"]<-2027
  scenarios<-list(baseline=default,screen2=default,init90=default,complete90=default,combined_cascade=default)
  scenarios$screen2["scrn_cov"]<-2
  scenarios$init90["ltbi_init_frc"]<-.9
  comp<-c("comp_3hp","comp_3hr","comp_4r")
  scenarios$complete90[comp]<-.9
  scenarios$combined_cascade["scrn_cov"]<-2
  scenarios$combined_cascade["ltbi_init_frc"]<-.9
  scenarios$combined_cascade[comp]<-.9
  z<-lapply(scenarios,function(q){
    x<-OutputsZint(ParMatrix=p,loc=sp$loc,endyr=2035,ttt_list=def_ttt(),prg_chng=q,intv_yr=2027)
    v<-measures_for(x)
    d<-do.call(rbind,lapply(c(ages,"all"),function(ag)do.call(rbind,lapply(c(nats,"all"),function(nat){
      o<-data.frame(year=years,age=ag,nativity=nat,stringsAsFactors=FALSE)
      for(k in keys)o[[k]]<-v[[paste(ag,nat,k,sep="|")]]
      o
    }))))
    stopifnot(all(is.finite(as.matrix(d[keys]))),all(d$population>0),all(d$tb_cases>=0))
    d
  })
  b<-z$baseline
  total<-function(d)d[d$age=="all"&d$nativity=="all",]
  bt<-total(b)
  subset_age<-b[b$age %in% ages & b$nativity %in% nats,]
  for(k in c("population","tb_cases","ltbi_count")){
    agg<-aggregate(subset_age[[k]],list(year=subset_age$year),sum)
    stopifnot(max(abs(agg$x-bt[[k]]))<1e-5)
  }
  s<-lapply(names(z),function(id){
    d<-total(z[[id]])
    stopifnot(max(abs(d$tb_cases[d$year<2027]-bt$tb_cases[bt$year<2027]))<1e-5)
    keep<-bt$year>=2027
    data.frame(model=sp$id,scenario=id,baseline_cases=sum(bt$tb_cases[keep]),
      cases_averted=sum(bt$tb_cases[keep]-d$tb_cases[keep]),
      percent_averted=100*sum(bt$tb_cases[keep]-d$tb_cases[keep])/sum(bt$tb_cases[keep]),
      deaths_averted=sum(bt$tb_deaths[keep]-d$tb_deaths[keep]),
      extra_tests=sum(d$ltbi_tests[keep]-bt$ltbi_tests[keep]),
      extra_starts=sum(d$ltbi_tx_inits[keep]-bt$ltbi_tx_inits[keep]),
      extra_completions=sum(d$ltbi_tx_comps[keep]-bt$ltbi_tx_comps[keep]))
  })
  s<-do.call(rbind,s)
  a<-bt[bt$year %in% 2020:2035,c("year","population","tb_cases","ltbi_count")]
  a$rate<-1e5*a$tb_cases/a$population;a$ltbi_pct<-100*a$ltbi_count/a$population
  emit("CORE_MODEL",list(id=sp$id,location=sp$loc,cutoff=sp$cut,convergence=convergence,annual=a,scenarios=s,defaults=as.list(default)))
  write.csv(a,file.path(out,paste0(sp$id,"_annual.csv")),row.names=FALSE)
  write.csv(s,file.path(out,paste0(sp$id,"_scenarios.csv")),row.names=FALSE)
  write.csv(subset_age,file.path(out,paste0(sp$id,"_strata.csv")),row.names=FALSE)
  core_records[[sp$id]]<-list(b=subset_age,z=z,s=s,annual=a)
}
# Reconcile the previously reported deployed standardisation before computing
# matched contemporary rate differences. In each pair apply CA rates to SD's
# own six age-nativity stratum populations, not to a different vintage.
compare<-function(ca,sd){
 a<-core_records[[ca]]$b;b<-core_records[[sd]]$b
 d<-merge(a,b,by=c("year","age","nativity"),suffixes=c("_CA","_SD"))
 stopifnot(nrow(d)==length(years)*6)
 d$expected_CA_cases<-d$tb_cases_CA/d$population_CA*d$population_SD
 d$expected_CA_LTBI<-d$ltbi_count_CA/d$population_CA*d$population_SD
 f<-aggregate(d[c("expected_CA_cases","expected_CA_LTBI","tb_cases_SD","ltbi_count_SD","population_SD")],list(year=d$year),sum)
 f$CA_std_rate<-1e5*f$expected_CA_cases/f$population_SD
 f$SD_rate<-1e5*f$tb_cases_SD/f$population_SD
 f$CA_std_ltbi_pct<-100*f$expected_CA_LTBI/f$population_SD
 f$SD_ltbi_pct<-100*f$ltbi_count_SD/f$population_SD
 f$ratio<-f$tb_cases_SD/f$expected_CA_cases
 # Reweight CA baseline and intervention separately to the same fixed SD baseline
 # denominators. This is a standardised contrast, not a county simulation.
 ss<-lapply(names(core_records[[ca]]$z),function(s){
   c<-core_records[[ca]]$z[[s]];c<-c[c$age %in% ages & c$nativity %in% nats,]
   r<-merge(d,c[c$year>=2027,c("year","age","nativity","population","tb_cases")],by=c("year","age","nativity"))
   exp<-sum(r$tb_cases/r$population*r$population_SD)
   base<-sum(r$expected_CA_cases)
   data.frame(scenario=s,CA_standardized_baseline=base,CA_standardized_cases_averted=base-exp,
              SD_cases_averted=core_records[[sd]]$s$cases_averted[match(s,core_records[[sd]]$s$scenario)])
 })
 ss<-do.call(rbind,ss)
 emit("CORE_PAIR",list(CA=ca,SD=sd,years=f[f$year %in% c(2025,2027,2030,2035),],interventions=ss,strata2030=d[d$year==2030,]))
 write.csv(f,file.path(out,paste0(ca,"_",sd,"_comparison.csv")),row.names=FALSE)
 write.csv(ss,file.path(out,paste0(ca,"_",sd,"_standardized_interventions.csv")),row.names=FALSE)
}
compare("CA_inherited","SD_deployed")
compare("CA_2025_native","SD_2025_native")
compare("CA_2025_floor","SD_2025_floor")
saveRDS(core_records,file.path(out,"core_results.rds"))
emit("CORE_DONE",list(models=length(core_records),scenario_definitions=5,pairs=3))
