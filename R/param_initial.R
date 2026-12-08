################################################################################
##### THE CODE BELOW WILL GATHER AND FORMAT INPUTS FOR THE TB_MODEL        #####
##### FUNCTION FILE. ALL VARIABLE NAMES THAT END IN t ARE INDEXED BY TIME; #####
##### VARIABLE NAMES BEGINNING WITH m ARE MATRICES & V ARE VECTORS.        #####
################################################################################

# Pivot year of the immigrant TB trend for a parameter set without
# ImmigPrevPivotYr.
immigrant_tb_pivot_default <- 2020

#' Return a parameter set's pivot year for the immigrant TB trend
#'
#' Takes \code{ImmigPrevPivotYr} from the parameter set, or
#' \code{immigrant_tb_pivot_default} when the set has none. Stops unless the
#' year is a whole year from 1950 to 2100.
#'
#' @param PV model parameter vector, named
#' @return integer calendar year
#' @noRd
immigrant_tb_pivot_year <- function(PV) {
  pivot <- immigrant_tb_pivot_default
  if ("ImmigPrevPivotYr" %in% names(PV)) pivot <- PV[["ImmigPrevPivotYr"]]
  if (pivot != round(pivot) || pivot < 1950 || pivot > 2100) {
    stop("ImmigPrevPivotYr must be a whole year from 1950 to 2100, not ", pivot, call. = FALSE)
  }
  as.integer(pivot)
}

#' Tilt the immigrant TB trend around its pivot year and decline it after
#'
#' Raises each year's ratio to the pivot year's value to the power
#' \code{exp(steepness)} from 1950 through the pivot year, keeping the pivot
#' year's value. Multiplies each later year by \code{(future / 0.99)^k}, where k
#' counts the years after the pivot.
#'
#' @param trend yearly immigrant TB trend, 1950 to 2100, named by year
#' @param steepness \code{TunLtbiTrend} or \code{TunActTrend}
#' @param future \code{ImmigPrevFutLat} or \code{ImmigPrevFutAct}
#' @param pivot pivot year, from \code{immigrant_tb_pivot_year}
#' @return yearly trend, 1950 to 2100, named by year
#' @noRd
tilted_immigrant_tb_trend <- function(trend, steepness, future, pivot) {
  last_past <- year_to_idx(pivot)
  later <- last_past + seq_len(year_to_idx(2100) - last_past)
  c(trend[seq_len(last_past)]^exp(steepness) * trend[[last_past]]^(1 - exp(steepness)),
    trend[later] * (future / 0.99)^seq_along(later))
}

#' Model parameters for one parameter set
#'
#' Applies a parameter set, and any interventions, scenarios, program changes
#' and targeted testing, to the input series \code{model_load} built for the
#' location, giving the time-varying rates and the other values \code{cSim}
#' takes.
#'
#'@name  param_init
#'@param PV model parameter vector. Its \code{ImmigPrevPivotYr} is the last year
#'  of the immigrant TB trend that \code{TunLtbiTrend} and \code{TunActTrend}
#'  tilt; later years decline by \code{ImmigPrevFutLat} and
#'  \code{ImmigPrevFutAct}, and exogenous infection is scaled to the active trend
#'  in that year. Without \code{ImmigPrevPivotYr} the year is 2020.
#'
#'  Its \code{Dx} coefficients shape the attendance curve of the diagnosis
#'  rate. With \code{DxEndYr}, the curve is fitted through that year and held
#'  after, and the set needs as many coefficients as \code{model_load} built.
#'  Without \code{DxEndYr}, \code{Dx1} to \code{Dx5} fit the curve through 2010
#'  and it continues its 2010 change at a slowing rate; for locations other
#'  than the US, the diagnosis rate then moves to its 2010 to 2020 average over
#'  2020 and 2021 and holds it from 2022.
#'@param loc location code; the location \code{model_load} loaded
#'@param Int1 boolean for intervention 1
#'@param Int2 boolean for intervention 2
#'@param Int3 boolean for intervention 3
#'@param Int4 boolean for intervention 4
#'@param Int5 boolean for intervention 5
#'@param Scen1 boolean for scenario 1
#'@param Scen2 boolean for scenario 2
#'@param Scen3 boolean for scenario 3
#'@param prg_chng vector of program change values
#'@param ttt_list list of ttt changes
#'@param immig fractional reduction in immigration from March 2020 through 2021,
#'  returning to the February 2020 level over 2022-2023; applied only where the
#'  location's immigration input is forecast from data ending before 2020; 99
#'  for none
#'@param intv_yr year the interventions and scenarios start: interventions 1 to 4
#'  phase in from January of this year to January five years later, scenario 2
#'  from January of this year to January of the next, and scenario 3 starts in
#'  January of the next year
#'@return InputParams list
#'@export
param_init <- function(PV, loc, Int1 = 0, Int2 = 0, Int3 = 0, Int4 = 0, Int5 = 0, Scen1 = 0,
                       Scen2 = 0, Scen3 = 0, prg_chng, ttt_list, immig = 99, intv_yr = 2022) {
  ################################################################################
  ##### DEFINE VARIABLES THAT WILL DETERMINE HOW LONG THE TIME               #####
  ##### DEPENDENT VARIABLES SHOULD BE                                        #####
  ################################################################################
  month<-year_month_to_idx(2100, 1); # total monthly time steps: Jan 1950 through Jan 2100
  # C++ model monthly index: ((yr-1949)*12)+1 — offset from year_month_to_idx by 12
  # because C++ uses a 1949-based convention for intervention timing
  intv_m<-((intv_yr-1949)*12)+1
  prg_yr <-prg_chng["start_yr"]
  prg_m  <-((prg_yr-1949)*12)+1
  ttt_month <-seq(year_month_to_idx(ttt_list[["StartYr"]], 6), year_month_to_idx(ttt_list[["EndYr"]], 6), 12) #passed to c++ so one less than r iterator
  #ttt_month <-ttt_month[-1]; ttt_month <- ttt_month - 1
  ################################################################################
  ##### CHECK IF ALL INTERVENTIONS OPTION IS SELECTED AND UPDATE INT VARS ########
  ################################################################################
  if(Int5==1) {
    Int1 = Int2 = Int3 = Int4 = 1
  }
  series <- input_series()
  if (!identical(series$loc, loc)) {
    stop("param_init() for '", loc, "' needs model_load(\"", loc, "\"); '", series$loc,
         "' is loaded", call. = FALSE)
  }
  check_attendance_coefficients(PV)
  InitPop <- series$init_pop
  NetMig <- series$net_migration
  ################################################################################
  ##########                PARAMETER DEFINITIONS                      ###########
  ##########                RISK FACTOR DISTRIBUTIONS   ##########################
  #turned off because the rebalancing has been moved back into the model
  adj_fact <- exp(PV[["adj_ag1"]]*(10:0)/11 + PV[["adj_ag11"]]*(0:10)/11)

  ################################################################################
  #######################           BIRTHS                 #######################
  ####### INDEXED BY TIME, ABSOLUTE NUMBER OF NEW ADULT ENTRANTS OVER TIME #######

  Birthst <- series$births * PV["TunBirths"] / 12
  Birthst   <- Birthst[1:month]

  ################################################################################
  ##########################      MORTALITY RATES       ##########################
  ########################## BACKGROUND MORTALITY BY TIME ########################

  mubt      <- matrix(NA,month,11)
  for(i in 1:11){
    mubt[, i] <- series$mortality_monthly[, i] * PV[["TunMubt"]] / 12
  }
  mubt<-mubt[1:month,]
  for(i in 1:11){
    mubt[,i] <- mubt[,i]*exp(PV[["TunmuAg"]]*i)
  }

  #########################     DISEASE SPECIFIC       ###########################
  #############    ACTIVE TB RATES DEFAULT TO THE SMEAR POS LEVELS   #############

  muIp  	  <- PV["muIp"]/12

  ######################## MULTIPLER OF MORT RATE ABOVE ########################

  TunmuTbAg <- PV["TunmuTbAg"]

  ###############  RATE RATIO OF MORTALITY INCREASE FOR HIGH RISK ###############

  RRmuHR    <- c(1,PV["RRmuHR"])

  ############### CREATE A MATRIX OF RF MORTALITIES BY AGE GROUP ###############
  mort_dist<-rowSums(dist_gen)

  RF_fact=20

  RRmuRF    <- rep(NA,4);
  names(RRmuRF) <- c("RF1","RF2","RF3","RF4")

  RRmuRF<-exp((0:3)/3*log(RF_fact))
  RRmuRF<-RRmuRF/sum(RRmuRF*mort_dist)
  #check
  #RRmuRF%*%mort_dist
  ##### combine the two RRs to a single factor
  RRs_mu <-matrix(NA,2,4)
  RRs_mu[1,] <-RRmuRF
  RRs_mu[2,] <-RRmuRF*RRmuHR[2]

  ############### CREATE A MATRIX OF TB MORTALITIES BY AGE GROUP ###############

  vTMort   <- matrix(0,11,6);
  rownames(vTMort) <- c("0_4",paste(0:8*10+5,1:9*10+4,sep="_"),"95p")
  colnames(vTMort) <- c("Su","Sp","Ls","Lf","Ac","Tx")
  vTMort[,5:6] <- muIp #active disease rates default to smear positive
  RRmuTbAg <- exp(c(0,0,1:9)*TunmuTbAg)
  for(i in 1:ncol(vTMort)) {
    vTMort[,i] <- vTMort[,i] * RRmuTbAg
  }

  ######################         IMMIGRATION             ########################
  ######################         OVERALL IMM.            ########################
  immig_growth <- c(rep(0, year_to_idx(2020)), cumsum(rep(PV["ImmigVolFut"], 80)))
  TotImmig0 <- (c(series$immigration) + immig_growth) / 12 * PV["ImmigVol"]
  if (loc=="ND"){
    TotImmig0[year_to_idx(2010):year_to_idx(2020)]<-seq(from=TotImmig0[year_to_idx(2010)], to=TotImmig0[year_to_idx(2010)]*3, length.out=11)
  }
  TotImmAge0      <-matrix(0,year_to_idx(2100),11)
  for (i in 1:year_to_idx(2100)){
    for (j in 1:11){
      TotImmAge0[i, j] <- TotImmig0[i] * as.matrix(series$immigration_age_dist[j, i])
    } }
  TotImmAge <-matrix(0,month,11)
  # for (i in 1:month){
  for (j in 1:11){
    TotImmAge[,j]        <- SmoCurve(TotImmAge0[,j])
  }
  if (immig != 99 && immigration_forecast_in_2020(series)) {
    #Hold reduction through December 2021
    TotImmAge[year_month_to_idx(2020,3):year_month_to_idx(2021,12),]<-TotImmAge[year_month_to_idx(2020,3):year_month_to_idx(2021,12),]-(TotImmAge[year_month_to_idx(2020,3):year_month_to_idx(2021,12),]*immig);
    # Bring up immigration to 50% by end of 2022 (smoothly)
    for (agegrp in 1:ncol(TotImmAge)){
      TotImmAge[year_month_to_idx(2022,1):year_month_to_idx(2023,12),agegrp] <- seq(TotImmAge[year_month_to_idx(2021,12),agegrp],TotImmAge[year_month_to_idx(2020,2),agegrp], length.out=24)
    }
  }
  ######################           LTBI IMM.             ########################
  trend <- series$immigrant_tb_trend
  pivot <- immigrant_tb_pivot_year(PV)
  PrevTrend25_340l <- tilted_immigrant_tb_trend(trend, PV[["TunLtbiTrend"]],
                                                PV[["ImmigPrevFutLat"]], pivot)
  PrevTrend25_341l <-   PrevTrend25_340l
  PrevTrend25_34_ls  <- SmoCurve(PrevTrend25_341l)
  PrevTrend25_34_ls <- PrevTrend25_34_ls/PrevTrend25_34_ls[year_month_to_idx(2011, 6)]
  # plot(PrevTrend25_34_ls[ (65*12):(75*12)], type="l")
  ImmLat          <- matrix(NA,length(PrevTrend25_34_ls),11)

  for(i in 1:11) ImmLat[,i] <- (1-exp((-(c(2.5,1:9*10,100)/100)[i]^PV["LtbiPar1"])*PrevTrend25_34_ls*PV["LtbiPar2"]))*TotImmAge[,i]
  ######################         ACTIVE TB IMM.           ########################
  # PrevTrend25_340a <- c(ImmigInputs[["PrevTrend25_34"]][1:69]^exp(PV["TunActTrend"])*ImmigInputs[["PrevTrend25_34"]][69]^exp((1-PV["TunActTrend"])),

  PrevTrend25_340a <- tilted_immigrant_tb_trend(trend, PV[["TunActTrend"]],
                                                PV[["ImmigPrevFutAct"]], pivot)

  PrevTrend25_34a  <- SmoCurve(PrevTrend25_340a)

  ImmAct <- outer(PrevTrend25_34a * exp(PV["RRtbprev"]), series$immigrant_tb_rr_age) *
    TotImmAge * PV["pImmAct"]
  ImmFst <- outer(PrevTrend25_34a * exp(PV["RRtbprev"]), series$immigrant_tb_rr_age) *
    TotImmAge * (1 - PV["pImmAct"])
  ImmNon         <- TotImmAge-ImmAct-ImmFst-ImmLat
  for (i in 1:length(ImmNon)) if (ImmNon[i]<0) ImmNon[i]<-0

  ###################### TRUNCATE THESE VALS
  ImmAct<-ImmAct[1:month,];ImmFst<-ImmFst[1:month,]; ImmLat<-ImmLat[1:month,]; ImmNon<-ImmNon[1:month,]
  # ImmNon[1:6,]<- ImmAct[1:6,]<-ImmFst[1:6,]<-ImmLat[1:6,]<-0

  #### #### #### SCEN 2 #### #### #### #### #### #### #### #### #### #### #### #### #### #### #### #### #### ####

  if(Scen2==1) {
    for(i in 1:11) ImmLat[,i] <- ImmLat[,i]*(1-LgtCurve(intv_yr,intv_yr+1,1))
    for(i in 1:11) ImmAct[,i] <- ImmAct[,i]*(1-LgtCurve(intv_yr,intv_yr+1,1))
    for(i in 1:11) ImmFst[,i] <- ImmFst[,i]*(1-LgtCurve(intv_yr,intv_yr+1,1))
    ImmNon        <- TotImmAge[1:month,]-ImmAct-ImmFst-ImmLat
    for (i in 1:length(ImmNon)) if (ImmNon[i]<0) ImmNon[i]<-0

  }


  #### #### #### SCEN 3 #### #### #### #### #### #### #### #### #### #### #### #### #### #### #### #### #### ####

  if(Scen3==1) {
    adjf <- (1-0.5)^(1/10/12);  adjfV <- adjf^(0:(length(intv_m:month)-1))
    for(i in 1:11) ImmLat[intv_m:month,i] <- ImmLat[intv_m:month,i]*adjfV
    for(i in 1:11) ImmAct[intv_m:month,i] <- ImmAct[intv_m:month,i]*adjfV
    for(i in 1:11) ImmFst[intv_m:month,i] <- ImmFst[intv_m:month,i]*adjfV
    ImmNon         <- TotImmAge[1:month,]-ImmAct-ImmFst-ImmLat
    for (i in 1:length(ImmNon)) if (ImmNon[i]<0) ImmNon[i]<-0

  }

  ######################   EXOGENEOUS INFECTION RISK      ########################

  ExogInf        <- matrix(NA,length(PrevTrend25_34a),5)
  ExogInf        <- PV["ExogInf"] * PrevTrend25_34a / PrevTrend25_340a[[year_to_idx(pivot)]] / 12
  ExogInf        <- ExogInf[1:month]
  #removed *(ImmigInputs[[7]][4]*DrN[,i]+(1-ImmigInputs[[7]][4])*DrE[,i])

  ######################             EMIGRATION          #########################

  rEmmigFB <- c(PV["rEmmigF1"],PV["rEmmigF2"])/12

  ######################          NET MIGRATION          #########################
  net_mig_usb  <- (NetMig[,"usb" ]*PV["TunNetMig"])^(1/12)-1
  net_mig_nusb <- (NetMig[,"nusb"]*PV["TunNetMig"])^(1/12)-1
  ######################       HIGH-RISK ENTRY/EXIT      ########################

  p_HR     <- PV["pHR"]
  yr       <- c(2.5,1:10*10)
  r0_5     <- 1/3; r45_55 <- 1/20
  HR_exit  <- r0_5*((r45_55/r0_5)^(1/(50-2.5)))^(yr-2.5)
  HR_entry <- HR_exit*p_HR*1.3
  HrEntEx  <- cbind(HR_entry,HR_exit)/12

  ######################       TB TRANSMISSION           #######################

  CR           <- PV["CR"]/12
  RRcrAG       <- c(0.517233655,
                    0.77454377,
                    1,
                    0.765666833,
                    0.783155643,
                    0.754892753,
                    0.581666584,
                    0.321227236,
                    0.244200692,
                    0.244200692,
                    0.244200692)
  RelInfRg     <- c(1.0,PV["RelCrHr"],1.0,PV["RelCrHr"])*CR
  TunTbTransTx <- 0 #PV["TunTbTransTx"]  # set to zero?
  Vmix         <- 1-c(PV["sigmaHr"],PV["sigmaFb"])
  RelInf       <- rep(0,6)
  names(RelInf) <- c("Su","Sp","Ls","Lf","Ac","Tx")
  RelInf[5] <- 1; #set to 1 as what it was in the old model
  RelInf[6] <- RelInf[5]*TunTbTransTx

  ######################      TB NATURAL HISTORY       ##########################
  ######################        EARLY EPIDEMIC         ##########################

  Early0 <- PV["Early0"]
  EarlyTrend <- c(rep(1+Early0,200*12),seq(1+Early0,1.0,length.out=50*12+2))

  ######################     PROGRESSION TO DISEASE     ##########################

  pfast      <- PV["pfast"]
  ORpfast1   <- PV["ORpfast1"] ## age group 1
  ORpfast2   <- PV["ORpfast2"] ## age group 2
  ORpfastRF  <- 40 ##riskfactor
  ORpfastPI  <- PV["ORpfastPI"]

  ##############            ORIGINAL Mpfast[ag][hv]             ################
  ##############          CREATE NEW Mpfast[ag][im]               ##############
  ############## MIGHT WRITE A NEW SCRIPT FOR THIS PART
  Mpfast       <- matrix(NA,11,4)
  ############## CREATE AN ODDS FROM THE PROB OF FAST PROGRESSION ##############
  Mpfast[,]    <- pfast/(1-pfast)
  Mpfast[1,]   <- Mpfast[1,]*ORpfast1 # progression for age group 1
  Mpfast[2,]   <- Mpfast[2,]*ORpfast2 # progression for age group 2


  #################       CREATE A NEW MATRIX PARTIAL. IMM.     #################
  MpfastPI     <- Mpfast

  #vector of ORpfastRF
  vORpfastPIRF<-vORpfastRF  <-c(1,1,1,1)
  vORpfastRF  <-(exp((0:3)/3*log(ORpfastRF)))
  vORpfastRF  <-vORpfastRF/sum(vORpfastRF*mort_dist)

  vORpfastPIRF  <- vORpfastRF*ORpfastPI

  ############ UPDATE PROBS FOR LEVEL 2 OF REACTIVATION ###########
  Mpfast[,1]   <- vORpfastRF[1]*Mpfast[,1]
  MpfastPI[,1]   <- vORpfastPIRF[1]*MpfastPI[,1]
  ############ UPDATE PROBS FOR LEVEL 2 OF REACTIVATION ###########
  Mpfast[,2]   <- vORpfastRF[2]*Mpfast[,2]
  MpfastPI[,2]   <- vORpfastPIRF[2]*MpfastPI[,2]
  ############ UPDATE PROBS FOR LEVEL 3 OF REACTIVATION ###########
  Mpfast[,3]   <- vORpfastRF[3]*Mpfast[,3]
  MpfastPI[,3]   <- vORpfastPIRF[3]*MpfastPI[,3]
  ############ UPDATE PROBS FOR LEVEL 4 OF REACTIVATION ###########
  Mpfast[,4]   <- vORpfastRF[4]*Mpfast[,4]
  MpfastPI[,4]   <- vORpfastPIRF[4]*MpfastPI[,4]

  ##### UPDATE BOTH MATRICES WITH PROBABILITIES, NOT RATES
  Mpfast[,]    <- Mpfast[,]  /(1+Mpfast[,]);
  MpfastPI[,]  <- MpfastPI[,]/(1+MpfastPI[,]);

  rslow      <- PV["rslow"]/12
  rrslowRF    <- 40 #PV["rslowH"]/12

  RRrslowRF  <- exp((0:3)/3*log(rrslowRF))
  RRrslowRF<-RRrslowRF/sum(RRrslowRF*mort_dist)
  rfast      <- PV["rfast"]/12
  #rrSlowFB0  <- PV["rrSlowFB"] #removed
  rrSlowFB   <- c(1,1,1)

  ############# CREATE A VECTOR FOR RATE OF SLOW PROGRESSION THAT WILL
  ############# VARY BASED ON LEVELS OF TB REACTIVATION RATES
  Vrslow     <- rep(1,4)
  ############# UPDATE LEVEL FOUR OF THE RATE OF SLOW BASED ON CALCULATED RR FROM
  ############# USER INPUTTED RR FOR THE RISK FACTOR
  Vrslow<-rslow*RRrslowRF

  TunrslowAge  <- PV["TunrslowAge"]
  rrReactAg       <- exp(c(0,0,0,0,0,0,0.5,1:4)*PV["TunrslowAge"])
  Mrslow <- outer(rrReactAg,Vrslow)

  #######################       RATE OF RECOVERY          ########################

  rRecov     <-  PV["rRecov"]/12

  #######################       RATE OF SELF CURE         ########################

  rSlfCur      <- PV["rSlfCur"]/12

  ######################          LTBI DIAGNOSIS           ########################

  ######################        TEST SPECIFICATIONS          ######################
  ####numbers from Stout paper
  Sens_IGRA <-c(.780,.675,.712,.789,.591)
  Spec_IGRA <-c(.979,.958,.989,.985,.931)
  IGRA_frc<-.50 #updated to 50% on 6/29/2021 per Suzanne
  Sens_TST <-c(.726,.540,.691,.807,.570)
  Spec_TST <-c(.921,.965,.739,.70,.885)
  names(Sens_TST)<- names(Spec_TST)<-names(Sens_IGRA)<- names(Spec_IGRA)<-c("US","hivUS","youngNUS","NUS","hivNUS")

  ###calculate the weighted mean of sensitivity and specificity
  SensLt<-matrix(NA,length(Sens_IGRA),month)
  SpecLt<-matrix(NA,length(Spec_IGRA),month)
  rownames(SensLt)<-rownames(SpecLt)<-names(Sens_IGRA)
  ###sensitivity and specificity must be time varying parameters in order to allow the user to change the
  ###percentage of IGRA used at a specific time range
  for (i in 1:nrow(SensLt)){
    SensLt[i,]          <-rep((Sens_IGRA[i]*IGRA_frc + (1-IGRA_frc)*Sens_TST[i]),month)
    SpecLt[i,]          <-rep((Spec_IGRA[i]*IGRA_frc + (1-IGRA_frc)*Spec_TST[i]),month)
  }
  ### In intervention 2, we would like to assume a smooth transition to 100% igra as the
  ### test of choice. In order to take account of this, we will transition the test
  ### sensitivities and specificities to IGRA levels.
  if (Int2 == 1) {
    for (i in 1:nrow(SensLt)){
    SensLt[i,] <- LgtCurve(intv_yr,intv_yr + 5,Sens_IGRA[i] - SensLt[i,]) + SensLt[i,]

    SpecLt[i,] <- LgtCurve(intv_yr, intv_yr + 5,Spec_IGRA[i] - SpecLt[i,]) + SpecLt[i,]
  } }


  ######################     IGRA FRACTION PROGRAM CHANGE    ########################
  # for (i in 1:nrow(SensLt)){
  #   SensLt[i,913:ncol(SensLt)]    <-rep(Sens_IGRA[i],1+month-913)
  #   SpecLt[i,913:ncol(SpecLt)]    <-rep(Spec_IGRA[i],1+month-913)
  # }
  if (prg_chng["IGRA_frc"] != IGRA_frc){
  for (i in 1:nrow(SensLt)){
    SensLt[i,prg_m:ncol(SensLt)]    <-rep((Sens_IGRA[i]*prg_chng["IGRA_frc"] + (1-prg_chng["IGRA_frc"])*Sens_TST[i]),1+month-prg_m)
    SpecLt[i,prg_m:ncol(SpecLt)]    <-rep((Spec_IGRA[i]*prg_chng["IGRA_frc"] + (1-prg_chng["IGRA_frc"])*Spec_TST[i]),1+month-prg_m)
  }
  }

  ### ADJUST THIS FOR THE FOREIGN BORN
  ######################        SCREENING RATES          ######################
  rLtScrt       <- cbind(LgtCurve(1985,2015,(PV["rLtScr"]))/12, LgtCurve(1985,2015,(PV["rLtScr"]))/12)
  ######################  SCREENING RATE PROGRAM CHANGE ########################
  if (prg_chng["scrn_cov"] !=1) {
    rLtScrt[prg_m:nrow(rLtScrt),]<-rLtScrt[prg_m:nrow(rLtScrt),]*prg_chng["scrn_cov"];
  }
  ################################################################################
  #################### TTT ADDITIONAL SCREENING PROBABILITIES ####################
  ################################################################################
  ###this is dependent on a basecase run so load in that data
  ttt_sampling_dist<-matrix(0,4,4)
  ttt_na<-99
  ttt_ag<-99
  ttt_pop_scrn<-0

  if (ttt_list[[3]]!=0 & ttt_list[[4]]!=0){
    # Base-case results for this location: prefer a {loc}_results_1.rds alongside
    # the other location files in the external data dir; the .rda in inst/ is the
    # convention the packaged state files follow.
    results_file <- find_loc_file(loc, "results_1", data_dir = get_data_dir(),
                                  required = FALSE)
    if (!is.null(results_file)) {
      out <- readRDS(results_file)
    } else {
      rda_file <- system.file(paste0(loc, "/", loc, "_results_1.rda"), package = "MITUS")
      if (!nzchar(rda_file)) {
        stop("No base-case results file (", loc, "_results_1) found for location '", loc,
             "'; a targeted testing and treatment scenario requires one")
      }
      load(rda_file)
    }
    # one parameter set as a year x output matrix, whether stored as 2-D or 3-D
    bc_results <- if (length(dim(out)) == 3) out[1,,] else out
    x<-create_ttt_dist(ttt_list = ttt_list,
                       results = bc_results,
                       PV = PV)
    # if (ttt_list[[7]]!=1 | ttt_list[[8]]!=1){
    ttt_sampling_dist<-matrix(x[[1]],1,16)
    # }
    ttt_pop_scrn<-x[[2]]
    ttt_ag<-switch(ttt_list[["AgeGrp"]], "All"=0:10,
                   "0 to 24"=0:2,
                   "25 to 64"=3:6,
                   "65+"=7:10
    )
    ttt_na<-switch(ttt_list[["NativityGrp"]], "All"=0:2,
                   "USB"=0,
                   "NUSB"=1:2
    )
  }

  if(length(ttt_na) == 1 && ttt_na == 99) {ttt_month <- c(9999)}

  ###adjustments to the screening rates dependent on risk and TB status
  rrTestHr    <- PV["rrTestHr"] # RR of LTBI screening for HIV and HR as cmpared to general
  rrTestLrNoTb  <- PV["rrTestLrNoTb"] # RR of LTBI screening for individuals with no risk factors
  ### because of the introduction of new time varying parameters, we will create 2 matrices to
  ### hold the three different sensitivity and specificity measures; one will be for those whose
  ### true LTBI status is positive and the other is for those whose true TB status is negative.
  LtDxPar_nolt <- LtDxPar_lt <- matrix(NA,nrow(SensLt),month);

  ##adjust for no latent
  LtDxPar_lt   <-SensLt
  LtDxPar_nolt <- 1-SpecLt
  #adjust for High Risk Populations
  LtDxPar_lt[2,]     <-rrTestHr*LtDxPar_lt[1,]
  LtDxPar_nolt[2,]   <-rrTestHr*LtDxPar_nolt[1,]
  #High risk foriegn born
  LtDxPar_lt[5,]     <-rrTestHr*LtDxPar_lt[4,]
  LtDxPar_nolt[5,]   <-rrTestHr*LtDxPar_nolt[4,]
  #adjust for no latent
  LtDxPar_nolt[1,]   <-LtDxPar_nolt[1,]*rrTestLrNoTb
  rownames(LtDxPar_lt) <- rownames(LtDxPar_nolt) <- c("US","HR.US","youngNUS","NUS","HR.NUS")

  #### #### #### INT 1 #### #### #### #### #### #### #### #### #### #### #### #### #### #### #### #### #### ####
  pctDoc <- (1-0.28)
  Int1Test <- Int1Init <- Int1Tx <- matrix(0,101,11)
  if(Int1==1) {
    ##### In order to properly cost this intervention, we need to record the number of
    ##### to individuals that transition TB states during this intervention
    ImmNon0 <- ImmNon; ImmLat0 <- ImmLat; ImmFst0 <- ImmFst; ImmAct0 <- ImmAct;
    ImmLatTx <- ImmActTx <- ImmFstTx <- ImmLatTest <- ImmActTest <- ImmFstTest <- ImmNonTest <- matrix(0, month, 11)
    TxPars <- PV["EffLt"]*(1-PV["pDefLt"])
    ##### Create the time varying, age-stratified change vectors for the number of tests
    TotImmAgeDoc  <- TotImmAge[1:month,] *(LgtCurve(intv_yr,intv_yr+5,1)*pctDoc)
    Int1Test <- rowsum(TotImmAgeDoc[-month,],rep(1:((month-1)/12),each=12))
    for(i in 1:11){
      ImmLat[,i] <- ImmLat0[,i]*(1-LgtCurve(intv_yr,intv_yr+5,1)*SensLt[4,1]*TxPars*pctDoc)
      # ImmLatTest[,i] <- ImmLat0[,i]*(LgtCurve(intv_yr,intv_yr+5,1)*pctDoc)
      ImmLatTx[,i] <- ImmLat0[,i]*(LgtCurve(intv_yr,intv_yr+5,1)*SensLt[4,1]*pctDoc)

      ImmAct[,i] <- ImmAct0[,i]*(1-LgtCurve(intv_yr,intv_yr+5,1)*SensLt[4,1]*TxPars*pctDoc)
      # ImmActTest[,i] <- ImmAct0[,i]*(LgtCurve(intv_yr,intv_yr+5,1)*pctDoc)
      ImmActTx[,i] <- ImmAct0[,i]*(LgtCurve(intv_yr,intv_yr+5,1)*SensLt[4,1]*pctDoc)

      ImmFst[,i] <- ImmFst0[,i]*(1-LgtCurve(intv_yr,intv_yr+5,1)*SensLt[4,1]*TxPars*pctDoc)
      # ImmFstTest[,i] <- ImmFst0[,i]*(LgtCurve(intv_yr,intv_yr+5,1)*pctDoc)
      ImmFstTx[,i] <- ImmFst0[,i]*(LgtCurve(intv_yr,intv_yr+5,1)*SensLt[4,1]*pctDoc)
      # ImmNonTest[,i] <- ImmNon0[,i]*(LgtCurve(intv_yr,intv_yr+5,1)*pctDoc)
    }
    ImmNon      <- TotImmAge[1:month,]-ImmAct-ImmFst-ImmLat
    for (i in 1:length(ImmNon)) if (ImmNon[i] < 0) ImmNon[i]<-0
    ##### Create the time varying, age-stratified change vectors for the number of inits and completions
    Int1Init <- rowsum(ImmLatTx[-month,],rep(1:((month-1)/12),each=12)) + rowsum(ImmActTx[-month,],rep(1:((month-1)/12),each=12)) +
                rowsum(ImmFstTx[-month,],rep(1:((month-1)/12),each=12))
    Int1Tx <- Int1Init * (1-PV["pDefLt"])
  }
  #### #### #### INT 1 #### #### #### #### #### #### #### #### #### #### #### #### #### #### #### #### #### ####

  ######################          LTBI DIAGNOSIS           ########################
  ##read in the default program change values
  default_pc<-def_prgchng(PV)
  ######################          LTBI DIAGNOSIS           ########################
  ### PROBABILITY OF LATENT TREATMENT INTIATION
  pTlInt        <- rep(.773,month)
  ###################### LTBI TX INITIATION PROGRAM CHANGE ########################
  if (prg_chng["ltbi_init_frc"] !=pTlInt[prg_m]){
    pTlInt[prg_m:length(pTlInt)] <- prg_chng["ltbi_init_frc"];
  }
  ########################################################################################
  ##### ##### LTBI TREATMENT COMPLETION RATE
  ########################################################################################
  bccomprate<-((default_pc[["frc_3hp"]]*default_pc[["comp_3hp"]])+(default_pc[["frc_3hr"]]*default_pc[["comp_3hr"]])+
                 (default_pc[["frc_4r"]]*default_pc[["comp_4r"]]))
  # print(bccomprate)
  if (prg_chng[["frc_3hp"]] != default_pc[["frc_3hp"]] | prg_chng[["comp_3hp"]] != default_pc[["comp_3hp"]] |
      prg_chng[["frc_3hr"]] != default_pc[["frc_3hr"]] | prg_chng[["comp_3hr"]] != default_pc[["comp_3hr"]] |
      prg_chng[["frc_4r"]] != default_pc[["frc_4r"]] | prg_chng[["comp_4r"]] != default_pc[["comp_4r"]]){
    #calculate the weighted treatment completion rate
    comprate<-(prg_chng[["frc_3hp"]]*prg_chng[["comp_3hp"]]+prg_chng[["frc_3hr"]]*prg_chng[["comp_3hr"]]+
                 prg_chng[["frc_4r"]]*prg_chng[["comp_4r"]])/1
    pDefLt         <- c(rep(1-bccomprate,prg_m-1),rep(1-comprate,1+month-prg_m))
  } else {
    pDefLt         <- rep(1-bccomprate,month)
  }

  ########################################################################################
  ##### ##### LTBI TREATMENT EFFECTIVENESS
  ########################################################################################

  EffLt         <- rep(PV["EffLt"],month)

  ### because of the introduction of new time varying parameters, we will create a matrix to
  ### hold the latent treatment parameters
  LtTxPar       <- matrix(NA,3,month)
  LtTxPar       <- cbind(pTlInt,pDefLt,EffLt)

  pImmScen    <- PV["pImmScen"] # lack of reactivitiy to IGRA for Sp

  #### #### #### INT 2 #### #### #### #### #### #### #### #### #### #### #### #### #### #### ####
  ### HOW TO ADD PROGRAM CHANGE HERE?

  if(Int2==1) {
    ## INCREASE SCREENING AMONG THE HIGH RISK POPULATION
    rLtScrt[,2]     <- rLtScrt[,2]  + LgtCurve(intv_yr,intv_yr+5,1)*rLtScrt[,2]
    ## INCREASE THE EFFECTIVENESS OF TREATMENT
    LtTxPar[,3] <-    LtTxPar[,3]+LgtCurve(intv_yr,intv_yr+5, (1-EffLt[intv_m])/2)
    ## INCREASE TREATMENT COMPLETION RATE
    LtTxPar[,2] <-    LtTxPar[,2]-LgtCurve(intv_yr,intv_yr+5, pDefLt[intv_m]/2)

  }
  pImmScen   <- PV["pImmScen"] # lack of reactivitiy to IGRA for Sp

  ################################################################################
  #######################         TB DIAGNOSIS            ########################
  #######################      TEST CHARACTERISTICS       ########################

  SensSp    <- PV["SensSp"]

  ######################           PROVIDER DELAY         ########################
  DelaySp    <- rep(PV["DelaySp"],month)

  if (prg_chng["tb_tim2tx_frc"] !=100){
    DelaySp[prg_m:length(DelaySp)] <- PV["DelaySp"]*(prg_chng["tb_tim2tx_frc"])/100;
  }

  #######################     PROVIDER DELAY RR ELDERLY     ########################

  TunRRdxAge    <- PV["TunRRdxAge"]
  RRdxAge       <- 1+(c(rep(1,6),cumprod(seq(1.05,1.3,length.out=5)))-1)*TunRRdxAge

  #######################         ATTENDANCE RATE           ########################
  rDx            <- attendance_curve(PV, series$forward_rules[["diagnosis"]])
  rDxt0          <- SmoCurve(rDx)/12;
  rDxt1          <- cbind(rDxt0,rDxt0)
  rDxt1<-rDxt1[1:month,]

  # Put it all together
  rDxt           <- 1/(1/rDxt1+DelaySp)*SensSp
  # The high-risk rate scales each month's rate above the lowest monthly rate.
  # With DxEndYr the lowest rate comes from the months through DxEndYr, so the
  # diagnosis forward rule changes no month before it.
  low_through <- nrow(rDxt)
  if ("DxEndYr" %in% names(PV)) {
    low_through <- min(low_through, year_month_to_idx(attendance_end_year(PV), 12))
  }
  low_rate       <- min(rDxt[seq_len(low_through), 1])
  rDxt[, 2]      <- (rDxt[, 1] - low_rate) / PV["rrDxH"] + low_rate # check this with Nick
  colnames(rDxt) <- c("Active","Active_HighRisk")

  if (loc != "US" && !"DxEndYr" %in% names(PV)) {
     rDxt<-adj_rDxt(rDxt)
  }
  #### #### #### INT 3 #### #### #### #### #### #### #### #### #### #### #### #### #### #### ####

  if(Int3==1) { for(i in 1:2) { rDxt[,i] <- rDxt[,i]+ rDxt[,i]*LgtCurve(intv_yr,intv_yr+5,1)}}

  #### #### #### INT 3 #### #### #### #### #### #### #### #### #### #### #### #### #### #### ####

  ######  TREATMENT OUTCOMES  ######
  TunTxMort	<- PV["TunTxMort"]	# Multiplier to adjust mortality rates while on treatment into reasonable range (based on observed data) 0 = no TB mort on TX

  # Regimen duration (no uncertainty?)
  d1st <- 1/9

  ## Regimen efficacy
  pCurPs  <- PV["pCurPs"]    # probability of cure with pansensitive TB, 1st line regimen (Menzies 09)
  # TxE1		<- PV["TxEf1"]     # RR cure given mono-resistance, 1st line regimen 0.90
  # TxE2		<- PV["TxEf2"]     # RR cure given multiresistance, 1st line or 2nd line 0.50
  # TxE3		<- PV["TxEf3"]     # RR cure given effective 2nd line 0.90

  ###########################        REGIMEN DEFAULT       ##########################

  rDef0         <- rep(NA,year_to_idx(2100))
  rDef0[year_to_idx(1950):year_to_idx(1979)]   <- PV["TxDefEarly"]
  rDef0[year_to_idx(as.integer(names(series$tx_default)))] <-
    ORAdd(series$tx_default, PV["TunTxDef"])
  rDef1         <- predict(smooth.spline(x=c(1950:1979,1993:2100),y=rDef0[-(year_to_idx(1980):year_to_idx(1992))],spar=0.4),x=1950:2100)$y
  rDeft         <- SmoCurve(rDef1)/12;
  rDeft<-rDeft[1:month]


  if (prg_chng["tb_txdef_frc"] != default_pc["tb_txdef_frc"]){
    rDeft[prg_m:length(rDeft)] <- prg_chng["tb_txdef_frc"];
  }

  rDeftH        <- rDeft*PV["RRdefHR"] # second col is HR default rate
  rDeftH<-rDeftH[1:month]

  #########################        REGIMEN QUALITY       ##########################

  TxQual0         <- rep(NA,year_to_idx(2100))
  TxQual0[year_to_idx(1950):year_to_idx(1979)]   <- PV["TxQualEarly"]
  TxQual0[year_to_idx(as.integer(names(series$tx_quality)))] <-
    ORAdd(series$tx_quality, PV["TunTxQual"])
  TxQual1         <- predict(smooth.spline(x=c(1950:1979,1993:2100),y=TxQual0[-(year_to_idx(1980):year_to_idx(1992))],spar=0.4),x=1950:2100)$y
  TxQualt         <- SmoCurve(TxQual1);
  TxQualt<-TxQualt[1:month]

  RRcurDef        <- PV["RRcurDef"]

  #########################         RETREATMENT         ##########################

  pReTx   <- LgtCurve(1985,2000,PV["pReTx"])   	# Probability Tx failure identified, patient initiated on tx experienced reg (may be same)
  pReTx   <- pReTx[1:month]
  #####################         NEW TB TREATMENT VECTOR       ####################

  TxVec           <- rep(NA,2)
  names(TxVec) <- c("TxCompRate","TxEff")
  TxVec[1]       <-  d1st
  TxVec[2]       <-  pCurPs
  NixTrans<- rep(1,month)
  #### #### #### INT 4 #### #### #### #### #### #### #### #### #### #### #### #### #### #### ####

  if(Int4==1) {  rDeftH <- rDeftH*(1-LgtCurve(intv_yr,intv_yr+5,0.5))
                  for (i in 1:length(rDeftH)) if (rDeftH[i] > 1) rDeftH[i] <-1
                  }
  if(Int4==1) {  rDeft<-rDeft[1:month]
              rDeft<- rDeft * (1-LgtCurve(intv_yr,intv_yr+5,0.5))
              for (i in 1:length(rDeft)) if (rDeft[i] > 1) rDeft[i] <-1
  }

  #### #### #### INT 4 #### #### #### #### #### #### #### #### #### #### #### #### #### #### ####
  ## Tx quality
  TxQual0         <- rep(NA,year_to_idx(2100))
  TxQual0[year_to_idx(1950):year_to_idx(1979)]   <- PV["TxQualEarly"]
  TxQual0[year_to_idx(as.integer(names(series$tx_quality)))] <-
    ORAdd(series$tx_quality, PV["TunTxQual"])
  TxQual1         <- predict(smooth.spline(x=c(1950:1979,1993:2100),y=TxQual0[-(year_to_idx(1980):year_to_idx(1992))],spar=0.4),x=1950:2100)$y
  TxQualt        <- SmoCurve(TxQual1);
  TxQualt         <-TxQualt[1:month]
  RRcurDef      <- PV["RRcurDef"]

  #### #### #### INT 4 #### #### #### #### #### #### #### #### #### #### #### #### #### #### ####

  if(Int4==1) {
    TxQualt<- 1-(1-TxQualt)*(1-LgtCurve(intv_yr,intv_yr+5,0.5))
    for (i in 1:length(TxQualt)) if (TxQualt[i] > 1) TxQualt[i] <-1
    }

  #### #### #### INT 4 #### #### #### #### #### #### #### #### #### #### #### #### #### #### ####

  #### #### #### SCEN 1 #### #### #### #### #### #### #### #### #### #### #### #### #### #### ####

  # NixTrans <- 1-LgtCurve(intv_yr,intv_yr+1,1)
  # if(Scen1==0) {  NixTrans[] <- 1     }

  #### #### #### SCEN 1 #### #### #### #### #### #### #### #### #### #### #### #### #### #### ####

  ## Retreatment
  pReTx   <- LgtCurve(1985,2000,PV["pReTx"])   	# Probability Tx failure identified, patient initiated on tx experienced reg (may be same)

  ### REMOVED ACQUIRED RESISTANCE PARAMETERS
  ### REPLACED TX MAT WITH VECTOR FOR SINGLE VALUES
  #####################   NEW TB TREATMENT TABLE ################
  TxVec          <- rep(NA,2)
  names(TxVec) <- c("TxCompRate","TxEff")
  TxVec[1]       <-  d1st
  TxVec[2]       <-  pCurPs
  ### REMOVED ART PARAMETERS
  for(i in 1:2){
  for (j in 1:nrow(rDxt)){
    if (rDxt[j,i]>1) {rDxt[j,i]<-1
  }   }}

  InputParams<-list()
  InputParams[["rDxt"]]      = rDxt
  InputParams[["TxQualt"]]   = TxQualt
  InputParams[["InitPop"]]   = InitPop
  InputParams[["Mpfast"]]    = Mpfast
  InputParams[["ExogInf"]]   = ExogInf
  InputParams[["MpfastPI"]]  = MpfastPI
  InputParams[["Mrslow"]]    = Mrslow
  InputParams[["rrSlowFB"]]  = rrSlowFB
  InputParams[["rfast"]]     = rfast
  InputParams[["RRcurDef"]]  = RRcurDef
  InputParams[["rSlfCur"]]   = rSlfCur
  InputParams[["p_HR"]]      = p_HR
  InputParams[["dist_gen"]]  = dist_gen
  InputParams[["vTMort"]]    = vTMort
  InputParams[["RRmuRF"]]    = RRmuRF
  InputParams[["RRmuHR"]]    = RRmuHR
  InputParams[["Birthst"]]   = Birthst
  InputParams[["HrEntEx"]]   = HrEntEx
  InputParams[["ImmNon"]]    = ImmNon
  InputParams[["ImmLat"]]    = ImmLat
  InputParams[["ImmAct"]]    = ImmAct
  InputParams[["ImmFst"]]    = ImmFst
  InputParams[["Int1Test"]]  = Int1Test
  InputParams[["Int1Init"]]  = Int1Init
  InputParams[["Int1Tx"]]  = Int1Tx
  InputParams[["mubt"]]      = mubt
  InputParams[["RelInf"]]    = RelInf
  InputParams[["RelInfRg"]]  = RelInfRg
  InputParams[["RRcrAG"]]    = RRcrAG
  InputParams[["Vmix"]]      = Vmix
  InputParams[["rEmmigFB"]]  = rEmmigFB
  InputParams[["TxVec"]]     = TxVec
  InputParams[["TunTxMort"]] = TunTxMort
  InputParams[["rDeft"]]     = rDeft
  InputParams[["pReTx"]]     = pReTx
  InputParams[["LtTxPar"]]   = LtTxPar
  InputParams[["LtDxPar_lt"]]   = LtDxPar_lt
  InputParams[["LtDxPar_nolt"]]   = LtDxPar_nolt
  InputParams[["rrTestLrNoTb"]] = rrTestLrNoTb
  InputParams[["rrTestHr"]] = rrTestHr
  InputParams[["ttt_month"]]<-ttt_month
  # print(ttt_sampling_dist)
  InputParams[["ttt_sampling_dist"]]<-ttt_sampling_dist
  InputParams[["ttt_na"]]<-ttt_na
  InputParams[["ttt_ag"]]<-ttt_ag
  InputParams[["ttt_pop_scrn"]]<-ttt_pop_scrn/12
  InputParams[["ttt_ltbi"]]<-ttt_list[["RRPrev"]]
  InputParams[["rLtScrt"]]   = rLtScrt
  InputParams[["RRdxAge"]]   = RRdxAge
  InputParams[["rRecov"]]    = rRecov
  InputParams[["pImmScen"]]  = pImmScen
  InputParams[["EarlyTrend"]]= EarlyTrend
  InputParams[["net_mig_usb"]]  = net_mig_usb
  InputParams[["net_mig_nusb"]]= net_mig_nusb
  InputParams[["aging_denom"]] <- series$aging_denom
  InputParams[["adj_fact"]] <- adj_fact
  InputParams[["NixTrans"]] <- NixTrans

  InputParams[["ResNam"]]    <- func_ResNam()
  return(InputParams)

  ###################################################
}
