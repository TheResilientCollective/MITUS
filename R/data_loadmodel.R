#' Load calibration data and inputs for a location
#'
#' Reads the location's model inputs and parameter files into the global
#' environment, builds the location's input series for \code{param_init}, and
#' sets the importance weights \code{wts}. For the US it also reads the
#' calibration data its likelihood uses. State and county calibration reads one
#' location's targets with \code{calib_targets}.
#'
#' Each input is read by its years and used through its last year, or through
#' an earlier year given in \code{input_through}. Later years through 2100 are
#' forecast by the input's forward rule from \code{forward_rules}. An input
#' that reaches 2100 with no year given is used as given. The aging
#' denominators hold the end of their smoothed curve.
#'
#' Background mortality takes the location's life-table rates for the years its
#' life table covers. The package's own state and national model input files
#' hold PPML's forecasts after their data, so from these files mortality is used
#' through 2016 and immigration through 2019 (2017 for the US) unless
#' \code{input_through} gives other years. The 2020 pandemic immigration
#' reduction applies only where immigration is forecast from 2020, that is,
#' where it is used through a year before 2020.
#'
#' @name model_load
#' @param loc location code: \code{"US"}, a state USPS code, or the code of
#'   another location whose files are in \code{data_dir}
#' @param data_dir optional external data directory to search before package
#'   inst/
#' @param last_weight_year last calendar year covered by the calibration
#'   importance weights \code{wts}. Likelihoods that take their year window from
#'   the calibration data use only the data years present in \code{names(wts)},
#'   so this sets the most recent year of data those targets can use.
#'   Calibration simulates through this year unless a later
#'   \code{calib_end_year} is given. Where the parameter file has
#'   \code{ImmigPrevPivotYr} or \code{DxEndYr}, this year also becomes their
#'   value in \code{P}, so a calibration tilts the immigrant TB trend and fits
#'   the attendance curve of the diagnosis rate through its last weighted year,
#'   and stores that year in the parameter sets it returns. Where the
#'   parameter file has \code{DxEndYr}, the parameters and start values also
#'   get one attendance curve coefficient, \code{Dx1}, \code{Dx2}, and so on,
#'   for each basis function the curve needs through this year: five through
#'   2010, six through 2030, and one more for each further 20 years.
#'   \code{param_init} then stops for a parameter set with \code{DxEndYr} and
#'   a different number of coefficients.
#' @param input_through named last years to use from the inputs, as a numeric
#'   vector or list, e.g. \code{c(births = 2023, immigration = 2024)}. Names
#'   are \code{mortality}, \code{immigration}, \code{immigration_age_dist},
#'   \code{births}, \code{immigrant_tb_trend}, \code{tx_default} and
#'   \code{tx_quality}. Each year must fall within its input's years. An input
#'   not named is used through its last year, or the fixed year above for the
#'   package's own files.
#' @param forward_rules named forward rules, as a character vector or list,
#'   e.g. \code{c(births = "hold", diagnosis = "slope")}. Names are those of
#'   \code{input_through} and \code{diagnosis}. Each rule is one of
#'   \describe{
#'     \item{\code{"ppml"}}{PPML's rule, the default for inputs: background
#'       mortality declines by a fixed yearly rate for each age group,
#'       immigration volume grows 0.5\% a year, the immigrant TB prevalence
#'       trend declines 1.5\% a year, and the other inputs hold their last
#'       value. For \code{diagnosis}, the attendance curve continues its last
#'       yearly change, shrinking it by 25\% a year.}
#'     \item{\code{"hold"}}{holds the last value used; the default for
#'       \code{diagnosis}}
#'     \item{\code{"slope"}}{continues the average yearly change in the log
#'       of the value over the last five years used. Background mortality
#'       continues each age group's change.}
#'   }
#'   The immigrant age distribution and the treatment inputs are proportions
#'   and take only \code{"ppml"} or \code{"hold"}, which are the same for
#'   them. The \code{diagnosis} rule applies after \code{DxEndYr} and only to
#'   parameter sets with \code{DxEndYr}. The parameters \code{ImmigPrevFutLat}
#'   and \code{ImmigPrevFutAct} add their own yearly change to the immigrant TB
#'   trend after \code{ImmigPrevPivotYr}, whatever the rule.
#' @return NULL, invisibly
model_load <- function(loc = "US", data_dir = NULL, last_weight_year = 2019,
                       input_through = NULL, forward_rules = NULL) {
  library(mnormt)
  library(parallel)
  library(lhs)
  library(Rcpp)
  library(MCMCpack)
  library(MASS)

  resolve_input_through(input_through)
  resolve_forward_rules(forward_rules)

  # Store data_dir, or NULL, so a directory from an earlier call is not reused.
  assign("data_dir", data_dir, envir = .mitus_state)

# load necessary datasets
if (loc=="US"){
  CalibDat<<-readRDS(find_loc_file("US","CalibDat",data_dir=data_dir))
  CalibDatCases<<-CalibDat
  ## ParamInit and StartVal were replaced on 8/1 to clean up, but 07-07 are last calibrated version
  param_file <- as.data.frame(readRDS(find_loc_file("US", "ParamInit", data_dir = data_dir)))
  start_file <- readRDS(find_loc_file("US", "StartVal", data_dir = data_dir))
  sized <- size_attendance_coefficients(param_file, start_file, last_weight_year)
  ParamInit <<- sized$param_init
  StartVal <<- sized$start_val
  inputs_file <- find_loc_file("US", "Inputs", data_dir = data_dir)
  Inputs <<- readRDS(inputs_file)
  Opt <<- readRDS(find_loc_file("US","Optim",data_dir=data_dir,required=FALSE))
  Par <<- readRDS(find_loc_file("US","Param",data_dir=data_dir,required=FALSE))
} else {
  # State and county calibration reads one location's targets with
  # calib_targets(), so any US target globals left from an earlier load are
  # removed.
  target_globals <- c("CalibDat", "CalibDatCases")
  rm(list = intersect(target_globals, ls(globalenv())), envir = globalenv())
  param_file <- readRDS(find_loc_file("ST", "ParamInit", fallback_loc = loc, data_dir = data_dir))
  start_file <- readRDS(find_loc_file("ST", "StartVal", fallback_loc = loc, data_dir = data_dir))
  sized <- size_attendance_coefficients(param_file, start_file, last_weight_year)
  ParamInit_st <<- ParamInit <<- sized$param_init
  StartVal_st <<- StartVal <<- sized$start_val
  inputs_file <- find_loc_file(loc, "ModelInputs", data_dir = data_dir)
  Inputs <<- readRDS(inputs_file)
  par_file<-find_loc_file(loc,"Param",data_dir=data_dir,required=FALSE)
  if(!is.null(par_file)){
    Par <<- readRDS(par_file)
  }
  #last input change was to update the RR active TB by age in immigrants
}
if (loc=="US"){
  wts <<- make_impt_weights(last_year=last_weight_year)
  P  <<- ParamInit[,1]
  names(P) <<- rownames(ParamInit)

  ii <<-  ParamInit[,5]==1
  ParamInitZ <<- ParamInit[ParamInit$Calib==1,]
  idZ0 <<- ParamInitZ[,4]==0
  idZ1 <<- ParamInitZ[,4]==1
  idZ2 <<- ParamInitZ[,4]==2
} else {
  wts <<- make_impt_weights(last_year=last_weight_year)

  #creation of background parameters
  #elements of P will be replaced from either the StartVals in the case
  #of optimization or the user inputted dataset

  P  <<- ParamInit_st[,1]
  names(P) <<- rownames(ParamInit_st)
  ii <<-  ParamInit_st[,5]==1
  ParamInitZ <<- ParamInit_st[ParamInit_st$Calib==1,]
  idZ0 <<- ParamInitZ[,4]==0
  idZ1 <<- ParamInitZ[,4]==1
  idZ2 <<- ParamInitZ[,4]==2
  ParamInit<<-ParamInit_st
}
  for (end_year_param in intersect(c("ImmigPrevPivotYr", "DxEndYr"), names(P))) {
    P[[end_year_param]] <<- last_weight_year
  }
  attendance <- NULL
  if ("DxEndYr" %in% names(P)) {
    attendance <- list(count = length(attendance_coefficient_names(names(P))),
                       last_weight_year = last_weight_year)
  }
  assign("attendance_coefficients", attendance, envir = .mitus_state)
  prgchng<<-def_prgchng(P)
  series <- build_input_series(loc, Inputs, legacy = is_package_file(inputs_file),
                               input_through = input_through, forward_rules = forward_rules)
  assign("input_series", series, envir = .mitus_state)

return(invisible(NULL))
}

#'loads data for the geography of interest
#'@name model_load_demo
#'@param loc \code{"US"}, the only location the demography calibration covers
#'@return void
model_load_demo<-function(loc="US"){
  library(mnormt)
  library(parallel)
  library(lhs)
  library(Rcpp)
  library(MCMCpack)
  library(MASS)

  if (loc != "US") {
    stop("model_load_demo() covers the US only", call. = FALSE)
  }

  #'lazy load necessary datasets
  #'Model Input
  CalibDat <<- readRDS(find_loc_file("US", "CalibDat"))
  ParamInit_demo <<- readRDS(find_loc_file("US", "ParamInitdemo"))
  StartVal_demo <<- readRDS(find_loc_file("US", "StartValdemo"))
  Inputs <<- readRDS(find_loc_file("US", "Inputs"))
  wts <<- CalibDat[["ImptWeights"]]
  #'creation of background parameters
  #'elements of P will be replaced from either the StartVals in the case
  #'of optimization or the user inputted dataset
  #'
  P  <<- ParamInit_demo[,1]
  names(P) <<- rownames(ParamInit_demo)

  ii <<-  ParamInit_demo[,5]==1
  ParamInitZ <<- ParamInit_demo[ParamInit_demo$Calib==1,]
  idZ0 <<- ParamInitZ[,4]==0
  idZ1 <<- ParamInitZ[,4]==1
  idZ2 <<- ParamInitZ[,4]==2

  #'format the calibration data
  # targets[["ParamInitZ"]]<-ParamInitZ
  # targets[["idZ0"]]<-idZ0
  # targets[["idZ1"]]<-idZ1
  # targets[["idZ2"]]<-idZ2
  # targets[["P"]]<-P
  ## ALSO LOAD IN THE BASELINE PROGRAM CHANGE VECTOR
  prgchng<<-def_prgchng(P)
  return(invisible(NULL))
}
