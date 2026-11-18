# Builds inst/ST/ST_ParamInit_2026-11-18.rds and inst/ST/ST_StartVal_2026-11-18.rds,
# the state parameter and start-value files with TunPandemic. Run from the package
# root: Rscript data-raw/st_tun_pandemic.R
#
# Starts from the 2022-07-08 files and adds TunPandemic, the calibrated multiplier
# on the national 2020 pandemic reductions in diagnosis and transmission:
# - a last ParamInit row with a gamma prior of shape 2 and rate 2, so mean 1 and
#   values near 0 plausible, with Lower and Upper at its 2.5% and 97.5% quantiles
# - a last StartVal column on the normal scale, one Latin hypercube column

param_init <- readRDS("inst/ST/ST_ParamInit_2022-07-08.rds")
start_val <- readRDS("inst/ST/ST_StartVal_2022-07-08.rds")
stopifnot(!"TunPandemic" %in% rownames(param_init),
          identical(colnames(start_val), rownames(param_init)[param_init$Calib == 1]))

shape <- 2
rate <- 2
param_init <- rbind(param_init, data.frame(
  BcValue = 1, Lower = qgamma(0.025, shape, rate), Upper = qgamma(0.975, shape, rate),
  B0_G1_N2 = 1L, Calib = 1, Par1 = shape, Par2 = rate, TransMean = log(1),
  row.names = "TunPandemic"
))

set.seed(20261118)
n <- nrow(start_val)
start_val <- cbind(start_val, TunPandemic = qnorm((sample(n) - runif(n)) / n))

saveRDS(param_init, "inst/ST/ST_ParamInit_2026-11-18.rds", version = 2)
saveRDS(start_val, "inst/ST/ST_StartVal_2026-11-18.rds", version = 2)
