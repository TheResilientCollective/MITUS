# Builds inst/ST/ST_ParamInit_2026-12-07.rds, the state parameter file with
# ImmigPrevPivotYr. Run from the package root: Rscript data-raw/st_immig_prev_pivot.R
#
# Starts from the 2026-11-18 file and adds ImmigPrevPivotYr as a last, fixed row:
# the last year of the immigrant TB trend that TunLtbiTrend and TunActTrend tilt.
# model_load replaces its value with last_weight_year. The file value, 2020, is
# the year PPML's code used. data-raw/st_dx_end_year.R then adds DxEndYr to
# the same file.

param_init <- readRDS("inst/ST/ST_ParamInit_2026-11-18.rds")
stopifnot(!"ImmigPrevPivotYr" %in% rownames(param_init))

pivot <- 2020
param_init <- rbind(param_init, data.frame(
  BcValue = pivot, Lower = pivot, Upper = pivot, B0_G1_N2 = 2L, Calib = 0, Par1 = pivot,
  Par2 = 0, TransMean = pivot, row.names = "ImmigPrevPivotYr"
))

saveRDS(param_init, "inst/ST/ST_ParamInit_2026-12-07.rds", version = 2)
