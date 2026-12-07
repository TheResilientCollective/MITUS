# Adds DxEndYr to inst/ST/ST_ParamInit_2026-12-07.rds. Run from the package
# root after data-raw/st_immig_prev_pivot.R: Rscript data-raw/st_dx_end_year.R
#
# DxEndYr is the last fitted year of the attendance curve of the diagnosis
# rate, added as a last, fixed row. model_load replaces its value with
# last_weight_year and adds or removes Dx rows and start value columns to fit
# that year. The file value, 2019, is model_load's default.

param_init <- readRDS("inst/ST/ST_ParamInit_2026-12-07.rds")
stopifnot("ImmigPrevPivotYr" %in% rownames(param_init),
          !"DxEndYr" %in% rownames(param_init))

end_year <- 2019
param_init <- rbind(param_init, data.frame(
  BcValue = end_year, Lower = end_year, Upper = end_year, B0_G1_N2 = 2L, Calib = 0,
  Par1 = end_year, Par2 = 0, TransMean = end_year, row.names = "DxEndYr"
))

saveRDS(param_init, "inst/ST/ST_ParamInit_2026-12-07.rds", version = 2)
