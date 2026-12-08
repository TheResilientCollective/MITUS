dx <- c(Dx1 = 0.3, Dx2 = -0.2, Dx3 = 0.5, Dx4 = 0.1, Dx5 = -0.4)

test_that("the curve without DxEndYr is PPML's five-function curve and extension", {
  x1 <- 1:61
  k1 <- c(-39, -19, 1, 21, 41, 61, 81, 101)
  sp_mat <- sapply(1:5, function(i) bspline(x = x1, k = k1, m = 1, i = i))
  dx_pri <- (seq(0.5, 4, length.out = 5) - 0.75) * 3.5 / 2.626 + 0.25
  ppml <- c(sp_mat %*% (dx_pri + dx), 62:151)
  ppml[62:151] <- ppml[61] + (ppml[61] - ppml[60]) * cumsum(0.75^(1:90))
  expect_identical(attendance_curve(dx), ppml)
})

test_that("each further 20 years of curve add a coefficient", {
  expect_identical(attendance_coefficient_count(2010), 5L)
  expect_identical(attendance_coefficient_count(2011), 6L)
  expect_identical(attendance_coefficient_count(2030), 6L)
  expect_identical(attendance_coefficient_count(2031), 7L)
  expect_identical(attendance_coefficient_count(2051), 8L)
})

test_that("the curve with DxEndYr is fitted through that year and held after", {
  curve <- function(dx6, end) attendance_curve(c(dx, Dx6 = dx6, DxEndYr = end))
  five <- attendance_curve(dx)
  expect_length(curve(0, 2025), 151)
  expect_equal(curve(0.7, 2025)[1:61], five[1:61], tolerance = 1e-12)
  expect_false(isTRUE(all.equal(curve(0.7, 2025)[62:76], curve(0, 2025)[62:76])))
  expect_equal(curve(0.7, 2025)[77:151], rep(curve(0.7, 2025)[[76]], 75))
  expect_equal(curve(0.7, 2019)[1:70], curve(0.7, 2025)[1:70], tolerance = 1e-12)
  early <- attendance_curve(c(dx, DxEndYr = 2005))
  expect_equal(early[1:56], five[1:56], tolerance = 1e-12)
  expect_equal(early[57:151], rep(early[[56]], 95))
})

test_that("the curve after DxEndYr follows its forward rule", {
  pv <- c(dx, Dx6 = 0.7, DxEndYr = 2025)
  held <- attendance_curve(pv)
  expect_identical(attendance_curve(pv, "hold"), held)
  sloped <- attendance_curve(pv, "slope")
  expect_identical(sloped[1:76], held[1:76])
  change <- log(held[[76]] / held[[71]]) / 5
  expect_equal(sloped[77:78], held[[76]] * exp(change * 1:2))
  slowing <- attendance_curve(pv, "ppml")
  expect_equal(slowing[[77]], held[[76]] + 0.75 * (held[[76]] - held[[75]]))
  expect_identical(attendance_curve(dx, "slope"), attendance_curve(dx))
})

test_that("param_init takes the diagnosis rule model_load set", {
  local_restore_globals()
  rdxt <- function() {
    # A falling curve, so the slope rule takes it below its 1950-2025 low.
    p <- replace(P, c("Dx5", "Dx6"), c(-2, -4))
    param_init(p, "CA", prg_chng = def_prgchng(p), ttt_list = def_ttt())$rDxt
  }
  suppressWarnings(model_load("CA", last_weight_year = 2025))
  held <- rdxt()
  suppressWarnings(model_load("CA", last_weight_year = 2025,
                              forward_rules = c(diagnosis = "slope")))
  sloped <- rdxt()
  june <- function(year) year_to_idx(year) * 12 - 6
  # Smoothing the yearly curve into months leaves differences near 1e-5.
  expect_equal(sloped[june(2020), ], held[june(2020), ], tolerance = 1e-4)
  expect_lt(sloped[june(2040), 1], held[june(2040), 1])
})

test_that("the curve stops unless its coefficients match DxEndYr", {
  expect_error(attendance_curve(c(dx, DxEndYr = 2025)), "needs Dx1 to Dx6, not Dx1 to Dx5")
  expect_error(attendance_curve(c(dx, Dx7 = 0, DxEndYr = 2025)), "without a gap")
  expect_error(attendance_curve(c(dx, Dx6 = 0, DxEndYr = 2025.5)), "whole year")
})

test_that("start values for added coefficients repeat and leave the random state", {
  set.seed(1)
  before <- .Random.seed
  first <- attendance_start_values(15, 6:7)
  expect_identical(.Random.seed, before)
  expect_identical(colnames(first), c("Dx6", "Dx7"))
  expect_identical(attendance_start_values(15, 6), first[, "Dx6", drop = FALSE])
})

test_that("sizing adds or removes coefficients and their start values", {
  param_init <- data.frame(Calib = c(1, 1, 1, 0), row.names = c("Dx1", "Dx2", "Other", "DxEndYr"))
  start_val <- matrix(1:6, 2, dimnames = list(NULL, c("Dx1", "Dx2", "Other")))
  expect_identical(attendance_coefficient_count(1950), 2L)
  expect_identical(size_attendance_coefficients(param_init, start_val, 1950),
                   list(param_init = param_init, start_val = start_val))
  added <- size_attendance_coefficients(param_init, start_val, 1955)
  expect_identical(rownames(added$param_init), c("Dx1", "Dx2", "Dx3", "Other", "DxEndYr"))
  expect_identical(colnames(added$start_val), c("Dx1", "Dx2", "Dx3", "Other"))
  expect_identical(added$start_val[, "Dx3"], attendance_start_values(2, 3)[, "Dx3"])
  removed <- size_attendance_coefficients(added$param_init, added$start_val, 1950)
  expect_equal(removed, list(param_init = param_init, start_val = start_val))
  expect_identical(size_attendance_coefficients(param_init[-4, , drop = FALSE], start_val, 2025),
                   list(param_init = param_init[-4, , drop = FALSE], start_val = start_val))
})

test_that("model_load builds the coefficients its last weighted year needs", {
  local_restore_globals()
  suppressWarnings(model_load("CA", last_weight_year = 2025))
  expect_identical(P[["DxEndYr"]], 2025)
  expect_false("DxEndYr" %in% rownames(ParamInitZ))
  expect_identical(grep("^Dx[0-9]", rownames(ParamInitZ), value = TRUE), paste0("Dx", 1:6))
  expect_identical(colnames(StartVal), rownames(ParamInitZ))
  expect_identical(ParamInitZ["Dx6", ], `rownames<-`(ParamInitZ["Dx5", ], "Dx6"))
  start_2025 <- StartVal[, "Dx6"]
  suppressWarnings(model_load("CA", last_weight_year = 2035))
  expect_identical(grep("^Dx[0-9]", rownames(ParamInitZ), value = TRUE), paste0("Dx", 1:7))
  expect_identical(colnames(StartVal), rownames(ParamInitZ))
  expect_identical(StartVal[, "Dx6"], start_2025)
})

test_that("param_init stops for a parameter set whose coefficients differ from the load", {
  local_restore_globals()
  run <- function(p) param_init(p, "CA", prg_chng = def_prgchng(p), ttt_list = def_ttt())
  suppressWarnings(model_load("CA", last_weight_year = 2025))
  fitted_2025 <- P
  expect_error(run(P[names(P) != "Dx6"]), "DxEndYr of 2025 needs Dx1 to Dx6, not Dx1 to Dx5")
  suppressWarnings(model_load("CA", last_weight_year = 2035))
  fitted_2035 <- P
  expect_error(run(fitted_2025),
               "Dx6, fitted through 2025, and model_load built Dx1 to Dx7 for last_weight_year")
  expect_no_error(run(fitted_2025[!names(fitted_2025) %in% c("Dx6", "DxEndYr")]))
  suppressWarnings(model_load("CA", last_weight_year = 2025))
  expect_error(run(fitted_2035),
               "Dx7, fitted through 2035, and model_load built Dx1 to Dx6 for last_weight_year")
})

test_that("param_init holds the diagnosis rate after DxEndYr only with DxEndYr", {
  local_restore_globals()
  suppressWarnings(model_load("CA", last_weight_year = 2025))
  rdxt <- function(p) param_init(p, "CA", prg_chng = def_prgchng(p), ttt_list = def_ttt())$rDxt
  june <- function(year) year_to_idx(year) * 12 - 6
  ppml <- rdxt(P[!names(P) %in% c("Dx6", "DxEndYr")])
  expect_identical(ppml[june(2030), ], ppml[june(2023), ])
  fitted <- rdxt(replace(P, "Dx6", 0.5))
  expect_false(isTRUE(all.equal(fitted[june(2023), ], fitted[june(2020), ])))
  # Smoothing the yearly curve into months leaves differences near 1e-5.
  expect_equal(fitted[june(2090), ], fitted[june(2030), ], tolerance = 1e-4)
})
