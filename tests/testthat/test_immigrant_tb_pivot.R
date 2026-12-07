test_that("the trend pivoting on 2020 is PPML's tilt and decline", {
  trend <- annual_values(seq(3, 1, length.out = 151))
  tilted <- tilted_immigrant_tb_trend(trend, 0.2, 0.98, 2020)
  ppml <- c(trend[1:71]^exp(0.2) * trend[71]^(1 - exp(0.2)), trend[72:151] * (0.98 / 0.99)^(1:80))
  expect_identical(tilted, ppml)
  expect_identical(names(tilted), as.character(1950:2100))
})

test_that("the trend is tilted through its pivot year and declines after it", {
  trend <- annual_values(seq(3, 1, length.out = 151))
  tilted <- tilted_immigrant_tb_trend(trend, 0.2, 0.98, 2025)
  expect_identical(tilted[["2025"]], trend[["2025"]])
  expect_equal(tilted[["2000"]], trend[["2000"]]^exp(0.2) * trend[["2025"]]^(1 - exp(0.2)))
  expect_equal(tilted[["2026"]], trend[["2026"]] * 0.98 / 0.99)
  expect_equal(tilted[["2030"]], trend[["2030"]] * (0.98 / 0.99)^5)
  expect_length(tilted_immigrant_tb_trend(trend, 0.2, 0.98, 2100), 151)
})

test_that("a parameter set without a pivot year pivots on 2020", {
  expect_identical(immigrant_tb_pivot_year(c(TunActTrend = 0)), 2020L)
  expect_identical(immigrant_tb_pivot_year(c(ImmigPrevPivotYr = 2025)), 2025L)
  expect_error(immigrant_tb_pivot_year(c(ImmigPrevPivotYr = 2025.5)), "whole year")
  expect_error(immigrant_tb_pivot_year(c(ImmigPrevPivotYr = 2101)), "from 1950 to 2100")
})

test_that("model_load sets the pivot year to the last weighted year", {
  local_restore_globals()
  suppressWarnings(model_load("CA", last_weight_year = 2025))
  expect_identical(P[["ImmigPrevPivotYr"]], 2025)
  expect_false("ImmigPrevPivotYr" %in% rownames(ParamInitZ))
})

test_that("param_init moves arrivals' TB and exogenous infection with the pivot year", {
  local_model_load("CA")
  drivers <- function(pivot) {
    p <- P
    if (is.na(pivot)) p <- p[names(p) != "ImmigPrevPivotYr"] else p[["ImmigPrevPivotYr"]] <- pivot
    param_init(p, "CA", prg_chng = def_prgchng(p), ttt_list = def_ttt())
  }
  at_2020 <- drivers(2020)
  expect_identical(drivers(NA)[c("ImmAct", "ImmLat", "ExogInf")],
                   at_2020[c("ImmAct", "ImmLat", "ExogInf")])
  at_2025 <- drivers(2025)
  expect_false(identical(at_2025$ImmAct, at_2020$ImmAct))
  expect_false(identical(at_2025$ExogInf, at_2020$ExogInf))
})
