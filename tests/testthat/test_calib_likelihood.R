# Calibration setup for three calibrated parameters, one from each prior
# family, and one background parameter.
fake_setup <- function() {
  prior <- matrix(0, 3, 8)
  prior[, 6:7] <- rbind(c(2, 3), c(2, 4), c(1, 2))
  prior[, 8] <- c(0.5, 0.5, 0.5)
  list(
    P = c(a = 0, b = 0, c = 0, background = 5),
    ii = c(TRUE, TRUE, TRUE, FALSE),
    ParamInitZ = prior,
    idZ0 = c(TRUE, FALSE, FALSE),
    idZ1 = c(FALSE, TRUE, FALSE),
    idZ2 = c(FALSE, FALSE, TRUE),
    wts = flat_wts()
  )
}

test_that("calib_params maps each prior family from the normal scale", {
  p <- calib_params(c(0, 1, -1), fake_setup())
  expect_equal(p[["a"]], stats::qbeta(0.5, 2, 3))
  expect_equal(p[["b"]], stats::qgamma(stats::pnorm(1), shape = 2, rate = 4))
  expect_equal(p[["c"]], -1)
  expect_identical(p[["background"]], 5)
})

test_that("the 2020 pandemic adjusts diagnosis, transmission and TB mortality", {
  month <- function(year, m) year_month_to_idx(year, m)
  prms <- list(rDxt = matrix(2, month(2100, 12), 3), NixTrans = rep(1, month(2100, 12)))
  adjusted <- apply_pandemic_2020(prms)
  rdxt <- adjusted$rDxt[, 1]
  trans <- adjusted$NixTrans
  rr <- adjusted$RRmuTBPand
  lockdown_rdxt <- 2 * (1 - 0.3707595)
  lockdown_trans <- 1 - 0.1984619

  expect_identical(c(rdxt[month(2020, 2)], trans[month(2020, 2)], rr[month(2020, 2)]), c(2, 1, 1))
  expect_equal(c(rdxt[month(2020, 3)], rdxt[month(2021, 12)]), rep(lockdown_rdxt, 2))
  expect_equal(c(trans[month(2020, 3)], trans[month(2021, 12)]), rep(lockdown_trans, 2))
  expect_equal(c(rr[month(2020, 3)], rr[month(2021, 12)]), rep(1.1158255, 2))

  recovery <- month(2022, 1):month(2023, 12)
  expect_equal(rdxt[recovery], seq(lockdown_rdxt, 2, length.out = 24))
  expect_equal(trans[recovery], seq(lockdown_trans, 1, length.out = 24))
  expect_equal(rr[recovery], seq(1.1158255, 1, length.out = 24))
  expect_identical(c(rdxt[month(2024, 1)], trans[month(2024, 1)], rr[month(2024, 1)]), c(2, 1, 1))
  expect_identical(adjusted$rDxt[, 3], adjusted$rDxt[, 1])
})

test_that("the 2020 pandemic diagnosis recovers to its own curve", {
  month <- function(year, m) year_month_to_idx(year, m)
  rdxt <- seq(1, 2, length.out = month(2100, 12))
  prms <- list(rDxt = matrix(rdxt, ncol = 1), NixTrans = rep(1, month(2100, 12)))
  adjusted <- apply_pandemic_2020(prms)$rDxt[, 1]
  recovery <- month(2022, 1):month(2023, 12)

  expect_equal(adjusted[recovery], rdxt[recovery] * seq(1 - 0.3707595, 1, length.out = 24))
  expect_identical(adjusted[month(2023, 12)], rdxt[month(2023, 12)])
  expect_identical(adjusted[-c(month(2020, 3):month(2023, 12))],
                   rdxt[-c(month(2020, 3):month(2023, 12))])
})

test_that("TunPandemic scales the national diagnosis and transmission reductions", {
  adjustments <- pandemic_adjustments(c(a = 1, TunPandemic = 0.5))
  expect_equal(adjustments, c(Immig = 0.4232265, Dxt = 0.3707595 / 2,
                              Trans = 0.1984619 / 2, CaseFat = 1))
  expect_identical(pandemic_adjustments(c(a = 1)), pandemic_2020)
})

test_that("a TunPandemic of 0 leaves diagnosis, transmission and TB deaths unadjusted", {
  n <- year_month_to_idx(2100, 12)
  prms <- list(rDxt = matrix(seq(1, 2, length.out = n), ncol = 1), NixTrans = rep(1, n))
  adjusted <- apply_pandemic_2020(prms, pandemic_adjustments(c(TunPandemic = 0)))
  expect_identical(adjusted$rDxt, prms$rDxt)
  expect_identical(adjusted$NixTrans, prms$NixTrans)
  expect_identical(adjusted$RRmuTBPand, rep(1, n))
})

test_that("the 2020 pandemic adjustments can be given", {
  month <- year_month_to_idx(2021, 1)
  prms <- list(rDxt = matrix(2, year_month_to_idx(2100, 12), 1),
               NixTrans = rep(1, year_month_to_idx(2100, 12)))
  adjusted <- apply_pandemic_2020(prms, c(Dxt = 0.5, Trans = 0.25, CaseFat = 2))
  expect_identical(c(adjusted$rDxt[month, 1], adjusted$NixTrans[month], adjusted$RRmuTBPand[month]),
                   c(1, 0.75, 2))
})

test_that("a valid simulation gives the sum of its terms", {
  local_mocked_bindings(calib_llik_terms = function(...) c(a = -1, b = -2))
  expect_identical(calib_llikelihood_one(c(0, 0, 0), "CA", list(), fake_setup(), TRUE, 2019), -3)
})

test_that("an invalid simulation gives the invalid likelihood", {
  local_mocked_bindings(calib_llik_terms = function(...) NULL)
  expect_identical(
    calib_llikelihood_one(c(0, 0, 0), "CA", list(), fake_setup(), TRUE, 2019),
    invalid_llik
  )
})

test_that("a likelihood that cannot be evaluated gives the distance penalty", {
  par <- c(1, 0.5, 0)
  penalty <- invalid_llik - sum((c(0.5, 0.5, 0.5) - par)^2)
  local_mocked_bindings(calib_llik_terms = function(...) stop("simulation failed"))
  expect_message(
    expect_identical(calib_llikelihood_one(par, "CA", list(), fake_setup(), TRUE, 2019), penalty),
    "could not be evaluated"
  )
  local_mocked_bindings(calib_llik_terms = function(...) c(a = -1, b = NaN))
  expect_identical(
    suppressMessages(calib_llikelihood_one(par, "CA", list(), fake_setup(), TRUE, 2019)),
    penalty
  )
  local_mocked_bindings(calib_llik_terms = function(...) c(a = -Inf))
  expect_identical(
    suppressMessages(calib_llikelihood_one(par, "CA", list(), fake_setup(), TRUE, 2019)),
    penalty
  )
})

# Run calib_llikelihood with a fake setup, scoring each parameter set by the sum
# of its values.
summed_llik <- function(par_matrix, n_cores = 1) {
  local_mocked_bindings(
    resolve_calib_end_year = function(calib_end_year) 2019,
    check_target_horizon = function(targets, wts) NULL,
    calib_setup = function() fake_setup(),
    calib_llikelihood_one = function(par, ...) sum(par)
  )
  calib_llikelihood(par_matrix, "CA", list(), n_cores = n_cores)
}

test_that("calib_llikelihood takes one parameter set in any shape, or a matrix of them", {
  expect_identical(summed_llik(c(a = 1, b = 2, c = 3)), 6)
  expect_identical(summed_llik(matrix(c(1, 2, 3), ncol = 1)), 6)
  expect_identical(summed_llik(data.frame(a = 1, b = 2, c = 3)), 6)
  expect_identical(summed_llik(rbind(c(1, 2, 3), c(4, 5, 6))), c(6, 15))
})

test_that("calib_llikelihood needs one value per calibrated parameter", {
  expect_error(summed_llik(c(1, 2)), "Each parameter set needs 3 values, not 2")
})

test_that("a parameter set that fails in parallel stops the calibration", {
  local_mocked_bindings(
    resolve_calib_end_year = function(calib_end_year) 2019,
    check_target_horizon = function(targets, wts) NULL,
    calib_setup = function() fake_setup(),
    calib_llikelihood_one = function(par, ...) if (par[1] > 1) stop("worker failed") else sum(par)
  )
  expect_error(
    suppressWarnings(
      calib_llikelihood(rbind(c(1, 2, 3), c(4, 5, 6)), "CA", list(), n_cores = 2)
    ),
    "failed for parameter set 2.*worker failed"
  )
})

test_that("calib_llikelihood passes the TB switch and end year to every set", {
  seen <- new.env()
  local_mocked_bindings(
    resolve_calib_end_year = function(calib_end_year) calib_end_year,
    check_target_horizon = function(targets, wts) NULL,
    calib_setup = function() fake_setup(),
    calib_llik_terms = function(p, loc, targets, wts, tb, calib_end_year) {
      seen$tb <- tb
      seen$calib_end_year <- calib_end_year
      c(a = 1)
    }
  )
  calib_llikelihood(c(0, 0, 0), "CA", list(), tb = FALSE, calib_end_year = 2021)
  expect_identical(seen$tb, FALSE)
  expect_identical(seen$calib_end_year, 2021)
})

test_that("calib_llik_terms keeps only the demographic terms without TB", {
  local_globals(list(wts = flat_wts()))
  seen <- new.env()
  local_mocked_bindings(
    simulate_calibration = function(p, loc, calib_end_year) {
      seen$calib_end_year <- calib_end_year
      list(out = fake_outputs(), prms = fake_progression())
    }
  )
  terms <- calib_llik_terms(c(rSlfCur = 0.01, muIp = 0.02), "CA", ca_targets(), flat_wts(),
                            tb = FALSE, calib_end_year = 2021)
  expect_named(terms, c("pop_nusb", "pop_usb", "pop_age", "homeless_pop", "deaths_total",
                        "deaths_age", "mort_dist"))
  expect_identical(seen$calib_end_year, 2021L)
})

test_that("calib_fit_for returns the fit of a parameter set's simulation", {
  local_mocked_bindings(
    calib_setup = function() list(wts = flat_wts()),
    calib_params = function(par, setup) c(rSlfCur = 0.01, muIp = 0.02),
    simulate_calibration = function(p, loc, calib_end_year) {
      list(out = fake_outputs(), prms = fake_progression())
    }
  )
  fit <- calib_fit_for(0, "CA", ca_targets(), calib_end_year = 2019)
  expected <- calib_fit(fake_outputs(), fake_progression(), c(rSlfCur = 0.01, muIp = 0.02),
                        ca_targets())
  expect_identical(fit, expected)
})

test_that("calib_fit_for checks the targets end within the weighted years", {
  local_mocked_bindings(calib_setup = function() list(wts = flat_wts()))
  targets <- ca_targets()
  targets$obs$end[targets$obs$target == "cases_homeless"] <- 2024L
  expect_error(calib_fit_for(0, "CA", targets), "run past the last weighted year")
})

test_that("calib_fit_for stops when the simulation is invalid", {
  local_mocked_bindings(
    calib_setup = function() list(wts = flat_wts()),
    calib_params = function(par, setup) c(rSlfCur = 0.01, muIp = 0.02),
    simulate_calibration = function(p, loc, calib_end_year) NULL
  )
  expect_error(calib_fit_for(0, "CA", ca_targets(), calib_end_year = 2019), "invalid simulation")
})

test_that("weights ending before the validity check year are an error", {
  expect_error(check_weight_years(flat_wts()[as.character(1950:2016)]),
               "checks each simulation's 2017 outputs, but the importance weights end in 2016")
  expect_silent(check_weight_years(flat_wts()[as.character(1950:2017)]))
})

test_that("calib_setup reads the globals model_load sets, and needs all of them", {
  setup <- fake_setup()
  local_globals(setup)
  expect_identical(calib_setup(), setup)
  rm("idZ2", envir = globalenv())
  expect_error(calib_setup(), "Run model_load\\(\\) before calibrating; missing idZ2$")
})

# Simulation run from cSim with every annual output set to 1, after applying
# `change` to the outputs matrix.
local_simulation <- function(change = identity, v1 = 1, env = parent.frame()) {
  outputs <- func_ResNam()
  local_mocked_bindings(
    param_init = function(...) list(RRmuHR = c(1, 1), ResNam = outputs),
    def_prgchng = function(...) NULL,
    def_ttt = function(...) NULL,
    apply_pandemic_2020 = function(prms, adjustments) prms,
    reblncd = function(...) matrix(0),
    cSim = function(...) {
      list(Outputs = change(matrix(1, 70, length(outputs))), V1 = array(v1, c(2, 2)))
    },
    .env = env
  )
}

test_that("a simulation with negative or missing 2017 outputs or state is invalid", {
  set_2017 <- function(value) function(out) replace(out, cbind(year_to_idx(2017), 5), value)
  local_simulation(set_2017(-1))
  expect_null(suppressMessages(simulate_calibration(1, "CA", 2019)))
  local_simulation(set_2017(NA))
  expect_null(suppressMessages(simulate_calibration(1, "CA", 2019)))
  local_simulation(v1 = -1)
  expect_null(suppressMessages(simulate_calibration(1, "CA", 2019)))
})

test_that("calibration applies the parameter set's pandemic adjustments", {
  local_simulation()
  immig <- NULL
  adjustments <- NULL
  local_mocked_bindings(
    param_init = function(..., immig = 99) {
      immig <<- immig
      list(RRmuHR = c(1, 1), ResNam = func_ResNam())
    },
    apply_pandemic_2020 = function(prms, adjustments) {
      adjustments <<- adjustments
      prms
    }
  )
  simulate_calibration(c(TunPandemic = 0.5), "CA", 2019)
  expect_identical(immig, 0.4232265)
  expect_identical(adjustments, pandemic_adjustments(c(TunPandemic = 0.5)))
  simulate_calibration(1, "CA", 2019)
  expect_identical(adjustments, pandemic_2020)
})

test_that("projections take each parameter set's pandemic adjustments by default", {
  expect_null(formals(OutputsZint)$par2020)
  expect_null(formals(OutputsInt)$par2020)
})

test_that("a valid simulation returns named outputs, and only 2017 is checked", {
  local_simulation(function(out) replace(out, cbind(year_to_idx(2016), 5), -1))
  sim <- simulate_calibration(1, "CA", 2019)
  expect_identical(colnames(sim$out), func_ResNam())
  expect_identical(unname(sim$out[year_to_idx(2016), 5]), -1)
})

# Log-likelihood terms of a fake simulation for a location, with California's
# targets.
terms_for <- function(loc, tb = TRUE, out = fake_outputs()) {
  targets <- ca_targets()
  fit <- calib_fit(out, fake_progression(), c(rSlfCur = 0.01, muIp = 0.02), targets)
  fit_llik_terms(fit, loc, targets, flat_wts(), tb)
}

all_tb_terms <- c(
  "cases_total", "cases_decline", "cases_age_usb", "cases_age_nusb", "cases_nusb", "cases_usb",
  "cases_nativity_trend", "cases_homeless", "recent_transmission", "cases_recent_entry",
  "tx_outcomes", "ltbi_tx_total", "ltbi_tx_dist", "ltbi_prev_usb", "ltbi_prev_nusb",
  "tb_deaths_total", "tb_deaths_age", "borgdorff", "ferebee", "sutherland", "tiemersma"
)
demographic_terms <- c("pop_nusb", "pop_usb", "pop_age", "homeless_pop", "deaths_total",
                       "deaths_age", "mort_dist")

test_that("all terms are present and finite for a typical state", {
  terms <- terms_for("CA")
  expect_named(terms, c(all_tb_terms, demographic_terms))
  expect_true(all(is.finite(terms)))
})

test_that("without TB, only the demographic terms remain", {
  expect_named(terms_for("CA", tb = FALSE), demographic_terms)
  expect_identical(terms_for("CA", tb = FALSE), terms_for("CA")[demographic_terms])
})

test_that("the terms leave out the targets each listed state drops", {
  expect_named(terms_for("MT"), c(setdiff(all_tb_terms, "cases_nativity_trend"),
                                  demographic_terms))
  for (loc in c("RI", "ID", "NH", "VT", "WY")) {
    expect_named(terms_for(loc), c(setdiff(all_tb_terms, "cases_homeless"), demographic_terms),
                 info = loc)
  }
})

test_that("each case term reads the rows of its own target and nativity group", {
  targets <- ca_targets()
  fit <- calib_fit(fake_outputs(), fake_progression(), c(rSlfCur = 0.01, muIp = 0.02), targets)
  rows <- function(target, nativity) fit[fit$target == target & fit$nativity == nativity, ]
  terms <- terms_for("CA")
  expect_identical(terms[["cases_usb"]],
                   llik_cases_nativity_5yr(rows("cases_nativity", "usb"), flat_wts()))
  expect_identical(terms[["cases_nusb"]],
                   llik_cases_nativity_5yr(rows("cases_nativity", "nusb"), flat_wts()))
  expect_identical(terms[["cases_age_usb"]],
                   llik_cases_age_5yr(rows("cases_age", "usb"), flat_wts()))
  expect_identical(terms[["ltbi_prev_nusb"]], llik_ltbi_prev(rows("ltbi_prev", "nusb")))
})

test_that("North Dakota's US-born case trend target is fixed", {
  targets <- ca_targets()
  fit <- calib_fit(fake_outputs(), fake_progression(), c(rSlfCur = 0.01, muIp = 0.02), targets)
  nativity <- fit[fit$target == "cases_nativity", ]
  usb <- nativity[nativity$nativity == "usb", ]
  nusb <- nativity[nativity$nativity == "nusb", ]
  expect_identical(terms_for("ND")[["cases_nativity_trend"]],
                   llik_cases_nativity_trend(usb, nusb, usb_trend = -0.1))
  expect_identical(terms_for("CA")[["cases_nativity_trend"]],
                   llik_cases_nativity_trend(usb, nusb))
})

# Recorded likelihoods of California's calibrated parameters with the default
# targets, with and without the TB terms. The stored optimum predates
# TunPandemic, and a calibration through 2019 gives the same likelihood for any
# TunPandemic. It was fitted with the immigrant TB trend pivoting on 2020 and
# the five-function attendance curve.
test_that("California's calibrated parameters give the recorded likelihood", {
  skip_on_cran()
  local_model_load("CA")
  local_globals(list(P = replace(P, "ImmigPrevPivotYr", 2020)))
  local_drop_parameters(c("Dx6", "DxEndYr"))
  optim <- readRDS(system.file("CA", "CA_Optim_all_15_0708.rds", package = "MITUS"))
  par <- c(optim[which.min(optim[, ncol(optim)]), seq_len(ncol(optim) - 1)], TunPandemic = 1.5)
  targets <- ca_targets()
  expect_equal(calib_llikelihood(par, "CA", targets), -350.4159354324, tolerance = 1e-10)
  expect_equal(calib_llikelihood(par, "CA", targets, tb = FALSE), -19.5614044724,
               tolerance = 1e-10)
  fit <- calib_fit_for(par, "CA", targets)
  expect_equal(sum(fit_llik_terms(fit, "CA", targets, calib_setup()$wts)), -350.4159354324,
               tolerance = 1e-10)
})
