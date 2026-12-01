# Annual outputs for California from the loaded parameters, through 2035.
intv_run <- function(...) {
  as.matrix(OutputsZint(samp_i = 1, ParMatrix = P, loc = "CA", endyr = 2035,
                        prg_chng = def_prgchng(P), ttt_list = def_ttt(), ...))
}

test_that("interventions and scenarios change no year before intv_yr", {
  local_model_load("CA")
  base <- intv_run()
  before <- seq_len(year_to_idx(2026))
  for (flag in c("Int1", "Int2", "Int3", "Int4", "Int5", "Scen2", "Scen3")) {
    run <- do.call(intv_run, c(stats::setNames(list(1), flag), list(intv_yr = 2027)))
    expect_identical(run[before, ], base[before, ], info = flag)
    expect_false(identical(run[-before, ], base[-before, ]), info = flag)
  }
})

test_that("interventions start in 2022 unless intv_yr is given", {
  local_model_load("CA")
  expect_identical(intv_run(Int3 = 1), intv_run(Int3 = 1, intv_yr = 2022))
  year <- year_to_idx(2025)
  expect_false(identical(intv_run(Int3 = 1)[year, ], intv_run()[year, ]))
  expect_identical(intv_run(Int3 = 1, intv_yr = 2027)[year, ], intv_run()[year, ])
})

test_that("OutputsInt passes intv_yr to every parameter set", {
  local_model_load("CA")
  sets <- rbind(P, P)
  run <- function(...) {
    OutputsInt("CA", sets, endyr = 2035, prg_chng = def_prgchng(P), ttt_list = def_ttt(), ...)
  }
  late <- run(Int3 = 1, intv_yr = 2027)
  expect_identical(unname(late[1, , ]), unname(intv_run(Int3 = 1, intv_yr = 2027)))
  expect_identical(late[2, , ], late[1, , ])
  expect_false(identical(late, run(Int3 = 1)))
})
