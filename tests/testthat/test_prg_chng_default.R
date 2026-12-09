# Annual outputs for California from one parameter set, through 2030.
prg_chng_run <- function(p, ...) {
  as.matrix(OutputsZint(samp_i = 1, ParMatrix = p, loc = "CA", endyr = 2030,
                        ttt_list = def_ttt(), ...))
}

# The loaded parameters with half the LTBI treatment default probability.
half_ltbi_default <- function() {
  p <- P
  p["pDefLt"] <- P[["pDefLt"]] / 2
  p
}

test_that("OutputsZint takes the parameter set's own program settings by default", {
  local_model_load("CA")
  other <- half_ltbi_default()
  own <- prg_chng_run(other)
  expect_identical(own, prg_chng_run(other, prg_chng = def_prgchng(other)))
  expect_false(identical(own, prg_chng_run(other, prg_chng = def_prgchng(P))))
})

test_that("OutputsInt takes each parameter set's own program settings by default", {
  local_model_load("CA")
  other <- half_ltbi_default()
  out <- OutputsInt("CA", rbind(P, other), endyr = 2030, ttt_list = def_ttt())
  expect_identical(unname(out[1, , ]), unname(prg_chng_run(P, prg_chng = def_prgchng(P))))
  expect_identical(unname(out[2, , ]),
                   unname(prg_chng_run(other, prg_chng = def_prgchng(other))))
})
