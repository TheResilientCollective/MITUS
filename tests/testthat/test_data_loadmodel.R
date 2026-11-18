test_that("model_load reads target globals for the US only", {
  local_model_load("US")
  expect_true(all(exists("CalibDat", envir = globalenv()), exists("CalibDatCases", envir = globalenv())))

  local_model_load("CA")
  expect_false(any(vapply(c("CalibDat", "CalibDatState", "CalibDatCases", "DeathByAge"),
                          exists, TRUE, envir = globalenv())))
})

test_that("model_load_demo covers the US only", {
  expect_error(model_load_demo("CA"), "^model_load_demo\\(\\) covers the US only$")
})

test_that("the state calibration fits TunPandemic last, with a start value in every row", {
  local_model_load("CA")
  expect_identical(tail(rownames(ParamInitZ), 1), "TunPandemic")
  expect_identical(nrow(ParamInitZ), 37L)
  expect_identical(colnames(StartVal), rownames(ParamInitZ))
  expect_false(anyNA(StartVal))
})
