# Years between the knots of the attendance curve's basis functions.
attendance_knot_spacing <- 20

# Baseline coefficients of the first five basis functions. Later basis
# functions take the fifth.
attendance_baseline <- (seq(0.5, 4, length.out = 5) - 0.75) * 3.5 / 2.626 + 0.25

#' Count the basis functions of an attendance curve fitted through a year
#'
#' Counts the quadratic B-splines, on knots 20 years apart from 1950, that are
#' nonzero in some year from 1950 through \code{end_year}.
#'
#' @param end_year last fitted calendar year
#' @return integer count
#' @noRd
attendance_coefficient_count <- function(end_year) {
  as.integer(ceiling((year_to_idx(end_year) - 1) / attendance_knot_spacing) + 2)
}

#' Return the attendance curve coefficient names among parameter names
#'
#' Picks the names \code{Dx1}, \code{Dx2}, and so on, in numeric order. Stops
#' unless they run from \code{Dx1} without a gap.
#'
#' @param names parameter names
#' @return character vector
#' @noRd
attendance_coefficient_names <- function(names) {
  dx <- grep("^Dx[0-9]+$", names, value = TRUE)
  dx <- dx[order(as.integer(sub("^Dx", "", dx)))]
  if (!identical(dx, paste0("Dx", seq_along(dx)))) {
    stop("Attendance curve coefficients must run from Dx1 without a gap, not ",
         paste(dx, collapse = ", "), call. = FALSE)
  }
  dx
}

#' Return a parameter set's last fitted year of the attendance curve
#'
#' Takes \code{DxEndYr} from the parameter set. Stops unless the year is a
#' whole year from 1950 to 2100.
#'
#' @param PV model parameter vector, named, with \code{DxEndYr}
#' @return integer calendar year
#' @noRd
attendance_end_year <- function(PV) {
  end <- PV[["DxEndYr"]]
  if (end != round(end) || end < 1950 || end > 2100) {
    stop("DxEndYr must be a whole year from 1950 to 2100, not ", end, call. = FALSE)
  }
  as.integer(end)
}

#' Return the attendance curve coefficient names of a parameter set with DxEndYr
#'
#' Stops unless the set has one \code{Dx} coefficient for each basis function
#' nonzero through its \code{DxEndYr}.
#'
#' @param PV model parameter vector, named, with \code{DxEndYr}
#' @return character vector
#' @noRd
attendance_fitted_coefficients <- function(PV) {
  end <- attendance_end_year(PV)
  dx <- attendance_coefficient_names(names(PV))
  need <- attendance_coefficient_count(end)
  if (length(dx) != need) {
    stop("A DxEndYr of ", end, " needs Dx1 to Dx", need, ", not Dx1 to Dx", length(dx),
         call. = FALSE)
  }
  dx
}

#' Build the yearly attendance curve of the diagnosis rate
#'
#' Sums quadratic B-splines on knots 20 years apart from 1950, each scaled by a
#' baseline coefficient plus its \code{Dx} parameter.
#'
#' A parameter set without \code{DxEndYr} uses \code{Dx1} to \code{Dx5}
#' through 2010. After 2010 the curve continues its 2009 to 2010 change,
#' shrinking it by 25\% a year.
#'
#' A parameter set with \code{DxEndYr} has one \code{Dx} for each basis
#' function nonzero through that year, and the curve runs through it and
#' follows \code{rule} after. Stops unless the count matches the year. The
#' first five basis functions match the curve without \code{DxEndYr}, so
#' through 2010 the two curves are equal.
#'
#' @param PV model parameter vector, named
#' @param rule forward rule after \code{DxEndYr}: \code{"hold"} holds that
#'   year's value, \code{"slope"} continues the curve's recent yearly change in
#'   log, and \code{"ppml"} continues its last yearly change, shrinking it by
#'   25\% a year. A parameter set without \code{DxEndYr} ignores it.
#' @return yearly attendance rate, 1950 to 2100
#' @noRd
attendance_curve <- function(PV, rule = "hold") {
  years <- seq_len(year_to_idx(2100))
  if (!"DxEndYr" %in% names(PV)) {
    fitted <- seq_len(year_to_idx(2010))
    knots <- year_to_idx(1950) + attendance_knot_spacing * (-2:5)
    basis <- sapply(1:5, function(i) bspline(x = fitted, k = knots, m = 1, i = i))
    curve <- c(basis %*% (attendance_baseline + PV[paste0("Dx", 1:5)]))
    return(c(curve, slowing_change(curve, length(years) - length(fitted))))
  }
  end <- attendance_end_year(PV)
  dx <- attendance_fitted_coefficients(PV)
  n <- length(dx)
  fitted <- seq_len(year_to_idx(end))
  knots <- year_to_idx(1950) + attendance_knot_spacing * (-2:n)
  basis <- matrix(vapply(seq_len(n), function(i) bspline(x = fitted, k = knots, m = 1, i = i),
                         numeric(length(fitted))), ncol = n)
  baseline <- c(attendance_baseline, rep(attendance_baseline[[5]], max(0, n - 5)))[seq_len(n)]
  curve <- c(basis %*% (baseline + PV[dx]))
  c(curve, forward_values(curve, length(years) - length(fitted), rule, slowing_change))
}

#' Return the values that continue a curve's last yearly change for \code{n}
#' years, shrinking the change by 25\% a year
#' @noRd
slowing_change <- function(x, n) {
  last <- x[[length(x)]]
  last + (last - x[[length(x) - 1]]) * cumsum(0.75^seq_len(n))
}

#' Draw start values for added attendance curve coefficients
#'
#' Draws one Latin hypercube column on the normal scale for each coefficient,
#' seeded by its number, so a coefficient's column is the same on every load.
#' Leaves the random number state as it was.
#'
#' @param n_rows number of start values per coefficient
#' @param numbers coefficient numbers, such as 6 for \code{Dx6}
#' @return matrix with one column per coefficient, named \code{Dx<number>}
#' @noRd
attendance_start_values <- function(n_rows, numbers) {
  seed <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (is.null(seed)) {
    rm(".Random.seed", envir = globalenv())
  } else {
    assign(".Random.seed", seed, envir = globalenv())
  })
  draws <- vapply(numbers, function(k) {
    set.seed(20261207 + k)
    qnorm((sample(n_rows) - runif(n_rows)) / n_rows)
  }, numeric(n_rows))
  matrix(draws, nrow = n_rows, dimnames = list(NULL, paste0("Dx", numbers)))
}

#' Size the attendance curve coefficients to a last fitted year
#'
#' For a parameter file with a \code{DxEndYr} row, keeps one \code{Dx} row for
#' each basis function nonzero through \code{end_year}. Removes rows beyond
#' that count, and adds missing rows after the last \code{Dx} row with its
#' prior, bounds and calibration flag. Removes or adds the matching start
#' value columns; added columns come from \code{attendance_start_values}.
#' Returns both unchanged for a parameter file without \code{DxEndYr}.
#'
#' @param param_init parameter file, one row per parameter
#' @param start_val start values, one column per calibrated parameter
#' @param end_year last fitted year of the attendance curve
#' @return list of \code{param_init} and \code{start_val}
#' @noRd
size_attendance_coefficients <- function(param_init, start_val, end_year) {
  unchanged <- list(param_init = param_init, start_val = start_val)
  if (!"DxEndYr" %in% rownames(param_init)) return(unchanged)
  calibrated <- rownames(param_init)[param_init$Calib == 1]
  if (!identical(colnames(start_val), calibrated)) {
    stop("Start values need one column for each calibrated parameter", call. = FALSE)
  }
  have <- attendance_coefficient_names(rownames(param_init))
  n <- attendance_coefficient_count(end_year)
  if (n == length(have)) return(unchanged)
  if (n < length(have)) {
    drop <- have[-seq_len(n)]
    return(list(param_init = param_init[!rownames(param_init) %in% drop, , drop = FALSE],
                start_val = start_val[, !colnames(start_val) %in% drop, drop = FALSE]))
  }
  last <- have[[length(have)]]
  added <- seq(length(have) + 1, n)
  rows <- param_init[rep(last, length(added)), , drop = FALSE]
  rownames(rows) <- paste0("Dx", added)
  at <- seq_len(match(last, rownames(param_init)))
  param_init <- rbind(param_init[at, , drop = FALSE], rows, param_init[-at, , drop = FALSE])
  columns <- attendance_start_values(nrow(start_val), added)
  if (param_init[last, "Calib"] == 1) {
    at <- seq_len(match(last, colnames(start_val)))
    start_val <- cbind(start_val[, at, drop = FALSE], columns, start_val[, -at, drop = FALSE])
  }
  list(param_init = param_init, start_val = start_val)
}

#' Check a parameter set's attendance curve coefficients against the load
#'
#' For a parameter set with \code{DxEndYr}, stops unless its \code{Dx}
#' coefficients match its \code{DxEndYr} and number as many as
#' \code{model_load} built for its \code{last_weight_year}. A parameter set
#' without \code{DxEndYr} passes.
#'
#' @param PV model parameter vector, named
#' @return \code{PV}, invisibly
#' @noRd
check_attendance_coefficients <- function(PV) {
  if (!"DxEndYr" %in% names(PV)) return(invisible(PV))
  loaded <- get0("attendance_coefficients", envir = .mitus_state, inherits = FALSE)
  if (is.null(loaded)) {
    stop("This parameter set has DxEndYr and the loaded parameter file has none",
         call. = FALSE)
  }
  have <- length(attendance_fitted_coefficients(PV))
  if (have != loaded$count) {
    stop("This parameter set has Dx1 to Dx", have, ", fitted through ",
         PV[["DxEndYr"]], ", and model_load built Dx1 to Dx", loaded$count,
         " for last_weight_year ", loaded$last_weight_year, call. = FALSE)
  }
  invisible(PV)
}
