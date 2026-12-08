# This file builds a location's input series: yearly or monthly values, from
# 1950 to 2100, for each model input that does not depend on the model
# parameters.
#
# build_input_series() takes a location's input object and returns the series.
# The forecast rules, set out below, are the only part of this file that
# produces values not derived from an input.
#
# Rules for inputs:
# - Yearly values are labelled by year, through names or a year column.
#   Unlabelled yearly values are taken as one per year from 1950.
# - An input is used through its last year, or through an earlier year given
#   for it in input_through. Every later year through 2100 is forecast by the
#   forward rule chosen for that input. An input that reaches 2100 with no
#   year given is used as given.
# - Background mortality takes its rates from the location's life table for
#   the years the life table covers, in place of the input's rates for those
#   years. A location that is not a state needs no life table; without one,
#   its input's rates are used.
# - The package's own state and national model input files hold PPML's
#   forecasts after their data. For these files only, mortality and
#   immigration are used through the years in legacy_input_through, and later
#   years are forecast by the rules.

# First and last year of every input series.
input_series_start_year <- 1950
input_series_end_year <- 2100

# Last year used from the package's own state and national model input files.
legacy_input_through <- list(
  state = c(mortality = 2016, immigration = 2019),
  US = c(mortality = 2016, immigration = 2017)
)

# ---- Forecast rules ---------------------------------------------------------
# An input used through a year before 2100 is extended through 2100 by its
# forward rule. The rules are modelling assumptions, not data:
#
#   "ppml"   PPML's rule for the input, listed below
#   "hold"   holds the last value used
#   "slope"  continues the average yearly change in the log of the value over
#            the last forward_slope_years years used
#
# PPML's rules:
#
#   background mortality            declines each year by mortality_declines
#   immigration volume              grows each year by immigration_growth
#   immigrant age distribution      holds the last year's distribution
#   births                          hold the last value
#   immigrant TB prevalence trend   declines each year by immigrant_tb_decline
#   treatment default and quality   hold their last values
#
# The aging denominators hold the value at the end of their smoothed curve and
# take no rule.

# Inputs that take a last year to use and a forward rule.
input_names <- c("mortality", "immigration", "immigration_age_dist", "births",
                 "immigrant_tb_trend", "tx_default", "tx_quality")

# Inputs whose values are proportions; they take "ppml" or "hold", which are
# the same for them.
proportion_inputs <- c("immigration_age_dist", "tx_default", "tx_quality")

forward_rule_choices <- c("ppml", "hold", "slope")

# Forward rules used where none is given. "diagnosis" is the rule for the
# attendance curve of the diagnosis rate after DxEndYr; its "ppml" rule
# continues the last yearly change, shrinking it by 25% a year.
default_forward_rules <- c(stats::setNames(rep("ppml", length(input_names)), input_names),
                           diagnosis = "hold")

# Years over which "slope" measures the recent yearly change.
forward_slope_years <- 5

# Yearly fractional declines in background mortality, one for each age group:
# 0-4, 5-14, 15-24, ..., 85-94 and 95 and over.
mortality_declines <- c(0.0159, 0.0159, 0.0090, 0.0090, 0.0090, 0.0107, 0.0107,
                        0.0083, 0.0083, 0.0069, 0.0069)

# Yearly fractional growth in immigration volume.
immigration_growth <- 0.005

# Yearly fractional decline in the TB prevalence trend among immigrants.
immigrant_tb_decline <- 0.015
# ------------------------------------------------------------------------------

#' Return the forward rule for each input and for the diagnosis rate
#'
#' Starts from \code{default_forward_rules} and replaces the rules given. Stops
#' for a name outside \code{default_forward_rules}, a rule outside
#' \code{forward_rule_choices}, or \code{"slope"} for a proportion input.
#'
#' @param forward_rules named character vector or list of rules, or NULL
#' @return named character vector, one rule for each name in
#'   \code{default_forward_rules}
#' @noRd
resolve_forward_rules <- function(forward_rules = NULL) {
  rules <- default_forward_rules
  if (length(forward_rules) == 0) return(rules)
  given <- unlist(forward_rules)
  check_setting_names(given, names(rules), "forward_rules")
  bad <- given[!given %in% forward_rule_choices]
  if (length(bad) > 0) {
    stop("forward_rules must be one of ", toString(forward_rule_choices), ", not ",
         toString(paste(names(bad), bad, sep = " = ")), call. = FALSE)
  }
  sloped <- intersect(names(given)[given == "slope"], proportion_inputs)
  if (length(sloped) > 0) {
    stop("Proportion inputs take the forward rule ppml or hold, not slope: ",
         toString(sloped), call. = FALSE)
  }
  rules[names(given)] <- given
  rules
}

#' Return the last year to use from each input
#'
#' Starts from no year for any input, sets the years in \code{legacy}, then
#' replaces them with the years given. Stops for a name outside
#' \code{input_names} or a year that is not a whole year from 1950 to 2100.
#'
#' @param input_through named numeric vector or list of years, or NULL
#' @param legacy named years for the package's own model input files, or NULL
#' @return named integer vector, one year or NA for each name in
#'   \code{input_names}
#' @noRd
resolve_input_through <- function(input_through = NULL, legacy = NULL) {
  through <- stats::setNames(rep(NA_integer_, length(input_names)), input_names)
  through[names(legacy)] <- as.integer(legacy)
  if (length(input_through) == 0) return(through)
  given <- unlist(input_through)
  check_setting_names(given, input_names, "input_through")
  bad <- given[!is.numeric(given) | given != round(given) |
                 given < input_series_start_year | given > input_series_end_year]
  if (length(bad) > 0) {
    stop("input_through years must be whole years from ", input_series_start_year, " to ",
         input_series_end_year, ", not ", toString(paste(names(bad), bad, sep = " = ")),
         call. = FALSE)
  }
  through[names(given)] <- as.integer(given)
  through
}

#' Stop unless every value of a setting is named, once, by an allowed name
#' @noRd
check_setting_names <- function(given, allowed, setting) {
  nms <- names(given)
  if (is.null(nms) || any(nms == "") || anyDuplicated(nms) > 0 || !all(nms %in% allowed)) {
    stop(setting, " needs values named once each from ", toString(allowed), call. = FALSE)
  }
}

#' Return the values that follow a yearly series by a forward rule
#'
#' @param x yearly values used, oldest first
#' @param n number of years to add
#' @param rule \code{"ppml"}, \code{"hold"} or \code{"slope"}
#' @param ppml PPML's rule: a function of \code{x} and \code{n} that returns
#'   the added values
#' @return numeric vector of length \code{n}
#' @noRd
forward_values <- function(x, n, rule, ppml) {
  last <- x[[length(x)]]
  switch(rule,
         ppml = ppml(x, n),
         hold = rep(last, n),
         slope = last * exp(recent_log_change(x) * seq_len(n)))
}

#' Return the average yearly change in the log of a series over its last
#' \code{forward_slope_years} years
#'
#' Stops unless the series has a value \code{forward_slope_years} years before
#' its last and both values are positive.
#' @noRd
recent_log_change <- function(x) {
  k <- forward_slope_years
  if (length(x) <= k) {
    stop("The slope forward rule needs ", k + 1, " years of values", call. = FALSE)
  }
  ends <- x[c(length(x) - k, length(x))]
  if (any(ends <= 0)) {
    stop("The slope forward rule needs positive values", call. = FALSE)
  }
  (log(ends[[2]]) - log(ends[[1]])) / k
}

#' Build a location's input series
#'
#' Reads each input by its years, uses it through its \code{input_through}
#' year, and extends it through 2100 by its forward rule, both set as at the
#' top of this file. Mortality and the aging denominators also use the
#' location's life table and census population, through \code{weight_mort} and
#' \code{age_denom}.
#'
#' @param loc location code; selects the life table, the census population and
#'   the adjustments made only for ND
#' @param inputs the location's input object: a list with \code{BgMort},
#'   \code{InitPop}, \code{Births}, \code{TxInputs}, \code{NetMigrState} and
#'   \code{ImmigInputs}
#' @param legacy whether \code{inputs} is one of the package's own state and
#'   national model input files, used through \code{legacy_input_through}
#' @param input_through last year to use from each input, for
#'   \code{resolve_input_through}
#' @param forward_rules forward rules, for \code{resolve_forward_rules}
#' @return list of
#'   \describe{
#'     \item{loc}{the location code}
#'     \item{input_through}{the last year taken from each input, named as
#'       \code{input_names}; later years are forecast}
#'     \item{forward_rules}{the forward rule for each input and for the
#'       diagnosis rate, from \code{resolve_forward_rules}}
#'     \item{init_pop}{initial population, as given}
#'     \item{births}{monthly births, smoothed from yearly births through 2100}
#'     \item{mortality}{yearly background mortality rates, one row per year and
#'       one column per age group}
#'     \item{mortality_monthly}{monthly background mortality rates, smoothed
#'       from \code{mortality}}
#'     \item{immigration}{yearly immigration volume in millions, named by year}
#'     \item{immigration_age_dist}{age distribution of immigrants, one column
#'       per year}
#'     \item{immigrant_tb_trend}{yearly trend in TB prevalence among
#'       immigrants, named by year}
#'     \item{immigrant_tb_rr_age}{relative risk of active TB among immigrants by
#'       age group, as given}
#'     \item{tx_default, tx_quality}{yearly treatment default and treatment
#'       quality from 1993, named by year}
#'     \item{aging_denom}{monthly aging denominators}
#'     \item{net_migration}{net migration rates by age group and nativity, as
#'       given}
#'   }
#' @noRd
build_input_series <- function(loc, inputs, legacy = FALSE, input_through = NULL,
                               forward_rules = NULL) {
  through <- resolve_input_through(
    input_through, if (legacy) legacy_input_through[[if (loc == "US") "US" else "state"]]
  )
  rules <- resolve_forward_rules(forward_rules)
  immig <- inputs[["ImmigInputs"]]
  mortality <- location_mortality(loc, inputs[["BgMort"]], through[["mortality"]],
                                  rules[["mortality"]])
  used <- function(x, name) through_year(annual_values(x), through[[name]], name)
  immigration <- used(immig[["TotByYear"]], "immigration")
  births <- used(inputs[["Births"]], "births")
  burden <- used(immig[["TBBurdenImmig"]], "immigrant_tb_trend")
  age_dist_through <- last_used_year(age_dist_years(immig[["AgeDist"]]),
                                     through[["immigration_age_dist"]], "immigration_age_dist")
  tx <- inputs[["TxInputs"]]
  tx_through <- c(
    tx_default = last_used_year(tx[[1]][, 1], through[["tx_default"]], "tx_default"),
    tx_quality = last_used_year(tx[[2]][, 1], through[["tx_quality"]], "tx_quality")
  )
  list(
    loc = loc,
    input_through = c(
      mortality = attr(mortality, "input_through"),
      immigration = last_year(immigration),
      immigration_age_dist = age_dist_through,
      births = last_year(births),
      immigrant_tb_trend = last_year(burden),
      tx_through
    ),
    forward_rules = rules,
    init_pop = inputs[["InitPop"]],
    births = SmoCurve(forecast_births(births, rules[["births"]])),
    mortality = mortality,
    mortality_monthly = sapply(seq_len(ncol(mortality)), function(i) SmoCurve(mortality[, i])),
    immigration = forecast_immigration(immigration, rules[["immigration"]]),
    immigration_age_dist = immigration_age_dist(immig[["AgeDist"]], age_dist_through),
    immigrant_tb_trend = immigrant_tb_trend(burden, loc, rules[["immigrant_tb_trend"]]),
    immigrant_tb_rr_age = immig[["RR_Active_TB_Age"]],
    tx_default = held_to_end(tx[[1]], tx_through[["tx_default"]]),
    tx_quality = held_to_end(tx[[2]], tx_through[["tx_quality"]]),
    aging_denom = age_denom(loc, year_month_to_idx(input_series_end_year, 1)),
    net_migration = inputs[["NetMigrState"]]
  )
}

#' Label yearly values by year
#'
#' Takes a numeric vector, named by year or unnamed, and returns it as a
#' numeric vector named by year. Unnamed values are labelled one per year from
#' 1950. Stops unless the years start in 1950 and run without gaps.
#' @noRd
annual_values <- function(x) {
  years <- if (is.null(names(x))) {
    seq(input_series_start_year, length.out = length(x))
  } else {
    as.integer(names(x))
  }
  if (years[1] != input_series_start_year || any(diff(years) != 1)) {
    stop("Input series must run year by year from ", input_series_start_year, call. = FALSE)
  }
  stats::setNames(as.numeric(x), years)
}

#' Return the last year of yearly values named by year
#' @noRd
last_year <- function(x) as.integer(names(x)[length(x)])

#' Return the last year to use from an input
#'
#' Returns \code{through}, or the input's last year when \code{through} is NULL
#' or NA. Stops when \code{through} falls outside the input's years.
#'
#' @param years the input's years
#' @param through last year to use, or NULL or NA
#' @param name the input's name, for the error
#' @return integer year
#' @noRd
last_used_year <- function(years, through, name) {
  if (is.null(through) || is.na(through)) return(as.integer(max(years)))
  if (through < min(years) || through > max(years)) {
    stop("The ", name, " input runs from ", min(years), " to ", max(years),
         ", so it cannot be used through ", through, call. = FALSE)
  }
  as.integer(through)
}

#' Return yearly values named by year through \code{year}, or all of them when
#' \code{year} is NULL or NA
#' @noRd
through_year <- function(x, year, name = "input") {
  years <- as.integer(names(x))
  x[years <= last_used_year(years, year, name)]
}

#' Extend yearly values through 2100
#'
#' Takes yearly values named by year, a forward rule, and PPML's rule for the
#' input, as for \code{forward_values}. Returns the values for 1950 to 2100,
#' named by year.
#' @noRd
extended <- function(x, rule, ppml) {
  n <- input_series_end_year - last_year(x)
  if (n > 0) {
    x <- c(x, stats::setNames(forward_values(x, n, rule, ppml), last_year(x) + seq_len(n)))
  }
  x[as.character(input_series_start_year:input_series_end_year)]
}

#' Return a series' last value changed by a yearly factor for each of \code{n}
#' years
#' @noRd
compounded <- function(x, n, factor) {
  Reduce(function(prev, year) prev * factor, seq_len(n), accumulate = TRUE,
         init = x[[length(x)]])[-1]
}

#' Extend yearly immigration volume through 2100 by a forward rule; PPML's
#' rule grows it by \code{immigration_growth} each year
#' @noRd
forecast_immigration <- function(immigration, rule = "ppml") {
  extended(immigration, rule, function(x, n) compounded(x, n, 1 + immigration_growth))
}

#' Extend yearly births through 2100 by a forward rule; PPML's rule holds the
#' last value
#' @noRd
forecast_births <- function(births, rule = "ppml") {
  extended(births, rule, function(x, n) rep(x[[length(x)]], n))
}

#' Return the years of the immigrant age distribution's columns: their labels,
#' or one per year from 1950 when unlabelled
#' @noRd
age_dist_years <- function(age_dist) {
  if (is.null(colnames(age_dist))) {
    seq(input_series_start_year, length.out = ncol(age_dist))
  } else {
    as.integer(colnames(age_dist))
  }
}

#' Return the immigrant age distribution with one column per year from 1950 to
#' 2100
#'
#' Takes a matrix with one row per age group and one column per year, labelled
#' by year or unlabelled from 1950. Years after \code{through}, or after its
#' last column when \code{through} is NA, take that year's distribution.
#' @noRd
immigration_age_dist <- function(age_dist, through = NA) {
  years <- age_dist_years(age_dist)
  last <- last_used_year(years, through, "immigration_age_dist")
  all_years <- input_series_start_year:input_series_end_year
  columns <- match(all_years, years)
  columns[is.na(columns) | all_years > last] <- match(last, years)
  age_dist[, columns]
}

#' Build a location's yearly background mortality rates, 1950 to 2100
#'
#' Takes the input's mortality table and replaces the years covered by
#' \code{weight_mort(loc)} with its weighted rates; a location without a life
#' table keeps the input's rates. Uses the result through \code{through}, or
#' through its last complete year when \code{through} is NULL or NA, and
#' forecasts any later years by \code{forecast_mortality}. Stops when a year
#' before then lacks a rate for any age group.
#'
#' @param loc location code
#' @param mortality the input's mortality table: a year column, then one column
#'   per age group
#' @param through last year to use, or NULL or NA
#' @param rule forward rule
#' @return matrix with one row per year from 1950 and one column per age group,
#'   with the last year used as attribute \code{input_through}
#' @noRd
location_mortality <- function(loc, mortality, through = NULL, rule = "ppml") {
  mortality <- as.matrix(mortality)
  all_years <- input_series_start_year:input_series_end_year
  rates <- matrix(NA_real_, length(all_years), ncol(mortality) - 1)
  rates[match(as.integer(mortality[, 1]), all_years), ] <- mortality[, -1]
  weighted <- weight_mort(loc)
  if (!is.null(weighted)) {
    rates[year_to_idx(as.integer(rownames(weighted))), ] <- weighted
  }
  complete <- stats::complete.cases(rates)
  last <- last_used_year(c(input_series_start_year, max(all_years[complete])), through,
                         "mortality")
  used <- seq_len(year_to_idx(last))
  if (!all(complete[used])) {
    stop("Background mortality for ", loc, " lacks rates for some age groups in ",
         toString(all_years[used][!complete[used]]), call. = FALSE)
  }
  if (last < input_series_end_year) {
    rates <- forecast_mortality(rates, last + 1, rule)
  }
  attr(rates, "input_through") <- last
  rates
}

#' Forecast yearly mortality by a forward rule
#'
#' PPML's rule lowers each year's rates by \code{mortality_declines}. The other
#' rules apply to each age group's rates.
#'
#' @param mortality matrix with one row per year from 1950 and one column per
#'   age group
#' @param from first year to forecast
#' @param rule forward rule
#' @return \code{mortality} with each year from \code{from} forecast
#' @noRd
forecast_mortality <- function(mortality, from, rule = "ppml") {
  later <- year_to_idx(from):nrow(mortality)
  if (rule == "ppml") {
    for (j in later) {
      mortality[j, ] <- mortality[j - 1, ] * (1 - mortality_declines)
    }
    return(mortality)
  }
  for (i in seq_len(ncol(mortality))) {
    mortality[later, i] <- forward_values(mortality[seq_len(later[1] - 1), i], length(later),
                                          rule, NULL)
  }
  mortality
}

#' Build the trend in TB prevalence among immigrants, 1950 to 2100
#'
#' Converts the yearly TB burden among immigrants to a crude rate, then extends
#' it after its last year by a forward rule; PPML's rule declines it by
#' \code{immigrant_tb_decline} each year. For ND, sets 2010 to 2020 to a line
#' rising from the 2010 value to double it.
#'
#' @param burden yearly TB burden among immigrants, named by year
#' @param loc location code
#' @param rule forward rule
#' @return yearly trend, named by year
#' @noRd
immigrant_tb_trend <- function(burden, loc, rule = "ppml") {
  trend <- extended(burden * (90 / 1e5), rule,
                    function(x, n) compounded(x, n, 1 - immigrant_tb_decline))
  if (loc == "ND") {
    trend[as.character(2010:2020)] <- seq(from = trend[["2010"]], to = trend[["2010"]] * 2,
                                          length.out = 11)
  }
  trend
}

#' Extend a table of yearly values through 2100, holding its last value used
#'
#' Takes a table with a year column and a value column, and returns its values
#' from its first year through \code{through}, or its last year when
#' \code{through} is NA, then held through 2100, named by year.
#' @noRd
held_to_end <- function(table, through = NA) {
  keep <- table[, 1] <= last_used_year(table[, 1], through, "treatment")
  years <- table[keep, 1]
  values <- table[keep, 2]
  later <- max(years) + seq_len(input_series_end_year - max(years))
  stats::setNames(c(values, rep(values[length(values)], length(later))), c(years, later))
}

#' Return whether an input series' immigration is forecast in every year from
#' 2020, that is, taken from its input only through a year before 2020
#' @noRd
immigration_forecast_in_2020 <- function(series) {
  series$input_through[["immigration"]] < 2020
}

#' Return the input series stored in the package state
#'
#' Stops if no input series is stored.
#' @noRd
input_series <- function() {
  if (!exists("input_series", envir = .mitus_state, inherits = FALSE)) {
    stop("Run model_load() before building model parameters", call. = FALSE)
  }
  get("input_series", envir = .mitus_state, inherits = FALSE)
}
