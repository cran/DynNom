get_range <- function(model) {
  UseMethod("get_range")
}

get_range.lm <- function(model) {
  response <- stats::model.response(stats::model.frame(model))

  mean_resp <- mean(response, na.rm = TRUE)
  sd_resp <- sd(response, na.rm = TRUE)
  range <- mean_resp + c(-3, 3) * sd_resp

  return(range |> round(2))
}


get_range.ols <- function(model) {
  range <- get_range.lm(model)

  return(range)
}

get_range.lrm <- function(model) {
  return(c(0, 1))
}

get_range.coxph <- function(model) {
  return(c(0, 1))
}

get_range.cph <- function(model) {
  return(c(0, 1))
}

get_range.glm <- function(model) {
  model_family <- family(model)$family
  var_values <- stats::model.response(stats::model.frame(model))

  if (model_family == "gaussian") {
    range <- get_range.lm(model)
  } else if ((model_family == "binomial") || (model_family == "quasibinomial")) {
    range <- c(0, 1)
  } else {
    range <- c(min(var_values, na.rm = TRUE) |> round(2), max(var_values, na.rm = TRUE) |> round(2))
  }
  return(range)
}

get_range.Glm <- function(model) {
  range <- get_range.glm(model)
  return(range)
}

get_range.lmerMod <- function(model) {
  get_range.lm(model)
}

get_range.default <- function(model) {
  NULL
}
