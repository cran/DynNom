get_pred <- function(model, new_data, clevel, ...) {
  UseMethod("get_pred")
}

get_pred.lm <- function(model, new_data, clevel, ...) {
  pred <- predict(model, newdata = new_data, se.fit = TRUE)

  fit <- pred$fit
  se.fit <- pred$se.fit
  lower_bound <- fit - (qnorm(1 - (1 - clevel) / 2) * se.fit)
  upper_bound <- fit + (qnorm(1 - (1 - clevel) / 2) * se.fit)

  Prediction <- zapsmall(fit, digits = 3)
  Lower.bound <- zapsmall(lower_bound, digits = 3)
  Upper.bound <- zapsmall(upper_bound, digits = 3)


  pred_df <- data.frame(new_data,
    Prediction = Prediction,
    Lower.bound = Lower.bound, Upper.bound = Upper.bound, check.names = FALSE
  )
  return(pred_df)
}

get_pred.glm <- function(model, new_data, clevel, ...) {
  linkinv <- family(model)$linkinv

  pred <- predict(model, newdata = new_data, se.fit = TRUE)

  fit <- pred$fit
  se.fit <- pred$se.fit
  lower_bound <- fit - (qnorm(1 - (1 - clevel) / 2) * se.fit)
  upper_bound <- fit + (qnorm(1 - (1 - clevel) / 2) * se.fit)

  fit <- linkinv(fit)
  lower_bound <- linkinv(lower_bound)
  upper_bound <- linkinv(upper_bound)

  Prediction <- zapsmall(fit, digits = 3)
  Lower.bound <- zapsmall(lower_bound, digits = 3)
  Upper.bound <- zapsmall(upper_bound, digits = 3)


  pred_df <- data.frame(new_data,
    Prediction = Prediction,
    Lower.bound = Lower.bound, Upper.bound = Upper.bound, check.names = FALSE
  )
  return(pred_df)
}

get_pred.coxph <- function(model, new_data, clevel, ptype, ...) {
  mterms <- terms(model)
  mterms <- attr(mterms, "variables") |> as.list()
  mterms <- mterms[-c(1)]
  response <- all.vars(attr(terms(model), "variables"))[[1]]


  sf <- survival::survfit(model, newdata = new_data, conf.int = clevel)

  max_time <- max(sf$time, na.rm = TRUE)

  if (new_data[[response]] <= max_time) {
    pred <- summary(sf, time = new_data[[response]])
  } else {
    pred <- summary(sf, time = max_time)
    new_data[[response]] <- max_time
  }


  if (ptype == "st") {
    fit <- pred$surv
    lower_bound <- pred$lower
    upper_bound <- pred$upper
  } else {
    fit <- 1 - pred$surv
    upper_bound <- 1 - pred$lower
    lower_bound <- 1 - pred$upper
  }


  Prediction <- zapsmall(fit, digits = 3)
  Lower.bound <- zapsmall(lower_bound, digits = 3)
  Upper.bound <- zapsmall(upper_bound, digits = 3)


  pred_df <- data.frame(new_data,
    Prediction = Prediction,
    Lower.bound = Lower.bound, Upper.bound = Upper.bound, check.names = FALSE
  )
  return(pred_df)
}

get_pred.ols <- function(model, new_data, clevel, ...) {
  pred <- predict(model, newdata = new_data, se.fit = TRUE, type = "lp")

  fit <- pred$linear.predictors
  se.fit <- pred$se.fit
  lower_bound <- fit - (qnorm(1 - (1 - clevel) / 2) * se.fit)
  upper_bound <- fit + (qnorm(1 - (1 - clevel) / 2) * se.fit)


  Prediction <- zapsmall(fit, digits = 3)
  Lower.bound <- zapsmall(lower_bound, digits = 3)
  Upper.bound <- zapsmall(upper_bound, digits = 3)


  pred_df <- data.frame(new_data,
    Prediction = Prediction,
    Lower.bound = Lower.bound, Upper.bound = Upper.bound, check.names = FALSE
  )
  return(pred_df)
}

get_pred.lrm <- function(model, new_data, clevel, ...) {
  pred <- predict(model, newdata = new_data, se.fit = TRUE, type = "lp")

  fit <- pred$linear.predictors
  se.fit <- pred$se.fit
  lower_bound <- fit - (qnorm(1 - (1 - clevel) / 2) * se.fit)
  upper_bound <- fit + (qnorm(1 - (1 - clevel) / 2) * se.fit)

  fit <- plogis(fit)
  lower_bound <- plogis(lower_bound)
  upper_bound <- plogis(upper_bound)

  Prediction <- zapsmall(fit, digits = 3)
  Lower.bound <- zapsmall(lower_bound, digits = 3)
  Upper.bound <- zapsmall(upper_bound, digits = 3)


  pred_df <- data.frame(new_data,
    Prediction = Prediction,
    Lower.bound = Lower.bound, Upper.bound = Upper.bound, check.names = FALSE
  )
  return(pred_df)
}

get_pred.Glm <- function(model, new_data, clevel, ...) {
  linkinv <- family(model)$linkinv

  pred <- predict(model, newdata = new_data, se.fit = TRUE, type = "lp")

  fit <- pred$linear.predictors
  se.fit <- pred$se.fit
  lower_bound <- fit - (qnorm(1 - (1 - clevel) / 2) * se.fit)
  upper_bound <- fit + (qnorm(1 - (1 - clevel) / 2) * se.fit)

  fit <- linkinv(fit)
  lower_bound <- linkinv(lower_bound)
  upper_bound <- linkinv(upper_bound)

  Prediction <- zapsmall(fit, digits = 3)
  Lower.bound <- zapsmall(lower_bound, digits = 3)
  Upper.bound <- zapsmall(upper_bound, digits = 3)


  pred_df <- data.frame(new_data,
    Prediction = Prediction,
    Lower.bound = Lower.bound, Upper.bound = Upper.bound, check.names = FALSE
  )
  return(pred_df)
}

get_pred.cph <- function(model, new_data, clevel, ptype, ...) {
  mterms <- terms(model)
  mterms <- attr(mterms, "variables") |> as.list()

  response <- all.vars(mterms[[2]])[[1]]
  time_at <- new_data[[response]]

  survpred <- rms::survest(model, newdata = new_data, times = time_at, conf.int = clevel)

  if (ptype == "st") {
    fit <- survpred$surv
    lower_bound <- survpred$lower
    upper_bound <- survpred$upper
  } else {
    fit <- 1 - survpred$surv
    upper_bound <- 1 - survpred$lower
    lower_bound <- 1 - survpred$upper
  }

  Prediction <- zapsmall(fit, digits = 3)
  Lower.bound <- zapsmall(lower_bound, digits = 3)
  Upper.bound <- zapsmall(upper_bound, digits = 3)


  pred_df <- data.frame(new_data,
    Prediction = Prediction,
    Lower.bound = Lower.bound, Upper.bound = Upper.bound, check.names = FALSE
  )
  return(pred_df)
}

get_pred.gam <- function(model, new_data, clevel, ...) {
  linkinv <- family(model)$linkinv
  pred <- mgcv::predict.gam(model, newdata = new_data, clevel = clevel, se.fit = TRUE)

  fit <- pred$fit
  se.fit <- pred$se.fit
  lower_bound <- fit - (qnorm(1 - (1 - clevel) / 2) * se.fit)
  upper_bound <- fit + (qnorm(1 - (1 - clevel) / 2) * se.fit)

  fit <- linkinv(fit)
  lower_bound <- linkinv(lower_bound)
  upper_bound <- linkinv(upper_bound)

  Prediction <- zapsmall(fit, digits = 3)
  Lower.bound <- zapsmall(lower_bound, digits = 3)
  Upper.bound <- zapsmall(upper_bound, digits = 3)


  pred_df <- data.frame(new_data,
    Prediction = Prediction,
    Lower.bound = Lower.bound, Upper.bound = Upper.bound, check.names = FALSE
  )
  return(pred_df)
}

get_pred.lmerMod <- function(model, new_data, clevel, ...) {
  pred <- predict(model, newdata = new_data, se.fit = TRUE, allow.new.levels = TRUE) |> as.data.frame()


  fit <- pred$fit
  se.fit <- pred$se.fit
  lower_bound <- fit - (qnorm(1 - (1 - clevel) / 2) * se.fit)
  upper_bound <- fit + (qnorm(1 - (1 - clevel) / 2) * se.fit)

  Prediction <- zapsmall(fit, digits = 4)
  Lower.bound <- zapsmall(lower_bound, digits = 4)
  Upper.bound <- zapsmall(upper_bound, digits = 4)


  pred_df <- data.frame(new_data,
    Prediction = Prediction,
    Lower.bound = Lower.bound, Upper.bound = Upper.bound, check.names = FALSE
  )
  return(pred_df)
}

get_pred.default <- function(model, new_data, clevel, ...) {
  stop("No method for prediction for this model")
}
