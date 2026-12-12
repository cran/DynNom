get_summary <- function(model, m.summary = c("raw", "formatted")) {
  UseMethod("get_summary")
}

get_summary.lmerMod <- function(model, m.summary = c("raw", "formatted")) {
  m.summary <- match.arg(m.summary)
  if (m.summary == "raw") {
    return(summary(model))
  } else {
    return(broom.mixed::tidy(model))
  }
}


get_summary.rms <- function(model, m.summary = c("raw", "formatted")) {
  m.summary <- match.arg(m.summary)

  if (m.summary == "raw") {
    return(model)
  } else {
    return(model)
  }
}



get_summary.default <- function(model, m.summary = c("raw", "formatted")) {
  m.summary <- match.arg(m.summary)
  if (m.summary == "raw") {
    return(summary(model))
  } else {
    return(broom::tidy(model))
  }
}
