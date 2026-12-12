resolve_DNtitle <- function(DNtitle) {
  if (is.null(DNtitle)) {
    DNtitle <- "Dynamic Nomogram"
  }
  return(DNtitle)
}

resolve_DNxlab <- function(DNxlab, model, ptype) {
  response_name <- get_xlab_response(model)

  if (is.null(DNxlab)) {
    if (inherits(model, "lrm")) {
      DNxlab <- "Probability"
    } else if (inherits(model, "glm") && any(model$family$family %in% c("binomial", "quasibinomial"))) {
      DNxlab <- "Probability"
    } else if (inherits(model, c("coxph", "cph"))) {
      if (ptype == "st") {
        DNxlab <- "Survival probability"
      } else {
        DNxlab <- "Probability"
      }
    } else {
      DNxlab <- response_name
    }
  }

  return(DNxlab)
}

resolve_DNylab <- function(DNylab) {
  return(DNylab)
}

resolve_DNlimits <- function(DNlimits) {
  return(DNlimits)
}

resolve_KMtitle <- function(KMtitle, ptype) {
  if (is.null(KMtitle)) {
    if (ptype == "st") {
      KMtitle <- "Estimated Survival Probability"
    } else {
      KMtitle <- "Estimated Probability"
    }
  }
  return(KMtitle)
}

resolve_KMxlab <- function(KMxlab) {
  if (is.null(KMxlab)) {
    KMxlab <- "Follow Up Time"
  }
  return(KMxlab)
}

resolve_KMylab <- function(KMylab, ptype) {
  if (is.null(KMylab)) {
    if (ptype == "st") {
      KMylab <- "S(t)"
    } else {
      KMylab <- "F(t)"
    }
  }

  return(KMylab)
}
