#' @title Dynamic nomogram to visualise statistical models
#'
#' @description
#' \code{DynNom} is a generic function that displays the results of statistical models as interactive dynamic nomograms in an 'RStudio' panel or web browser. It supports linear models, generalised linear models, Cox proportional hazards models, generalised additive models and linear mixed-effects models.
#'
#' @usage DynNom(model, data = NULL, clevel = 0.95, m.summary = c("raw", "formatted"),
#'               covariate = c("slider", "numeric"), ptype = c("st", "1-st"),
#'               DNtitle = NULL, DNxlab = NULL, DNylab = NULL, DNlimits = NULL,
#'               KMtitle = NULL, KMxlab = NULL, KMylab = NULL)
#'
#' @param model a fitted model object of class \code{lm}, \code{glm}, \code{coxph}, \code{ols}, \code{Glm}, \code{lrm}, \code{cph}, \code{gam}, or \code{lmer} model object.
#' @param data a dataframe containing the data used to fit the model, if required.
#' @param clevel the confidence level for constructing confidence interval for the estimated response (default is 0.95).
#' @param m.summary the format of the model summary displayed in the "Model Summary" tab. \code{"raw"} (default) displays the original model summary; \code{"formatted"} displays a formatted summary table.
#' @param covariate the type of input widget for numeric covariates. \code{"slider"} (default) uses sliders; \code{"numeric"} uses numeric input fields.
#' @param ptype the type of survival plot for \code{coxph} and \code{cph} models. \code{"st"} (default) displays the estimated survival probability, \eqn{S(t)}; \code{"1-st"} displays the estimated failure probability, \eqn{1-S(t)}.
#' @param DNtitle the application title (default is "Dynamic Nomogram").
#' @param DNxlab the x-axis label in the "Graphical Summary" tab. Defaults to "Probability" for logistic regression and Cox proportional hazards models, and the name of the response variable for other models.
#' @param DNylab the y-axis label in the "Graphical Summary" tab (default is \code{NULL}).
#' @param DNlimits a numeric vector of length two specifying the x-axis limits in the "Graphical Summary" tab. When specified, the x-axis range control is removed from the sidebar.
#' @param KMtitle the plot title in the "Survival plot" tab. Defaults to "Estimated Survival Probability" for \code{ptype = "st"} and "Estimated Probability" for \code{ptype = "1-st"}.
#' @param KMxlab the x-axis label in the "Survival plot" tab (default is "Follow Up Time").
#' @param KMylab the y-axis label in the "Survival plot" tab. Defaults to "S(t)" for \code{ptype = "st"} and "F(t)" for \code{ptype = "1-st"}.
#'
#' @returns A dynamic nomogram in a 'Shiny' application for model visualisation and decision support tool. Predictions and their corresponding confidence intervals are calculated using the \code{predict()} function and displayed as an interactive plot in the "Graphical Summary" tab and a table in the "Numerical Summary" tab. A model summary is also available in the "Model Summary" tab.
#' For Cox proportional hazards models, an additional tab displays the estimated survival or failure probability over time.
#'
#' @author
#' Amirhossein Jalali, Kishor Das, Davood Roshan, Alberto Alvarez-Iglesias, John Newell
#'
#' Maintainer: Amirhossein Jalali <amir.jalali@ul.ie>
#'
#' @references
#' Banks J (2006). "Nomograms."
#' In: Kotz S, Read CB, Balakrishnan N, Vidakovic B (eds),
#' Encyclopedia of Statistical Sciences.
#'
#' Jalali A, Alvarez-Iglesias A, Roshan D, Newell J (2019).
#' Visualising statistical models using dynamic nomograms.
#' PLOS ONE, 14(11): e0225253.
#' \doi{10.1371/journal.pone.0225253}.
#'
#' Chang W, Cheng J, Allaire J, Sievert C, Schloerke B, Aden-Buie G, Xie Y, Allen J, McPherson J, Dipert A, Borges B (2026).
#' shiny: Web Application Framework for R.
#' R package version 1.13.0
#' \doi{10.32614/CRAN.package.shiny}.
#'
#' Harrell FE Jr (2017).
#' rms: Regression Modeling Strategies.
#' R package version 8.3-0.
#' \url{https://CRAN.R-project.org/package=rms}.
#'
#' @seealso
#' \code{\link{DNbuilder}}
#'
#' @section Please cite as:
#' Jalali A, Alvarez-Iglesias A, Roshan D, Newell J (2019).
#' Visualising statistical models using dynamic nomograms.
#' PLOS ONE, 14(11): e0225253.
#' \doi{10.1371/journal.pone.0225253}.
#'
#' @examples
#' \dontrun{
#' # Simple linear regression models
#' fit1 <- lm(uptake ~ Plant + conc + Plant * conc, data = CO2)
#' DynNom(fit1)
#'
#' fit2 <- rms::ols(Fertility ~ Agriculture + Education + rcs(Catholic, 4), data = swiss)
#' DynNom(fit2, clevel = 0.9, m.summary = "formatted")
#' # Generalised linear models (GLM)
#' fit3 <- glm(Survived ~ Age + Class + Sex,
#'   data = as.data.frame(Titanic),
#'   weights = Freq, family = binomial("probit")
#' )
#' DynNom(fit3, DNtitle = "Titanic", DNxlab = "Probability of survival")
#'
#' counts <- c(18, 17, 15, 20, 10, 20, 25, 13, 12)
#' outcome <- gl(3, 1, 9)
#' treatment <- gl(3, 3)
#' fit4 <- rms::Glm((2 * counts) ~ outcome + treatment,
#'   family = poisson(),
#'   data = data.frame(counts, outcome, treatment)
#' )
#' DynNom(fit4)
#'
#' # Cox proportional hazard models
#' library(survival)
#' fit5 <- survival::coxph(Surv(time, status) ~ age + strata(sex) + ph.ecog, data = lung)
#' DynNom(fit5)
#'
#' data.kidney <- kidney
#' data.kidney$sex <- as.factor(data.kidney$sex)
#' levels(data.kidney$sex) <- c("male", "female")
#' fit6 <- survival::coxph(Surv(time, status) ~ age + strata(sex) + disease, data.kidney)
#' DynNom(fit6, ptype = "1-st")
#'
#' d <- datadist(veteran)
#' options(datadist = "d")
#' fit7 <- rms::cph((Surv(time / 30, status)) ~ rcs(age, 4) * strat(trt) +
#'   diagtime + strat(prior) + lsp(karno, 60), veteran, x = TRUE, y = TRUE)
#' DynNom(fit7,
#'   DNxlab = "Survival probability", KMtitle = "Kaplan-Meier plot",
#'   KMxlab = "Time (Days)", KMylab = "Survival probability"
#' )
#'
#' # Generalised additive model (GAM)
#' fit8 <- mgcv::gam(Fertility ~ s(Agriculture) + Education + s(Catholic),
#'   data = swiss
#' )
#' DynNom(fit8, DNlimits = c(0, 110), m.summary = "formatted")
#'
#' # Linear Mixed-effects model (LMM)
#' fit9 <- lme4::lmer(Reaction ~ Days + (Days | Subject), sleepstudy)
#' DynNom(fit9)
#' }
#'
#' @concept dynamic nomogram
#' @concept statistical model visualisation
#' @concept translational statistics
#' @concept shiny
#'
#' @export
DynNom <- function(model, data = NULL, clevel = 0.95, m.summary = c("raw", "formatted"),
                   covariate = c("slider", "numeric"), ptype = c("st", "1-st"),
                   DNtitle = NULL, DNxlab = NULL, DNylab = NULL, DNlimits = NULL,
                   KMtitle = NULL, KMxlab = NULL, KMylab = NULL) {
  if (!inherits(model, c("lm", "coxph", "glm", "lmerMod", "gam"))) stop("This model is not supported by DynNom/DNbuilder")
  if (!(clevel > 0 && clevel < 1)) stop("clevel has to be 0<clevel<1")
  if (inherits(model, "rms") && match.arg(m.summary) == "formatted") message("The formatted model summary table is not available for this model")
  if (inherits(model, "lmerMod") && isTRUE(model@call[["control"]][["autoscale"]])) message("Potential issue: Models fitted with lmerControl(autoscale = TRUE) may not produce correct confidence intervals for predictions. Consider refitting the model with autoscale = FALSE to avoid potential issues with interval estimation.")

  if (inherits(model, "rms")) model <- update(model, x = TRUE, y = TRUE)

  m.summary <- match.arg(m.summary)
  covariate <- match.arg(covariate)
  ptype <- match.arg(ptype)


  data <- get_data(model, data = data)
  spec_list <- get_var_spec(data)


  DNtitle <- resolve_DNtitle(DNtitle)
  DNxlab <- resolve_DNxlab(DNxlab, model, ptype)
  KMtitle <- resolve_KMtitle(KMtitle, ptype)
  KMxlab <- resolve_KMxlab(KMxlab)
  KMylab <- resolve_KMylab(KMylab, ptype)


  if (inherits(model, "coxph")) {
    DynNom.surv(
      model,
      spec_list, clevel, m.summary, covariate, ptype, DNtitle, DNxlab, DNylab, DNlimits,
      KMtitle, KMxlab, KMylab
    )
  } else {
    DynNom.core(
      model, spec_list, clevel, m.summary, covariate, ptype, DNtitle, DNxlab, DNylab, DNlimits,
      KMtitle, KMxlab, KMylab
    )
  }
}
