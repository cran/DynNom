#' @title Publishing a dynamic nomogram
#'
#' @description
#' \code{DNbuilder} is a generic function that generates the R scripts and supporting files required to deploy a dynamic nomogram as a 'Shiny' application on a web server such as \url{https://connect.posit.cloud/}. Once deployed, the application can be accessed through a web browser without requiring a local installation of R. \code{DNbuilder} supports the same model types as \code{DynNom}.
#'
#'
#' @usage DNbuilder(model, data = NULL, clevel = 0.95, m.summary = c("raw", "formatted"),
#'                  covariate = c("slider", "numeric"), ptype = c("st", "1-st"),
#'                  DNtitle = NULL, DNxlab = NULL, DNylab = NULL, DNlimits = NULL,
#'                  KMtitle = NULL, KMxlab = NULL, KMylab = NULL)
#'
#' @inheritParams DynNom
#'
#' @return A new folder called \code{DynNomapp} is created in the current working directory, containing all the files required to deploy the dynamic nomogram as a 'Shiny' application.
#' The folder includes \code{ui.R}, \code{server.R}, \code{global.R}, \code{functions.R} and \code{app-data.RData}.
#' A user guide (\code{README.txt}) is also included with instructions for deploying the application.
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
#'
#' Chang W, Cheng J, Allaire J, Sievert C, Schloerke B, Aden-Buie G, Xie Y, Allen J, McPherson J, Dipert A, Borges B (2026).
#' shiny: Web Application Framework for R.
#' R package version 1.13.0
#' \doi{10.32614/CRAN.package.shiny}.
#'
#'
#' Harrell FE Jr (2017).
#' rms: Regression Modeling Strategies.
#' R package version 8.3-0.
#' \url{https://CRAN.R-project.org/package=rms}.
#'
#' @seealso
#' \code{\link{DynNom}}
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
#' DNbuilder(fit1)
#'
#' t.data <- datadist(swiss)
#' options(datadist = "t.data")
#' fit2 <- rms::ols(Fertility ~ Agriculture + Education + rcs(Catholic, 4), data = swiss)
#' DNbuilder(fit2, clevel = 0.9, m.summary = "formatted")
#'
#' # Generalised linear models (GLM)
#' fit3 <- glm(Survived ~ Age + Class + Sex,
#'   data = as.data.frame(Titanic), weights = Freq, binomial("probit")
#' )
#' DNbuilder(fit3, DNtitle = "Titanic", DNxlab = "Probability of survival")
#'
#' counts <- c(18, 17, 15, 20, 10, 20, 25, 13, 12)
#' outcome <- gl(3, 1, 9)
#' treatment <- gl(3, 3)
#' d <- datadist(treatment, outcome)
#' options(datadist = "d")
#' fit4 <- rms::Glm((2 * counts) ~ outcome + treatment,
#'   family = poisson(),
#'   data = data.frame(counts, outcome, treatment)
#' )
#' DNbuilder(fit4)
#'
#' # Cox proportional hazard models
#' fit5 <- survival::coxph(Surv(time, status) ~ age + strata(sex) + ph.ecog, data = lung)
#' DNbuilder(fit5)
#'
#' data.kidney <- kidney
#' data.kidney$sex <- as.factor(data.kidney$sex)
#' levels(data.kidney$sex) <- c("male", "female")
#' fit6 <- survival::coxph(Surv(time, status) ~ age + strata(sex) + disease, data.kidney)
#' DNbuilder(fit6, ptype = "1-st")
#'
#' fit7 <- rms::cph((Surv(time / 30, status)) ~ rcs(age, 4) * strat(trt) + diagtime +
#'   strat(prior) + lsp(karno, 60), data = veteran, x = TRUE, y = TRUE)
#' DNbuilder(fit7,
#'   DNxlab = "Survival probability",
#'   KMtitle = "Kaplan-Meier plot", KMxlab = "Time (Days)", KMylab = "Survival probability"
#' )
#'
#' # Generalised additive model (GAM)
#' fit8 <- mgcv::gam(Fertility ~ s(Agriculture) + Education + s(Catholic), data = swiss)
#' DNbuilder(fit8, DNlimits = c(0, 110), m.summary = "formatted")
#'
#' # Linear Mixed-effects model (LMM)
#' fit9 <- lme4::lmer(Reaction ~ Days + (Days | Subject), sleepstudy)
#' DNbuilder(fit9)
#' }
#'
#' @concept dynamic nomogram
#' @concept statistical model visualisation
#' @concept translational statistics
#' @concept shiny
#' @concept web application deployment
#'
#' @export
DNbuilder <- function(model, data = NULL, clevel = 0.95, m.summary = c("raw", "formatted"),
                      covariate = c("slider", "numeric"), ptype = c("st", "1-st"),
                      DNtitle = NULL, DNxlab = NULL, DNylab = NULL, DNlimits = NULL,
                      KMtitle = NULL, KMxlab = NULL, KMylab = NULL) {
  if (!inherits(model, c("lm", "coxph", "glm", "lmerMod"))) stop("This model is not supported by DynNom/DNbuilder")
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

  DNbuilder.core(
    model,
    spec_list, clevel, m.summary, covariate, ptype, DNtitle, DNxlab, DNylab, DNlimits,
    KMtitle, KMxlab, KMylab
  )
}
