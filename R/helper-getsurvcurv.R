get_pred_surv_curv <- function(model, new_data) {
  UseMethod("get_pred_surv_curv")
}

get_pred_surv_curv.coxph <- function(model, new_data) {
  survfit_obj <- survival::survfit(model, newdata = new_data)
  data_out <- data.frame(time = survfit_obj[["time"]], n.risk = survfit_obj[["n.risk"]], surv = survfit_obj[["surv"]], event = I(1 - survfit_obj[["surv"]]))
  return(data_out)
}

get_pred_surv_curv.cph <- function(model, new_data) {
  survfit_obj <- rms::survest(model, newdata = new_data)
  data_out <- data.frame(time = survfit_obj[["time"]], n.risk = survfit_obj[["n.risk"]], surv = survfit_obj[["surv"]], event = I(1 - survfit_obj[["surv"]]))
  return(data_out)
}
