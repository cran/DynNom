get_data <- function(model, data = NULL) {
  UseMethod("get_data")
}

get_data.lmerMod <- function(model, data = NULL) {
  model_class <- base::class(model)


  model_formula <- stats::formula(model)
  formula_expanded <- reformulas::expandDoubleVerts(model_formula)

  fix_f <- reformulas::nobars(formula_expanded)
  has_response <- base::attr(terms(fix_f), "response") == 1
  resp_v <- if (has_response) base::all.vars(fix_f)[1] else character(0)
  fixed_v <- if (has_response) base::all.vars(fix_f)[-1] else all.vars(fix_f)

  r_bars <- reformulas::findbars(formula_expanded)
  rand_eff_v <- character(0)
  group_v <- character(0)
  if (length(r_bars) > 0) {
    rand_eff_v <- unique(unlist(lapply(r_bars, function(x) all.vars(x[[2]]))))
    group_v <- unique(unlist(lapply(r_bars, function(x) all.vars(x[[3]]))))
  }

  exclusive_group_v <- setdiff(group_v, union(fixed_v, rand_eff_v))
  fixed_rand_v <- union(fixed_v, rand_eff_v)
  fixed_rand_group_v <- union(union(fixed_v, rand_eff_v), group_v)


  response <- resp_v
  regressor <- c(exclusive_group_v, fixed_rand_v)
  group <- exclusive_group_v

  all_vars <- c(response, regressor) |> unique()

  all_vars <- lapply(all_vars, str2lang)

  df_call <- c(as.name("list"), all_vars) |> as.call()

  fenv <- environment(stats::terms(model)) %||% parent.frame()


  if (is.null(data)) {
    data <- lme4::getData(model)
  } else {
    data <- try(eval(data, fenv), silent = TRUE)
    if (inherits(data, "try-error")) stop("Provide a dataset containing all the variables in the model.")
  }


  raw_df <- try(as.data.frame(setNames(eval(df_call, data, fenv), all_vars), check.names = FALSE), silent = TRUE)
  if (inherits(raw_df, "try-error")) stop("Variables cannot be extracted. Rewrite the formula or provide the dataset.")


  valid_var_names <- try(get_pred(model, new_data = na.omit(raw_df)[1, ], clevel = 0.95, ptype = "st"), silent = TRUE)
  if (inherits(valid_var_names, "try-error")) stop("Variables cannot be extracted. Rewrite the formula or provide the dataset.")


  model_xlevels <- stats::.getXlevels(terms(model), stats::model.frame(model))

  if (length(model_xlevels) == 0) {
    xlevels <- NULL
  } else {
    xlevels_name <- sapply(names(model_xlevels), function(x) {
      extract_name(str2lang(x))
    }, USE.NAMES = FALSE)
    xlevels <- model_xlevels
    names(xlevels) <- xlevels_name
  }


  data_class <- sapply(raw_df, function(var) {
    var_calss <- base::class(var)[1]
    return(var_calss)
  })

  range <- get_range(model)


  attr(raw_df, "response") <- as.character(response)
  attr(raw_df, "regressor") <- as.character(regressor)
  attr(raw_df, "group") <- as.character(group)
  attr(raw_df, "model_class") <- model_class
  attr(raw_df, "range") <- range
  attr(raw_df, "data_classes") <- data_class
  attr(raw_df, "xlevels") <- xlevels


  return(raw_df)
}

get_data.rms <- function(model, data = NULL) {
  call_list <- as.list(stats::getCall(model))
  mformula <- formula(model)

  mterms <- try(model$terms %||% attr(model, "terms") %||% terms(formula(model)), silent = TRUE)
  if (inherits(mterms, "try-error")) stop("no terms component in the model")


  variables <- attr(mterms, "variables") |> as.list()
  variables <- variables[-c(1)]

  if (attr(mterms, "response") == 1) {
    response <- extract_name(variables[[1]])
    regressor <- sapply(variables[-1], extract_name) |> unique()
  } else {
    response <- ""
    regressor <- sapply(variables, extract_name) |> unique()
  }


  offset <- extract_name(call_list$offset %||% NULL)


  all_vars <- c(response, regressor, offset) |> unique()

  df_call <- c(as.name("list"), all_vars) |> as.call()
  fenv <- environment(mterms) %||% parent.frame()

  data <- call_list$data %||% data %||% NULL
  data <- try(eval(data, fenv), silent = TRUE)
  if (inherits(data, "try-error")) stop("Provide a dataset containing all the variables in the model.")


  raw_df <- try(as.data.frame(setNames(eval(df_call, data, fenv), all_vars), check.names = FALSE), silent = TRUE)
  if (inherits(raw_df, "try-error")) stop("Variables cannot be extracted. Rewrite the formula or provide the dataset.")


  valid_var_names <- try(get_pred(model, new_data = na.omit(raw_df)[1, ], clevel = 0.95, ptype = "st"), silent = TRUE)
  if (inherits(valid_var_names, "try-error")) stop("Variables cannot be extracted. Rewrite the formula or provide the dataset.")


  mf <- tryCatch(model.frame(model), error = function(e) NULL)
  if (is.null(mf) || !is.data.frame(mf)) mf <- tryCatch(rms::modelData(data = raw_df, formula = mformula), error = function(e) NULL)
  if (is.null(mf) || !is.data.frame(mf)) mf <- tryCatch(model.frame(mformula, data = raw_df), error = function(e) NULL)

  model_xlevels <- stats::.getXlevels(mterms, mf)

  if (length(model_xlevels) == 0) {
    xlevels <- NULL
  } else {
    xlevels_name <- sapply(names(model_xlevels), \(x){
      extract_name(str2lang(x))
    }, USE.NAMES = FALSE)
    xlevels <- model_xlevels
    names(xlevels) <- xlevels_name
  }

  data_class <- sapply(raw_df, function(var) {
    var_calss <- base::class(var)[1]
    return(var_calss)
  })

  range <- get_range(model)

  class <- base::class(model)


  # setting attributes
  attr(raw_df, "response") <- as.character(response)
  attr(raw_df, "regressor") <- as.character(regressor)
  attr(raw_df, "offset") <- as.character(offset)
  attr(raw_df, "xlevels") <- xlevels
  attr(raw_df, "model_class") <- class
  attr(raw_df, "data_classes") <- data_class
  attr(raw_df, "range") <- range

  return(raw_df)
}

get_data.default <- function(model, data = NULL) {
  call_list <- as.list(stats::getCall(model))


  mterms <- try(model$terms %||% attr(model, "terms") %||% terms(formula(model)), silent = TRUE)
  if (inherits(mterms, "try-error")) stop("no terms component in the model")


  variables <- attr(mterms, "variables") |> as.list()
  variables <- variables[-c(1)]

  if (attr(mterms, "response") == 1) {
    response <- extract_name(variables[[1]])
    regressor <- sapply(variables[-1], extract_name) |> unique()
  } else {
    response <- ""
    regressor <- sapply(variables, extract_name) |> unique()
  }


  offset <- extract_name(call_list$offset %||% NULL)


  all_vars <- c(response, regressor, offset) |> unique()

  df_call <- c(as.name("list"), all_vars) |> as.call()
  fenv <- environment(mterms) %||% parent.frame()

  data <- call_list$data %||% data %||% NULL
  data <- try(eval(data, fenv), silent = TRUE)
  if (inherits(data, "try-error")) stop("Provide a dataset containing all the variables in the model.")

  raw_df <- try(as.data.frame(setNames(eval(df_call, data, fenv), all_vars), check.names = FALSE), silent = TRUE)
  if (inherits(raw_df, "try-error")) stop("Variables cannot be extracted. Rewrite the formula or provide the dataset.")


  valid_var_names <- try(get_pred(model, new_data = na.omit(raw_df)[1, , drop = FALSE], clevel = 0.95, ptype = "st"), silent = TRUE)
  if (inherits(valid_var_names, "try-error")) stop("Variables cannot be extracted. Rewrite the formula or provide the dataset.")


  if (length(model$xlevels) == 0) {
    xlevels <- NULL
  } else {
    xlevels_name <- sapply(names(model$xlevels), function(x) {
      extract_name(str2lang(x))
    }, USE.NAMES = FALSE)
    xlevels <- model$xlevels
    names(xlevels) <- xlevels_name
  }

  data_class <- sapply(raw_df, function(var) {
    var_calss <- base::class(var)[1]
    return(var_calss)
  })

  range <- get_range(model)
  class <- base::class(model)

  # setting attributes
  attr(raw_df, "response") <- as.character(response)
  attr(raw_df, "regressor") <- as.character(regressor)
  attr(raw_df, "offset") <- as.character(offset)
  attr(raw_df, "xlevels") <- xlevels
  attr(raw_df, "model_class") <- class
  attr(raw_df, "data_classes") <- data_class
  attr(raw_df, "range") <- range

  return(raw_df)
}
