get_var_spec <- function(data) {
  stopifnot(is.data.frame(data))
  response <- attr(data, "response")
  regressor <- attr(data, "regressor")
  group <- attr(data, "group")
  offset <- attr(data, "offset")
  xlevels <- attr(data, "xlevels")
  xlevels_name <- names(xlevels)
  model_class <- attr(data, "model_class")
  family <- attr(data, "family")
  covariates <- c(regressor, offset)
  data_class <- attr(data, "data_classes")
  range <- attr(data, "range")

  if (is.null(covariates)) covariates <- names(data)


  specs <- lapply(covariates, function(x) {
    # numeric group id
    if (is.numeric(data[[x]]) && (x %in% group)) {
      choices <- unique(stats::na.omit(data[[x]]))
      return(list(
        type = "categorical",
        choices = choices,
        default = choices[1]
      ))
    }
    # all the factor variables defined in the formula
    if (x %in% xlevels_name) {
      choices <- unique(stats::na.omit(data[[x]]))
      names(choices) <- xlevels[[x]]
      return(list(
        type = "categorical",
        choices = choices,
        default = choices[1]
      ))
    }
    # Numeric variables but not defined as factor
    if (is.numeric(data[[x]]) && !(x %in% xlevels_name)) {
      return(list(
        type = "numeric",
        min = min(data[[x]], na.rm = TRUE) |> round(2),
        max = max(data[[x]], na.rm = TRUE) |> round(2),
        default = stats::median(data[[x]], na.rm = TRUE) |> round(2)
      ))
    }
    # Factors but not defined as factor (ever used?)
    if (is.factor(data[[x]]) && !(x %in% xlevels_name)) {
      return(list(
        type = "categorical",
        choices = levels(data[[x]]),
        default = levels(data[[x]])[1]
      ))
    }
    # Character variables but not defined as a factor
    if (is.character(data[[x]]) && !(x %in% xlevels_name)) {
      choices <- unique(stats::na.omit(data[[x]]))
      return(list(
        type = "categorical",
        choices = choices,
        default = choices[1]
      ))
    }
    # Logical variables
    if (is.logical(data[[x]])) {
      return(list(
        type = "categorical",
        choices = c(TRUE, FALSE),
        default = TRUE
      ))
    }
    # Fallback
    list(
      type = class(data[[x]])[1]
    )
  })

  names(specs) <- covariates

  specs <- mapply(function(x, y) {
    return(c(name = x, y))
  }, names(specs), specs, SIMPLIFY = FALSE)

  if (any(model_class %in% c("coxph"))) {
    surv_var <- data[[response[[1]]]]
    survival_time_range <- c(min(surv_var, na.rm = TRUE), max(surv_var, na.rm = TRUE))
    survival_time_median <- mean(surv_var, na.rm = TRUE)
    survival_time <- list(
      survival_time_range = survival_time_range,
      survival_time_median = survival_time_median
    )
    attr(specs, "survival_time") <- survival_time
  }


  attr(specs, "response") <- response
  attr(specs, "regressor") <- regressor
  attr(specs, "group") <- group
  attr(specs, "offset") <- offset
  attr(specs, "range") <- range
  attr(specs, "model_class") <- model_class
  attr(specs, "data_classes") <- data_class

  return(specs)
}

make_input_panel <- function(spec_list, DNlimits, covariate = c("slider", "numeric"), prefix_input_id = "var_") {
  stopifnot(is.list(spec_list))
  covariate <- match.arg(covariate)
  model_class <- attr(spec_list, "model_class")
  response_var <- attr(spec_list, "response")
  range <- attr(spec_list, "range")
  group <- attr(spec_list, "group")

  input_control <- lapply(spec_list, function(lt) {
    if (lt$type == "numeric" && covariate == "numeric") {
      return(shiny::numericInput(
        inputId = paste0(prefix_input_id, lt$name),
        label = paste(lt$name),
        value = as.numeric(lt$default),
        min = as.numeric(lt$min),
        max = as.numeric(lt$max)
      ))
    }

    if (lt$type == "numeric" && covariate == "slider") {
      return(shiny::sliderInput(
        inputId = paste0(prefix_input_id, lt$name),
        label = paste(lt$name),
        value = as.numeric(lt$default),
        min = as.numeric(lt$min),
        max = as.numeric(lt$max)
      ))
    }

    if (lt$type == "categorical" && !(lt$name %in% group)) {
      return(shiny::selectInput(
        inputId = paste0(prefix_input_id, lt$name),
        label = paste(lt$name),
        choices = lt$choices,
        selected = as.character(lt$default)
      ))
    }

    if (lt$type == "categorical" && (lt$name %in% group)) {
      gr_choices <- c(NA, lt$choices)
      names(gr_choices) <- c("New level", lt$choices)

      return(shiny::selectInput(
        inputId = paste0(prefix_input_id, lt$name),
        label = paste(lt$name),
        choices = gr_choices,
        selected = gr_choices[1]
      ))
    }
  })

  if (any(model_class %in% c("coxph"))) {
    survival_time_range <- attr(spec_list, "survival_time")$survival_time_range
    survival_time_median <- attr(spec_list, "survival_time")$survival_time_median

    if (covariate == "slider") {
      surv_ui <- list(
        br(), shiny::checkboxInput("times", "Predicted Survival at this Follow Up:"),
        shiny::conditionalPanel(
          condition = "input.times == true",
          shiny::sliderInput(paste0(prefix_input_id, response_var[1]), paste(response_var[1]), min = 0, max = survival_time_range[2], value = survival_time_median)
        ),
        shiny::checkboxInput("alpha", "Alpha blending (transparency)", value = TRUE)
      )
    } else {
      surv_ui <- list(
        br(), shiny::checkboxInput("times", "Predicted Survival at this Follow Up:"),
        shiny::conditionalPanel(
          condition = "input.times == true",
          shiny::numericInput(paste0(prefix_input_id, response_var[1]), paste(response_var[1]), min = 0, max = survival_time_range[2], value = survival_time_median)
        ),
        shiny::checkboxInput("alpha", "Alpha blending (transparency)", value = TRUE)
      )
    }
    input_control <- shiny::tagList(input_control, surv_ui)
  }


  if (is.null(DNlimits) && !any(model_class %in% c("coxph", "cph"))) {
    setlim <- list(
      shiny::checkboxInput("limits", "Set x-axis ranges"),
      shiny::conditionalPanel(
        condition = "input.limits == true",
        shiny::numericInput("lxlim", "x-axis lower", zapsmall(range[1], digits = 2)),
        shiny::numericInput("uxlim", "x-axis upper", zapsmall(range[2], digits = 2))
      )
    )
    input_control <- shiny::tagList(input_control, setlim)
  }

  return(input_control)
}

get_input_data <- function(spec_list, prefix_input_id = "var_", input) {
  response_var <- attr(spec_list, "response")
  model_class <- attr(spec_list, "model_class")

  all_vars <- if (any(model_class %in% "coxph")) c(response_var[[1]], names(spec_list)) else names(spec_list)
  data_classes <- attr(spec_list, "data_classes")[all_vars]
  new_row <- data.frame(
    lapply(all_vars, function(p) {
      val <- input[[paste0(prefix_input_id, p)]]
      if (!is.numeric(val) && (data_classes[[p]] == "numeric")) val <- as.numeric(val)
      return(val)
    }),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  colnames(new_row) <- all_vars


  return(new_row)
}

gen_pred_plotly <- function(pred_data, limits, clevel, DNxlab, DNylab) {
  if (nrow(pred_data) == 0) {
    return(NULL)
  }

  ylimits <- c(0 - 0.5, 10 + 0.5)
  xlimits <- limits
  colour_vec <- c("#0E0000", "#0066CC", "#E41A1C", "#54A552", "#FF8000", "#BA55D3", "#006400", "#994C00", "#F781BF", "#00BFFF", "#A9A9A9")


  pred_data$whole_row_tooltip <- apply(pred_data, 1, function(row) {
    paste0("<b>", names(row), ":</b> ", row, collapse = "<br>")
  })

  pred_data$row_index <- seq_len(nrow(pred_data))
  pred_data$col_vec <- rep_len(colour_vec, length.out = nrow(pred_data))

  plot_dat <- pred_data


  if (nrow(pred_data) > 11) {
    plot_dat <- pred_data[-c(1:(nrow(pred_data) - 11)), ]
    ylimits <- c(nrow(pred_data) - 11.5, nrow(pred_data) - 0.5)
  }

  row_index <- plot_dat$row_index
  Prediction <- plot_dat$Prediction
  whole_row_tooltip <- plot_dat$whole_row_tooltip
  Upper.bound <- plot_dat$Upper.bound
  Lower.bound <- plot_dat$Lower.bound
  col_vec <- plot_dat$col_vec

  p <- ggplot2::ggplot(, aes(y = I(row_index - 1), x = Prediction, text = whole_row_tooltip)) +
    ggplot2::geom_errorbar(aes(xmax = Upper.bound, xmin = Lower.bound), linewidth = 1.45, width = 0.4, colour = col_vec) +
    ggplot2::geom_point(size = 2, color = col_vec, shape = 15) +
    ggplot2::ylim(ylimits[1], ylimits[2]) +
    ggplot2::coord_cartesian(xlim = xlimits) +
    ggplot2::labs(
      title = paste(clevel * 100, "% ", "Confidence Interval", sep = ""),
      x = DNxlab,
      y = DNylab
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.y = element_blank(), text = element_text(face = "bold", size = 10))

  gp <- plotly::ggplotly(p, tooltip = c("text"))
  gp$elementId <- NULL
  return(gp)
}

gen_pred_KMplot <- function(pred_surv_data, ptype, alpha, KMtitle, KMxlab, KMylab) {
  if (is.null(pred_surv_data)) {
    return(NULL)
  }

  combined_df <- pred_surv_data

  colour_vec <- c("#0E0000", "#0066CC", "#E41A1C", "#54A552", "#FF8000", "#BA55D3", "#006400", "#994C00", "#F781BF", "#00BFFF", "#A9A9A9")

  time <- combined_df$time
  surv <- combined_df$surv
  event <- combined_df$event
  n.risk <- combined_df$n.risk
  index <- combined_df$index

  if (alpha) {
    if (ptype == "st") {
      pl <- ggplot2::ggplot() +
        ggplot2::geom_step(aes(x = time, y = surv, alpha = n.risk, group = index), colour = colour_vec[index])
    } else {
      pl <- ggplot2::ggplot() +
        ggplot2::geom_step(aes(x = time, y = event, alpha = n.risk, group = index), colour = colour_vec[index])
    }
  } else {
    if (ptype == "st") {
      pl <- ggplot2::ggplot() +
        ggplot2::geom_step(aes(x = time, y = surv, group = index), colour = colour_vec[index])
    } else {
      pl <- ggplot2::ggplot() +
        ggplot2::geom_step(aes(x = time, y = event, group = index), colour = colour_vec[index])
    }
  }


  pl <- pl + ggplot2::ylim(0, 1) + ggplot2::xlim(0, max(time) * 1.05) +
    ggplot2::labs(title = KMtitle, x = KMxlab, y = KMylab) + ggplot2::theme_bw() +
    ggplot2::theme(
      text = element_text(face = "bold", size = 12), legend.position = "none",
      plot.title = element_text(hjust = .5)
    )
  print(pl)
}

get_xlab_response <- function(model) {
  Terms <- terms(formula(getCall(model)))
  response_name <- attr(Terms, "variables") |> _[[2]]

  if (is.symbol(response_name)) {
    return(deparse(response_name))
  }

  if (is.call(response_name)) {
    if (identical(response_name[[1]], str2lang("Surv"))) {
      return(deparse(response_name[[2]]))
    } else {
      return(deparse(response_name))
    }
  }

  return("Response")
}

extract_name <- function(expr) {
  if (is.symbol(expr)) {
    return(expr)
  }

  if (is.character(expr)) {
    return(as.symbol(expr))
  }

  if (is.call(expr)) {
    if (identical(expr[[1]], quote(`get`))) {
      return(as.symbol(eval(expr[[2]])))
    }
    if (identical(expr[[1]], quote(`mget`))) {
      return(as.symbol(eval(expr[[2]])))
    }
    if (identical(expr[[1]], quote(`$`))) {
      return(as.symbol(expr[[3]]))
    }
    if (identical(expr[[1]], quote(`[[`))) {
      if (is.character(expr[[3]])) {
        return(as.symbol(as.symbol(expr[[3]])))
      }
      if (is.symbol(expr[[3]]) || is.call(expr[[3]])) {
        return(as.symbol(eval(expr[[3]])))
      }
    }
    return(sapply(all.vars(expr), as.symbol, USE.NAMES = FALSE))
  }

  NULL
}
