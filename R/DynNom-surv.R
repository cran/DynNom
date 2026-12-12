DynNom.surv <- function(
  model,
  spec_list, clevel, m.summary, covariate, ptype, DNtitle, DNxlab, DNylab, DNlimits,
  KMtitle, KMxlab, KMylab
) {
  ui <- bootstrapPage(fluidPage(
    titlePanel(DNtitle),
    sidebarLayout(
      sidebarPanel(
        uiOutput("all_vars_ui"),
        actionButton("predict", "Predict"),
        br(),
        br(),
        helpText("Press Quit to exit the application"),
        actionButton("quit", "Quit"),
        br(),
        br(),
        tags$small(
          HTML(
            'Reference:<br>

            Jalali A, Alvarez-Iglesias A, Roshan D, Newell J (2019).
            <i>Visualising statistical models using dynamic nomograms.<i>
               PLOS ONE, 14(11): e0225253.
              <br>
                  <a href="https://doi.org/10.1371/journal.pone.0225253" target="_blank">
    https://doi.org/10.1371/journal.pone.0225253
    </a>'
          )
        )
      ),
      mainPanel(
        tabsetPanel(
          tabPanel("Survival plot", plotOutput("km_plot")),
          tabPanel("Predicted Survival", plotlyOutput("pred_plot")),
          tabPanel("Numerical Summary", tableOutput("pred_table")),
          tabPanel("Model Summary", verbatimTextOutput("summary"))
        )
      )
    )
  ))

  server <- function(input, output, session) {
    # quit button
    observe({
      if (input$quit == 1) {
        stopApp()
      }
    })


    # interactive setting limits
    limits <- reactive({
      if (!is.null(DNlimits)) {
        DNlimits
      } else if (is.null(input$limits)) {
        get_range(model)
      } else {
        if (input$limits) {
          c(input$lxlim, input$uxlim)
        } else {
          attr(spec_list, "range")
        }
      }
    })


    # creating input panel for next prediction
    output$all_vars_ui <- renderUI(make_input_panel(spec_list, DNlimits, covariate = covariate, prefix_input_id = "var_"))

    # creating empty data frame to store all the prediction
    history_log <- reactiveValues(data = data.frame())

    # Capturing current user input data for prediction
    new_data <- eventReactive(input$predict, get_input_data(spec_list, prefix_input_id = "var_", input))


    # Prediction for the current user input data
    augmented_data <- eventReactive(
      input$predict,
      tryCatch(
        {
          get_pred(model = model, new_data = new_data(), clevel = clevel, ptype = ptype)
        },
        error = function(e) {
          showNotification(paste("Error in prediction:", e$message), type = "error")
          later(function() {
            stopApp()
          })
        }
      )
    )

    # adding the current prediction with the previous one
    observeEvent(augmented_data(), history_log$data <- rbind(history_log$data, augmented_data()))


    # output prediction table
    output$pred_table <- renderTable(history_log$data, digits = 4)

    # output prediction plot
    output$pred_plot <- renderPlotly(gen_pred_plotly(
      pred_data = history_log$data, limits = limits(),
      clevel = clevel, DNxlab = DNxlab, DNylab = DNylab
    ))

    # genrating model summary
    output$summary <- renderPrint(get_summary(model))

    ## Survival part

    survival_log <- reactiveValues(list = NULL)
    augmented_list <- eventReactive(input$predict, get_pred_surv_curv(model = model, new_data = new_data()))
    observeEvent(augmented_list(), {
      survival_log$list <- c(survival_log$list, list(augmented_list()))
    })

    survival_df <- reactive({
      do.call(
        rbind,
        Map(cbind, index = seq_along(survival_log$list), survival_log$list)
      )
    })


    output$km_plot <- renderPlot(gen_pred_KMplot(
      pred_surv_data = survival_df(), ptype = ptype, alpha = input$alpha,
      KMtitle = KMtitle, KMxlab = KMxlab, KMylab = KMylab
    ))
  }
  runApp(list(ui = ui, server = server))
}
