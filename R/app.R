#' Launch the canonDiscrim teaching/professional Shiny app
#'
#' @description
#' Launches an optional Shiny interface with canonical-space, chi-square confidence
#' circle/grouping, diagnostics, and linked observation-profile views. Clicking an
#' observation in the interactive canonical map updates the standardized profile of
#' its original quantitative variables.
#'
#' @param fit Optional pre-fitted `cda_fit`. When `NULL`, the iris demonstration is used.
#' @param launch.browser Passed to `shiny::runApp()`.
#' @return No return value; launches an application.
#' @export
#' @examples
#' # Case launch_cda_app-01: Launch the built-in demonstration
#' \dontrun{
#' launch_cda_app()
#' }
#'
#' # Case launch_cda_app-02: Launch with a user-supplied classical fit
#' \dontrun{
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' launch_cda_app(fit=f)
#' }
#'
#' # Case launch_cda_app-03: Launch simulated treatment data without opening browser automatically
#' \dontrun{
#' d <- cda_example_data("agro")
#' a <- cda(treatment ~ .,data=d)
#' launch_cda_app(fit=a,launch.browser=FALSE)
#' }
launch_cda_app <- function(fit=NULL, launch.browser=TRUE) {
  .stop_if_missing_pkg("shiny","interactive application")
  .stop_if_missing_pkg("plotly","interactive linked canonical application")
  if (is.null(fit)) {
    fit <- cda(Species~Sepal.Length+Sepal.Width+Petal.Length+Petal.Width,
               data=datasets::iris)
    demo_note <- "Built-in iris demonstration."
  } else {
    if (!inherits(fit,"cda_fit")) stop("'fit' must be a cda_fit object.", call.=FALSE)
    demo_note <- "User-supplied cda_fit object."
  }
  fit0 <- fit
  Xscaled <- scale(fit0$X)
  app <- shiny::shinyApp(
    ui=shiny::fluidPage(
      shiny::titlePanel("canonDiscrim"),
      shiny::sidebarLayout(
        shiny::sidebarPanel(
          shiny::selectInput("level","Confidence level",choices=c("90%"=.90,"95%"=.95,"99%"=.99),selected=.95),
          shiny::checkboxInput("groups","Show confidence-circle overlap groups",TRUE),
          shiny::helpText(demo_note),
          shiny::helpText("Click an observation in Canonical Space to inspect its standardized original-variable profile.")),
        shiny::mainPanel(shiny::tabsetPanel(
          shiny::tabPanel("Canonical Space",plotly::plotlyOutput("canonical")),
          shiny::tabPanel("Selected Profile",shiny::plotOutput("profile"),shiny::verbatimTextOutput("selected_info")),
          shiny::tabPanel("Circle Groups",shiny::tableOutput("circle_groups")),
          shiny::tabPanel("Dimensions",shiny::tableOutput("dimensions")),
          shiny::tabPanel("Diagnostics",shiny::verbatimTextOutput("diagnostics")))))
    ),
    server=function(input,output,session) {
      fitr <- shiny::reactive(fit0)
      output$canonical <- plotly::renderPlotly(
        plot_interactive(fitr(), confidence="chi-square", confidence_level=as.numeric(input$level),
                         show_groups=input$groups, source="canonical"))
      selected_row <- shiny::reactive({
        ed <- plotly::event_data("plotly_click", source="canonical")
        if (is.null(ed) || is.null(ed$key)) return(1L)
        z <- suppressWarnings(as.integer(ed$key[[1L]]))
        if (!is.finite(z) || z < 1L || z > nrow(fitr()$X)) 1L else z
      })
      output$profile <- shiny::renderPlot({
        i <- selected_row()
        d <- data.frame(variable=colnames(fitr()$X), z=as.numeric(Xscaled[i,]))
        ggplot2::ggplot(d,ggplot2::aes(x=stats::reorder(variable,z),y=z)) +
          ggplot2::geom_hline(yintercept=0,linewidth=.35) +
          ggplot2::geom_col() + ggplot2::coord_flip() +
          ggplot2::labs(x=NULL,y="Standardized value",title=paste("Observation",i,"profile")) +
          ggplot2::theme_minimal()
      })
      output$selected_info <- shiny::renderPrint({
        i <- selected_row(); list(row=i, group=as.character(fitr()$group[i]), values=fitr()$X[i,])
      })
      output$circle_groups <- shiny::renderTable(cda_confidence_groups(fitr(),level=as.numeric(input$level))$membership)
      output$dimensions <- shiny::renderTable(cda_dimensions(fitr()))
      output$diagnostics <- shiny::renderPrint(cda_diagnose(fitr()))
    })
  shiny::runApp(app,launch.browser=launch.browser)
}
