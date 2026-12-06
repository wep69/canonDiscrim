# 08D: opt-in workbench; legacy launch_cda_app is unchanged.
#' Build or launch the integrated Shiny workbench
#' @param run Launch the app if TRUE, otherwise return the Shiny app object.
#' @param launch.browser Passed to shiny::runApp.
#' @details Requires shiny and plotly. Local CSV upload or Iris demonstration, explicit descriptive fit, contributions, bootstrap intervals, matrix plots and nested predictive validation. CSV and feature limits protect interactive resources. Bootstrap is independent-row stratified only; use experimental design APIs for dependent data. Controls are captured at fitting; changed data invalidate results. No automatic browser launch unless requested. Legacy launch_cda_app is unchanged.
#' @return A shiny.appobj when run is FALSE; otherwise runApp result.
#' @export
#' @examples
#' # Case cda_workbench-01: Construct a nonblocking Shiny application object
#' if (requireNamespace("shiny",quietly=TRUE) && requireNamespace("plotly",quietly=TRUE)) {
#'   app <- cda_workbench(run=FALSE)
#'   class(app)
#' }
#'
#' # Case cda_workbench-02: Launch default browser for interactive CSV analysis
#' \dontrun{
#' cda_workbench(run=TRUE)
#' }
#'
#' # Case cda_workbench-03: Launch server without automatically opening a browser
#' \dontrun{
#' cda_workbench(run=TRUE,launch.browser=FALSE)
#' }
cda_workbench <- function(run=FALSE,launch.browser=TRUE) {
  .stop_if_missing_pkg("shiny","workbench"); .stop_if_missing_pkg("plotly","workbench")
  if(!is.logical(run)||length(run)!=1L||is.na(run)) stop("run must be TRUE or FALSE.",call.=FALSE)
  families<-c("coefficients","structure","potency","drc","singh","loss","shapley","dominance","commonality","subspace")
  ui<-shiny::fluidPage(shiny::titlePanel("canonDiscrim scientific workbench"),
    shiny::sidebarLayout(shiny::sidebarPanel(
      shiny::fileInput("file","Optional CSV (header, comma-separated)"),shiny::helpText("Default: iris. Complete finite numeric responses only. Local session; no external upload by the app."),
      shiny::selectInput("group","Group",choices="Species"),shiny::selectInput("variables","Responses",choices=names(datasets::iris)[1:4],selected=names(datasets::iris)[1:4],multiple=TRUE),
      shiny::selectInput("units","Independent unit ID for predictive validation",choices=c("Independent rows"="")),
      shiny::selectInput("method","Descriptive geometry",choices=c("classical","ridge","shrinkage")),shiny::numericInput("lambda","Regularization",.1,min=.001,max=.99),
      shiny::actionButton("fit","Fit descriptive CDA"),shiny::hr(),
      shiny::selectInput("family","Contribution family",choices=families,selected="drc"),shiny::numericInput("B","Bootstrap draws",499,min=199,max=999,step=100),shiny::numericInput("seed","Seed",1234,min=0,max=2147483647),
      shiny::checkboxInput("independent","I confirm independent observations within groups for bootstrap",FALSE),shiny::actionButton("boot","Run bootstrap"),shiny::actionButton("validate","Run nested predictive validation"),
      shiny::helpText("Bootstrap assumes independent rows within groups. Do not use for complex experimental designs. Predictive comparison does not establish variable importance.")),
      shiny::mainPanel(shiny::verbatimTextOutput("status"),shiny::tabsetPanel(
        shiny::tabPanel("Dimensions",shiny::tableOutput("dimensions"),plotly::plotlyOutput("geometry")),
        shiny::tabPanel("Contributions",shiny::selectInput("column","Estimand",choices=NULL),plotly::plotlyOutput("importance"),shiny::downloadButton("point_csv","Download contributions"),shiny::tableOutput("point_table")),
        shiny::tabPanel("Bootstrap",shiny::helpText("Pointwise intervals; coverage is not certified. Invalid or insufficient draws are withheld."),shiny::plotOutput("forest"),shiny::downloadButton("boot_csv","Download intervals"),shiny::tableOutput("boot_table")),
        shiny::tabPanel("H/E/T",shiny::plotOutput("matrices")),
        shiny::tabPanel("Prediction",shiny::helpText("Outer-fold predictions only. Nested selection within each training fold. Metrics withheld if any outer prediction is missing."),shiny::tableOutput("prediction"),shiny::tableOutput("choices"),shiny::downloadButton("prediction_csv","Download metrics"))))))
  server<-function(input,output,session) {
    data0<-shiny::reactive({if(is.null(input$file)) return(datasets::iris); if(input$file$size>5e6) stop("CSV exceeds 5 MB workbench limit."); z<-utils::read.csv(input$file$datapath,check.names=FALSE,stringsAsFactors=FALSE); if(anyDuplicated(names(z))||any(!nzchar(names(z)))||nrow(z)>5000L||ncol(z)>100L) stop("Use unique column names, up to 5000 rows and 100 columns."); z})
    fitted<-shiny::reactiveVal(NULL); boot<-shiny::reactiveVal(NULL); pred<-shiny::reactiveVal(NULL); msg<-shiny::reactiveVal("Choose responses and fit. Changes to input data invalidate previous results.")
    fail<-function(e) {msg(conditionMessage(e)); shiny::showNotification(conditionMessage(e),type="error"); NULL}
    shiny::observeEvent(input$file,{fitted(NULL);boot(NULL);pred(NULL); z<-tryCatch(data0(),error=fail); if(is.null(z)) return(); shiny::updateSelectInput(session,"group",choices=names(z),selected=if("Species"%in%names(z)) "Species" else names(z)[1]); shiny::updateSelectInput(session,"units",choices=c("Independent rows"="",stats::setNames(names(z),names(z))),selected=""); shiny::updateSelectInput(session,"variables",choices=names(z)[vapply(z,is.numeric,logical(1))],selected=names(z)[vapply(z,is.numeric,logical(1))])},ignoreNULL=FALSE)
    shiny::observeEvent(input$fit,{fitted(NULL);boot(NULL);pred(NULL); a<-tryCatch({z<-data0(); if(!length(input$variables)||input$group%in%input$variables||nzchar(input$units)&&input$units%in%c(input$variables,input$group)) stop("Select distinct group, unit and numeric response columns."); if(!all(vapply(z[input$variables],is.numeric,logical(1)))) stop("Responses must be numeric."); X<-as.matrix(z[input$variables]); d<-.pred_data(X,z[[input$group]]); if(ncol(X)>30L) stop("Workbench descriptive fits limited to 30 responses."); f<-cda(y=X,group=d$g,method=input$method,lambda=if(input$method=="classical") NULL else input$lambda); list(fit=f,X=X,g=d$g,units=if(nzchar(input$units)) z[[input$units]] else NULL)},error=fail); if(!is.null(a)) {fitted(a);msg("Descriptive fit ready. Results refer to the last explicit fit, not unsaved control changes.")}})
    point<-shiny::reactive({a<-fitted(); shiny::req(a); if(input$family%in%c("shapley","dominance","commonality")&&ncol(a$X)>10L) shiny::validate(shiny::need(FALSE,"Exact coalition methods limited to 10 responses in workbench.")); cda_importance(a$fit,methods=input$family,max_exact=10L)})
    shiny::observeEvent(point(),{d<-cda_graphics_catalog(point()); shiny::updateSelectInput(session,"column",choices=stats::setNames(d$column_id,paste(d$method_id,d$metric_id,d$scope,d$dimension,d$unit,sep=" | ")),selected=d$column_id[1])})
    shiny::observeEvent(input$family,boot(NULL),ignoreInit=TRUE)
    shiny::observeEvent(input$boot,{boot(NULL);a<-fitted();shiny::req(a);b<-tryCatch({if(!isTRUE(input$independent)) stop("Confirm independent observations before bootstrap."); if(!is.null(a$units)) stop("Independent-row bootstrap disabled when unit IDs are supplied; use the experimental-design API."); if(input$family%in%c("shapley","dominance","commonality")&&ncol(a$X)>6L) stop("Bootstrap coalition methods limited to six responses in workbench."); .pred_scalar(input$B,199,999,"bootstrap draws",TRUE); shiny::withProgress(message="Bootstrap refits",value=0,{r<-cda_bootstrap(a$fit,R=input$B,seed=input$seed);shiny::incProgress(.5);cda_bootstrap_importance(r,methods=input$family,max_exact=6L)})},error=fail);if(!is.null(b)){boot(b);msg("Bootstrap completed; inspect valid counts and withheld intervals.")}})
    shiny::observeEvent(input$validate,{pred(NULL);a<-fitted();shiny::req(a);r<-tryCatch(shiny::withProgress(message="Nested validation",value=0,cda_nested_validate(a$X,a$g,units=a$units,seed=input$seed)),error=fail);if(!is.null(r)){pred(r);msg("Nested validation completed on the saved data and unit IDs.")}})
    output$status<-shiny::renderText(msg());output$dimensions<-shiny::renderTable({a<-fitted();shiny::req(a);cda_dimensions(a$fit)})
    output$geometry<-plotly::renderPlotly({a<-fitted();shiny::req(a);d<-ncol(a$fit$canonical$scores); if(d>=2L){p<-cda_plot_triplot(cda_score_geometry(a$fit,dims=seq_len(min(3L,d))));if(inherits(p,"ggplot")) plotly::ggplotly(p) else p} else {z<-data.frame(score=a$fit$canonical$scores[,1],group=a$g);plotly::ggplotly(ggplot2::ggplot(z,ggplot2::aes(x=score,y=group,colour=group))+ggplot2::geom_point())}})
    output$importance<-plotly::renderPlotly({d<-point();k<-as.integer(input$column);shiny::req(length(k)==1L,k%in%cda_graphics_catalog(d)$column_id);cda_plot_interactive_importance(d,columns=k)})
    output$point_table<-shiny::renderTable(point());output$matrices<-shiny::renderPlot({a<-fitted();shiny::req(a);print(cda_matrix_plot(a$fit,geometry="fitted"))})
    output$forest<-shiny::renderPlot({b<-boot();shiny::req(b);print(cda_plot_bootstrap_importance(b,columns=utils::head(cda_graphics_catalog(b)$column_id,6L)))})
    intervals<-shiny::reactive({b<-boot();shiny::req(b);cda_bootstrap_intervals(b)})
    output$boot_table<-shiny::renderTable(intervals());output$prediction<-shiny::renderTable({p<-pred();shiny::req(p);p$summary});output$choices<-shiny::renderTable({p<-pred();shiny::req(p);p$choices})
    output$point_csv<-shiny::downloadHandler(filename=function() "contributions.csv",content=function(file) utils::write.csv(point(),file,row.names=FALSE))
    output$boot_csv<-shiny::downloadHandler(filename=function() "bootstrap_intervals.csv",content=function(file) utils::write.csv(intervals(),file,row.names=FALSE))
    output$prediction_csv<-shiny::downloadHandler(filename=function() "nested_metrics.csv",content=function(file){p<-pred();shiny::req(p);utils::write.csv(p$summary,file,row.names=FALSE)})
  }
  app<-shiny::shinyApp(ui,server);if(run) shiny::runApp(app,launch.browser=launch.browser) else app
}
