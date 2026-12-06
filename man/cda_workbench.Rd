\name{cda_workbench}
\alias{cda_workbench}
\title{Build or launch the integrated Shiny workbench}
\usage{cda_workbench(run=FALSE,launch.browser=TRUE)}
\arguments{
\item{run}{Launch the app if TRUE, otherwise return the Shiny app object.}
\item{launch.browser}{Passed to shiny::runApp.}
}
\description{Build or launch the integrated Shiny workbench.}
\details{Requires shiny and plotly. Local CSV upload or Iris demonstration, explicit descriptive fit, contributions, bootstrap intervals, matrix plots and nested predictive validation. CSV and feature limits protect interactive resources. Bootstrap is independent-row stratified only; use experimental design APIs for dependent data. Controls are captured at fitting; changed data invalidate results. No automatic browser launch unless requested. Legacy launch_cda_app is unchanged.}
\value{A shiny.appobj when run is FALSE; otherwise runApp result.}
\examples{
# Case cda_workbench-01: Construct a nonblocking Shiny application object
if (requireNamespace("shiny",quietly=TRUE) && requireNamespace("plotly",quietly=TRUE)) {
  app <- cda_workbench(run=FALSE)
  class(app)
}

# Case cda_workbench-02: Launch default browser for interactive CSV analysis
\dontrun{
cda_workbench(run=TRUE)
}

# Case cda_workbench-03: Launch server without automatically opening a browser
\dontrun{
cda_workbench(run=TRUE,launch.browser=FALSE)
}
}
