#packages for the simulations and tumor analysis
library(FarmTest)
library(aod)
library(digest)
library(fs)
library(dplyr)
library(tidyr)
library(withr)

#plots and report
library(ggplot2)
library(scales)
library(knitr)
library(rmarkdown)

if (packageVersion("FarmTest") != "2.2.0") {
  stop("install FarmTest 2.2.0 from the packages folder")
}
