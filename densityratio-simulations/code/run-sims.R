
library(densityratio)
library(dplyr)
library(synthpop)
library(purrr)
library(tidyr)
library(pbapply)

nsim <- 500

source("code/functions.R")

keep <- c(ls())
source("code/sim1a.R"); rm(list = setdiff(ls(), c(keep, "keep")))
source("code/sim1b.R"); rm(list = setdiff(ls(), c(keep, "keep")))
source("code/sim2.R"); rm(list = setdiff(ls(), c(keep, "keep")))
source("code/sim3.R"); rm(list = setdiff(ls(), c(keep, "keep")))
source("code/application.R"); rm(list = setdiff(ls(), c(keep, "keep")))
