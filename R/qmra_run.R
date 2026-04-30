# packages
library(terra)
library(dplyr)
library(EnvStats)
library(matrixStats)
library(rockchalk)

# wd
working_dir <- "your wd"
output_directory <- "your out folder"

setwd(working_dir)

# Load Rasters
# Upload concentration raster
# assumming you have generated dummy concentrations/dummy

conc.list <- mapply(
  rast,
  list.files("./dummy", pattern = "dummy_concentration_*.", full.names = TRUE)
)

conc.list <- lapply(conc.list, "*", 1000) # i dont know why this is here?

## upload treatment raster

treatment.ras <- rast(list.files("./dummy", pattern = "dummy_treatment_*.", full.names = TRUE))

## Daily volume parameters
exposure.groups <- list(
  list(
    name = 'drinking',
    route = 'drinking',
    type = 'poisson',
    lambda = 3.49,
    glass = 250,
    frequency = 365 # every day
  ),
  list(
    name = 'swimming',
    route = 'swimming',
    type = 'triangular',
    min = 20, mode = 35, max = 50, # mL per swim event
    frequency = list(dist = "nbinom", size = 0.4, prob = 0.11) # frequency distribution
  ),
  list(
    name = 'flooding',
    route = 'flooding',
    type = 'triangular',
    min = 10, mode = 100, max = 300, # mL per event
    frequency = list(dist = "poisson", lambda = 1) # ~1 flood event/year
  ),
  list(
    name = 'open_drain',
    route = 'open_drain',
    type = 'triangular',
    min = 0.5, mode = 3, max = 20, # mL per event
    frequency = list(dist = "poisson", lambda = 200) # ~200 events/year
  ),
  list(
    name = 'playing',
    route = 'playing',
    type = 'triangular',
    min = 1, mode = 10, max = 50, # mL per event
    frequency = list(dist = "poisson", lambda = 30) # ~150 events/year
  ),
  list(
    name = 'washing_clothes',
    route = 'washing_clothes',
    type = 'triangular',
    min = 0.1, mode = 1, max = 5, # mL per event
    frequency = list(dist = "poisson", lambda = 200) # ~200 events/year
  )
)

## Define needed quantiles (0.5 is median)
quantiles <- c(0.025, 0.5, 0.975)

## For beta-poisson dose-response calculation
bp.params <- list(
  cryptosporidium = list(
    muw  = -1.323, muz  = -0.206, varw = 0.294, varz = 1.054, cov  = -0.0625
  ),
  rotavirus = list(
    muw  = 0.571, muz  =  -5.093, varw =  0.677, varz =  28.180, cov  = -2.728
  )
)

# pathogen for run
pathogen <- "rotavirus"

## Source the new engine script
source("./qmra_engine.R")

# Monthly risk for drinking with treatment, boiling and immunity
rota.run.ug.fast <-  # Doesnt store in memory if you dont assign to object.
  qmra_ras_batch_fast(
    conc.list = conc.list[1:10], # have more but dont want to run on all.
    output.directory = output_directory,
    pathogen = pathogen,
    treatment.raster = treatment.ras,
    exposure.groups = exposure.groups,
    model = 'bp',
    bp.params = bp.params,
    quantiles = quantiles,
    mci = 10000,
    routes = 'playing', # QMRA coding leads to drinking
    include.boiling = TRUE,
    output.type = 'monthly',
    include.immunological = FALSE,
    run.name = 'wow_such_an_interesting_run'
  )



plot(
  rota.run.ug.fast$results[[1]]
)



