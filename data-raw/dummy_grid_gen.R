# Load the required spatial package
library(terra)

# Set a random seed so your maps are reproducible
set.seed(123)

# Use a temporary directory for package generation to prevent local clutter
outdir <- tempdir()

# Create our base 100x100 grid
base_grid <- rast(nrows = 100, ncols = 100, xmin = 0, xmax = 100, ymin = 0, ymax = 100)

coords <- crds(base_grid)
x_coords <- coords[,1]
y_coords <- coords[,2]

base_width <- 5 + ((100 - y_coords)^2) / 200
noise_grid <- base_grid
values(noise_grid) <- runif(10000, min = -20, max = 20)
smoothed_noise <- focal(noise_grid, w = matrix(1, 5, 5), fun = mean, na.rm = TRUE)

dist_from_center <- abs(x_coords - 50)
is_water <- ifelse(dist_from_center < (base_width + values(smoothed_noise)), 1, NA)

estuary_map <- base_grid
values(estuary_map) <- is_water
names(estuary_map) <- "Estuary_Water"

num_maps <- 10
w_risk <- matrix(1, nrow = 9, ncol = 9)

for (i in 1:num_maps) {
  raw_conc <- base_grid
  values(raw_conc) <- rlnorm(10000, meanlog = 1, sdlog = 1.5)
  patchy_conc <- focal(raw_conc, w = w_risk, fun = mean, na.rm = TRUE)
  estuary_conc <- mask(patchy_conc, estuary_map)
  names(estuary_conc) <- paste0("pathogen_concentration_", i)

  filename <- file.path(outdir, sprintf("dummy_concentration_%03d.tif", i))
  writeRaster(estuary_conc, filename, overwrite = TRUE)
}
cat("Successfully generated and saved", num_maps, "estuary concentration maps in:", outdir, "\n")

low_res_treat <- rast(nrows = 5, ncols = 5, xmin = 0, xmax = 100, ymin = 0, ymax = 100)
treatment_codes <- c(NA, 5, 6, 7, 8)
probabilities <- c(0.50, 0.125, 0.125, 0.125, 0.125)
values(low_res_treat) <- sample(treatment_codes, size = 25, replace = TRUE, prob = probabilities)

treat_map <- disagg(low_res_treat, fact = 20, method = "near")
estuary_treat <- mask(treat_map, estuary_map)
names(estuary_treat) <- "treatment_level"

writeRaster(estuary_treat, file.path(outdir, "dummy_treatment_100x100.tif"), overwrite = TRUE)
