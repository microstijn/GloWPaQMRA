# tests/testthat/test-spatial-logic.R

library(terra)

test_that("Spatial logic, treatment, and boiling correctly modify risk bounds", {
  set.seed(42)

  dummy_conc <- rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10, ymin = 0, ymax = 10)
  values(dummy_conc) <- rlnorm(100, meanlog = 5, sdlog = 1)

  dummy_treat <- rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10, ymin = 0, ymax = 10)
  values(dummy_treat) <- sample(c(NA, 5, 8), size = 100, replace = TRUE)

  test_routes <- c('drinking')
  test_exposure <- list(
    list(name = 'drinking', route = 'drinking', type = 'poisson', lambda = 3.49, glass = 250)
  )

  test_output <- qmra_ras_batch_fast(
    conc.list = list(dummy_conc),
    output.directory = tempdir(),
    pathogen = "cryptosporidium",
    treatment.raster = dummy_treat,
    exposure.groups = test_exposure,
    model = 'bp',
    quantiles = c(0.5),
    mci = 1000,
    routes = test_routes,
    include.boiling = TRUE,
    output.type = 'monthly',
    random.seed = 123,
    run.name = "automated_test_run"
  )

  result_map <- test_output$results[[1]]

  vals_un  <- values(result_map[["drinking_untreated_monthly_q0.5"]], mat = FALSE)
  vals_trt <- values(result_map[["drinking_treated_monthly_q0.5"]], mat = FALSE)
  vals_bl  <- values(result_map[["drinking_untreated_boiled_monthly_q0.5"]], mat = FALSE)

  # TEST A: Mathematical Bounds (0 to 1)
  expect_true(all(vals_un >= 0 & vals_un <= 1, na.rm = TRUE))
  expect_true(all(vals_trt >= 0 & vals_trt <= 1, na.rm = TRUE))
  expect_true(all(vals_bl >= 0 & vals_bl <= 1, na.rm = TRUE))

  # TEST B: Treatment Efficacy (Treated <= Untreated)
  expect_true(all(vals_trt <= vals_un, na.rm = TRUE))

  # TEST C: Boiling Efficacy (Boiled <= Untreated)
  expect_true(all(vals_bl <= vals_un, na.rm = TRUE))

  # TEST D: Spatial Consistency
  expect_equal(as.vector(ext(result_map)), as.vector(ext(dummy_conc)))
})
