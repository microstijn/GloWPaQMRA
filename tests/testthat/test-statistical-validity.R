# tests/testthat/test-statistical-validity.R

library(terra)
library(MASS)

test_that("LUT interpolation matches pure mathematical expectation", {
  # 1. SETUP ENGINE RUN
  test_concentration <- 5000
  dummy_conc <- rast(nrows = 5, ncols = 5, xmin = 0, xmax = 5, ymin = 0, ymax = 5)
  values(dummy_conc) <- test_concentration

  engine_output <- qmra_ras_batch_fast(
    conc.list = list(dummy_conc),
    output.directory = tempdir(),
    pathogen = "cryptosporidium",
    treatment.raster = NULL,
    exposure.groups = list(list(name = 'drinking', route = 'drinking', type = 'poisson', lambda = 3.49, glass = 250)),
    model = 'bp',
    quantiles = c(0.025, 0.5, 0.975),
    mci = 10000,
    routes = 'drinking',
    output.type = 'daily',
    random.seed = 42,
    run.name = "stat_test"
  )

  engine_map <- engine_output$results[[1]]
  engine_res <- c(
    values(engine_map[["drinking_untreated_daily_q0.025"]], mat = FALSE)[1],
    values(engine_map[["drinking_untreated_daily_q0.5"]], mat = FALSE)[1],
    values(engine_map[["drinking_untreated_daily_q0.975"]], mat = FALSE)[1]
  )

  # 2. PURE MATH EXPECTATION
  set.seed(42)
  mci <- 10000

  sigma <- 1 * log(10)
  c_log <- log(test_concentration) - (sigma^2)/2
  c_sim <- exp(c_log + sigma * rnorm(mci))

  v_sim <- rpois(mci, lambda = 3.49) * 250 * 10^-6
  dose_sim <- c_sim * v_sim

  dr_samples <- MASS::mvrnorm(mci, mu = c(-1.323, -0.206), Sigma = matrix(c(0.294, -0.0625, -0.0625, 1.054), ncol = 2))
  u <- exp(dr_samples[,1]) / (1 + exp(dr_samples[,1]))
  v <- exp(dr_samples[,2])
  alpha_param <- u * v
  beta_param <- (1 - u) * v

  risk_sim <- 1 - (1 + (dose_sim / beta_param)) ^ (-alpha_param)
  true_quantiles <- as.numeric(quantile(risk_sim, probs = c(0.025, 0.5, 0.975)))

  # 3. ASSERTION (Tolerance set to 1.5%)
  expect_equal(engine_res, true_quantiles, tolerance = 0.015)
})
