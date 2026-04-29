# Consolidated QMRA Engine Test Suite
library(terra)
library(dplyr)
library(MASS)
library(EnvStats)
library(GloWPaQMRA)

# Assumes qmraEngine is loaded (e.g., via devtools::load_all() or library(qmraEngine))

# ==============================================================================
# Helper for Distribution Tests
# ==============================================================================
run_stat_check <- function(test_name, simulated_mean, theoretical_mean, tolerance = 0.01) {
  abs_error <- abs(simulated_mean - theoretical_mean)
  rel_error <- if(theoretical_mean == 0) abs_error else abs_error / abs(theoretical_mean)

  cat(sprintf("--- %s ---\n", test_name))
  if (rel_error <= tolerance) {
    cat("[PASS] Error: ", round(rel_error * 100, 4), "%\n", sep="")
    return(TRUE)
  } else {
    cat("[FAIL] Error: ", round(rel_error * 100, 4), "%\n", sep="")
    return(FALSE)
  }
}

# ==============================================================================
# 1. Distribution Tests
# ==============================================================================
test_distributions <- function() {
  cat("\n[1/3] STATISTICAL DISTRIBUTION AUDIT\n")
  mci <- 1000000
  set.seed(42)
  all_passed <- TRUE

  # Triangular
  sim_tri <- rtri(mci, min = 20, max = 50, mode = 35)
  if(!run_stat_check("rtri", mean(sim_tri), (20 + 35 + 50) / 3)) all_passed <- FALSE

  # Uniform
  sim_uni <- runif(mci, min = 3, max = 5)
  if(!run_stat_check("runif", mean(sim_uni), (3 + 5) / 2)) all_passed <- FALSE

  # Normal
  sim_norm <- rnorm(mci, mean = 2.5, sd = 0.5)
  if(!run_stat_check("rnorm", mean(sim_norm), 2.5)) all_passed <- FALSE

  # Negative Binomial
  sim_nbinom <- rnbinom(mci, size = 0.4, prob = 0.11) / 12
  theo_nbinom <- (0.4 * (1 - 0.11) / 0.11) / 12
  if(!run_stat_check("rnbinom", mean(sim_nbinom), theo_nbinom)) all_passed <- FALSE

  return(all_passed)
}

# ==============================================================================
# 2. Pure Math Expectation Test
# ==============================================================================
test_statistical_validity <- function() {
  cat("\n[2/3] LUT INTERPOLATION vs PURE MATH\n")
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
    values(engine_map[["drinking_untreated_daily_q0.025"]])[1],
    values(engine_map[["drinking_untreated_daily_q0.5"]])[1],
    values(engine_map[["drinking_untreated_daily_q0.975"]])[1]
  )

  # Pure Math True Expectation
  set.seed(42)
  mci <- 10000
  sigma <- 1 * log(10)
  c_sim <- exp(log(test_concentration) - (sigma^2)/2 + sigma * rnorm(mci))
  v_sim <- rpois(mci, lambda = 3.49) * 250 * 10^-6
  dose_sim <- c_sim * v_sim
  dr_samples <- MASS::mvrnorm(mci, mu = c(-1.323, -0.206), Sigma = matrix(c(0.294, -0.0625, -0.0625, 1.054), ncol = 2))
  u <- exp(dr_samples[,1]) / (1 + exp(dr_samples[,1]))
  v <- exp(dr_samples[,2])
  alpha_param <- u * v
  beta_param <- (1 - u) * v

  risk_sim <- 1 - (1 + (dose_sim / beta_param)) ^ (-alpha_param)
  true_quantiles <- as.numeric(quantile(risk_sim, probs = c(0.025, 0.5, 0.975)))

  errors <- abs(engine_res - true_quantiles)
  if (all(errors < 0.015)) {
    cat("[PASS] Engine matches pure mathematical expectation within 1.5% tolerance.\n")
    return(TRUE)
  } else {
    cat("[FAIL] Engine diverged from expectation.\n")
    return(FALSE)
  }
}

# ==============================================================================
# 3. Spatial Logic Integration Test
# ==============================================================================
test_spatial_logic <- function() {
  cat("\n[3/3] SPATIAL LOGIC AND BOUNDS CHECK\n")
  set.seed(42)
  dummy_conc <- rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10, ymin = 0, ymax = 10)
  values(dummy_conc) <- rlnorm(100, meanlog = 5, sdlog = 1)

  dummy_treat <- rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10, ymin = 0, ymax = 10)
  values(dummy_treat) <- sample(c(NA, 5, 8), size = 100, replace = TRUE)

  test_output <- qmra_ras_batch_fast(
    conc.list = list(dummy_conc),
    output.directory = tempdir(),
    pathogen = "cryptosporidium",
    treatment.raster = dummy_treat,
    exposure.groups = list(list(name = 'drinking', route = 'drinking', type = 'poisson', lambda = 3.49, glass = 250)),
    model = 'bp',
    quantiles = c(0.5),
    mci = 1000,
    routes = 'drinking',
    include.boiling = TRUE,
    output.type = 'monthly',
    random.seed = 123,
    run.name = "logic_test"
  )

  result_map <- test_output$results[[1]]
  vals_un  <- values(result_map[["drinking_untreated_monthly_q0.5"]], mat = FALSE)
  vals_trt <- values(result_map[["drinking_treated_monthly_q0.5"]], mat = FALSE)
  vals_bl  <- values(result_map[["drinking_untreated_boiled_monthly_q0.5"]], mat = FALSE)

  passed <- TRUE
  if(max(c(vals_un, vals_trt, vals_bl), na.rm=TRUE) <= 1 && min(c(vals_un, vals_trt, vals_bl), na.rm=TRUE) >= 0) {
    cat("[PASS] Bounds are valid (0 to 1).\n")
  } else { passed <- FALSE }

  if(all(vals_trt <= vals_un, na.rm=TRUE)) {
    cat("[PASS] Treatment effectively lowered risk.\n")
  } else { passed <- FALSE }

  if(all(vals_bl <= vals_un, na.rm=TRUE)) {
    cat("[PASS] Boiling effectively lowered risk.\n")
  } else { passed <- FALSE }

  return(passed)
}

# ==============================================================================
# Run All
# ==============================================================================
cat("=== QMRA ENGINE TEST SUITE ===\n")
res1 <- test_distributions()
res2 <- test_statistical_validity()
res3 <- test_spatial_logic()

if(all(c(res1, res2, res3))) {
  cat("\n=== ALL TESTS PASSED ===\n")
} else {
  cat("\n=== TESTS FAILED ===\n")
}
