# tests/testthat/test-distributions.R

# testthat automatically loads your package, but we load extra tools needed for the tests
library(EnvStats)

test_that("Triangular distribution (rtri) calculates correctly", {
  set.seed(42)
  mci <- 1000000

  sim_tri <- rtri(mci, min = 20, max = 50, mode = 35)
  theoretical_tri <- (20 + 35 + 50) / 3

  # expect_equal handles the tolerance check cleanly
  expect_equal(mean(sim_tri), theoretical_tri, tolerance = 0.01)
})

test_that("Uniform distribution (runif) calculates correctly", {
  set.seed(42)
  mci <- 1000000

  sim_uni <- runif(mci, min = 3, max = 5)
  theoretical_uni <- (3 + 5) / 2

  expect_equal(mean(sim_uni), theoretical_uni, tolerance = 0.01)
})

test_that("Normal distribution (rnorm) calculates correctly", {
  set.seed(42)
  mci <- 1000000

  sim_norm <- rnorm(mci, mean = 2.5, sd = 0.5)
  theoretical_norm <- 2.5

  expect_equal(mean(sim_norm), theoretical_norm, tolerance = 0.01)
})

test_that("Negative Binomial frequency (rnbinom) calculates correctly", {
  set.seed(42)
  mci <- 1000000

  # Note: Engine divides by 12 for monthly rates
  sim_nbinom <- rnbinom(mci, size = 0.4, prob = 0.11) / 12
  theoretical_nbinom <- (0.4 * (1 - 0.11) / 0.11) / 12

  expect_equal(mean(sim_nbinom), theoretical_nbinom, tolerance = 0.01)
})
