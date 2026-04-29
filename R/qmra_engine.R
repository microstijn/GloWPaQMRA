#' @import terra
#' @import dplyr
#' @import EnvStats
#' @import matrixStats
#' @import rockchalk
#' @importFrom MASS mvrnorm
NULL

# ==============================================================================
# Helper Functions
# ==============================================================================

#' Get Scenario Names
#'
#' Determines the applicable scenarios (e.g., untreated, treated, boiled) based on
#' the provided routes, treatment rasters, and boiling flags.
#'
#' @param routes Character vector of exposure routes.
#' @param treatment.raster A `terra::SpatRaster` containing treatment codes, or `NULL`.
#' @param include.boiling Logical. If `TRUE`, includes boiled water scenarios.
#' @return A character vector of scenario names.
#' @export
get_scenario_names <- function(routes, treatment.raster, include.boiling) {
  has.drinking <- any(grepl("drinking", routes, ignore.case = TRUE))
  if (has.drinking) {
    if (!is.null(treatment.raster) && include.boiling) {
      return(c("untreated", "treated", "untreated_boiled", "treated_boiled"))
    } else if (!is.null(treatment.raster)) {
      return(c("untreated", "treated"))
    } else if (include.boiling) {
      return(c("untreated", "untreated_boiled"))
    } else {
      return(c("untreated"))
    }
  } else {
    return(c("untreated"))
  }
}

#' Sample Bivariate Distribution for Beta-Poisson
#'
#' Generates correlated Monte Carlo samples for Beta-Poisson dose-response parameters.
#'
#' @param muw Mean of parameter w.
#' @param muz Mean of parameter z.
#' @param varw Variance of parameter w.
#' @param varz Variance of parameter z.
#' @param cov Covariance between w and z.
#' @param sample_size Number of samples to generate.
#' @return A tibble with parameters `a` and `b`.
#' @export
sample_bivariate <- function(muw, muz, varw, varz, cov, sample_size) {
  # 1. Generate the matrix
  samples_mat <- MASS::mvrnorm(
    n = sample_size,
    mu = c(muw, muz),
    Sigma = matrix(c(varw, cov, cov, varz), ncol = 2)
  )

  # 2. Assign column names to the matrix to prevent the tibble warning
  colnames(samples_mat) <- c("w", "z")

  # 3. Convert to tibble and apply mutations
  samples_mat |>
    dplyr::as_tibble() |>
    dplyr::mutate(
      u = exp(w) / (1 + exp(w)),
      v = exp(z),
      a = u * v,
      b = (1 - u) * v
    ) |>
    dplyr::select(a, b)
}

#' Setup Dose Response Parameters
#'
#' Configures the dose-response parameters for the specified pathogen and model.
#'
#' @param model Character. The dose-response model (`'exp'` or `'bp'`).
#' @param pathogen Character. The target pathogen (`'cryptosporidium'`, `'rotavirus'`).
#' @param bp.params List of Beta-Poisson parameters. Defaults to `NULL`.
#' @param rmin Numeric. Minimum r value for exponential model.
#' @param rmax Numeric. Maximum r value for exponential model.
#' @param rmode Numeric. Mode r value for exponential model.
#' @param include.immunological Logical. If `TRUE`, includes immuno-response parameters.
#' @param immuno.models List of immunological models. Defaults to `NULL`.
#' @param mci Integer. Monte Carlo Iterations. Defaults to 1000.
#' @return A list containing configured dose-response parameters.
#' @export
setup_dose_response_params <- function(model, pathogen, bp.params = NULL,
                                       rmin = NULL, rmax = NULL, rmode = NULL,
                                       include.immunological = FALSE,
                                       immuno.models = NULL, mci = 1000) {

  default.immuno.params <- list(
    cryptosporidium = list(a = 3.56, b = -53.2, c = 1.64, d = 2.12, x.mean = 0.64, x.sd = 0.28)
  )

  default.dose.response <- list(
    cryptosporidium = list(
      immunocompetent = list(model = 'bp'),
      immunocompromised = list(model = 'exp', rmin = 0.353, rmax = 0.355, rmode = 0.354))
  )

  result <- list(
    model = model,
    pathogen = pathogen,
    include.immunological = include.immunological
  )

  if (model == "bp") {
    if (!is.null(bp.params) && !is.null(bp.params[[pathogen]])) {
      bpp <- bp.params[[pathogen]]
    } else {
      if (pathogen == "cryptosporidium") {
        bpp <- list(muw = -1.323, muz = -0.206, varw = 0.294, varz = 1.054, cov = -0.0625)
      } else if (pathogen == "rotavirus") {
        bpp <- list(muw = 0.571, muz = -5.093, varw = 0.677, varz = 28.180, cov = -2.728)
      } else {
        stop("No beta-Poisson defaults defined for pathogen: ", pathogen)
      }
    }

    result$param.samples <- sample_bivariate(
      muw = bpp$muw, muz = bpp$muz, varw = bpp$varw,
      varz = bpp$varz, cov = bpp$cov, sample_size = mci
    )
  }

  if (model == "exp" && !include.immunological) {
    if (is.null(rmin) || is.null(rmode) || is.null(rmax)) {
      if (pathogen == "cryptosporidium") {
        result$rmin <- 0.0042; result$rmode <- 0.018; result$rmax <- 0.065
      } else if (pathogen == "rotavirus") {
        result$rmin <- 0.015; result$rmode <- 0.253; result$rmax <- 0.795
      }
    } else {
      result$rmin <- rmin; result$rmode <- rmode; result$rmax <- rmax
    }
  }

  if (include.immunological) {
    dr_default <- default.dose.response[[pathogen]]

    if (!is.null(dr_default$immunocompetent)) {
      dr_default$immunocompetent_no_antibodies <- dr_default$immunocompetent
      dr_default$immunocompetent_with_antibodies <- dr_default$immunocompetent
      dr_default$immunocompetent <- NULL
    }

    result$immuno.params <- default.immuno.params[[pathogen]]
    result$dose.response <- dr_default

    if (!is.null(immuno.models)) {
      for (group in names(immuno.models)) {
        if (group %in% names(result$dose.response)) {
          for (param in names(immuno.models[[group]])) {
            if (!is.null(immuno.models[[group]][[param]])) {
              result$dose.response[[group]][[param]] <- immuno.models[[group]][[param]]
            }
          }
        }
      }
    }

    for (grp in names(result$dose.response)) {
      drp <- result$dose.response[[grp]]
      if (!is.null(drp$model) && drp$model == "bp" &&
          (is.null(drp$alpha) || is.null(drp$beta))) {

        drp$param.samples <- sample_bivariate(
          muw = bpp$muw, muz = bpp$muz, varw = bpp$varw,
          varz = bpp$varz, cov = bpp$cov, sample_size = mci
        )
        result$dose.response[[grp]] <- drp
      }
    }
  }

  return(result)
}

#' Calculate Dose Response Risk Vector
#'
#' Computes the daily probability of infection (Pi) based on dose and parameters.
#'
#' @param dose.vec Numeric vector of doses.
#' @param dr.params List of dose-response parameters.
#' @param pm.vec Optional numeric vector for immunological modifiers.
#' @return A numeric vector of daily probabilities of infection.
#' @export
calculate_dose_response_risk_vec <- function(dose.vec, dr.params, pm.vec = NULL) {
  final.dose <- if (!is.null(pm.vec)) dose.vec * pm.vec else dose.vec

  if (dr.params$model == 'exp') {
    r.vec <- dr.params$r.vec
    daily.pi <- 1 - 10^(-r.vec * final.dose)

  } else if (dr.params$model == 'bp') {
    if (!is.null(dr.params$param.samples)) {
      alpha.vec <- dr.params$param.samples$a
      beta.vec <- dr.params$param.samples$b
      daily.pi <- 1 - (1 + (final.dose / beta.vec)) ^ (-alpha.vec)
    } else if (!is.null(dr.params$alpha) && !is.null(dr.params$beta)) {
      alpha.vec <- if (length(dr.params$alpha) == 1) rep(dr.params$alpha, length(final.dose)) else dr.params$alpha
      beta.vec <- if (length(dr.params$beta) == 1) rep(dr.params$beta, length(final.dose)) else dr.params$beta
      daily.pi <- 1 - (1 + (final.dose / beta.vec)) ^ (-alpha.vec)
    } else {
      stop("No beta-Poisson parameters available.")
    }
  } else {
    stop(paste("Unknown dose-response model:", dr.params$model))
  }

  return(daily.pi)
}

# ==============================================================================
# LUT Generation & Interpolation (Internal/Exported Core)
# ==============================================================================

#' Generate QMRA Lookup Table (LUT)
#'
#' Simulates risks across a range of log concentrations to build a mapping LUT.
#'
#' @param min.log.conc Numeric. Minimum log concentration.
#' @param max.log.conc Numeric. Maximum log concentration.
#' @param n.conc Integer. Number of concentration steps. Defaults to 1000.
#' @param exposure.groups List of exposure configurations.
#' @param routes Character vector of active routes.
#' @param scenario.names Character vector of scenarios.
#' @param treatment.codes Numeric vector of valid treatment raster codes.
#' @param treatment.options List of custom treatment removals.
#' @param pathogen Character. Target pathogen.
#' @param include.boiling Logical.
#' @param boiling.lrv List defining minimum and maximum log removal by boiling.
#' @param dr.setup List from `setup_dose_response_params`.
#' @param immuno.groups Character vector of immunological groups.
#' @param output.type Character. `'daily'` or `'monthly'`.
#' @param quantiles Numeric vector of probability quantiles (e.g. c(0.025, 0.5, 0.975)).
#' @param mci Integer. Monte Carlo Iterations.
#' @return A list containing the resulting dataframe `lut` and `log_conc_vec`.
#' @export
generate_qmra_lut <- function(min.log.conc, max.log.conc, n.conc = 1000,
                              exposure.groups, routes, scenario.names,
                              treatment.codes, treatment.options, pathogen,
                              include.boiling, boiling.lrv,
                              dr.setup, immuno.groups, output.type,
                              quantiles, mci) {

  log.conc.vec <- seq(min.log.conc, max.log.conc, length.out = n.conc)
  sigma <- 1 * log(10)

  group.vars <- list()
  filtered.groups <- Filter(function(grp) grp$route %in% routes, exposure.groups)

  for (group in filtered.groups) {
    if (group$type == 'poisson') {
      volume.vec <- rpois(mci, group$lambda) * group$glass
    } else if (group$type == 'triangular') {
      volume.vec <- rtri(mci, group$min, group$max, group$mode)
    } else {
      stop(paste("Unknown group type:", group$type))
    }
    volume.vec <- volume.vec * 10^-6

    if (output.type == "daily") {
      freq.vec <- rep(1, mci)
    } else if (output.type == "monthly") {
      if (!is.null(group$frequency)) {
        if (is.numeric(group$frequency)) {
          freq.vec <- rep(group$frequency / 12, mci)
        } else if (!is.null(group$frequency$dist) && group$frequency$dist == "nbinom") {
          annual.freq <- rnbinom(mci, size = group$frequency$size, prob = group$frequency$prob)
          freq.vec <- annual.freq / 12
        } else if (!is.null(group$frequency$dist) && group$frequency$dist == "poisson") {
          annual.freq <- rpois(mci, lambda = group$frequency$lambda)
          freq.vec <- annual.freq / 12
        } else {
          stop(paste("Unsupported frequency for group:", group$name))
        }
      } else {
        freq.vec <- rep(1, mci)
      }
    }

    group.vars[[group$name]] <- list(volume.vec = volume.vec, freq.vec = freq.vec, route = group$route)
  }

  treatment.regimes <- list(
    `5` = c("chlorination", "coagulation/flocculation", "rapid sand filtration"),
    `6` = c("chlorination", "coagulation/flocculation", "GAC", "chlorination"),
    `7` = c("coagulation/flocculation", "ozonation", "rapid sand filtration", "GAC", "chlorination"),
    `8` = c("microfiltration", "coagulation/flocculation", "rapid sand filtration", "UV", "GAC", "microfiltration", "chlorination")
  )

  default.removal <- list(
    cryptosporidium = list(
      `coagulation/flocculation` = list(type = 'triangular', min = 0.4, mode = 1.9, max = 3.8),
      `rapid sand filtration` = list(type = 'triangular', min = 0.8, mode = 2.6, max = 5.5),
      `GAC` = list(type = 'uniform', min = 0.7, max = 3.5),
      `microfiltration` = list(type = 'uniform', min = 4, max = 6),
      `ozonation` = list(type = 'uniform', min = 1, max = 3),
      `UV` = list(type = 'uniform', min = 3, max = 5),
      `chlorination` = list(type = 'normal', mean = 0, sd = 0)
    ),
    rotavirus = list(
      `coagulation/flocculation` = list(type = 'triangular', min = 0.2, mode = 1.8, max = 4.3),
      `rapid sand filtration` = list(type = 'triangular', min = 0.2, mode = 1.1, max = 2.5),
      `GAC` = list(type = 'uniform', min = 2.4, mode = 3.1, max = 3.8),
      `microfiltration` = list(type = 'uniform', min = 1.3, mode = 1.8, max = 2.3),
      `ozonation` = list(type = 'uniform', min = 1, max = 3),
      `UV` = list(type = 'uniform', min = 3, max = 5),
      `chlorination` = list(type = 'uniform', min = 2, max = 4)
    )
  )

  treatment.reductions <- list()
  if ("treated" %in% scenario.names || "treated_boiled" %in% scenario.names) {
    default.lrv <- default.removal[[pathogen]]
    for (t_code in as.character(treatment.codes)) {
      if (!t_code %in% names(treatment.regimes)) next
      treatment.steps <- treatment.regimes[[t_code]]
      total.reduction <- rep(0, mci)
      for (step in treatment.steps) {
        if (!is.null(treatment.options) && !is.null(treatment.options$custom.removal) && step %in% names(treatment.options$custom.removal)) {
          dist <- treatment.options$custom.removal[[step]]
        } else {
          if (!step %in% names(default.lrv)) next
          dist <- default.lrv[[step]]
        }

        if (dist$type == 'triangular') {
          lrvs <- rtri(mci, dist$min, dist$max, dist$mode)
        } else if (dist$type == 'normal') {
          lrvs <- rnorm(mci, mean = dist$mean, sd = dist$sd)
        } else if (dist$type == 'uniform') {
          lrvs <- runif(mci, min = dist$min, max = dist$max)
        }
        total.reduction <- total.reduction + lrvs
      }
      treatment.reductions[[t_code]] <- 10^total.reduction
    }
  }

  boiling.reduction <- rep(1, mci)
  if (include.boiling) {
    boil.lrvs <- runif(mci, boiling.lrv$min, boiling.lrv$max)
    boiling.reduction <- 10^boil.lrvs
  }

  pm.vec <- NULL
  if (dr.setup$include.immunological) {
    x.vals <- rnorm(mci, dr.setup$immuno.params$x.mean, dr.setup$immuno.params$x.sd)
    pm.vec <- exp(-dr.setup$immuno.params$d) +
      (exp(dr.setup$immuno.params$a + dr.setup$immuno.params$b * x.vals - dr.setup$immuno.params$c)) /
      (1 + exp(dr.setup$immuno.params$a + dr.setup$immuno.params$b * x.vals))
  }

  if (!dr.setup$include.immunological) {
    if (dr.setup$model == 'exp') {
      dr.setup$r.vec <- rtri(mci, dr.setup$rmin, dr.setup$rmax, dr.setup$rmode)
    }
  } else {
    for (grp in names(dr.setup$dose.response)) {
      if (dr.setup$dose.response[[grp]]$model == 'exp') {
        dr.setup$dose.response[[grp]]$r.vec <- rtri(mci,
                                                    dr.setup$dose.response[[grp]]$rmin,
                                                    dr.setup$dose.response[[grp]]$rmax,
                                                    dr.setup$dose.response[[grp]]$rmode)
      }
    }
  }

  output.groups <- if (length(routes) > 1) {
    c(list(list(name = "combined", route = "combined")), filtered.groups)
  } else {
    filtered.groups
  }

  lut_list <- list()

  cat("  Generating lognormal concentration samples...\n")
  z_vec <- rnorm(mci)
  conc.mat <- exp(matrix(log.conc.vec, nrow=mci, ncol=n.conc, byrow=TRUE) + sigma * z_vec)

  cat("  Computing doses and risks...\n")

  for (c_idx in 1:n.conc) {
    conc_sample <- conc.mat[, c_idx]
    group_scenarios <- list()

    for (group in filtered.groups) {
      g_name <- group$name
      g_route <- group$route
      g_vars <- group.vars[[g_name]]

      dose_base <- conc_sample * g_vars$volume.vec * g_vars$freq.vec
      group_scenarios[[g_name]] <- list()

      for (scenario in scenario.names) {
        group_scenarios[[g_name]][[scenario]] <- list()

        t_codes_to_run <- if (startsWith(scenario, "treated")) as.character(treatment.codes) else "NA"

        for (t_code in t_codes_to_run) {
          dose_final <- dose_base

          if (g_route == "drinking") {
            if (startsWith(scenario, "treated") && t_code %in% names(treatment.reductions)) {
              dose_final <- dose_final / treatment.reductions[[t_code]]
            }
            if (grepl("boiled", scenario)) {
              dose_final <- dose_final / boiling.reduction
            }
          }

          group_scenarios[[g_name]][[scenario]][[t_code]] <- dose_final
        }
      }
    }

    for (og_idx in seq_along(output.groups)) {
      og <- output.groups[[og_idx]]
      og_name <- if(!is.null(og$name)) og$name else paste0("group_", og_idx)

      for (scenario in scenario.names) {
        t_codes_to_run <- if (startsWith(scenario, "treated")) as.character(treatment.codes) else "NA"

        for (t_code in t_codes_to_run) {

          if (og$route == "combined") {
            total_dose <- rep(0, mci)
            og_freq <- rep(1, mci)
            for (g_name in names(group_scenarios)) {
              if (scenario %in% names(group_scenarios[[g_name]]) && t_code %in% names(group_scenarios[[g_name]][[scenario]])) {
                total_dose <- total_dose + group_scenarios[[g_name]][[scenario]][[t_code]]
              } else {
                total_dose <- total_dose + group_scenarios[[g_name]][["untreated"]][["NA"]]
              }
              og_freq <- pmax(og_freq, group.vars[[g_name]]$freq.vec)
            }
          } else {
            total_dose <- group_scenarios[[og_name]][[scenario]][[t_code]]
            og_freq <- group.vars[[og_name]]$freq.vec
          }

          for (immuno.idx in seq_along(immuno.groups)) {
            immuno.group <- immuno.groups[immuno.idx]

            if (dr.setup$include.immunological) {
              if (immuno.group %in% names(dr.setup$dose.response)) {
                dr.params <- dr.setup$dose.response[[immuno.group]]
              } else if (grepl("^immunocompetent", immuno.group, ignore.case = TRUE)) {
                ic_names <- names(dr.setup$dose.response)[grepl("^immunocompetent", names(dr.setup$dose.response), ignore.case = TRUE)]
                chosen <- intersect(ic_names, immuno.group)
                if (length(chosen) == 0) chosen <- ic_names[1]
                dr.params <- dr.setup$dose.response[[chosen]]
              } else if (grepl("immunocompromised", immuno.group, ignore.case = TRUE)) {
                dr.params <- dr.setup$dose.response$immunocompromised
              }
            } else {
              dr.params <- list(
                model = dr.setup$model, rmin = dr.setup$rmin, rmax = dr.setup$rmax, rmode = dr.setup$rmode,
                param.samples = dr.setup$param.samples, r.vec = dr.setup$r.vec
              )
            }

            current.pm.vec <- NULL
            if (dr.setup$include.immunological && immuno.group == "immunocompetent_with_antibodies") {
              current.pm.vec <- pm.vec
            }

            daily.pi <- calculate_dose_response_risk_vec(total_dose, dr.params, current.pm.vec)

            if (output.type == "daily") {
              final.pi <- daily.pi
            } else {
              final.pi <- 1 - (1 - daily.pi)^og_freq
            }

            q_vals <- quantile(final.pi, probs = quantiles, na.rm = TRUE, names = FALSE)

            lut_list[[length(lut_list) + 1]] <- data.frame(
              log_conc = log.conc.vec[c_idx],
              output_group = og_name,
              scenario = scenario,
              t_code = t_code,
              immuno_group = immuno.group,
              q_val = q_vals,
              quantile = quantiles,
              stringsAsFactors = FALSE
            )
          }
        }
      }
    }
  }

  cat("  Aggregating LUT...\n")
  lut_df <- do.call(rbind, lut_list)
  return(list(lut = lut_df, log_conc_vec = log.conc.vec))
}

#' Interpolate QMRA Rasters
#'
#' Applies the generated LUT onto the spatial rasters to output risk mapping.
#'
#' @param lut_data LUT list output from `generate_qmra_lut`.
#' @param raster `terra::SpatRaster` of log-concentrations.
#' @param treatment.raster `terra::SpatRaster` of treatment codes.
#' @param output.groups List of output groups to map.
#' @param scenario.names Character vector of scenarios.
#' @param immuno.groups Character vector of immune groups.
#' @param quantiles Numeric vector of quantiles.
#' @param output.type `'daily'` or `'monthly'`.
#' @param include.immunological Logical.
#' @return A combined `terra::SpatRaster` of all calculated risks.
#' @export
interpolate_qmra_rasters <- function(lut_data, raster, treatment.raster, output.groups,
                                     scenario.names, immuno.groups, quantiles, output.type,
                                     include.immunological) {

  lut_df <- lut_data$lut
  log_conc_vec <- lut_data$log_conc_vec

  sigma <- 1 * log(10)
  log.vals.ras <- log(raster) - (sigma^2/2)

  t_vals_ras <- NULL
  if (!is.null(treatment.raster)) {
    t_vals_ras <- treatment.raster
  }

  output.list <- list()
  raster.counter <- 1

  cat("Interpolating rasters...\n")

  for (og_idx in seq_along(output.groups)) {
    og <- output.groups[[og_idx]]
    og_name <- if (!is.null(og$name)) og$name else paste0("group_", og_idx)

    for (scenario in scenario.names) {
      for (immuno.group in immuno.groups) {
        for (q in quantiles) {

          target_og <- og_name
          target_scenario <- scenario
          target_immuno <- immuno.group
          target_q <- q

          sub_lut <- lut_df %>%
            dplyr::filter(output_group == target_og,
                          scenario == target_scenario,
                          immuno_group == target_immuno,
                          quantile == target_q)

          if (nrow(sub_lut) == 0)
            next
          if (startsWith(scenario, "treated") && !is.null(t_vals_ras)) {

            out_layer <- rast(log.vals.ras, nlyr=1)
            values(out_layer) <- NA

            t_codes <- unique(sub_lut$t_code)
            for (tc in t_codes) {
              if (tc == "NA") next
              tc_num <- as.numeric(tc)

              sub_lut_tc <- sub_lut %>% dplyr::filter(t_code == tc)
              if(nrow(sub_lut_tc) == 0) next

              mask_tc <- t_vals_ras == tc_num
              masked_log_vals <- mask(log.vals.ras, mask_tc, maskvalues=0)

              approx_func <- function(x) {
                res <- rep(NA, length(x))
                valid <- !is.na(x)
                if (any(valid)) {
                  res[valid] <- approx(x = sub_lut_tc$log_conc, y = sub_lut_tc$q_val, xout = x[valid], rule = 2)$y
                }
                return(res)
              }

              tc_layer <- app(masked_log_vals, approx_func)
              out_layer <- cover(tc_layer, out_layer)
            }

          } else {
            sub_lut_tc <- sub_lut %>% dplyr::filter(t_code == "NA")

            approx_func <- function(x) {
              res <- rep(NA, length(x))
              valid <- !is.na(x)
              if (any(valid)) {
                res[valid] <- approx(x = sub_lut_tc$log_conc, y = sub_lut_tc$q_val, xout = x[valid], rule = 2)$y
              }
              return(res)
            }

            out_layer <- app(log.vals.ras, approx_func)
          }

          risk.type <- if (output.type == 'daily') 'daily' else 'monthly'
          layer_name <- if (include.immunological) {
            paste0(og_name, "_", scenario, "_", immuno.group, "_", risk.type, "_q", q)
          } else {
            paste0(og_name, "_", scenario, "_", risk.type, "_q", q)
          }
          names(out_layer) <- layer_name
          output.list[[raster.counter]] <- out_layer
          raster.counter <- raster.counter + 1
        }
      }
    }
  }

  cat("Combine rasters...\n")
  final.rast <- do.call(c, output.list)
  return(final.rast)
}

# ==============================================================================
# Main Execution Function
# ==============================================================================

#' Batch Run Fast QMRA Engine
#'
#' The primary user-facing function. Executes the full LUT generation and spatial
#' interpolation pipeline across a list of concentration rasters.
#'
#' @param conc.list List of `terra::SpatRaster` objects representing pathogen concentrations.
#' @param output.directory Path to save the resulting rasters.
#' @param pathogen Character. `'cryptosporidium'` or `'rotavirus'`.
#' @param treatment.raster `terra::SpatRaster` containing treatment zones, or `NULL`.
#' @param exposure.groups List detailing exposure routes and volumes.
#' @param model Character. Dose-response model to use (`'exp'` or `'bp'`). Defaults to `'exp'`.
#' @param bp.params List. Custom Beta-Poisson parameters. Defaults to `NULL`.
#' @param rmin Numeric. Minimum r for exponential model. Defaults to `NULL`.
#' @param rmax Numeric. Maximum r for exponential model. Defaults to `NULL`.
#' @param rmode Numeric. Mode r for exponential model. Defaults to `NULL`.
#' @param quantiles Numeric vector of quantiles. Defaults to `c(0.025, 0.5, 0.975)`.
#' @param mci Integer. Number of Monte Carlo iterations. Defaults to `1000`.
#' @param routes Character vector specifying which routes to calculate.
#' @param treatment.options List of custom treatment removal distributions. Defaults to `NULL`.
#' @param include.boiling Logical. If `TRUE`, calculates boiling scenarios. Defaults to `FALSE`.
#' @param boiling.lrv List with `min` and `max` for boiling log removal.
#' @param output.type Character. `'monthly'` or `'daily'`.
#' @param include.immunological Logical. Enables immune subgroup analysis. Defaults to `FALSE`.
#' @param immuno.params List of immunological constants.
#' @param immuno.models List of immunological models for subpopulations.
#' @param random.seed Integer. Random seed for reproducibility. Defaults to `100`.
#' @param run.name Character. Name for the output folder.
#' @return A list containing `results` (raster layers), `annual_risk`, `folder` path, and `lut`.
#' @export
qmra_ras_batch_fast <- function(conc.list,
                                output.directory,
                                pathogen = c("cryptosporidium", "rotavirus"),
                                treatment.raster = NULL,
                                exposure.groups,
                                model = c('exp', 'bp'),
                                bp.params = NULL,
                                rmin = NULL, rmax = NULL, rmode = NULL,
                                quantiles = c(0.025, 0.5, 0.975),
                                mci = 1000,
                                routes = c('drinking', 'swimming', 'flooding', 'open_drain', 'playing', 'washing_clothes'),
                                treatment.options = NULL,
                                include.boiling = FALSE,
                                boiling.lrv = list(min = 6, max = 9),
                                output.type = c('monthly', 'daily'),
                                include.immunological = FALSE,
                                immuno.params = list(
                                  a = NULL, b = NULL, c = NULL, d = NULL,
                                  x.mean = NULL, x.sd = NULL
                                ),
                                immuno.models = list(
                                  immunocompetent = list(model = NULL, rmin = NULL, rmax = NULL, rmode = NULL, alpha = NULL, beta = NULL),
                                  immunocompromised = list(model = NULL, rmin = NULL, rmax = NULL, rmode = NULL, alpha = NULL, beta = NULL)
                                ),
                                random.seed = 100,
                                run.name = NULL) {

  set.seed(random.seed)

  pathogen <- match.arg(pathogen)
  model <- match.arg(model)
  output.type <- match.arg(output.type)
  routes <- match.arg(routes, several.ok = TRUE)

  if (include.immunological && pathogen == "rotavirus") {
    required.params <- c("a", "b", "c", "d", "x.mean", "x.sd")
    has.all.immuno.params <- all(!sapply(immuno.params[required.params], is.null))
    has.custom.models <- length(immuno.models$immunocompetent) > 0 && length(immuno.models$immunocompromised) > 0
    if (!has.all.immuno.params || !has.custom.models) {
      warning("Immunological modeling disabled for rotavirus: missing parameters.")
      include.immunological <- FALSE
    }
  }

  dr.setup <- setup_dose_response_params(model, pathogen, bp.params, rmin, rmax, rmode,
                                         include.immunological, immuno.models, mci)
  immuno.groups <- if (include.immunological) c("immunocompetent_no_antibodies", "immunocompetent_with_antibodies", "immunocompromised") else c("standard")
  scenario.names <- get_scenario_names(routes, treatment.raster, include.boiling)

  treatment.codes <- c()
  if (!is.null(treatment.raster)) {
    t_vals <- unique(values(treatment.raster))
    treatment.codes <- t_vals[!is.na(t_vals)]
  }

  cat("Determining global concentration bounds...\n")
  sigma <- 1 * log(10)
  global.min <- Inf
  global.max <- -Inf

  for (i in seq_along(conc.list)) {
    r <- conc.list[[i]]
    v <- minmax(r)
    r_min <- v[1]
    r_max <- v[2]
    if (!is.na(r_min) && r_min > 0) {
      log_min <- log(r_min) - (sigma^2/2)
      if (log_min < global.min) global.min <- log_min
    }
    if (!is.na(r_max) && r_max > 0) {
      log_max <- log(r_max) - (sigma^2/2)
      if (log_max > global.max) global.max <- log_max
    }
  }

  if (is.infinite(global.min)) {
    global.min <- -10
    global.max <- 10
  } else {
    global.min <- global.min - 1
    global.max <- global.max + 1
  }

  cat(sprintf("Global bounds: log min = %.2f, log max = %.2f\n", global.min, global.max))

  lut_data <- generate_qmra_lut(
    min.log.conc = global.min,
    max.log.conc = global.max,
    n.conc = 1000,
    exposure.groups = exposure.groups,
    routes = routes,
    scenario.names = scenario.names,
    treatment.codes = treatment.codes,
    treatment.options = treatment.options,
    pathogen = pathogen,
    include.boiling = include.boiling,
    boiling.lrv = boiling.lrv,
    dr.setup = dr.setup,
    immuno.groups = immuno.groups,
    output.type = output.type,
    quantiles = quantiles,
    mci = mci
  )

  filtered.groups <- Filter(function(grp) grp$route %in% routes, exposure.groups)
  output.groups <- if (length(routes) > 1) {
    c(list(list(name = "combined", route = "combined")), filtered.groups)
  } else {
    filtered.groups
  }

  results <- list()
  for (i in seq_along(conc.list)) {
    cat(sprintf("Processing raster %d of %d...\n", i, length(conc.list)))

    r_interp <- interpolate_qmra_rasters(
      lut_data = lut_data,
      raster = conc.list[[i]],
      treatment.raster = treatment.raster,
      output.groups = output.groups,
      scenario.names = scenario.names,
      immuno.groups = immuno.groups,
      quantiles = quantiles,
      output.type = output.type,
      include.immunological = include.immunological
    )

    results[[i]] <- r_interp
  }

  if (length(results) == 12) {
    month.names <- tolower(month.abb)
  } else {
    month.names <- paste0("month_", sprintf("%02d", 1:length(results)))
  }
  names(results) <- paste0(pathogen, "_", month.names)

  if (is.null(run.name)) {
    run.name <- paste0("qmra_", pathogen, "_fast_", format(Sys.time(), "%d%m%Y_%H%M"))
  }
  folder.name <- file.path(output.directory, run.name)
  dir.create(folder.name, recursive = TRUE, showWarnings = FALSE)

  cat("Saving to:", folder.name, "\n")
  for (nm in names(results)) {
    out.file <- file.path(folder.name, paste0(nm, ".tif"))
    writeRaster(results[[nm]], filename = out.file, overwrite = TRUE)
  }

  annual.risk <- NULL
  if (length(results) == 12 && output.type == "monthly") {
    risk.stack <- sds(results)
    annual.risk <- app(risk.stack, \(x) (1 - prod(1 - x)))
    writeRaster(annual.risk, filename = paste0(folder.name, "/annual_risk.tif"), overwrite = TRUE)
  }

  return(list(
    results = results,
    annual_risk = annual.risk,
    folder = folder.name,
    lut = lut_data
  ))
}
