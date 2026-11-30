package_path <- "C:\\Users\\jd191252\\Downloads\\AddiVortes"
pkgload::load_all(package_path, export_all = FALSE, debug = FALSE)

seed <- 123L
n <- 1000L
horizon <- 1000L
period <- 12L
noise_sd <- 0.25
train_fraction <- 0.7
m <- 200L
iterations <- 5000L
burn_in <- 4000L
thin <- 1L
n_reps <- 1L
n_chains <- 8L
max_workers <- 8L
protocols <- c("Interpolation")
scenarios <- c("No seasonality", "Pure seasonality", "Season + trend",
               "Growing amplitude", "Phase drift", "Complex seasonality",
               "Intermittent seasonality")
out_dir <- "AV_seasonality_benchmark"
make_plots <- TRUE
show_progress <- TRUE
stopifnot(n >= 4 * period, horizon >= 4 * period, period >= 4,
          train_fraction > 0, train_fraction < 1,
          iterations > burn_in, burn_in >= 0, thin >= 1,
          iterations - burn_in >= thin, n_chains >= 1, max_workers >= 1,
          n_reps >= 1, m >= 1, noise_sd > 0,
          all(protocols %in% c("Interpolation", "Forecasting")))
if (make_plots) library(ggplot2)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

phase_angle <- function(t, tau) 2 * pi * (t %% tau) / tau
simulate_series <- function(scenario, t, tau, horizon, noise_sd) {
  a <- phase_angle(t, tau)
  z <- t / horizon
  trend <- rep(0, length(t))
  season <- rep(0, length(t))
  if (scenario == "No seasonality") {
    trend <- 1.2 * z + 0.4 * z^2
  } else if (scenario == "Pure seasonality") {
    season <- 0.8 * sin(a)
  } else if (scenario == "Season + trend") {
    trend <- 1.2 * z
    season <- 0.8 * sin(a)
  } else if (scenario == "Growing amplitude") {
    trend <- 0.4 * z
    season <- (0.4 + 1.8 * z) * sin(a)
  } else if (scenario == "Phase drift") {
    trend <- 0.35 * z
    season <- sin(a + 1.4 * z)
  } else if (scenario == "Complex seasonality") {
    trend <- 0.6 * z
    season <- 0.8 * sin(a) + 0.5 * cos(2 * a) + 0.3 * sin(3 * a)
  } else if (scenario == "Intermittent seasonality") {
    trend <- 0.4 * z
    amplitude <- ifelse(z < 0.25, 0,
                        ifelse(z < 0.6, 1.2, 0.8 * (z >= 0.8)))
    season <- amplitude * (sin(a) + 0.35 * cos(2 * a))
  } else stop("Unknown scenario: ", scenario)
  truth <- trend + season
  data.frame(t = t, phase = (t - 1L) %% tau + 1L,
             cycle = (t - 1L) %/% tau + 1L,
             trend = trend, season = season, truth = truth,
             y = truth + rnorm(length(t), sd = noise_sd))
}

features <- function(t, tau) {
  a <- phase_angle(t, tau)
  theta <- ifelse(a >= pi, a - 2 * pi, a)
  list(
    "AV-Linear" = list(x = cbind(time = t), metric = "E"),
    "AV-Circular" = list(x = cbind(cos = cos(a), sin = sin(a)), metric = "E"),
    "AV-Native-Circular" = list(x = cbind(angle = theta), metric = "S"),
    "AV-Linear-Circular" = list(x = cbind(time = t, cos = cos(a), sin = sin(a)), metric = "E"),
    "AV-Helix" = list(x = cbind(axial = t / tau, cos = cos(a), sin = sin(a)), metric = "E"),
    "AV-Cylinder" = list(x = cbind(time = t, angle = theta), metric = c("E", "S"))
  )
}
model_names <- c(names(features(seq_len(n), period)), "Harmonic")

fit_chain <- function(chain_seed, features_x, y, train, metric, m, iterations,
                      burn_in, thin, show_progress) {
  set.seed(chain_seed)
  args <- list(y = y[train], x = features_x[train, , drop = FALSE], m = m,
               totalMCMCIter = iterations, mcmcBurnIn = burn_in,
               thinning = thin, metric = metric,
               Omega = 0.8 * ncol(features_x), InitialSigma = "Naive",
               showProgress = show_progress)
  fit <- do.call(AddiVortes::AddiVortes, args)
  pred <- as.numeric(stats::predict(fit, features_x, showProgress = show_progress))
  stopifnot(length(pred) == nrow(features_x), all(is.finite(pred)))
  pred
}

make_split <- function(times, fraction, protocol) {
  n <- length(times)
  n_train <- floor(n * fraction)
  if (protocol == "Interpolation") {
    train <- sort(sample.int(n, n_train))
  } else if (protocol == "Forecasting") {
    ordered_times <- sort(times)
    unique_times <- unique(ordered_times)
    if (length(unique_times) < 2L) stop("Forecasting requires at least two distinct observation times.")
    candidates <- unique_times[-length(unique_times)]
    sizes <- findInterval(candidates, ordered_times)
    cutoff <- candidates[which.min(abs(sizes - n_train))]
    train <- which(times <= cutoff)
  } else {
    stop("Unknown protocol: ", protocol)
  }
  list(train = train, test = setdiff(seq_len(n), train))
}

score <- function(d, pred, test) {
  e <- pred[test] - d$truth[test]
  eo <- pred[test] - d$y[test]
  phase <- d$phase[test]
  true_profile <- tapply(d$season[test], phase, mean)
  pred_profile <- tapply(pred[test] - d$trend[test], phase, mean)
  true_profile <- true_profile - mean(true_profile)
  pred_profile <- pred_profile - mean(pred_profile)
  cycle <- d$cycle[test]
  unique_times <- tapply(d$t[test], cycle, function(x) length(unique(x)))
  valid <- unique_times[as.character(cycle)] >= 2L
  within <- e - ave(e, cycle, FUN = mean)
  c(RMSE = sqrt(mean(e^2)), MSE = mean(e^2), MAE = mean(abs(e)),
    RMSE_Observed = sqrt(mean(eo^2)),
    Seasonal_Profile_RMSE = sqrt(mean((pred_profile - true_profile)^2)),
    Predicted_Profile_SD = sqrt(mean(pred_profile^2)),
    True_Profile_SD = sqrt(mean(true_profile^2)),
    Within_Cycle_RMSE = if (any(valid)) sqrt(mean(within[valid]^2)) else NA_real_)
}

make_figures <- function(d, predictions, split, result, scenario, protocol, folder) {
  long <- do.call(rbind, lapply(names(predictions), function(nm) {
    data.frame(d, Model = nm, Prediction = predictions[[nm]])
  }))
  long$Model <- factor(long$Model, levels = model_names)
  p <- ggplot(long, aes(t)) + geom_point(aes(y = y, colour = Sample), size = 0.5, alpha = 0.45) +
    geom_line(aes(y = truth), colour = "black", linewidth = 0.55) +
    geom_line(aes(y = Prediction), colour = "#0072B2", linewidth = 0.6) +
    facet_wrap(~Model, ncol = 2) + theme_bw(base_size = 11) +
    labs(title = paste(scenario, protocol, sep = " / "),
         subtitle = "Black: true function; blue: posterior mean / harmonic prediction",
         y = "Response", x = "Time", colour = NULL)
  if (protocol == "Forecasting") p <- p + geom_vline(xintercept = max(d$t[split$train]) + 0.5, linetype = 2)
  ggsave(file.path(folder, "01_series.pdf"), p, width = 12, height = 9)
  test_long <- long[long$Sample == "Test", ]
  prof <- aggregate(cbind(Estimated = Prediction - trend, Truth = season) ~ Model + phase,
                    data = test_long, FUN = mean)
  prof$Estimated <- prof$Estimated - ave(prof$Estimated, prof$Model, FUN = mean)
  prof$Truth <- prof$Truth - ave(prof$Truth, prof$Model, FUN = mean)
  p2 <- ggplot(prof, aes(phase)) + geom_line(aes(y = Truth), colour = "black", linewidth = 0.7) +
    geom_point(aes(y = Estimated), colour = "#0072B2", size = 1.5) +
    geom_line(aes(y = Estimated), colour = "#0072B2", linewidth = 0.7) +
    facet_wrap(~Model, ncol = 3) + theme_bw(base_size = 11) +
    labs(title = "Held-out seasonal profiles (known trend removed)",
         subtitle = "Black: truth; blue: estimated", x = "Phase within cycle", y = "Centred seasonal effect")
  ggsave(file.path(folder, "02_seasonal_profiles.pdf"), p2, width = 11, height = 7)
  result$Model <- factor(result$Model, levels = model_names)
  p3 <- ggplot(result, aes(Model, RMSE)) + geom_col(fill = "#0072B2") +
    coord_flip() + theme_bw(base_size = 11) + labs(x = NULL, y = "Test RMSE (noise-free)")
  ggsave(file.path(folder, "03_test_RMSE.pdf"), p3, width = 7, height = 5)
}

make_summary_figures <- function(mean_results, folder) {
  data <- mean_results
  data$Scenario <- factor(data$Scenario, levels = rev(scenarios))
  data$Model <- factor(data$Model, levels = model_names)
  data$Protocol <- factor(data$Protocol, levels = protocols)

  save_heatmap <- function(metric, title, subtitle, filename, percent = FALSE) {
    data$Value <- data[[metric]]
    data$Value[!is.finite(data$Value)] <- NA_real_
    data$Label <- ifelse(
      is.na(data$Value), "",
      if (percent) sprintf("%+.1f%%", data$Value) else sprintf("%.3f", data$Value)
    )
    p <- ggplot(data, aes(Model, Scenario, fill = Value)) +
      geom_tile(colour = "white") +
      geom_text(aes(label = Label), size = 3) +
      facet_wrap(~Protocol, ncol = 1) +
      theme_minimal(base_size = 11) +
      theme(axis.text.x = element_text(angle = 35, hjust = 1),
            panel.grid = element_blank()) +
      labs(title = title, subtitle = subtitle, x = NULL, y = NULL,
           fill = if (percent) "Reduction (%)" else "RMSE")
    if (percent) {
      p <- p + scale_fill_gradient2(
        low = "#f4a582", mid = "white", high = "#92c5de",
        midpoint = 0, na.value = "grey90"
      )
    } else {
      p <- p + scale_fill_gradient(
        low = "#f7fbff", high = "#6baed6", na.value = "grey90"
      )
    }
    height <- max(5, length(protocols) * (1.5 + 0.45 * length(scenarios)))
    ggsave(file.path(folder, filename), p, width = 12, height = height)
  }

  save_heatmap("RMSE", "Held-out prediction error",
               "Mean RMSE against the noise-free truth; lower is better",
               "summary_test_RMSE.pdf")
  save_heatmap("Seasonal_Profile_RMSE", "Seasonal pattern recovery",
               "Mean profile RMSE after removing the known generating trend; lower is better",
               "summary_seasonal_profile_RMSE.pdf")
  save_heatmap("RMSE_Reduction_vs_Linear", "Improvement over AV-Linear",
               "Mean percentage reduction in RMSE across replicates; positive is better",
               "summary_RMSE_reduction.pdf", percent = TRUE)
}

run_benchmark <- function() {
  cores <- parallel::detectCores(logical = FALSE)
  if (is.na(cores)) cores <- 1L
  workers <- min(n_chains, max_workers, max(1L, cores - 1L))
  cl <- NULL
  if (workers > 1L) {
    cl <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterCall(cl, function(path) {
      pkgload::load_all(path, export_all = FALSE, debug = FALSE, quiet = TRUE)
      NULL
    }, package_path)
  }
  cat("Chains:", n_chains, " Parallel workers:", workers, "\n")
  all_results <- list()
  all_chain_results <- list()
  for (s in seq_along(scenarios)) for (r in seq_len(n_reps)) {
    set.seed(seed + 100000L + r)
    t <- sort(sample.int(horizon, n, replace = TRUE))
    X <- features(t, period)
    set.seed(seed + 10000L * s + r)
    d <- simulate_series(scenarios[s], t, period, horizon, noise_sd)
    for (pr in seq_along(protocols)) {
      protocol <- protocols[pr]
      set.seed(seed + 1000L * pr + r)
      split <- make_split(t, train_fraction, protocol)
      key <- paste(s, r, pr, sep = "_")
      folder <- file.path(out_dir, gsub("[^A-Za-z0-9]+", "_", scenarios[s]),
                          protocol, paste0("rep_", r))
      dir.create(folder, recursive = TRUE, showWarnings = FALSE)
      predictions <- list()
      chain_rows <- list()
      for (j in seq_along(X)) {
        nm <- names(X)[j]
        cat("\n", scenarios[s], " / ", protocol, " / rep ", r, " / ", nm, "\n", sep = "")
        seeds <- seed + 1000000L * s + 10000L * r + 1000L * pr + 100L * j + seq_len(n_chains)
        args <- list(features_x = X[[j]]$x, y = d$y, train = split$train,
                     metric = X[[j]]$metric, m = m, iterations = iterations,
                     burn_in = burn_in, thin = thin, show_progress = show_progress)
        start <- proc.time()[["elapsed"]]
        chains <- if (is.null(cl)) {
          do.call(lapply, c(list(X = seeds, FUN = fit_chain), args))
        } else {
          do.call(parallel::parLapply, c(list(cl = cl, X = seeds, fun = fit_chain), args))
        }
        elapsed <- proc.time()[["elapsed"]] - start
        predictions[[nm]] <- Reduce(`+`, chains) / length(chains)
        chain_rows[[nm]] <- do.call(rbind, lapply(seq_along(chains), function(k) {
          data.frame(Scenario = scenarios[s], Protocol = protocol, Rep = r,
                     Model = nm, Chain = k, Seed = seeds[k],
                     as.list(score(d, chains[[k]], split$test)))
        }))
        cat("Elapsed seconds:", round(elapsed, 1), "\n")
        saveRDS(list(Pooled = predictions[[nm]], Chain_predictions = chains,
                     elapsed_seconds = elapsed), file.path(folder, paste0(nm, ".rds")))
      }
      a <- phase_angle(t, period)
      hdata <- data.frame(y = d$y, t = t, c = cos(a), s = sin(a))
      fit_h <- lm(y ~ t + c + s, data = hdata[split$train, ])
      predictions[["Harmonic"]] <- as.numeric(predict(fit_h, newdata = hdata))
      res <- do.call(rbind, lapply(names(predictions), function(nm) {
        data.frame(Scenario = scenarios[s], Protocol = protocol, Rep = r,
                   Model = nm, N_train = length(split$train), N_test = length(split$test),
                   as.list(score(d, predictions[[nm]], split$test)))
      }))
      baseline <- res$RMSE[res$Model == "AV-Linear"]
      res$RMSE_Reduction_vs_Linear <- if (baseline > 0) 100 * (1 - res$RMSE / baseline) else NA_real_
      rownames(res) <- NULL
      print(res[, c("Model", "RMSE", "MSE", "Seasonal_Profile_RMSE", "Within_Cycle_RMSE")])
      all_results[[key]] <- res
      all_chain_results[[key]] <- do.call(rbind, chain_rows)
      d$Sample <- ifelse(seq_len(n) %in% split$train, "Train", "Test")
      write.csv(cbind(d, as.data.frame(predictions, check.names = FALSE)),
                file.path(folder, "predictions.csv"), row.names = FALSE)
      write.csv(res, file.path(folder, "test_metrics.csv"), row.names = FALSE)
      write.csv(do.call(rbind, all_results), file.path(out_dir, "all_results.csv"), row.names = FALSE)
      write.csv(do.call(rbind, all_chain_results), file.path(out_dir, "chain_metrics.csv"), row.names = FALSE)
      if (make_plots && r == 1L) make_figures(d, predictions, split, res, scenarios[s], protocol, folder)
    }
  }
  results <- do.call(rbind, all_results)
  metrics <- c("RMSE", "MSE", "MAE", "RMSE_Observed", "Seasonal_Profile_RMSE",
               "Predicted_Profile_SD", "True_Profile_SD", "Within_Cycle_RMSE", "RMSE_Reduction_vs_Linear")
  grouping <- results[c("Scenario", "Protocol", "Model")]
  mean_results <- aggregate(results[metrics], grouping, mean, na.rm = TRUE)
  write.csv(mean_results, file.path(out_dir, "mean_results.csv"), row.names = FALSE)
  if (n_reps > 1L) {
    se <- aggregate(results[metrics], grouping, function(x) sd(x, na.rm = TRUE) / sqrt(sum(is.finite(x))))
    write.csv(se, file.path(out_dir, "split_SE.csv"), row.names = FALSE)
  }
  if (make_plots) make_summary_figures(mean_results, out_dir)
  writeLines(capture.output(sessionInfo()), file.path(out_dir, "session_info.txt"))
  print(mean_results[, c("Scenario", "Protocol", "Model", "RMSE", "MSE", "Seasonal_Profile_RMSE")], row.names = FALSE)
  invisible(mean_results)
}

results <- run_benchmark()
