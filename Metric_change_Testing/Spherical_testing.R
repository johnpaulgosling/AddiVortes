


library(ggplot2)

set.seed(123)


rad <- pi / 180

n <- 500
n_test <- 3000

m <- 200
lambda_rate <- 3
total_iter <- 5000
burn_in <- 4000
total_iter_euc <-5000
burn_in_euc<-4000


noise_sd <- 0.5

near_deg <- 30
stopifnot(near_deg > 0, near_deg <= 45)


out_dir <- "AV_spherical_same_distribution"

dir.create(out_dir, showWarnings = FALSE)


spherical_distance <- function(lat, lon, lat0, lon0) {

  z <- sin(lat) * sin(lat0) +
    cos(lat) * cos(lat0) * cos(lon - lon0)

  z <- pmax(-1, pmin(1, z))

  acos(z)
}


spherical_kernel <- function(lat, lon, lat0, lon0, ell) {

  d <- spherical_distance(
    lat, lon, lat0, lon0
  )

  exp(-d^2 / (2 * ell^2))
}


f <- function(lat, lon) {
  
  k1 <- spherical_kernel(
    lat, lon,
    lat0 = -10 * rad,
    lon0 = 174 * rad,
    ell = 14 * rad
  )
  
  k2 <- spherical_kernel(
    lat, lon,
    lat0 = 5 * rad,
    lon0 = 179 * rad,
    ell = 7 * rad
  )
  
  k3 <- spherical_kernel(
    lat, lon,
    lat0 = 15 * rad,
    lon0 = 166 * rad,
    ell = 10 * rad
  )
  
  k4 <- spherical_kernel(
    lat, lon,
    lat0 = 0,
    lon0 = 178 * rad,
    ell = 22 * rad
  )
  
  h <- sin(
    12 * sin(lat) +
      10 * cos(lat) * sin(lon - 178 * rad)
  )
  
  8 * k1 + 5 * k3 - 6 * k2 + 5 * k3 + 4 * k4 * h
}


chordal_embedding <- function(lat, lon) {

  cbind(
    u1 = cos(lat) * cos(lon),
    u2 = cos(lat) * sin(lon),
    u3 = sin(lat)
  )
}

recenter_longitude <- function(lon) {

  lon %% 360 - 180
}

restore_longitude <- function(lon_rel) {

  (lon_rel + 360) %% 360 - 180
}


simulate_data <- function(N) {
  lat <- runif(N, -30, 30) * rad
  lon <- runif(N, -180, 180) * rad
  truth <- f(lat, lon)
  response <- truth + rnorm(N, sd = noise_sd)
  list(lat = lat, lon = lon, truth = truth, response = response)
}

train <- simulate_data(n)
test <- simulate_data(n_test)

lat <- train$lat
lon <- train$lon
x <- cbind(lat, lon)
x_chord <- chordal_embedding(lat, lon)
y_true <- train$truth
y <- train$response

training_data <- data.frame(
  Latitude = lat / rad,
  Longitude = lon / rad,
  Relative_Longitude = recenter_longitude(lon / rad),
  Truth = y_true,
  Response = y
)


lat_test <- test$lat
lon_test <- test$lon
x_test <- cbind(lat_test, lon_test)
x_test_chord <- chordal_embedding(lat_test, lon_test)

y_test <- test$truth
y_test_observed <- test$response

test_data <- data.frame(
  Latitude = lat_test / rad,
  Longitude = lon_test / rad,
  Relative_Longitude = recenter_longitude(lon_test / rad),
  Truth = y_test,
  Response = y_test_observed
)

cat("Training and test counts within +/-", near_deg,
    "degrees of the date line:\n")
print(c(Training = sum(abs(training_data$Relative_Longitude) <= near_deg),
        Test = sum(abs(test_data$Relative_Longitude) <= near_deg)))


cat("\nFitting spherical AddiVortes...\n")

set.seed(101)

fit_sph <- AddiVortes(
  y = y,
  x = x,
  m = m,
  LambdaRate = lambda_rate,
  totalMCMCIter = total_iter,
  mcmcBurnIn = burn_in,
  metric = "S",
  showProgress = TRUE
)


cat("\nFitting Euclidean AddiVortes...\n")

set.seed(102)

fit_euc <- AddiVortes(
  y = y,
  x = x,
  m = m,
  LambdaRate = lambda_rate,
  totalMCMCIter = total_iter_euc,
  mcmcBurnIn = burn_in_euc,
  metric = "E",
  showProgress = TRUE
)


cat("\nFitting chordal AddiVortes...\n")

set.seed(103)

fit_chord <- AddiVortes(
  y = y,
  x = x_chord,
  m = m,
  LambdaRate = lambda_rate,
  totalMCMCIter = total_iter_euc,
  mcmcBurnIn = burn_in_euc,
  metric = "E",
  showProgress = TRUE
)


cat("\nObtaining test predictions...\n")

pred_sph <- as.numeric(
  predict(
    fit_sph,
    x_test,
    showProgress = TRUE
  )
)

pred_euc <- as.numeric(
  predict(
    fit_euc,
    x_test,
    showProgress = TRUE
  )
)

pred_chord <- as.numeric(
  predict(
    fit_chord,
    x_test_chord,
    showProgress = TRUE
  )
)

stopifnot(
  length(pred_sph) == n_test,
  length(pred_euc) == n_test,
  length(pred_chord) == n_test,
  all(is.finite(pred_sph)),
  all(is.finite(pred_euc)),
  all(is.finite(pred_chord))
)

test_data$Spherical <- pred_sph
test_data$Euclidean <- pred_euc
test_data$Chordal <- pred_chord


rmse <- function(y, pred) {

  sqrt(mean((y - pred)^2))
}

mae <- function(y, pred) {

  mean(abs(y - pred))
}

model_names <- c(
  "AV-Sph",
  "AV-Euc",
  "AV-Chord"
)

results <- data.frame(
  Model = model_names,

  RMSE = c(
    rmse(y_test, pred_sph),
    rmse(y_test, pred_euc),
    rmse(y_test, pred_chord)
  ),

  MAE = c(
    mae(y_test, pred_sph),
    mae(y_test, pred_euc),
    mae(y_test, pred_chord)
  )
)

model_predictions <- list(pred_sph, pred_euc, pred_chord)
results$RMSE_Observed <- vapply(model_predictions,
  function(p) rmse(y_test_observed, p), numeric(1))
results$MAE_Observed <- vapply(model_predictions,
  function(p) mae(y_test_observed, p), numeric(1))

near_test <- abs(test_data$Relative_Longitude) <= near_deg
if (any(near_test)) {
  near_results <- data.frame(
    Model = model_names,
    N_Test = sum(near_test),
    RMSE = vapply(model_predictions, function(p)
      rmse(y_test[near_test], p[near_test]), numeric(1)),
    MAE = vapply(model_predictions, function(p)
      mae(y_test[near_test], p[near_test]), numeric(1)),
    RMSE_Observed = vapply(model_predictions, function(p)
      rmse(y_test_observed[near_test], p[near_test]), numeric(1)),
    MAE_Observed = vapply(model_predictions, function(p)
      mae(y_test_observed[near_test], p[near_test]), numeric(1))
  )
  cat("\nNear-date-line test results (same-distribution subset):\n")
  print(near_results, digits = 4)
} else {
  warning("No test observations in the near-date-line diagnostic window.")
}

results$RMSE_Reduction <- 100 * (
  1 - results$RMSE / results$RMSE[2]
)

results$MAE_Reduction <- 100 * (
  1 - results$MAE / results$MAE[2]
)

cat("\n============================================\n")
cat("FULL TEST SET RESULTS (NOISE-FREE TRUTH)\n")
cat("============================================\n")

print(results, digits = 4)

cat(
  "\nSpherical improvement over Euclidean:",
  round(
    100 * (1 - results$RMSE[1] / results$RMSE[2]),
    2
  ),
  "%\n"
)

cat(
  "Spherical improvement over Chordal:",
  round(
    100 * (1 - results$RMSE[1] / results$RMSE[3]),
    2
  ),
  "%\n"
)



grid <- expand.grid(
  Longitude = seq(-45, 45, by = 1),
  Latitude = seq(-30, 30, by = 1)
)

lat_grid <- grid$Latitude * rad

lon_grid <- restore_longitude(
  grid$Longitude
) * rad

grid$Truth <- f(lat_grid, lon_grid)

x_grid <- cbind(
  lat_grid,
  lon_grid
)

x_grid_chord <- chordal_embedding(
  lat_grid,
  lon_grid
)


cat("\nPredicting spherical regression surface...\n")

grid$Spherical <- as.numeric(
  predict(
    fit_sph,
    x_grid,
    showProgress = TRUE
  )
)

cat("\nPredicting Euclidean regression surface...\n")

grid$Euclidean <- as.numeric(
  predict(
    fit_euc,
    x_grid,
    showProgress = TRUE
  )
)

cat("\nPredicting chordal regression surface...\n")

grid$Chordal <- as.numeric(
  predict(
    fit_chord,
    x_grid_chord,
    showProgress = TRUE
  )
)

stopifnot(
  all(is.finite(grid$Spherical)),
  all(is.finite(grid$Euclidean)),
  all(is.finite(grid$Chordal))
)


plot_data <- rbind(

  data.frame(
    Longitude = grid$Longitude,
    Latitude = grid$Latitude,
    Model = "True surface",
    Value = grid$Truth,
    Truth = grid$Truth
  ),

  data.frame(
    Longitude = grid$Longitude,
    Latitude = grid$Latitude,
    Model = "AV-Sph",
    Value = grid$Spherical,
    Truth = grid$Truth
  ),

  data.frame(
    Longitude = grid$Longitude,
    Latitude = grid$Latitude,
    Model = "AV-Euc",
    Value = grid$Euclidean,
    Truth = grid$Truth
  ),

  data.frame(
    Longitude = grid$Longitude,
    Latitude = grid$Latitude,
    Model = "AV-Chord",
    Value = grid$Chordal,
    Truth = grid$Truth
  )
)

plot_data$Model <- factor(
  plot_data$Model,
  levels = c(
    "True surface",
    "AV-Sph",
    "AV-Euc",
    "AV-Chord"
  )
)


model_colours <- c(
  "True surface" = "black",
  "AV-Sph" = "#009E73",
  "AV-Euc" = "#D55E00",
  "AV-Chord" = "#0072B2"
)

model_lines <- c(
  "True surface" = "solid",
  "AV-Sph" = "solid",
  "AV-Euc" = "dashed",
  "AV-Chord" = "dotdash"
)

paper_theme <- theme_bw(base_size = 13) +

  theme(
    panel.grid = element_blank(),
    strip.background = element_rect(
      fill = "grey95",
      colour = "grey30"
    ),
    strip.text = element_text(face = "bold"),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 11)
  )

date_line <- geom_vline(
  xintercept = 0,
  linetype = "dashed",
  colour = "black",
  linewidth = 0.5
)

save_figure <- function(p, filename, width, height) {

  print(p)

  ggsave(
    filename = file.path(
      out_dir,
      paste0(filename, ".pdf")
    ),
    plot = p,
    width = width,
    height = height
  )

  ggsave(
    filename = file.path(
      out_dir,
      paste0(filename, ".png")
    ),
    plot = p,
    width = width,
    height = height,
    dpi = 300,
    bg = "white"
  )
}


sampling_data <- rbind(
  data.frame(Longitude = training_data$Relative_Longitude,
             Latitude = training_data$Latitude, Sample = "Training"),
  data.frame(Longitude = test_data$Relative_Longitude,
             Latitude = test_data$Latitude, Sample = "Test")
)
sampling_data <- subset(sampling_data, abs(Longitude) <= 45)
sampling_data$Sample <- factor(sampling_data$Sample,
                               levels = c("Training", "Test"))

p0 <- ggplot(sampling_data, aes(Longitude, Latitude, colour = Sample)) +
  date_line +
  geom_point(size = 1.4, alpha = 0.75) +
  scale_colour_manual(values = c(Training = "#0072B2", Test = "#D55E00")) +
  scale_x_continuous(breaks = seq(-45, 45, 15)) +
  coord_fixed(xlim = c(-45, 45), ylim = c(-30, 30)) +
  labs(x = "Longitude relative to date line (degrees)",
       y = "Latitude (degrees)", colour = NULL) +
  paper_theme + theme(legend.position = "bottom")

save_figure(p0, "00_sampling_design", width = 8, height = 5)


response_limit <- max(
  abs(plot_data$Value),
  .Machine$double.eps
)

p1 <- ggplot(
  plot_data,
  aes(
    x = Longitude,
    y = Latitude,
    fill = Value
  )
) +

  geom_raster() +

  date_line +

  facet_wrap(
    ~Model,
    ncol = 2
  ) +

  scale_fill_gradient2(
    low = "#2166AC",
    mid = "#F7F7F7",
    high = "#B2182B",
    midpoint = 0,
    limits = c(
      -response_limit,
      response_limit
    ),
    name = "Response"
  ) +

  scale_x_continuous(
    breaks = seq(-45, 45, 15)
  ) +

  labs(
    x = "Longitude relative to date line (degrees)",
    y = "Latitude (degrees)"
  ) +

  coord_fixed() +

  paper_theme

save_figure(
  p1,
  "01_prediction_heatmaps",
  width = 9,
  height = 7
)


plot_data$Absolute_Error <- abs(
  plot_data$Value - plot_data$Truth
)

error_data <- subset(
  plot_data,
  Model != "True surface" &
    Longitude >= -near_deg &
    Longitude <= near_deg &
    Latitude >= -30 &
    Latitude <= 30
)

error_data$Model <- factor(
  error_data$Model,
  levels = model_names
)

p2 <- ggplot(
  error_data,
  aes(
    x = Longitude,
    y = Latitude,
    fill = Absolute_Error
  )
) +

  geom_raster() +

  facet_wrap(
    ~Model,
    nrow = 1
  ) +

  scale_fill_viridis_c(
    option = "magma",
    name = "Absolute error"
  ) +

  scale_x_continuous(
    breaks = seq(-near_deg, near_deg, length.out = 5)
  ) +

  labs(
    x = "Longitude relative to date line (degrees)",
    y = "Latitude (degrees)"
  ) +

  coord_fixed() +

  paper_theme

save_figure(
  p2,
  "02_absolute_error_heatmaps",
  width = 9,
  height = 5
)



grid$Error_Sph <- abs(
  grid$Truth - grid$Spherical
)

grid$Error_Euc <- abs(
  grid$Truth - grid$Euclidean
)

grid$Error_Chord <- abs(
  grid$Truth - grid$Chordal
)

grid$Gain_Euc <- grid$Error_Euc -
  grid$Error_Sph

grid$Gain_Chord <- grid$Error_Chord -
  grid$Error_Sph

advantage_data <- rbind(

  data.frame(
    Longitude = grid$Longitude,
    Latitude = grid$Latitude,
    Comparison = "Spherical vs Euclidean",
    Improvement = grid$Gain_Euc
  ),

  data.frame(
    Longitude = grid$Longitude,
    Latitude = grid$Latitude,
    Comparison = "Spherical vs Chordal",
    Improvement = grid$Gain_Chord
  )
)

advantage_data <- subset(
  advantage_data,
  Longitude >= -near_deg &
    Longitude <= near_deg &
    Latitude >= -30 &
    Latitude <= 30
)

advantage_data$Comparison <- factor(
  advantage_data$Comparison,
  levels = c(
    "Spherical vs Euclidean",
    "Spherical vs Chordal"
  )
)

gain_limit <- max(
  abs(advantage_data$Improvement),
  .Machine$double.eps
)

p3 <- ggplot(
  advantage_data,
  aes(
    x = Longitude,
    y = Latitude,
    fill = Improvement
  )
) +

  geom_raster() +

  facet_wrap(
    ~Comparison,
    nrow = 1
  ) +

  scale_fill_gradient2(
    low = "#B2182B",
    mid = "#F7F7F7",
    high = "#2166AC",
    midpoint = 0,
    limits = c(
      -gain_limit,
      gain_limit
    ),
    name = "Error reduction"
  ) +

  scale_x_continuous(
    breaks = seq(-near_deg, near_deg, length.out = 5)
  ) +

  labs(
    x = "Longitude relative to date line (degrees)",
    y = "Latitude (degrees)",
    subtitle = paste(
      "Blue: spherical performs better;",
      "red: alternative performs better"
    )
  ) +

  coord_fixed() +

  paper_theme

save_figure(
  p3,
  "03_spherical_advantage",
  width = 8,
  height = 5
)


cross_data <- subset(
  plot_data,
  Latitude %in% c(-10, 0, 10) &
    Longitude >= -30 &
    Longitude <= 30
)

p4 <- ggplot(
  cross_data,
  aes(
    x = Longitude,
    y = Value,
    colour = Model,
    linetype = Model
  )
) +

  date_line +

  geom_line(
    linewidth = 0.9
  ) +

  facet_wrap(
    ~Latitude,
    ncol = 1,
    labeller = label_both
  ) +

  scale_colour_manual(
    values = model_colours
  ) +

  scale_linetype_manual(
    values = model_lines
  ) +

  scale_x_continuous(
    breaks = seq(-30, 30, 10)
  ) +

  labs(
    x = "Longitude relative to date line (degrees)",
    y = "Regression function",
    colour = NULL,
    linetype = NULL
  ) +

  paper_theme +

  theme(
    legend.position = "bottom"
  )

save_figure(
  p4,
  "04_cross_sections",
  width = 8,
  height = 8
)


error_data$Squared_Error <- (
  error_data$Value - error_data$Truth
)^2

distance_results <- aggregate(
  Squared_Error ~ Longitude + Model,
  data = error_data,
  FUN = mean
)

distance_results$RMSE <- sqrt(
  distance_results$Squared_Error
)

p5 <- ggplot(
  distance_results,
  aes(
    x = Longitude,
    y = RMSE,
    colour = Model,
    linetype = Model
  )
) +

  geom_line(
    linewidth = 1
  ) +

  geom_point(
    size = 1.8
  ) +

  date_line +

  scale_colour_manual(
    values = model_colours[model_names]
  ) +

  scale_linetype_manual(
    values = model_lines[model_names]
  ) +

  scale_x_continuous(
    breaks = seq(-near_deg, near_deg, length.out = 5)
  ) +

  labs(
    x = "Longitude relative to date line (degrees)",
    y = "Grid RMSE (noise-free truth)",
    colour = NULL,
    linetype = NULL
  ) +

  paper_theme +

  theme(
    legend.position = "bottom"
  )

save_figure(
  p5,
  "05_rmse_by_longitude",
  width = 8,
  height = 5
)


scatter_data <- rbind(

  data.frame(
    Truth = y_test,
    Prediction = pred_sph,
    Model = "AV-Sph"
  ),

  data.frame(
    Truth = y_test,
    Prediction = pred_euc,
    Model = "AV-Euc"
  ),

  data.frame(
    Truth = y_test,
    Prediction = pred_chord,
    Model = "AV-Chord"
  )
)

scatter_data$Model <- factor(
  scatter_data$Model,
  levels = model_names
)

axis_limits <- range(
  scatter_data$Truth,
  scatter_data$Prediction
)

annotation_data <- data.frame(
  Model = factor(
    results$Model,
    levels = model_names
  ),
  Label = paste0(
    "RMSE = ",
    round(results$RMSE, 3)
  )
)

p6 <- ggplot(
  scatter_data,
  aes(
    x = Truth,
    y = Prediction,
    colour = Model
  )
) +

  geom_point(
    alpha = 0.5,
    size = 1.5
  ) +

  geom_abline(
    intercept = 0,
    slope = 1,
    colour = "black",
    linewidth = 0.7,
    linetype = "dashed"
  ) +

  geom_text(
    data = annotation_data,
    aes(
      x = -Inf,
      y = Inf,
      label = Label
    ),
    inherit.aes = FALSE,
    hjust = -0.15,
    vjust = 1.5,
    size = 3.8
  ) +

  facet_wrap(
    ~Model,
    nrow = 1
  ) +

  scale_colour_manual(
    values = model_colours[model_names]
  ) +

  coord_fixed(
    xlim = axis_limits,
    ylim = axis_limits
  ) +

  labs(
    x = "True regression function",
    y = "Predicted regression function"
  ) +

  paper_theme +

  theme(
    legend.position = "none"
  )

save_figure(
  p6,
  "06_predicted_vs_true",
  width = 10,
  height = 4
)


near_grid <- subset(
  grid,
  Longitude >= -near_deg &
    Longitude <= near_deg &
    Latitude >= -30 &
    Latitude <= 30
)


pct_better_euc <- 100 * mean(
  near_grid$Error_Sph <
    near_grid$Error_Euc
)

pct_better_chord <- 100 * mean(
  near_grid$Error_Sph <
    near_grid$Error_Chord
)

pct_best <- 100 * mean(
  near_grid$Error_Sph <
    near_grid$Error_Euc &
    near_grid$Error_Sph <
    near_grid$Error_Chord
)

cat("\n============================================\n")
cat("SPATIAL PERFORMANCE DIAGNOSTICS\n")
cat("============================================\n")

cat(
  "\nPercentage of near-date-line grid locations",
  "where spherical outperforms Euclidean:",
  round(pct_better_euc, 2),
  "%\n"
)

cat(
  "\nPercentage of near-date-line grid locations",
  "where spherical outperforms Chordal:",
  round(pct_better_chord, 2),
  "%\n"
)

cat(
  "\nPercentage of near-date-line grid locations",
  "where spherical is strictly the best method:",
  round(pct_best, 2),
  "%\n"
)


library(dbarts)

fit_bart <- dbarts::bart(
  x.train = x,
  y.train = y,
  x.test = x_test,
  ntree = m,
  nskip = burn_in,
  ndpost = total_iter - burn_in,
  verbose = FALSE
)

pred_bart <- fit_bart$yhat.test.mean

fit_bart_chord <- dbarts::bart(
  x.train = x_chord,
  y.train = y,
  x.test = x_test_chord,
  ntree = m,
  nskip = burn_in,
  ndpost = total_iter - burn_in,
  verbose = FALSE
)

pred_bart_chord <- fit_bart_chord$yhat.test.mean

mse <- function(y, pred) {
  mean((y - pred)^2)
}

rmse <- function(y, pred) {
  sqrt(mean((y - pred)^2))
}

predictions <- list(
  "AV-Sph"     = pred_sph,
  "AV-Euc"     = pred_euc,
  "AV-Chord"   = pred_chord,
  "BART-Raw"   = pred_bart,
  "BART-Chord" = pred_bart_chord
)

results <- data.frame(
  Model = names(predictions),
  RMSE = sapply(predictions, function(p) rmse(y_test, p)),
  MSE  = sapply(predictions, function(p) mse(y_test, p)),
  row.names = NULL
)

print(results)

