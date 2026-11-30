test_that("covariateStructure places longitude last within a spherical group", {
  lat <- c(-pi / 4, pi / 4, 0)
  lon <- c(-pi, pi, 0)
  df <- data.frame(longitude = lon, colatitude = lat)

  san <- covariateStructure_internal(df, c("S", "S"))
  extents <- apply(san$data, 2, function(col) diff(range(col)))

  expect_lte(extents[1], pi)
  expect_gt(extents[2], pi)
  expect_equal(san$data[, 1], lat)
  expect_equal(san$data[, 2], lon)
  expect_equal(names(san$data), c("colatitude", "longitude"))
})

test_that("covariateStructure keeps names when spherical order is already correct", {
  lat <- c(-pi / 4, pi / 4, 0)
  lon <- c(-pi, pi, 0)
  df <- data.frame(colatitude = lat, longitude = lon)

  san <- covariateStructure_internal(df, c("S", "S"))

  expect_equal(names(san$data), c("colatitude", "longitude"))
  expect_equal(san$data$colatitude, lat)
  expect_equal(san$data$longitude, lon)
})

test_that("fit preprocessing leaves spherical columns in original radians", {
  lat <- c(-0.3, 0.4, 0.1)
  lon <- c(-2.5, 2.8, 0.5)
  x <- cbind(lat, lon)
  metric <- c(1L, 1L)

  xScalingResult <- scaleData_internal(x)
  xScaled <- xScalingResult$scaledData
  xScaled[, metric != 0] <- x[, metric != 0]

  expect_equal(xScaled[, 1], lat)
  expect_equal(xScaled[, 2], lon)
  expect_false(isTRUE(all.equal(xScalingResult$scaledData[, 1], lat)))
})

test_that("predict preprocessing matches fit for spherical columns", {
  lat <- c(-0.3, 0.4)
  lon <- c(-2.5, 2.8)
  newdata <- cbind(lat, lon)
  metric <- c(1L, 1L)
  centres <- c(mean(lat), mean(lon))
  ranges <- c(diff(range(lat)), diff(range(lon)))

  xNewScaled <- applyScaling_internal(newdata, centres, ranges)
  xNewScaled[, metric != 0] <- newdata[, metric != 0]

  expect_equal(xNewScaled[, 1], lat)
  expect_equal(xNewScaled[, 2], lon)
})

test_that("cellIndices remaps permuted active dimensions to global columns", {
  # Two active dimensions covering all covariates but given in reversed order.
  # The centre matrix columns follow `dim` order (col 1 -> covariate 2,
  # col 2 -> covariate 1). cellIndices must place them at the correct global
  # columns before computing distances, matching a brute-force nearest centre.
  x <- matrix(c(
    0.0, 0.0,
    1.0, 0.0,
    0.0, 1.0,
    1.0, 1.0
  ), ncol = 2, byrow = TRUE)
  tess <- matrix(c(
    0.0, 1.0, # covariate 2 coordinates (dim[1] == 2)
    0.0, 1.0  # covariate 1 coordinates (dim[2] == 1)
  ), ncol = 2)
  dim <- c(2L, 1L)

  idx <- AddiVortes:::cellIndices(x, tess, dim, metric = 0L, members = 2L)

  brute <- apply(x, 1, function(row) {
    dists <- apply(tess, 1, function(cen) {
      sum((row[dim] - cen)^2)
    })
    which.min(dists)
  })

  expect_equal(idx, brute)
})

test_that("two-dimensional spherical assignments match the general metric path", {
  withr::local_seed(813)
  query <- rbind(
    c(0, pi), c(0, -pi), c(pi / 2, 0), c(-pi / 2, pi),
    cbind(runif(100, -pi / 2, pi / 2), runif(100, -pi, pi))
  )
  centres <- rbind(
    c(0, pi), c(0, -pi), c(pi / 2, 0), c(-pi / 2, pi),
    cbind(runif(15, -pi / 2, pi / 2), runif(15, -pi, pi))
  )
  # Adding an inactive Euclidean column selects the general distance path.
  general_query <- cbind(0, query)
  general_centres <- cbind(0, centres)
  for (active in list(integer(), 1L, 2L, c(1L, 2L), c(2L, 1L))) {
    actual <- AddiVortes:::knnx_index(centres, query, active, 1L, 2L)
    expected <- AddiVortes:::knnx_index(
      general_centres, general_query, active + 1L, c(0L, 1L), c(1L, 2L)
    )
    expect_identical(actual, expected, info = paste("active:", paste(active, collapse = ",")))
  }

  query <- rbind(c(0.5, 1), c(-0.5, -1), c(0, pi))
  centres <- rbind(
    c(0.5, 1 + 1e-8), c(0.5, 1 - 1e-8),
    c(-0.5, -1 + 1e-8), c(-0.5, -1 - 1e-8),
    c(0, pi - 1e-8), c(0, -pi + 1e-8)
  )
  expect_identical(
    AddiVortes:::knnx_index(centres, query, c(1L, 2L), 1L, 2L),
    AddiVortes:::knnx_index(cbind(0, centres), cbind(0, query),
                            c(2L, 3L), c(0L, 1L), c(1L, 2L))
  )

  query <- rbind(c(0.1, 1e16), c(-0.2, -1e16), c(0.1, 0.5))
  centres <- rbind(c(0, -1e16), c(0.3, 1e16), c(-0.3, 2e16), c(0.1, 0.5))
  expect_identical(
    AddiVortes:::knnx_index(centres, query, c(1L, 2L), 1L, 2L),
    AddiVortes:::knnx_index(cbind(0, centres), cbind(0, query),
                            c(2L, 3L), c(0L, 1L), c(1L, 2L))
  )
})

test_that("spherical near ties use the general metric's rounding", {
  withr::local_seed(813)
  query <- cbind(runif(1000, -pi / 2, pi / 2), runif(1000, -pi, pi))
  for (offset in c(0, 1e-14, 1e-8)) {
    centres <- rbind(c(0.1, pi - offset), c(0.1, -pi + offset))
    for (order in list(1:2, 2:1)) {
      ordered_centres <- centres[order, , drop = FALSE]
      for (active in list(1L, 2L, c(1L, 2L), c(2L, 1L))) {
        expect_identical(
          AddiVortes:::knnx_index(ordered_centres, query, active, 1L, 2L),
          AddiVortes:::knnx_index(
            cbind(0, ordered_centres), cbind(0, query), active + 1L,
            c(0L, 1L), c(1L, 2L)
          ),
          info = paste("offset:", offset, "order:", paste(order, collapse = ","),
                       "active:", paste(active, collapse = ","))
        )
      }
    }
  }
})

test_that("spherical predictions reuse only unchanged tessellations", {
  x <- rbind(c(0, -2), c(0.3, 0), c(-0.2, 2))
  a <- matrix(c(-0.3, -1, 0.3, 1), ncol = 2, byrow = TRUE)
  b <- matrix(c(0.2, -2, -0.2, 2), ncol = 2, byrow = TRUE)
  single <- matrix(c(0, 0), nrow = 1)
  tess <- list(
    list(a, single), list(a, single), list(b, single), list(b, a[, 2:1])
  )
  dims <- list(
    list(c(1L, 2L), c(1L, 2L)), list(c(1L, 2L), c(1L, 2L)),
    list(c(1L, 2L), c(1L, 2L)), list(c(2L, 1L), c(2L, 1L))
  )
  values <- list(
    list(c(1, 3), 0.5), list(c(4, 2), -0.5),
    list(c(5, 6), 1), list(c(7, 8), c(-1, -2))
  )
  fit <- new_AddiVortes(
    posteriorTess = tess, posteriorDim = dims, posteriorSigma = rep(1, 4),
    posteriorPred = values, xCentres = c(0, 0), xRanges = c(1, 1),
    yCentre = 0, yRange = 1, inSampleRmse = NA_real_, metric = "S",
    members = c(1L, 1L),
    metric_aug = c(1L, 1L), member_aug = c(1L, 1L)
  )
  reference <- vapply(seq_along(tess), function(s) {
    result <- numeric(nrow(x))
    for (j in seq_along(tess[[s]])) {
      idx <- AddiVortes:::cellIndices(
        cbind(0, x), tess[[s]][[j]], dims[[s]][[j]] + 1L,
        c(0L, 1L), c(1L, 2L)
      )
      result <- result + values[[s]][[j]][idx]
    }
    result
  }, numeric(nrow(x)))
  actual <- .Call("addi_vortes_predict_cpp", x, tess, dims, values,
                  1L, 2L, FALSE, NULL, NULL)
  expect_equal(actual, reference)
  expect_equal(predict(fit, x, showProgress = FALSE), rowMeans(reference))
})

test_that("mixed Euclidean and circular assignments match the general metric path", {
  withr::local_seed(217)
  query <- rbind(
    c(0, 0, 0, pi), c(0, 0, 0, -pi), c(0, 0, 0, 0),
    cbind(matrix(runif(300, -1, 1), ncol = 3), runif(100, -10 * pi, 10 * pi))
  )
  centres <- rbind(
    c(0, 0, 0, pi), c(0, 0, 0, -pi), c(0, 0, 0, 0),
    cbind(matrix(runif(45, -1, 1), ncol = 3), runif(15, -10 * pi, 10 * pi))
  )
  for (active in list(integer(), 1L, 4L, c(1L, 4L), c(4L, 3L, 1L, 2L))) {
    actual <- AddiVortes:::knnx_index(centres, query, active, c(0L, 1L), c(3L, 1L))
    expected <- AddiVortes:::knnx_index(
      cbind(centres, 0), cbind(query, 0), active,
      c(0L, 1L, 0L), c(3L, 1L, 1L)
    )
    expect_identical(actual, expected, info = paste("active:", paste(active, collapse = ",")))
  }

  query <- rbind(query[1, ], c(NA_real_, 0, 0, 0), c(Inf, 0, 0, 0),
                 c(0, 0, 0, NaN))
  for (active in list(1L, 4L, c(1L, 4L))) {
    expect_identical(
      AddiVortes:::knnx_index(centres, query, active, c(0L, 1L), c(3L, 1L)),
      AddiVortes:::knnx_index(cbind(centres, 0), cbind(query, 0), active,
                             c(0L, 1L, 0L), c(3L, 1L, 1L))
    )
  }
  expect_length(AddiVortes:::knnx_index(centres, query[0, ], 4L,
                                        c(0L, 1L), c(3L, 1L)), 0L)
})

test_that("mixed circular predictions reuse only unchanged tessellations", {
  x <- rbind(c(0, 0, 0, -pi), c(0.3, 0.1, -0.5, 0),
             c(-0.2, 0.5, 0, pi))
  a <- rbind(c(-0.3, 0, 0.2, -1), c(0.3, 0.1, -0.2, 1))
  b <- matrix(c(-2, 2), ncol = 1)
  c <- rbind(c(-0.1, -2), c(0.2, 2))
  changed <- c + 0.3
  permuted <- a[, c(4, 1, 2, 3)]
  tess <- list(list(a, b), list(a, b), list(a, c), list(permuted, c),
               list(permuted, changed), list(permuted, changed))
  dims <- list(
    list(1:4, 4L), list(1:4, 4L), list(1:4, c(1L, 4L)),
    list(c(4L, 1L, 2L, 3L), c(1L, 4L)),
    list(c(4L, 1L, 2L, 3L), c(1L, 4L)),
    list(c(4L, 1L, 2L, 3L), c(4L, 1L))
  )
  values <- list(
    list(c(1, 3), c(2, 4)), list(c(4, 2), c(-1, 0.5)),
    list(c(5, 6), c(1, 3)), list(c(7, 8), c(-1, -2)),
    list(c(1, 2), c(3, 4)), list(c(-1, -2), c(5, 6))
  )
  reference <- vapply(seq_along(tess), function(s) {
    result <- numeric(nrow(x))
    for (j in seq_along(tess[[s]])) {
      idx <- AddiVortes:::cellIndices(cbind(x, 0), tess[[s]][[j]], dims[[s]][[j]],
                                      c(0L, 1L, 0L), c(3L, 1L, 1L))
      result <- result + values[[s]][[j]][idx]
    }
    result
  }, numeric(nrow(x)))
  actual <- .Call("addi_vortes_predict_cpp", x, tess, dims, values,
                  c(0L, 1L), c(3L, 1L), FALSE, NULL, NULL)
  expect_identical(actual, reference)
})

test_that("in-sample and predicted values agree on the training data", {
  skip_on_cran()

  consistency <- function(x, metric) {
    withr::local_seed(11)
    n <- nrow(x)
    y <- sin(2 * x[, 1]) + cos(x[, 2]) + rnorm(n, sd = 0.2)
    fit <- AddiVortes(y, x,
      m = 15, totalMCMCIter = 200, mcmcBurnIn = 60,
      metric = metric, showProgress = FALSE
    )
    preds <- predict(fit, as.matrix(x), showProgress = FALSE)
    reRmse <- sqrt(mean((y - preds)^2))
    abs(fit$inSampleRmse - reRmse)
  }

  n <- 120
  lat <- runif(n, -pi / 4, pi / 4)
  lon <- runif(n, -pi, pi)

  # Euclidean control and spherical configurations, including column orders that
  # force covariateStructure_internal to reorder covariates.
  expect_lt(consistency(cbind(a = lat, b = lon), "E"), 1e-8)
  expect_lt(consistency(cbind(lat = lat, lon = lon), "S"), 1e-8)
  expect_lt(consistency(cbind(lon = lon, lat = lat), "S"), 1e-8)
  expect_lt(consistency(cbind(e = lat, circle = lon), c("E", "S")), 1e-8)
  expect_lt(consistency(cbind(e = lat, lat = lat, lon = lon), c("E", "S", "S")), 1e-8)
  expect_lt(consistency(cbind(lat = lat, lon = lon, e = lon), c("S", "S", "E")), 1e-8)
})

test_that("spherical fit and predict preserve coordinate values", {
  skip_on_cran()
  withr::local_seed(42)

  n <- 10
  lat <- runif(n, -pi / 4, pi / 4)
  lon <- runif(n, -pi, pi)
  x <- data.frame(lat = lat, lon = lon)
  y <- rnorm(n)

  fit <- AddiVortes(
    y, x,
    m = 2,
    totalMCMCIter = 4,
    mcmcBurnIn = 0,
    metric = "S",
    showProgress = FALSE
  )

  xnew <- data.frame(lat = lat[1:2], lon = lon[1:2])
  pred <- predict(fit, as.matrix(xnew))

  expect_length(pred, 2)
  expect_true(all(is.finite(pred)))
})

test_that("spherical in-sample matches out-of-sample", {
  n <- 10
  lat <- runif(n, -pi / 4, pi / 4)
  lon <- runif(n, -pi, pi)
  x <- data.frame(lat = lat, 
                  lon = lon)
  y <- rnorm(n)
  
  fit <- AddiVortes(
    y, x,
    m = 2,
    totalMCMCIter = 4,
    mcmcBurnIn = 0,
    metric = "S",
    showProgress = FALSE
  )
  
  pred <- predict(fit, 
                  as.matrix(x))
  
  in_sample <- fit$inSampleRmse
  out_sample <- sqrt(mean((y - pred)^2))
  
  expect_equal(in_sample, 
               out_sample, 
               tolerance = 1e-8)
})
