# run() on the class rather than the wrapper, to reach the plots' own data
analysis <- function(data, ...) {
    options <- regInspect:::regInspectOptions$new(...)
    a <- regInspect:::regInspectClass$new(options = options, data = data)
    a$run()
    a
}

# the points and the line of the first marginal means plot
emmPlotData <- function(a) {
    state <- a$results$models[[1]]$emm[[1]]$emmPlot$state
    list(
        line = state$data,
        names = state$names,
        points = a$.__enclos_env__$private$.emmPointData(
            1, state$term, state$termB64, state$names, state$data))
}

testthat::test_that("collinear predictors give a warning, and every estimate its own interval", {

    set.seed(3)
    data <- data.frame(x1 = rnorm(40), x3 = rnorm(40))
    data$x2 <- 2 * data$x1
    data$y <- data$x1 + data$x3 + rnorm(40)

    a <- analysis(data, dep = "y", covs = c("x1", "x2", "x3"),
        blocks = list(list("x1", "x2", "x3")), ci = TRUE, stdEst = TRUE, ciStdEst = TRUE,
        anova = TRUE, collin = TRUE)
    coef <- a$results$models[[1]]$coef$asDF
    expected <- confint(lm(y ~ x1 + x3, data))

    testthat::expect_equal(coef$lower[c(1, 2, 4)], unname(expected[, 1]))
    testthat::expect_equal(coef$upper[c(1, 2, 4)], unname(expected[, 2]))
    testthat::expect_true(is.nan(coef$est[3]))
    testthat::expect_true(all(coef$stdEstLower[c(2, 4)] < coef$stdEst[c(2, 4)]))
    testthat::expect_output(print(a$results), "singularity")
})

testthat::test_that("partial residuals lie around the plotted line with interactions", {

    set.seed(1)
    n <- 200
    data <- data.frame(x = rnorm(n), z = rnorm(n, 5), f = factor(sample(c("m", "w", "k"), n, TRUE, c(.6, .3, .1))))
    data$y <- data$x + data$z + 2 * data$x * data$z + 3 * data$x * (data$f == "w") + rnorm(n)
    blocks <- list(list("x", "z", "f", c("x", "z"), c("x", "f")))
    ref <- list(list(var = "f", ref = "m"))
    residuals <- unname(residuals(lm(y ~ x + z + f + x:z + x:f, data)))

    for (weights in c(TRUE, FALSE)) {
        plot <- emmPlotData(analysis(data, dep = "y", covs = c("x", "z"), factors = "f",
            blocks = blocks, refLevels = ref, emMeans = list("x"), emmWeights = weights))
        x <- plot$names$x
        line <- approx(plot$line[[x]], plot$line$emmean, plot$points[[x]])$y
        testthat::expect_equal(plot$points$.y - line, residuals)
        slope <- coef(lm(plot$line$emmean ~ plot$line[[x]]))[[2]]
        testthat::expect_equal(coef(lm(plot$points$.y ~ plot$points[[x]]))[[2]], slope, tolerance = .1)
    }

    plot <- emmPlotData(analysis(data, dep = "y", covs = c("x", "z"), factors = "f",
        blocks = blocks, refLevels = ref, emMeans = list(c("x", "f"))))
    testthat::expect_false(anyNA(plot$points$.y))
    for (level in levels(data$f)) {
        line <- plot$line[plot$line[[plot$names$lines]] == level, ]
        obs <- data$f == level
        at <- approx(line[[plot$names$x]], line$emmean, data$x[obs])$y
        testthat::expect_equal(plot$points$.y[obs] - at, residuals[obs])
    }

    plot <- emmPlotData(analysis(data, dep = "y", covs = c("x", "z"), factors = "f",
        blocks = blocks, refLevels = ref, emMeans = list("f")))
    at <- plot$line$emmean[match(data$f, plot$line[[plot$names$x]])]
    testthat::expect_equal(plot$points$.y - at, residuals)
})

testthat::test_that("with a single predictor partial residuals are the raw values", {

    plot <- emmPlotData(analysis(mtcars, dep = "mpg", covs = "wt", blocks = list(list("wt")), emMeans = list("wt")))
    testthat::expect_equal(plot$points$.y, mtcars$mpg)
})

testthat::test_that("the VIF column says when it shows GVIF^(1/(2*df))", {

    data <- mtcars
    data$cyl <- factor(data$cyl)
    a <- analysis(data, dep = "mpg", covs = c("wt", "hp"), factors = "cyl", collin = TRUE,
        blocks = list(list("wt", "hp", "cyl")), refLevels = list(list(var = "cyl", ref = "4")))
    testthat::expect_output(print(a$results$models[[1]]$assump$collin), "GVIF")

    a <- analysis(data, dep = "mpg", covs = c("wt", "hp"), collin = TRUE, blocks = list(list("wt", "hp")))
    testthat::expect_false(any(grepl("GVIF", capture.output(print(a$results$models[[1]]$assump$collin)))))
})

testthat::test_that("the sample size note is translated", {

    options <- regInspect:::regInspectOptions$new(dep = "mpg", covs = "wt", blocks = list(list("wt")))
    options$.__enclos_env__$private$.lang <- "es"
    a <- regInspect:::regInspectClass$new(options = options, data = mtcars)
    a$run()
    testthat::expect_output(print(a$results$modelFit), "Modelos estimados")
})

testthat::test_that("long plot captions are wrapped", {

    a <- analysis(mtcars, dep = "mpg", covs = c("wt", "hp"), blocks = list(list("wt", "hp")),
        emMeans = list(c("wt", "hp")))
    image <- a$results$models[[1]]$emm[[1]]$emmPlot
    plot <- a$.__enclos_env__$private$.emmPlot(image, ggplot2::theme_bw(),
        list(bw = FALSE, color = c("black", "black"), fill = c("white", "grey")))
    lines <- strsplit(plot$labels$caption, "\n")[[1]]
    testthat::expect_true(all(nchar(lines) <= 70))
})
