# Detailed regression tests: run locally and on CI (NOT_CRAN=true), skipped
# on CRAN to keep its check time short. The core suite runs everywhere.
skip_on_cran()

# Separation ---------------------------------------------------------------

# Profile-likelihood end of level b against a separated reference level, from
# the binomial likelihood itself: n rows of `s` in a, z of n events in b.
profile_end <- function(link, s, n, z) {
  ll <- function(x, up) switch(link,
    probit = stats::pnorm(x, lower.tail = up, log.p = TRUE),
    cloglog = if (up) log(-expm1(-exp(x))) else -exp(x))
  sat <- -2 * (z * log(z / n) + (n - z) * log1p(-z / n))
  m <- seq(-14, 14, by = 0.004)
  gap <- function(t) {
    min(-2 * (n * ll(m, s == 1) + z * ll(m + t, TRUE) +
                (n - z) * ll(m + t, FALSE)), na.rm = TRUE) - sat - stats::qchisq(0.95, 1)
  }
  stats::uniroot(gap, c(-10, 10), tol = 1e-7)$root
}

test_that("separation is found, and its intervals are right, under probit and cloglog links", {
  for (link in c("probit", "cloglog")) for (s in 0:1) for (z in c(10, 19)) {
    d <- data.frame(g = rep(c("a", "b"), each = 20),
                    y = c(rep(s, 20), rep(1:0, c(z, 20 - z))))
    fit <- anova_glm(d, "y", "g", stats::binomial(link), plots = FALSE)
    info <- paste(link, s, z)
    expect_true(any(grepl("separation detected.*g = a", fit$notes)), info = info)
    expect_false(any(grepl("odds ratio", grep("separation detected", fit$notes, value = TRUE))),
                 info = info)
    ci <- unlist(fit$assumptions$coefficients[2L, c("conf_low", "conf_high")],
                 use.names = FALSE)
    end <- profile_end(link, s, 20, z)
    expect_equal(ci, if (s == 0) c(end, Inf) else c(-Inf, end),
                 tolerance = 1e-4, info = info)
  }
})

test_that("a zero-count cell is found whatever the units of the exposure", {
  skip_if_not_installed("sandwich")
  d <- withr::with_seed(1, data.frame(
    g = rep(c("a", "b", "c"), c(6, 60, 60)), y = c(rep(0, 6), stats::rpois(120, 4))))
  run <- function(e) {
    d$e <- e
    anova_count(d, "y", "g", offset = "e", model = "poisson", vcov_type = "HC3",
                plots = FALSE)
  }
  ref <- run(1)
  for (e in c(1e-5, 1e5)) {
    got <- run(e)
    expect_true(any(grepl("No events were observed in g = a", got$notes)))
    expect_equal(got$effect_sizes$conf_low, ref$effect_sizes$conf_low, tolerance = 1e-5)
    expect_identical(got$effect_sizes$conf_high, c(Inf, Inf))
    expect_true(all(got$effect_sizes$p_value > 0.9))
  }
})

test_that("a zero-count cell beside very large counts is found", {
  skip_if_not_installed("sandwich")
  for (mu in c(5e3, 5e7)) {
    d <- withr::with_seed(2, data.frame(
      g = rep(c("a", "b", "c"), c(6, 60, 60)),
      y = c(rep(0, 6), round(stats::rgamma(120, 1.2) / 1.2 * mu))))
    fit <- anova_count(d, "y", "g", model = "quasipoisson", vcov_type = "HC3",
                       plots = FALSE)
    expect_true(any(grepl("No events were observed in g = a", fit$notes)))
    expect_true(all(fit$effect_sizes$p_value > 0.5))
  }
})

test_that("rare but observed events are not called separation", {
  d <- data.frame(g = rep(c("a", "b"), each = 5000), y = 0)
  d$y[c(1, 5001:5020)] <- 1
  for (link in c("logit", "probit", "cloglog")) {
    fit <- suppressWarnings(stats::glm(y ~ g, stats::binomial(link), data = d))
    expect_identical(.check_separation(fit), character(0))
  }
  fit <- stats::glm(y ~ g + offset(rep(log(1e6), 10000)), stats::poisson(), data = d)
  expect_identical(.check_separation(fit), character(0))
})

# Estimability ---------------------------------------------------------------

test_that("marginal means do not depend on the units of a covariate", {
  base <- withr::with_seed(1, {
    d <- expand.grid(A = c("a1", "a2", "a3"), B = c("b1", "b2", "b3"), r = 1:8)
    d <- d[!(d$A == "a3" & d$B == "b3"), ]
    d$x <- stats::rnorm(nrow(d))
    d$y <- as.integer(d$A) + d$x + stats::rnorm(nrow(d))
    d$y2 <- stats::rnorm(nrow(d))
    d
  })
  # cell means at the overall covariate mean, from a cell-means model
  cell <- interaction(base$A, base$B, drop = TRUE)
  xc <- base$x - mean(base$x)
  ref_add <- sort(unname(stats::coef(stats::lm(y ~ 0 + cell + xc, base))[1:8]))
  ref_int <- sort(unname(stats::coef(stats::lm(y ~ 0 + cell + cell:xc, base))[1:8]))
  for (s in c(1e-9, 1e-6, 1e6, 1e9)) for (at in c(0, 5)) {
    d <- base
    d$x <- s * (d$x + at)
    for (centre in c(TRUE, FALSE)) {
      info <- paste(s, at, centre)
      add <- anova_ancova(d, "y", c("A", "B"), "x", force_interaction = FALSE,
                          center_covariates = centre, plots = FALSE)
      expect_equal(sort(add$emmeans$estimate), ref_add, tolerance = 1e-6, info = info)
      expect_identical(nrow(add$posthoc), 28L, info = info)
      int <- anova_ancova(d, "y", c("A", "B"), "x", force_interaction = TRUE,
                          center_covariates = centre, plots = FALSE)
      expect_equal(sort(int$emmeans$estimate), ref_int, tolerance = 1e-6, info = info)
      expect_identical(nrow(int$simple_slopes), 8L, info = info)
    }
    m <- anova_manova(d, c("y", "y2"), c("A", "B"), "x", interaction = TRUE,
                      type = "III", plots = FALSE)
    expect_identical(nrow(m$emmeans), 16L)
  }
})

test_that("Scheffe's rank counts only the estimable comparisons of a factor", {
  d <- withr::with_seed(3, {
    d <- expand.grid(a = factor(1:4), b = factor(1:2), r = 1:6)
    d$x <- stats::rnorm(48)
    d$x[d$a == 4] <- 1
    d$y <- stats::rnorm(48) + 0.6 * as.numeric(d$a) + d$x
    d
  })
  ph <- anova_ancova(d, "y", c("a", "b"), "x", interaction = FALSE,
                     force_interaction = TRUE, adjust = "scheffe", plots = FALSE)$posthoc
  ph <- ph[ph$term == "a", ]
  expect_equal(ph$p_adjusted,
               stats::pf(ph$statistic^2 / 2, 2, ph$df, lower.tail = FALSE))
  expect_equal((ph$conf_high - ph$estimate) / ph$se,
               sqrt(2 * stats::qf(0.95, 2, ph$df)))
})

test_that("estimable differences between non-estimable means are reported", {
  d <- withr::with_seed(3, {
    d <- expand.grid(a = factor(1:4), b = factor(1:3), r = 1:4)
    d <- d[!(d$a == 4 & d$b != 3) & !(d$a != 4 & d$b == 3), ]
    d$y <- stats::rnorm(nrow(d)) + as.numeric(d$a)
    d
  })
  fit <- anova_glm(d, "y", c("a", "b"), interaction = FALSE, plots = FALSE)
  co <- stats::coef(summary(stats::lm(y ~ a + b, d)))
  expect_equal(-fit$posthoc$estimate[c(1, 2, 4)], unname(co[c("a2", "a3", "b2"), 1]))
  expect_equal(fit$posthoc$se[c(1, 2, 4)], unname(co[c("a2", "a3", "b2"), 2]))
  off <- anova_glm(d, "y", c("a", "b"), interaction = FALSE, posthoc = FALSE,
                   plots = FALSE)
  expect_true(any(grepl("there would have been 4", off$notes)))
})

test_that("a covariate with no estimable slope in any cell does not stop the analysis", {
  d <- withr::with_seed(12, {
    d <- expand.grid(A = c("a", "b", "e"), B = c("c", "d", "f"), r = 1:6)
    ci <- as.integer(interaction(d$A, d$B))
    d$x <- stats::rnorm(9)[ci]
    d$y <- stats::rnorm(9, 0, 3)[ci] + stats::rnorm(54)
    d
  })
  fit <- anova_ancova(d, "y", c("A", "B"), "x", interaction = FALSE)
  expect_null(fit$simple_slopes)
  expect_true(any(grepl("slope of x is not estimable", fit$notes)))
  ref <- stats::anova(stats::lm(y ~ A + B + x, d), stats::lm(y ~ (A + B) * x, d))
  expect_equal(fit$slopes_test$statistic, ref$F[2L])
  for (p in fit$plots) expect_no_error(ggplot2::ggplot_build(p))
})

test_that("the covariate plot leaves out a cell whose line is not estimable", {
  d <- withr::with_seed(4, data.frame(
    g = rep(c("a", "b", "c"), each = 20), x1 = stats::rnorm(60), x2 = stats::rnorm(60)))
  d$x2[d$g == "c"] <- 5
  d$y <- withr::with_seed(5, 10 + 2 * d$x1 + 3 * d$x2 + stats::rnorm(60))
  fit <- anova_ancova(d, "y", "g", c("x1", "x2"), force_interaction = TRUE)
  expect_match(fit$plots$covariate_x1$labels$subtitle, "no line for c")
  expect_identical(as.character(fit$emmeans$g), c("a", "b"))
})

# Repeated measures ------------------------------------------------------------

test_that("real error variance on a large level is not read as zero", {
  d <- withr::with_seed(1, {
    d <- expand.grid(id = factor(1:12), time = factor(1:3))
    d$e <- stats::rnorm(36, 0, 0.06) + rep(stats::rnorm(12, 0, 0.05), 3) +
      0.2 * (d$time == 2)
    d
  })
  skip_if_not_installed("afex")
  ref <- summary(stats::aov(e ~ time + Error(id / time), d))[[2L]][[1L]]
  for (level in c(0, 2461000)) {
    d$y <- level + d$e
    fit <- anova_rm(d, "y", "id", "time", correction = "none", plots = FALSE)
    expect_equal(fit$anova$statistic, ref[["F value"]][1L], tolerance = 1e-5)
    expect_equal(fit$anova$p_value, ref[["Pr(>F)"]][1L], tolerance = 1e-4)
  }
  # and none at all is still recognised, at any level
  for (level in c(0, 5, 1e6, 1.7e9)) {
    d$y <- level + as.numeric(d$id) / 7 + as.numeric(d$time) / 3
    fit <- anova_rm(d, "y", "id", "time", plots = FALSE)
    expect_identical(fit$anova$p_value, NA_real_, info = level)
    expect_true(any(grepl("error variance is zero", fit$notes)), info = level)
  }
})

test_that("an empty between-subject combination is named", {
  skip_if_not_installed("afex")
  d <- expand.grid(id = 1:12, t = factor(1:3))
  d$g <- ifelse(d$id > 6, "trt", "ctl")
  d$h <- ifelse(d$id > 6 & d$id %% 2 == 1, "f", "m")
  d$y <- withr::with_seed(1, stats::rnorm(36))
  expect_error(anova_rm(d, "y", "id", "t", between = c("g", "h")),
               "not fully crossed: no subject has the combination\\(s\\) ctl : f")
})

# MANOVA and ANCOVA checks -------------------------------------------------------

test_that("the MANOVA slopes test says why it is missing, and copes with near-collinear responses", {
  small <- withr::with_seed(5, data.frame(
    g = gl(4, 2), x = stats::rnorm(8), a = stats::rnorm(8), b = stats::rnorm(8)))
  for (r in list(c("a", "b"), "a")) {
    fit <- anova_manova(small, r, "g", "x", plots = FALSE)
    expect_identical(fit$slopes_test$p_value, NA_real_)
    expect_true(any(grepl("more observations per group", fit$notes)))
  }
  d <- withr::with_seed(6, data.frame(g = gl(3, 30), x = stats::rnorm(90),
                                      y = stats::rnorm(90), z = stats::rnorm(90)))
  d$near <- d$y + 1e-4 * d$z
  # the test is invariant to a linear recombination of the responses
  expect_equal(anova_manova(d, c("y", "near"), "g", "x", plots = FALSE)$slopes_test$p_value,
               anova_manova(d, c("y", "z"), "g", "x", plots = FALSE)$slopes_test$p_value,
               tolerance = 1e-5)
})

test_that("anova_ancova() refuses a constant response", {
  d <- data.frame(g = gl(3, 20), x = withr::with_seed(1, stats::rnorm(60)), y = 0.1)
  expect_error(anova_ancova(d, "y", "g", "x"), "same value")
})

# Inputs ----------------------------------------------------------------------

test_that("labelled columns work without haven, and SPSS missing codes are missing", {
  d <- withr::with_seed(7, data.frame(g = rep(1:3, each = 8), y = stats::rnorm(24)))
  lab <- d
  lab$y <- structure(d$y, class = c("haven_labelled", "vctrs_vctr", "double"),
                     labels = c(low = 1))
  lab$g <- structure(d$g, class = c("haven_labelled", "vctrs_vctr", "integer"),
                     labels = c(one = 1L))
  for (f in list(anova_welch, anova_kw, anova_glm)) {
    expect_equal(f(lab, "y", "g", plots = FALSE)$anova, f(d, "y", "g", plots = FALSE)$anova)
  }
  lab$y[1L] <- 99
  lab$y <- structure(unclass(lab$y), na_values = 99,
                     class = c("haven_labelled_spss", "haven_labelled", "vctrs_vctr", "double"))
  expect_equal(anova_welch(lab, "y", "g", plots = FALSE)$anova,
               anova_welch(d[-1L, ], "y", "g", plots = FALSE)$anova)
})

test_that("unusable columns are refused by name", {
  d <- withr::with_seed(8, data.frame(g = gl(2, 10), y = stats::rnorm(20), x = stats::rnorm(20)))
  expect_error(anova_glm(stats::setNames(d, c("g", "a\\d", "x")), "a\\d", "g"), "backslash")
  expect_error(anova_ancova(stats::setNames(d, c("g", "y", ".")), "y", "g", "."),
               "special meaning")
  d$l <- as.list(1:20)
  expect_error(anova_welch(d, "l", "g"), "list column")
  d$w <- 1
  for (f in list(anova_glm, anova_bin, anova_count)) {
    expect_error(f(d, "y", "g", weights = d$w), "`weights` must be a single column name")
  }
  d$when <- as.POSIXlt("2020-01-01", tz = "UTC") + 86400 * as.integer(d$g)
  d$when <- as.POSIXlt(d$when)
  expect_equal(anova_welch(d, "y", "when", plots = FALSE)$anova$statistic,
               anova_welch(d, "y", "g", plots = FALSE)$anova$statistic)
})

test_that("a cell lost to missing values is named", {
  d <- expand.grid(r = 1:6, a = c("a1", "a2"), b = c("b1", "b2"))
  d$y <- withr::with_seed(9, stats::rnorm(24))
  d$y[d$a == "a2" & d$b == "b2"] <- NA
  for (f in list(anova_welch, anova_kw)) {
    expect_true(any(grepl("Cell \"a2 : b2\" had no complete rows",
                          f(d, "y", c("a", "b"), plots = FALSE)$notes)))
  }
  d$y[d$a == "a2"] <- NA
  notes <- anova_welch(d, "y", c("a", "b"), plots = FALSE)$notes
  expect_false(any(grepl("^Cell", notes)))   # the level's own note covers it
})

# Notes and plots -----------------------------------------------------------------

test_that("neighbouring large whole numbers are not near-ties", {
  expect_false(.has_near_ties(1.7e15 + c(1, 2, 5)))
  expect_true(.has_near_ties(c(0.1 + 0.2, 0.3, 1)))
})

test_that("a Wald test with an estimated dispersion says so", {
  d <- withr::with_seed(10, data.frame(g = gl(3, 3), y = stats::rnorm(9), n = stats::rpois(9, 9)))
  pat <- "Wald test in \\$anova divides by the estimated dispersion"
  expect_true(any(grepl(pat, anova_glm(d, "y", "g", test_statistic = "Wald", plots = FALSE)$notes)))
  expect_true(any(grepl(pat, anova_count(d, "n", "g", model = "quasipoisson",
                                         test_statistic = "Wald", plots = FALSE)$notes)))
  expect_false(any(grepl(pat, anova_glm(d, "n", "g", "poisson", test_statistic = "Wald",
                                        plots = FALSE)$notes)))
})

test_that("the box plot of a frequency table draws its observations", {
  k <- data.frame(g = rep(c("a", "b"), each = 3), y = rep(0:2, 2),
                  w = c(80, 15, 5, 40, 40, 20))
  p <- anova_glm(k, "y", "g", "poisson", weights = "w")$plots$box
  expect_identical(nrow(p$data), 200L)
})

test_that("each panel of the additive means plot keeps its factor's order", {
  z <- expand.grid(pre = factor(c("no", "yes")),
                   post = factor(c("yes", "no", "maybe"), levels = c("yes", "no", "maybe")),
                   r = 1:10)
  z$y <- withr::with_seed(11, stats::rnorm(60))
  b <- ggplot2::ggplot_build(
    anova_glm(z, "y", c("pre", "post"), interaction = FALSE)$plots$emmeans)
  labs <- lapply(b$layout$panel_params, function(p) as.character(p$x$get_labels()))
  expect_identical(labs, list(c("no", "yes"), c("yes", "no", "maybe")))
})
