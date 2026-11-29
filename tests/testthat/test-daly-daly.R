# DALY = YLL + YLD

test_that("daly_calc_daly adds YLL and YLD, treating a missing side as 0", {
  yld <- data.frame(h = c("H1", "H2", "H4"), YLD_associated = c(0.5, 0.2, NA), YLD_attributable = c(0.1, 0.05, NA))
  yll <- data.frame(h = c("H1", "H3", "H4"), YLL_associated = c(40, 10, 5), YLL_attributable = c(15, 3, 1))
  d <- suppressMessages(daly_calc_daly(yld, yll, by = "h"))
  d <- d[order(d$h), ]
  expect_equal(d$h, c("H1", "H2", "H3", "H4"))
  expect_equal(d$DALY_associated, c(40.5, 0.2, 10, NA))
  expect_equal(d$DALY_attributable, c(15.1, 0.05, 3, NA))
  expect_equal(d$has_yld, c(TRUE, TRUE, FALSE, TRUE))
  expect_equal(d$has_yll, c(TRUE, FALSE, TRUE, TRUE))
  expect_equal(d$YLL_share_associated[1], 40 / 40.5)
})

test_that("daly_calc_daly adds draws index by index for the interval", {
  set.seed(2)
  yld <- data.frame(h = c("H1", "H2"), YLD_associated = c(1, 2), YLD_attributable = c(0.5, 1))
  yll <- data.frame(h = c("H2", "H1"), YLL_associated = c(20, 10), YLL_attributable = c(8, 4))
  dd <- list(associated = matrix(rnorm(200, 1), 2), attributable = matrix(rnorm(200, 0.5), 2))
  dl <- list(associated = matrix(rnorm(200, 15), 2), attributable = matrix(rnorm(200, 6), 2))
  d <- suppressMessages(daly_calc_daly(yld, yll, by = "h", yld_draws = dd, yll_draws = dl))
  i1 <- which(d$h == "H1")
  # H1 is yll row 2, yld row 1
  y <- dd$associated[1, ] + dl$associated[2, ]
  expect_equal(d$DALY_associated_lower[i1], unname(stats::quantile(y, 0.025)))
  expect_equal(d$DALY_associated_upper[i1], unname(stats::quantile(y, 0.975)))
  expect_equal(d$n_draws, c(100L, 100L))
  expect_equal(unique(d$uncertainty_sources), "YLD draws + YLL draws")
  # without YLD draws, YLD is held at its point value
  e <- suppressMessages(daly_calc_daly(yld, yll, by = "h", yll_draws = dl))
  y2 <- 1 + dl$associated[2, ]
  expect_equal(e$DALY_associated_lower[e$h == "H1"], unname(stats::quantile(y2, 0.025)))
  expect_error(daly_calc_daly(yld, yll, by = "h", yld_draws = list(associated = matrix(1, 3, 2), attributable = matrix(1, 3, 2))),
               "one row per row")
})
