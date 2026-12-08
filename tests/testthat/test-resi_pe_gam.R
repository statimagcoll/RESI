test_that("resi_pe.gam converts mgcv Wald statistics", {
  skip_if_not_installed("mgcv")
  ins <- RESI::insurance
  ins$region <- factor(ins$region)
  b <- mgcv::gam(log10(charges) ~ smoker + region + s(age) + s(bmi),
                 data = ins, method = "REML")
  s <- mgcv::summary.gam(b)
  r <- resi_pe(b)
  n <- nrow(ins)
  expect_equal(r$coefficients["smoker", "RESI"],
               t2S(s$p.table["smoker", "t value"], b$df.residual, n))
  expect_equal(r$anova["s(age)", "RESI"],
               f2S(s$s.table["s(age)", "F"], s$s.table["s(age)", "Ref.df"],
                   b$df.residual, n))
  expect_equal(r$anova["region", "RESI"],
               f2S(s$pTerms.table["region", "F"], 3, b$df.residual, n))
  ri <- resi(b)
  expect_true(ri$anova["region", "2.5%"] <= ri$anova["region", "RESI"])
  expect_true(ri$anova["region", "RESI"] <= ri$anova["region", "97.5%"])

  bb <- mgcv::gam(I(charges > 15000) ~ smoker + s(age), family = binomial,
                  data = ins)
  sb <- mgcv::summary.gam(bb)
  rb <- resi_pe(bb)
  expect_equal(rb$anova["s(age)", "RESI"],
               chisq2S(sb$s.table["s(age)", "Chi.sq"],
                       sb$s.table["s(age)", "Ref.df"], n))
  expect_true("z value" %in% colnames(rb$coefficients))
  rbi <- resi(bb)
  expect_true(all(is.finite(
    unlist(rbi$anova["s(age)", c("2.5%", "97.5%")])
  )))
})

test_that("resi_pe.gam returns NA for smooths without a null space", {
  skip_if_not_installed("mgcv")
  ins <- RESI::insurance
  ins$region <- factor(ins$region)
  b <- mgcv::bam(log10(charges) ~ smoker + s(age) + s(region, bs = "re"),
                 data = ins)
  expect_warning(r <- resi_pe(b), "null space")
  expect_true(is.na(r$anova["s(region)", "RESI"]))
  expect_false(is.na(r$anova["s(age)", "RESI"]))
  expect_warning(ri <- resi(b), "null space")
  expect_true(is.na(ri$anova["s(region)", "2.5%"]))
  expect_true(is.finite(ri$anova["s(age)", "97.5%"]))
})

test_that("gam QF intervals invert the mgcv smooth Wald statistic", {
  skip_if_not_installed("mgcv")
  set.seed(1)
  d <- data.frame(x = rnorm(400), z = runif(400))
  d$y <- sin(2 * pi * d$z) + 0.4 * d$x + rnorm(400)
  b <- mgcv::gam(y ~ x + s(z, k = 10), data = d, method = "REML")
  sm <- b$smooth[[1]]
  idx <- seq.int(sm$first.para, sm$last.para)
  A <- RESI:::.gamQfTransform(
    b$R[, idx, drop = FALSE], b$Vp[idx, idx, drop = FALSE],
    summary(b)$s.table["s(z)", "Ref.df"]
  )
  stat <- sum(drop(A %*% b$coefficients[idx])^2)
  expect_equal(stat,
               summary(b)$s.table["s(z)", "F"] *
                 summary(b)$s.table["s(z)", "Ref.df"],
               tolerance = 1e-8)
  contrast <- RESI:::.gamQfContrast(
    A, b$coefficients[idx], b$Vp[idx, idx, drop = FALSE], nrow(d), Inf
  )
  expect_equal(contrast$m1, sum(diag(contrast$Sigma_R)), tolerance = 1e-8)
  expect_equal(contrast$m1, summary(b)$s.table["s(z)", "Ref.df"],
               tolerance = 1e-6)

  r <- resi(b)
  expect_true(all(c("2.5%", "97.5%") %in% names(r$coefficients)))
  expect_true(all(c("2.5%", "97.5%") %in% names(r$anova)))
  expect_true(r$anova["s(z)", "2.5%"] <= r$anova["s(z)", "RESI"])
  expect_true(r$anova["s(z)", "RESI"] <= r$anova["s(z)", "97.5%"])
  expect_true(r$anova["s(z)", "2.5%"] >= 0)

  robust <- resi(b, vcovfunc = function(object) {
    stats::vcov(object, sandwich = TRUE)
  })
  expect_true(all(is.finite(as.matrix(robust$anova["s(z)", c("2.5%", "97.5%")]))))
})
