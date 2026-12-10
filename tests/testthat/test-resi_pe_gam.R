test_that("resi_pe.gam: mgcv tests, RESI from the fixed-basis refit", {
  skip_if_not_installed("mgcv")
  ins <- RESI::insurance
  ins$region <- factor(ins$region)
  b <- mgcv::gam(log10(charges) ~ smoker + region + s(age) + s(bmi),
                 data = ins, method = "REML")
  s <- mgcv::summary.gam(b)
  r <- resi_pe(b)
  expect_equal(r$coefficients[, "Pr(>|t|)"], unname(s$p.table[, "Pr(>|t|)"]))
  # Independent fixed-basis refit: lm on the gam model-matrix columns, HC0.
  X <- stats::model.matrix(b)
  sm <- lapply(b$smooth, function(x) X[, x$first.para:x$last.para])
  l <- lm(log10(charges) ~ smoker + region + sm[[1]] + sm[[2]], data = ins)
  V0 <- sandwich::vcovHC(l, type = "HC0")
  expect_equal(r$coefficients["smoker", "RESI"],
               t2S(coef(l)[["smoker"]] / sqrt(V0["smoker", "smoker"]),
                   l$df.residual, nrow(ins)))
  idx <- grep("^sm\\[\\[1\\]\\]", names(coef(l)))
  w <- drop(crossprod(coef(l)[idx], solve(V0[idx, idx], coef(l)[idx])))
  expect_equal(r$anova["s(age)", "RESI"],
               f2S(w / length(idx), length(idx), l$df.residual, nrow(ins)))
  ri <- resi(b)
  for (tab in list(ri$coefficients, ri$anova)) {
    expect_true(all(tab[["2.5%"]] <= tab$RESI & tab$RESI <= tab[["97.5%"]]))
  }
  expect_equal(ri$anova$RESI, r$anova$RESI)
  expect_equal(suppressWarnings(resi(b, resi.vcovfunc = stats::vcov, ci.method = "none"))$anova["s(age)", "RESI"],
               resi_pe(l, overall = FALSE, vcovfunc = stats::vcov)$anova["sm[[1]]", "RESI"])

  bb <- mgcv::gam(I(charges > 15000) ~ smoker + s(age), family = binomial,
                  data = ins)
  rbi <- resi(bb)
  expect_true("z value" %in% colnames(rbi$coefficients))
  expect_true(all(is.finite(unlist(rbi$anova["s(age)", c("2.5%", "97.5%")]))))
})

test_that("resi.gam: bam and gam give the same RESI", {
  skip_if_not_installed("mgcv")
  ins <- RESI::insurance
  ins$region <- factor(ins$region)
  ins$smoker <- factor(ins$smoker)
  f <- log10(charges) ~ smoker + region + s(age) + s(bmi, by = smoker)
  g <- mgcv::gam(f, data = ins, method = "REML")
  b <- mgcv::bam(f, data = ins)
  # bam parameterizes each smooth's span differently; the RESI and the normal
  # CI are invariant to that, the qf CI only approximately.
  rg <- resi(g, ci.method = "normal")
  rb <- resi(b, ci.method = "normal")
  expect_equal(rb$anova[, c("RESI", "2.5%", "97.5%")],
               rg$anova[, c("RESI", "2.5%", "97.5%")], tolerance = 1e-8)
  expect_equal(resi(b)$anova$RESI, resi(g)$anova$RESI, tolerance = 1e-8)
})

test_that("resi_pe.gam returns NA for smooths without a null space", {
  skip_if_not_installed("mgcv")
  ins <- RESI::insurance
  ins$region <- factor(ins$region)
  b <- mgcv::bam(log10(charges) ~ smoker + s(age) + s(region, bs = "re"),
                 data = ins)
  # The random-effect basis is collinear with the intercept, so the RESI falls
  # back to the summary.gam statistics and no CIs are computed.
  w <- character()
  r <- withCallingHandlers(resi(b), warning = function(cond) {
    w <<- c(w, conditionMessage(cond)); invokeRestart("muffleWarning")
  })
  expect_true(any(grepl("null space", w)))
  expect_true(any(grepl("rank-deficient", w)))
  expect_true(is.na(r$anova["s(region)", "RESI"]))
  expect_false(is.na(r$anova["s(age)", "RESI"]))
})
