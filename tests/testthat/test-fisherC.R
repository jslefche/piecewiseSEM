test_that("fisherC warns naming NA claims and returns NA instead of erroring", {
  dTable_single <- data.frame(
    Independ.Claim = "y ~ x + ...",
    Test.Type = "coef",
    DF = 30,
    Crit.Value = NaN,
    P.Value = NaN,
    stringsAsFactors = FALSE
  )

  expect_warning(
    res_single <- fisherC(dTable_single),
    "y ~ x \\+ \\.\\.\\."
  )
  expect_true(is.na(res_single$Fisher.C))
  expect_equal(res_single$df, 2)
  expect_true(is.na(res_single$P.Value))

  dTable_multi <- data.frame(
    Independ.Claim = c("y ~ x + ...", "z ~ x + ...", "w ~ x + ..."),
    Test.Type = c("coef", "coef", "coef"),
    DF = c(30, 30, 30),
    Crit.Value = c(NaN, 10, NaN),
    P.Value = c(NaN, 0, NA_real_),
    stringsAsFactors = FALSE
  )

  msg <- NULL
  res_multi <- withCallingHandlers(
    fisherC(dTable_multi),
    warning = function(w) {
      msg <<- conditionMessage(w)
      invokeRestart("muffleWarning")
    }
  )
  expect_match(msg, "y ~ x \\+ \\.\\.\\.")
  expect_match(msg, "w ~ x \\+ \\.\\.\\.")
  expect_false(grepl("z ~ x", msg))
  expect_true(is.na(res_multi$Fisher.C))
  expect_equal(res_multi$df, 6)
  expect_true(is.na(res_multi$P.Value))
})

test_that("fisherC handles NA in add.claims and preserves valid behavior", {
  dTable_ok <- data.frame(
    Independ.Claim = c("y ~ x + ...", "z ~ x + ..."),
    Test.Type = c("coef", "coef"),
    DF = c(30, 30),
    Crit.Value = c(1.0, 2.0),
    P.Value = c(0.3, 0.05),
    stringsAsFactors = FALSE
  )

  expect_no_warning(res_ok <- fisherC(dTable_ok))
  expect_equal(res_ok$df, 4)
  expect_equal(res_ok$Fisher.C, round(-2 * sum(log(c(0.3, 0.05))), 3))

  expect_warning(
    suppressMessages(res_add <- fisherC(dTable_ok, add.claims = c("w ~ x" = NA_real_))),
    "w ~ x"
  )
  expect_true(is.na(res_add$Fisher.C))
  expect_equal(res_add$df, 6)
  expect_true(is.na(res_add$P.Value))
})

test_that("dSep and fisherC handle zero-df lm claims producing NaN P-values", {
  d <- data.frame(x = c(1, 2, 3), m = c(1, 3, 2), y = c(2, 4, 6))
  mod <- psem(
    lm(m ~ x, data = d),
    lm(y ~ m, data = d)
  )
  b <- list("1" = c("x", "y", "m"))

  dt <- dSep(mod, basis.set = b, conditioning = TRUE, .progressBar = FALSE)
  expect_true(is.na(dt$P.Value))

  expect_warning(res <- fisherC(dt), "y ~ x \\+ m")
  expect_true(is.na(res$Fisher.C))
  expect_equal(res$df, 2)
  expect_true(is.na(res$P.Value))

  d_fullrank <- data.frame(x = c(1, 2, 3), m = c(1, 3, 2), y = c(1, 2, 4))
  mod_conserve <- psem(
    lm(m ~ x, data = d_fullrank),
    lm(y ~ x, data = d_fullrank)
  )
  b_dup <- list("1" = c("m", "y", "x"), "1" = c("y", "m", "x"))
  dt_conserve <- dSep(mod_conserve, basis.set = b_dup, conserve = TRUE, conditioning = TRUE, .progressBar = FALSE)
  expect_equal(nrow(dt_conserve), 1)
  expect_true(is.na(dt_conserve$P.Value))
})
