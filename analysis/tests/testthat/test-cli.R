defaults <- list(data_dir = "data", out = "build")

test_that("no arguments keep the defaults", {
  expect_identical(parse_args(character(), defaults), defaults)
})

test_that("flags override the defaults", {
  options <- parse_args(c("--out", "x", "--data-dir", "y"), defaults)
  expect_identical(options, list(data_dir = "y", out = "x"))
})

test_that("unknown flags and missing values stop", {
  expect_error(parse_args("--out", defaults), "Usage")
  expect_error(parse_args(c("--outdir", "x"), defaults), "Usage")
})
