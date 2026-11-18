test_that("inputs whose bytes differ from the manifest are refused", {
  dir <- withr::local_tempdir()
  writeLines("a\tb\n1\t2", file.path(dir, "x.tsv"))
  manifest <- file.path(dir, "inputs.tsv")
  readr::write_tsv(
    tibble::tibble(
      input_id = "x", path = "x.tsv", sha256 = strrep("0", 64), bytes = 8,
      kind = "primary", description = "test"
    ),
    manifest
  )
  inputs <- input_context(dir, manifest)
  expect_error(read_input("x", inputs), "differs from the manifest")

  readr::write_tsv(
    tibble::tibble(
      input_id = "x", path = "x.tsv", sha256 = sha256_file(file.path(dir, "x.tsv")),
      bytes = 8, kind = "primary", description = "test"
    ),
    manifest
  )
  expect_equal(read_input("x", input_context(dir, manifest))$b, 2)
})

test_that("an existing output directory is never overwritten", {
  dir <- withr::local_tempdir()
  expect_error(write_build(list(), NULL, dir), "Refusing to overwrite")
})
