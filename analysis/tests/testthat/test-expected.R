# Each table must equal its expected version, <table id>.rds, when one exists.

test_that("tables match their expected versions", {
  skip_without(expected_dir, "SAPROPEL_EXPECTED_DIR")
  tables <- built_tables()
  expected <- tools::file_path_sans_ext(list.files(expected_dir, pattern = "\\.rds$"))
  expect_true(length(intersect(names(tables), expected)) > 0)
  for (id in intersect(names(tables), expected)) {
    expect_same_table(tables[[id]], readRDS(file.path(expected_dir, paste0(id, ".rds"))))
  }
})
