test_that("library labels keep sample, blank and negative-control numbers", {
  expect_equal(
    parse_library_label(c("MED-2021-7-ver15_S7", "MED-2022-NC11-x", "MED-2022-NL3", "other")),
    c("MED-2021-7", "MED-2022-NC11", "MED-2022-NL3", NA)
  )
})

test_that("the shallower replicate of a sample is removed", {
  key <- tibble::tibble(
    label = c("A1", "A2", "B1"),
    internal_name_by_dom = c("A", "A", "B"),
    sample_id = c(1, 1, 2)
  )
  initial <- tibble::tibble(label = c("A1", "A2", "B1"), num_seqs = c(10, 10, 10))
  derep <- tibble::tibble(label = c("A1", "A2", "B1"), num_seqs = c(5, 8, 1))
  expect_equal(select_replicate_removals(key, initial, derep)$label, "A1")
})

test_that("a library missing from one processing stage is kept with NA", {
  stage <- function(labels) {
    tibble::tibble(label = labels, num_seqs = 10, sum_len = 500, avg_len = 50)
  }
  summary <- summarise_sequencing(stage(c("A", "B")), stage("A"), stage(c("A", "B")))
  expect_equal(summary$label, c("A", "B"))
  expect_true(is.na(summary$num_seqs_extension[2]))
})
