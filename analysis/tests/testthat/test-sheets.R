test_that("events and codes are spelled out as in the workbooks", {
  expect_equal(event_label(c("Sapropel1", "Sapropel6", "Non-sapropel")), c("S1", "S6", "NS"))
  expect_equal(
    host_category_label(c("iPHoP_prokaryote", "taxonomy_inferred_eukaryote", "unresolved")),
    c("Prokaryote (iPHoP)", "Eukaryote (viral taxonomy)", "Unresolved")
  )
  expect_equal(damage_status_label("no_damage_fit"), "No damage fit")
})

test_that("a tab renames and orders columns without changing values", {
  specs <- sheet_specs(tibble::tibble(label = "L1", internal_name_by_dom = "S1"))
  expect_equal(anyDuplicated(purrr::map_chr(specs, "tab")), 0)

  seq_spec <- purrr::keep(specs, \(s) s$tab == "2 - Sequencing")[[1]]
  summary <- tibble::tibble(
    label = c("NC1", "L1"), num_seqs_initial = c(5, 10), sum_len_initial = 1, avg_len_initial = 1,
    num_seqs_extension = 1, sum_len_extension = 1, avg_len_extension = 1, num_seqs_derep = 1,
    sum_len_derep = 1, avg_len_derep = 1, record_reduction_percent = 1, extension_bp = 1
  )
  out <- sheet_data(seq_spec, list(sequencing_summary = list(data = summary)))
  expect_equal(out$Library, c("L1", "NC1"))
  expect_equal(out$Sample, c("S1", "Negative control"))
  expect_equal(out$`Initial read count`, c(10, 5))
})
