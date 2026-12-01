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
  funnel <- tibble::tibble(
    label = c("L1", "NC1"), reads_reassigned = c(8, 2), reads_reassigned_percent = 1,
    reads_filtered = c(6, 1), reads_filtered_percent = 1, reads_profiled = c(4, 0),
    reads_profiled_percent = 1, references_profiled = c(3, 0)
  )
  out <- sheet_data(seq_spec, list(
    sequencing_summary = list(data = summary), read_funnel = list(data = funnel)
  ))
  expect_equal(out$Library, c("L1", "NC1"))
  expect_equal(out$Sample, c("S1", "Negative control"))
  expect_equal(out$`Initial read count`, c(10, 5))
  expect_equal(out$`Profiled reads`, c(4, 0))
})

test_that("the read funnel counts reads at each profiling step", {
  sequencing <- tibble::tibble(label = c("MED-2021-1", "MED-2022-2"), num_seqs_derep = c(100, 50))
  mapping <- tibble::tibble(
    label = c("MED-2021-1-ver15_S1", "MED-2021-1-ver15_S1", "MED-2022-2_S2"),
    reference = c("a", "b", "a"), n_reads = c(30, 10, 5)
  )
  lca <- tibble::tibble(label = c("MED-2021-1", "MED-2021-1", "MED-2022-2"),
                        name = c("root", "S__a", "root"), n_reads = c(25, 20, 4))
  damage <- tibble::tibble(label = "MED-2021-1", n_reads = c(12, 8))
  out <- read_funnel(sequencing, mapping, lca, damage)
  expect_equal(out$reads_reassigned, c(40, 5))
  expect_equal(out$reads_filtered, c(25, 4))
  expect_equal(out$reads_profiled, c(20, NA))
  expect_equal(out$references_profiled, c(2L, NA))
  expect_equal(out$reads_profiled_percent, c(20, NA))
  expect_equal(out$reads_filtered_percent, c(25, 8))
})
