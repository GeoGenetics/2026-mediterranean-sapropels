source(test_path("..", "..", "libs", "figures", "ed-fig3.R"))

test_that("Extended Data Fig. 3 plots every query run against every category", {
  tables <- built_tables()
  data <- ed_fig3_data(tables$sourcetracker_mediterranean, tables$sourcetracker_accessions)
  expect_equal(nrow(data$cells), 49 * 15)
  runs <- distinct(data$cells, run_index, study_group)
  expect_equal(as.vector(table(runs$study_group)), c(14, 7, 8, 18, 2))
  expect_equal(sum(data$categories$reference_runs, na.rm = TRUE), 502)
  expect_true(is.na(data$categories$reference_runs[data$categories$biome == "Unknown"]))
})
