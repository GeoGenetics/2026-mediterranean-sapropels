test_that("Supplementary Table 1 computed from the sample metadata equals the author compilation", {
  inputs <- test_inputs()
  metadata <- read_sample_metadata(input_path("sample_metadata", inputs))
  compilation <- read_input("geochemistry_compilation", inputs)
  computed <- build_geochemistry(
    input_path("sample_metadata", inputs), build_sample_key(metadata), compilation
  )
  expect_equal(nrow(computed), 11L)
  ages <- distinct(metadata$dating, Sample = sub("_", " ", internal_name_by_dom), estimated_age_ka_bp)
  expect_identical(computed$`Age (ka)`, ages$estimated_age_ka_bp[match(computed$Sample, ages$Sample)])
  computed <- select(computed, -`Age (ka)`)
  expect_identical(names(computed), names(compilation))
  expect_equal(as.data.frame(computed), as.data.frame(compilation), tolerance = 1e-9)
})

test_that("Supplementary Table 1c keeps every depth of the three sapropel sheets", {
  hires <- build_hires_organic_matter(test_path("..", "..", "curated", "hires-organic-matter.tsv"))
  expect_identical(as.vector(table(hires$Event)), c(22L, 23L, 37L))
  expect_true(all(is.na(hires$`C/N`)))
  expect_identical(sum(is.na(hires$`TOC (%)`)), 1L)
})
