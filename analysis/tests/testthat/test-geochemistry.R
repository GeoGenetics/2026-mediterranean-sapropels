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
  expect_identical(sum(is.na(hires$`TOC (%)`)), 1L)
  expect_identical(hires$`Depth (cm)`[is.na(hires$`C/N`)], 17.85)
})

test_that("Supplementary Table 1b assigns each scan depth to the sample interval that holds it", {
  geochemistry <- readr::read_tsv(
    test_path("..", "..", "curated", "geochemistry.tsv"),
    col_types = readr::cols(.default = "c")
  )
  scans <- build_core_reflectance(test_path("..", "..", "curated", "core-reflectance.tsv"), geochemistry)
  expect_identical(as.vector(table(scans$Core)), c(673L, 700L))
  counts <- dplyr::count(dplyr::filter(scans, !is.na(`Sampled interval`)), Core, `Sampled interval`)
  expect_identical(
    paste(counts$Core, counts$`Sampled interval`, counts$n),
    c(
      "GeoB15103-1 NS 13", "GeoB15103-1 S1 16", "GeoB15103-1 S3 13", "GeoB15103-1 S5 14",
      "GeoB15103-2 NS 37", "GeoB15103-2 S1 14", "GeoB15103-2 S3 12", "GeoB15103-2 S5 21",
      "GeoB15103-2 S6 18"
    )
  )
})
