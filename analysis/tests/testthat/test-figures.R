for (file in c("ed-fig3.R", "ed-fig4.R", "fig1.R", "fig5.R")) source(test_path("..", "..", "libs", "figures", file))

test_that("Extended Data Fig. 3 plots every query run against every category", {
  tables <- built_tables()
  data <- ed_fig3_data(tables$sourcetracker_mediterranean, tables$sourcetracker_accessions)
  expect_equal(nrow(data$cells), 49 * 15)
  runs <- distinct(data$cells, run_index, study_group)
  expect_equal(as.vector(table(runs$study_group)), c(14, 7, 8, 18, 2))
  expect_equal(sum(data$categories$reference_runs, na.rm = TRUE), 502)
  expect_true(is.na(data$categories$reference_runs[data$categories$biome == "Unknown"]))
})

test_that("waffle squares always add up to 100", {
  withr::with_seed(1, {
    for (i in 1:50) expect_equal(sum(round_to_hundred(100 * prop.table(runif(16)))), 100)
  })
})

test_that("Fig. 1 orders samples by the community clustering", {
  inputs <- test_inputs()
  samples <- stage_samples(inputs)
  key <- fig1_samples(samples)
  tree <- community_clustering(stage_community(inputs, samples)$damage_assignments$data, key)
  expect_equal(labels(tree), c(
    "GeoB15103-3_2-4cm", "GeoB15103-2_220-240cm", "GeoB15103-1_291-303cm", "GeoB15103-2_465-480cm",
    "GeoB15103-1_19-34cm", "GeoB15103-2_21-34cm", "GeoB15103-1_453-466cm", "GeoB15103-2_435-455cm",
    "GeoB15103-2_287-298cm", "GeoB15103-1_308-320cm", "GeoB15103-2_550-567cm"
  ))
})

test_that("Fig. 5 groups IMG/VR ecosystems as the panel legend", {
  expect_equal(
    ecosystem_group(
      c("IMGVR_UViG_1", "IMGVR_UViG_2", "IMGVR_UViG_3", "TARA_MED_NCLDV_00107"),
      c("Environmental;Aquatic;Marine;Epipelagic", "Environmental;Aquatic;Marine;Coastal", NA, NA)
    ),
    c("Marine", "Coastal", "Other", "Marine")
  )
})

test_that("Fig. 5 reference shares add up to the references of each sample", {
  references <- tibble::tibble(
    sample = c("a", "a", "a", "b"), is_dmg = c("Damaged", "Damaged", "Non-damaged", "Damaged"),
    group = c("x", "y", "x", "x"), abundance = c(98.5, 1, 0.5, 2)
  )
  shares <- reference_shares(references, group, min_share = 0.01)
  expect_equal(summarise(shares, n = sum(references), .by = sample)$n, c(3, 1))
  expect_setequal(shares$group[shares$sample == "a"], c("x", "y", "Other"))
})

test_that("event_runs breaks lines at a missing sapropel", {
  lfc <- tibble::tibble(species = c("a", "a", "a", "b", "b"), event = c("S1", "S6", "S3", "S5", "S3"))
  runs <- event_runs(lfc, "species")
  expect_equal(n_distinct(runs$run[runs$species == "a"]), 2)
  expect_equal(n_distinct(runs$run[runs$species == "b"]), 1)
})
