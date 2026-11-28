test_that("a dbCAN target counts once per family, subfamilies merged", {
  summary <- tibble::tibble(
    target_id = c("A|GH13_1|GH13_5", "B|GH3|GT2", "C|GH999"),
    n_ancient = c(2, 3, 5)
  )
  out <- cazy_sample_support(summary)
  expect_equal(nrow(out), nrow(cazy_families))
  expect_equal(out$support[out$family == "GH13"], 2)
  expect_equal(out$targets[out$family == "GH13"], 1L)
  expect_equal(out$support[out$family == "GH5"], 0)
  expect_equal(unique(out$denominator), 10)
  expect_equal(unique(out$all_targets), 3L)
})

test_that("a run keeps its role in each SourceTracker panel", {
  global <- tibble::tibble(`#SampleID` = c("R1", "R2", "S1"), SourceSink = c("source", "source", "sink"),
    Env = c("root:A", "root:B", "Sapropel1"))
  mediterranean <- tibble::tibble(`#SampleID` = c("R2", "R3"), SourceSink = c("source", "sink"),
    Env = c("root:B", "root:C"))
  metadata <- tibble::tibble(run_accession = c("R1", "R2", "R3"), sample_accession = c("B1", "B2", "B3"),
    study_accession = "P1")
  out <- source_accessions(global, mediterranean, metadata)
  # References first, then comparison runs, then runs used only in the global panel.
  expect_equal(out$run, c("R2", "R3", "R1"))
  expect_equal(out$global_panel, c("Source", NA, "Source"))
  expect_equal(out$mediterranean_panel, c("Reference", "Comparison", NA))
  expect_equal(out$environment, c("root:B", "root:C", "root:A"))
})

test_that("selected viral functions count the reference-authenticated subset and annotation conflicts", {
  proteins <- tibble::tibble(
    protein_id = c("p1", "p1", "p2", "p3"), reference = c("r1", "r1", "r2", "r3"),
    pfam_acc = c("PF12689.10", "PF12689.10", "PF12689.10", "PF00001.1"),
    phrog_annotation = c("phosphoheptose isomerase", "phosphoheptose isomerase", NA, NA),
    short_label = c("A", "B", "A", "A"), host_family = "f__X"
  )
  authenticated <- tibble::tibble(reference = "r1", short_label = factor("B"))
  samples <- tibble::tibble(short_label = c("A", "B"), event = factor(c("Sapropel3", "Sapropel1")))
  out <- viral_selected_functions(proteins, authenticated, samples)
  expect_equal(nrow(out), 1)
  expect_equal(unlist(out[c("proteins", "references", "intervals", "protein_intervals")]), c(2, 2, 2, 3),
               ignore_attr = TRUE)
  expect_equal(out$events, "S1;S3")
  expect_equal(unlist(out[c("proteins_also", "intervals_also", "conflicting")]), c(1, 1, 1), ignore_attr = TRUE)
  expect_equal(out$events_also, "S1")
})

test_that("Dsr shares keep fractions without selected references and use prokaryote totals", {
  community <- tibble::tibble(
    label = "A", is_dmg = c("Damaged", "Damaged", "Damaged", "Non-damaged"),
    domain = c("d__Bacteria", "d__Bacteria", "d__Eukaryota", "d__Archaea"),
    reference = c("r1", "r2", "e1", "r3"), abundance = c(10, 30, 100, 5)
  )
  screen <- tibble::tibble(reference = c("r1", "r3"), passes = c(TRUE, FALSE), dsra = "Oxidative", dsrb = "Oxidative")
  key <- tibble::tibble(internal_name_by_dom = c("A", "A"), specific_feature = "Sapropel1", estimated_age_ka_bp = 9.3)
  geochemistry <- tibble::tibble(Sample = "A", `TOC (%)*` = 1, `Mo/Al (x10000)` = 2, `V/Al (x10000)` = 3)
  contributors <- dsr_contributors(community, screen)
  expect_equal(contributors$share, 25)
  out <- dsr_shares(community, contributors, key, geochemistry)
  expect_equal(out$fraction, c("Damaged", "Non-damaged"))
  expect_equal(out$total, c(40, 5))
  expect_equal(out$share, c(25, 0))
})
