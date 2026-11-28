# Stage 5: carbon metabolism.
#
# SAP predictions and reference-genome CAZy counts are frozen per-genome
# results; read-level CAZy support comes from DART damage-annotated dbCAN runs
# of the sapropel samples. Bulk pigments are curated; DiSCo Dsr calls and the
# oxygen-signature abundances are frozen results.

stage_function <- function(inputs, samples, community) {
  paper_key <- filter(samples$sample_key, !label %in% samples$removed)
  sapropels <- paper_key |>
    filter(grepl("^Sapropel", specific_feature)) |>
    transmute(label, sample = internal_name_by_dom, event = specific_feature, age_ka = estimated_age_ka_bp)

  dbcan_ids <- grep("^dbcan_damaged_", inputs$manifest$input_id, value = TRUE)
  summaries <- purrr::map(dbcan_ids, \(id) {
    read_input(
      id, inputs,
      col_types = readr::cols_only(target_id = "c", n_ancient = "d"), quote = ""
    )
  }) |>
    rlang::set_names(sub("^dbcan_damaged_", "", dbcan_ids))
  hashes <- read_input("dart_sample_hashes", inputs) |>
    inner_join(sapropels, by = "label", relationship = "one-to-one") |>
    select(sample_hash, sample, event)
  if (!setequal(hashes$sample_hash, names(summaries))) {
    cli::cli_abort("dbCAN summaries must cover exactly the sapropel samples.")
  }

  community_data <- community$community_detailed$data
  screen <- dsr_screen(
    read_input("disco_dsr_calls", inputs),
    module_completeness(c(input_path("kegg_modules_gtdb", inputs), input_path("kegg_modules_other", inputs)), "M00596"),
    community_data
  )
  contributors <- dsr_contributors(community_data, screen)
  dsr_inputs <- c("disco_dsr_calls", "kegg_modules_gtdb", "kegg_modules_other", "lca_summary", "mapping_summary")
  list(
    sap_references = supp_table(
      "sap_references",
      sap_references(read_input("sap_predictions", inputs), community_data),
      "Sugar-acid preference predictions for reference genomes in the community",
      "derived", c("sap_predictions", "lca_summary", "mapping_summary"),
      "The SAP model was trained on bacteria."
    ),
    cazy_reads = supp_table(
      "cazy_reads", cazy_read_support(summaries, hashes),
      "Damaged-read support for selected CAZy families by sapropel sample",
      "derived", c(dbcan_ids, "dart_sample_hashes", "sample_metadata"),
      "Families overlap, so support is not additive across families."
    ),
    cazy_genomes = supp_table(
      "cazy_genomes",
      cazy_genome_estimates(
        community_data, read_input("cazy_reference_families", inputs),
        select(sapropels, sample, event, age_ka)
      ),
      "Abundance-weighted CAZy copies of damaged reference genomes by sapropel sample",
      "derived", c("cazy_reference_families", "lca_summary", "mapping_summary", "sample_metadata"),
      "Imputed from reference genomes; not read evidence, activity or flux."
    ),
    bulk_pigments = supp_table(
      "bulk_pigments", bulk_pigments(read_input("bulk_pigments", inputs)),
      "Bulk chlorophyll pigment composition of the sapropel samples",
      "derived", "bulk_pigments"
    ),
    dsr_screen = supp_table(
      "dsr_screen", screen,
      "DiSCo Dsr classifications and M00596 completeness of screened references",
      "derived", dsr_inputs
    ),
    dsr_shares = supp_table(
      "dsr_shares", dsr_shares(community_data, contributors, paper_key, read_input("geochemistry_compilation", inputs)),
      "Share of selected oxidative Dsr references by sample and damage fraction",
      "derived", c(dsr_inputs, "geochemistry_compilation", "sample_metadata")
    ),
    dsr_contributors = supp_table(
      "dsr_contributors", contributors,
      "Selected oxidative Dsr references by sample and damage fraction",
      "derived", dsr_inputs
    ),
    oxygen_sensitivity = supp_table(
      "oxygen_sensitivity",
      filter(read_input("oxygen_within_domain", inputs), fraction == "Damaged", sample %in% sapropels$sample),
      "Oxygen-signature abundance within the archaeal and bacterial domains, damaged fraction",
      "passthrough", "oxygen_within_domain"
    )
  )
}
