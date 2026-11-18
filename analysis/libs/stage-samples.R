# Stage 1: samples, sequencing and controls.

split_lineage <- function(data, col = tax_path) {
  data |>
    mutate(.path = sub("^root;", "", {{ col }})) |>
    tidyr::separate_wider_delim(
      .path,
      delim = ";", too_few = "align_start",
      names = c(
        "domain", "lineage", "kingdom", "phylum", "class", "order",
        "family", "genus", "species", "subspecies"
      )
    )
}

stage_samples <- function(inputs) {
  metadata <- read_sample_metadata(input_path("sample_metadata", inputs))
  sample_key <- build_sample_key(metadata)
  stats <- purrr::map(
    c(initial = "seqkit_initial", extension = "seqkit_extension", derep = "seqkit_derep"),
    \(id) read_sequence_stats(read_input(id, inputs))
  )
  controls <- control_libraries(metadata)
  control_taxa <- find_control_taxa(read_input("lca_summary", inputs), controls)

  removed <- select_replicate_removals(sample_key, stats$initial, stats$derep)
  seq_ids <- c("seqkit_initial", "seqkit_extension", "seqkit_derep")
  geochemistry <- build_geochemistry(
    input_path("sample_metadata", inputs), sample_key,
    read_input("geochemistry_compilation", inputs)
  )
  tables <- list(
    sample_key = supp_table(
      "sample_key", sample_key,
      "Sequencing libraries with sample, site and dating metadata",
      "derived", "sample_metadata",
      "South of Cyprus libraries only; blanks excluded."
    ),
    removed_libraries = supp_table(
      "removed_libraries", removed,
      "Libraries removed in favour of a deeper replicate of the same sample",
      "derived", c("sample_metadata", "seqkit_initial", "seqkit_derep")
    ),
    sequencing_summary = supp_table(
      "sequencing_summary",
      summarise_sequencing(stats$initial, stats$extension, stats$derep),
      "Sequence counts and lengths at each read-processing stage",
      "derived", seq_ids,
      "Record reduction is processing redundancy, not loss of cells."
    ),
    control_taxa = supp_table(
      "control_taxa", control_taxa,
      "Subspecies-level references with at least 100 reads in control libraries",
      "derived", c("sample_metadata", "lca_summary")
    ),
    control_contaminants = supp_table(
      "control_contaminants", list_control_contaminants(control_taxa),
      "References identified as control contaminants",
      "derived", c("sample_metadata", "lca_summary")
    ),
    control_contaminant_lineage = supp_table(
      "control_contaminant_lineage",
      control_taxa |>
        distinct(name, rank, taxid, tax_path) |>
        split_lineage(),
      "Control contaminants with taxon ID and lineage",
      "derived", c("sample_metadata", "lca_summary")
    ),
    geochemistry = supp_table(
      "geochemistry",
      geochemistry,
      "Geochemical characteristics of the investigated samples",
      "derived", c("sample_metadata", "geochemistry_compilation"),
      "TOC, δ13Corg, C/N and element ratios from the sample metadata; SST from the author compilation."
    ),
    hires_organic_matter = supp_table(
      "hires_organic_matter",
      build_hires_organic_matter(input_path("hires_organic_matter", inputs)),
      "High-resolution bulk organic matter across S1, S3 and S5 in core GeoB15103-1",
      "curated", "hires_organic_matter",
      "No C/N at 17.85 cm."
    ),
    core_reflectance = supp_table(
      "core_reflectance",
      build_core_reflectance(input_path("core_reflectance", inputs), geochemistry),
      "Sediment luminosity and chlorin index of cores GeoB15103-1 and GeoB15103-2",
      "curated", c("core_reflectance", "sample_metadata"),
      "Sampled interval from the Supplementary Table 1 samples."
    )
  )
  list(
    tables = tables,
    metadata = metadata,
    sample_key = sample_key,
    removed = removed$label,
    contaminants = list_control_contaminants(control_taxa)$name
  )
}
