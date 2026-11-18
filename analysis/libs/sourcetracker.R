# SourceTracker2 mixing proportions.

# Short names used in Supplementary Table 5, in the column order of the SourceTracker output.
biome_labels <- tibble::tribble(
  ~biome, ~biome_label,
  "root:Environmental:Aquatic:Estuary", "Estuary",
  "root:Environmental:Aquatic:Freshwater", "Freshwater",
  "root:Environmental:Aquatic:Freshwater:Lake", "Freshwater lake",
  "root:Environmental:Aquatic:Freshwater:Lake:Boreal shield", "Boreal Shield lake",
  "root:Environmental:Aquatic:Freshwater:Sediment", "Freshwater sediment",
  "root:Environmental:Aquatic:Marine:Atlantic ocean Central", "Central Atlantic Ocean",
  "root:Environmental:Aquatic:Marine:Atlantic ocean North", "North Atlantic Ocean",
  "root:Environmental:Aquatic:Marine:Atlantic ocean South", "South Atlantic Ocean",
  "root:Environmental:Aquatic:Marine:Coastal", "Coastal marine",
  "root:Environmental:Aquatic:Marine:Mediterranean sea", "Mediterranean Sea",
  "root:Environmental:Aquatic:Marine:Salt marsh", "Salt marsh",
  "root:Environmental:Aquatic:Marine:Sargasso Sea", "Sargasso Sea",
  "root:Environmental:Aquatic:Marine:Sediment", "Marine sediment",
  "root:Environmental:Aquatic:Marine:brackish water", "Brackish water",
  "root:Environmental:Terrestrial:Soil:Agricultural", "Agricultural soil",
  "root:Environmental:Terrestrial:Soil:Grasslands", "Grassland soil",
  "root:Environmental:Terrestrial:Soil:Permafrost", "Permafrost soil",
  "root:Environmental:Terrestrial:Soil:Temperate", "Temperate soil",
  "root:Host-associated:Plants", "Plant-associated",
  "Unknown", "Unknown"
)

# One row per sample and source, keeping the file's sample and source order.
tidy_mixing <- function(proportions, sd) {
  long <- function(data, value) {
    data |>
      rename(sample = "#SampleID") |>
      tidyr::pivot_longer(-sample, names_to = "biome", values_to = value)
  }
  inner_join(
    long(proportions, "proportion"), long(sd, "sd"),
    by = c("sample", "biome"), relationship = "one-to-one"
  )
}

label_biomes <- function(mixing) {
  unknown <- setdiff(mixing$biome, biome_labels$biome)
  if (length(unknown)) {
    cli::cli_abort("No short name for source{?s} {.val {unknown}}.")
  }
  left_join(mixing, biome_labels, by = "biome") |>
    relocate(biome_label, .after = biome)
}

# Supplementary Table 5 layout: samples in rows, sources in columns.
mixing_wide <- function(mixing) {
  mixing |>
    select(sample, biome_label, proportion) |>
    tidyr::pivot_wider(names_from = biome_label, values_from = proportion)
}

# Range of percentages across the samples of each event, as quoted in the text.
mixing_ranges <- function(mixing) {
  mixing |>
    summarise(
      n_samples = n(),
      min_percent = 100 * min(proportion),
      max_percent = 100 * max(proportion),
      .by = c(label_fig, biome_label)
    )
}

# Public metagenomes in the SourceTracker maps, one row per run, with the role
# of the run in each panel. The global sinks are this study's samples and are
# left out. Environment is the GOLD classification used in the map.
source_accessions <- function(global_map, mediterranean_map, metadata) {
  roles <- function(map, labels) {
    map |>
      rename(run = 1) |>
      filter(SourceSink %in% names(labels)) |>
      transmute(run, role = unname(labels[SourceSink]), environment = Env, map_row = row_number())
  }
  runs <- full_join(
    roles(global_map, c(source = "Source")),
    roles(mediterranean_map, c(source = "Reference", sink = "Comparison")),
    by = "run", suffix = c("_global", "_mediterranean"), relationship = "one-to-one"
  )
  if (any(runs$environment_global != runs$environment_mediterranean, na.rm = TRUE)) {
    cli::cli_abort("The two panels give different environments for the same run.")
  }
  runs |>
    mutate(environment = dplyr::coalesce(environment_global, environment_mediterranean)) |>
    inner_join(
      select(metadata, run = run_accession, biosample = sample_accession, study = study_accession),
      by = "run", relationship = "one-to-one", unmatched = "error"
    ) |>
    # Order as Supplementary Table 5b: Mediterranean references in map order,
    # comparison runs by study and run, then the remaining runs by accession.
    arrange(
      match(role_mediterranean, c("Reference", "Comparison"), nomatch = 3L),
      if_else(role_mediterranean %in% "Reference", map_row_mediterranean, NA_integer_),
      if_else(role_mediterranean %in% "Comparison", study, NA_character_),
      run
    ) |>
    select(
      run, biosample, study, environment,
      global_panel = role_global, mediterranean_panel = role_mediterranean
    )
}
