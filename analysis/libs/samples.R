# Samples, sequencing and negative controls.

# MED-2021-7, MED-2022-NC11 (negative control), MED-2022-NL3 (library blank)
library_pattern <- "MED-\\d+-(?:\\d+|NC\\d+|NL\\d+)"

parse_library_label <- function(x) {
  stringr::str_extract(x, library_pattern)
}

read_sample_metadata <- function(path) {
  sheets <- c(
    basic = "med_metadata_basic",
    extra = "med_metadata_extra",
    cgg = "med_metadata_cgg",
    dating = "med_metadata_dating"
  )
  purrr::map(sheets, function(sheet) {
    readxl::read_xlsx(path, sheet = sheet) |>
      janitor::clean_names(replace = c("µ" = "ug"))
  })
}

# One row per non-blank library from the South of Cyprus cores.
build_sample_key <- function(metadata) {
  build_library_key(metadata) |>
    filter(geographic_location == "South of Cyprus")
}

# One row per non-blank library, all cores.
build_library_key <- function(metadata) {
  keys <- c("sample_id", "internal_name_by_dom")
  libraries <- metadata$cgg |>
    select(all_of(keys), cgg_id, unique_sample_id, is_blank) |>
    filter(tolower(as.character(is_blank)) == "false")

  # `extra` repeats core_id from `basic`; join on it so the two must agree.
  join_keys <- list(basic = keys, extra = c(keys, "core_id"), dating = keys)
  for (sheet in names(join_keys)) {
    by <- join_keys[[sheet]]
    rhs <- metadata[[sheet]]
    if (anyDuplicated(rhs[by])) {
      cli::cli_abort("Metadata sheet {.val {sheet}} is not unique on {.field {by}}.")
    }
    unmatched <- anti_join(libraries, rhs, by = by)
    if (nrow(unmatched)) {
      cli::cli_abort("{nrow(unmatched)} librar{?y/ies} lack {.val {sheet}} metadata.")
    }
    libraries <- inner_join(libraries, rhs, by = by, relationship = "many-to-one")
  }

  libraries |>
    mutate(label = unique_sample_id) |>
    tidyr::separate_wider_delim(
      core_id,
      delim = "-", names = c("core", "c_id"), cols_remove = FALSE
    ) |>
    mutate(
      age = estimated_age_ka_bp * 1000,
      specific_feature = tidyr::replace_na(specific_feature, "Non-sapropel"),
      label_fig = paste0(specific_feature, " - ", estimated_age_ka_bp, " ka")
    )
}

read_sequence_stats <- function(data) {
  data |>
    mutate(label = parse_library_label(label))
}

# When a sample was sequenced more than once, drop the library with the
# fewest dereplicated reads.
select_replicate_removals <- function(sample_key, initial, derep) {
  replicated <- sample_key |>
    add_count(internal_name_by_dom, name = "n_libraries") |>
    filter(n_libraries > 1, !is.na(sample_id)) |>
    select(label, internal_name_by_dom)

  initial |>
    select(label, num_seqs_initial = num_seqs) |>
    inner_join(
      select(derep, label, num_seqs_derep = num_seqs),
      by = "label", relationship = "one-to-one"
    ) |>
    inner_join(replicated, by = "label", relationship = "one-to-one") |>
    slice_min(num_seqs_derep, by = internal_name_by_dom) |>
    arrange(internal_name_by_dom) |>
    select(label)
}

# Full join: a library missing from a stage keeps NA for that stage.
summarise_sequencing <- function(initial, extension, derep) {
  stages <- list(initial = initial, extension = extension, derep = derep)
  stage_tables <- purrr::imap(stages, function(data, stage) {
    data <- select(data, label, num_seqs, sum_len, avg_len)
    if (anyNA(data$label) || anyDuplicated(data$label)) {
      cli::cli_abort("Stage {.val {stage}} has missing or duplicated library labels.")
    }
    rename_with(data, \(x) paste(x, stage, sep = "_"), -label)
  })
  purrr::reduce(stage_tables, \(x, y) full_join(x, y, by = "label", relationship = "one-to-one")) |>
    mutate(
      record_reduction_percent = if_else(
        num_seqs_initial > 0, 100 * (1 - num_seqs_derep / num_seqs_initial), NA_real_
      ),
      extension_bp = avg_len_extension - avg_len_initial
    )
}

# Controls are the libraries with no sediment sample attached.
control_libraries <- function(metadata) {
  metadata$cgg |>
    filter(is.na(internal_name_by_dom)) |>
    pull(unique_sample_id)
}

find_control_taxa <- function(lca_summary, controls, min_reads = 100) {
  lca_summary |>
    mutate(label = parse_library_label(label)) |>
    filter(label %in% controls, rank == "subspecies", n_reads >= min_reads) |>
    arrange(desc(n_reads))
}

list_control_contaminants <- function(control_taxa) {
  control_taxa |>
    distinct(name, rank)
}

# Supplementary Table 1. Element totals are in mg/kg; ratios are scaled and rounded as
# printed. Alkenone SST is not in the sample metadata, so it is taken from the
# author compilation, as is the row order. Age is the estimated age in the sample metadata.
build_geochemistry <- function(path, sample_key, compilation) {
  samples <- distinct(sample_key, internal_name_by_dom, specific_feature, estimated_age_ka_bp)
  sst <- select(compilation, Sample, `SST (°C)`, `SST Site 967 (°C)**`)
  readxl::read_xlsx(path, sheet = "med_metadata_geochemistry") |>
    inner_join(
      samples,
      by = c(`Internal name by DOM` = "internal_name_by_dom"), relationship = "one-to-one"
    ) |>
    transmute(
      Sample = sub("_", " ", `Internal name by DOM`),
      Event = sub("Sapropel", "S", na_if(specific_feature, "Non-sapropel")),
      `Age (ka)` = estimated_age_ka_bp,
      `TOC (%)*` = TOC,
      `δ13Corg (‰)*` = `d13C TOC`,
      `C/N` = `C/N mol`,
      `Ba/Al (x100)` = round(100 * `Ba t` / `Al t`, 2),
      `Mg/Al` = round(`Mg t` / `Al t`, 2),
      `Ti/Al (x100)` = round(100 * `Ti t` / `Al t`, 2),
      `Mo/Al (x10000)` = round(1e4 * `Mo t` / `Al t`, 2),
      `V/Al (x10000)` = round(1e4 * `V t` / `Al t`, 2),
      `V/Mo` = round(`V t` / `Mo t`, 2)
    ) |>
    left_join(sst, by = "Sample", relationship = "one-to-one") |>
    arrange(match(Sample, compilation$Sample))
}

# Supplementary Table 1c: high-resolution TOC, δ13Corg and C/N of core GeoB15103-1.
build_hires_organic_matter <- function(path) {
  readr::read_tsv(path, col_types = "cdddd") |>
    transmute(Core = "GeoB15103-1", Event, `Depth (cm)`, `TOC (%)`, `δ13Corg (‰)`, `C/N`)
}

# Supplementary Table 1b: 1-cm colour scans of cores GeoB15103-1 and -2. Sampled
# interval is the event of the Supplementary Table 1 sample whose depth range
# (inclusive) holds the scan depth; NS for non-sapropel samples.
build_core_reflectance <- function(path, geochemistry) {
  intervals <- geochemistry |>
    transmute(
      Core = sub(" .*", "", Sample),
      top = as.numeric(sub(".* ([0-9.]+)-.*", "\\1", Sample)),
      bottom = as.numeric(sub(".*-([0-9.]+)cm$", "\\1", Sample)),
      `Sampled interval` = coalesce(Event, "NS")
    )
  readr::read_tsv(path, col_types = "cddd") |>
    left_join(
      intervals,
      by = join_by(Core, between(`Depth (cm)`, top, bottom)), relationship = "many-to-one"
    ) |>
    select(-top, -bottom)
}
