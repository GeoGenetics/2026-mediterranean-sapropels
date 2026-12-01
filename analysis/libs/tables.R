# kind: "derived" is computed here, "passthrough" copies a pipeline output,
# "curated" is author-supplied and taken as is.

supp_table <- function(id, data, title, kind, inputs, note = "") {
  kinds <- c("derived", "passthrough", "curated")
  if (!kind %in% kinds) {
    cli::cli_abort("{.arg kind} must be one of {.val {kinds}}.")
  }
  if (!is.data.frame(data) || !ncol(data) || anyDuplicated(names(data))) {
    cli::cli_abort("Table {.val {id}} must be a data frame with unique column names.")
  }
  structure(
    list(
      id = id, data = tibble::as_tibble(data), title = title, kind = kind,
      inputs = inputs, note = note
    ),
    class = "supp_table"
  )
}

# Supplementary Table numbers as cited in the manuscript (Nature style, no "S").
# Tables not cited in the manuscript have no number.
supplementary_numbers <- c(
  geochemistry = "1", core_reflectance = "1b", hires_organic_matter = "1c",
  sample_key = "2", removed_libraries = "2", sequencing_summary = "2", read_funnel = "2",
  control_taxa = "3", control_contaminants = "3", control_contaminant_lineage = "3",
  damage_assignments = "4", community_detailed = "4",
  sourcetracker_global = "5", sourcetracker_s5 = "5", sourcetracker_event_ranges = "5",
  sourcetracker_mediterranean = "5", sourcetracker_accessions = "5b",
  bulk_pigments = "6", dsr_screen = "7a", dsr_shares = "7b", dsr_contributors = "7c",
  viral_references = "8", viral_hosts = "8", viral_hosts_iphop = "8a", viral_selected_functions = "8b",
  viral_authentication = "8c", viral_proteins = "8d", viral_hosts_paper = "8e",
  viral_host_universes = "8f", viral_family_counts = "8g",
  viral_authentication_crosswalk = "8h", viral_host_ties = "8i",
  sap_references = "9", cazy_reads = "10a", cazy_genomes = "10b", oxygen_sensitivity = "11",
  turnover_between_events = "12a", turnover_within_events = "12b", turnover_module_nulls = "12c",
  turnover_read_nulls = "12d", turnover_domain_pairs = "12e", turnover_covariates = "12f",
  turnover_event_covariates = "12f", carrier_turnover = "12g"
)

supplementary_number <- function(id) unname(supplementary_numbers[id])

# File stem: Table_<number>_<id> for numbered tables, the ID otherwise.
table_file_stem <- function(id) {
  number <- supplementary_number(id)
  if (is.na(number)) id else paste0("Table_", number, "_", id)
}

table_index <- function(tables) {
  purrr::map(tables, function(table) {
    tibble::tibble(
      table_id = table$id,
      supplementary_table = supplementary_number(table$id),
      title = table$title,
      kind = table$kind,
      rows = nrow(table$data),
      columns = ncol(table$data),
      inputs = paste(table$inputs, collapse = ";"),
      note = table$note
    )
  }) |>
    purrr::list_rbind()
}

# All supplementary tables, stage by stage.
build_tables <- function(inputs) {
  samples <- stage_samples(inputs)
  community <- stage_community(inputs, samples)
  c(
    samples$tables,
    community,
    stage_sourcetracker(inputs, samples),
    stage_viruses(inputs, samples, community$damage_assignments$data),
    stage_function(inputs, samples, community),
    stage_turnover(inputs)
  )
}
