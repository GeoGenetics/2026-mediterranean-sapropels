# Reference-level community with damage classes.

lineage_ranks <- c(
  "domain", "lineage", "kingdom", "phylum", "class", "order",
  "family", "genus", "species", "subspecies"
)

split_tax_path <- function(data) {
  data |>
    mutate(tax_path = sub("root;", "", tax_path, fixed = TRUE)) |>
    tidyr::separate_wider_delim(
      tax_path,
      delim = ";", names = lineage_ranks,
      too_few = "align_start", too_many = "drop"
    )
}

# Mapping filters from the paper: evenness, breadth and observed versus
# expected breadth. Abundance is TAD, falling back to read abundance where TAD
# is zero.
filter_mapping <- function(mapping_summary) {
  mapping_summary |>
    filter(norm_entropy > 0.6, breadth > 0.01, breadth_exp_ratio >= 0.75) |>
    mutate(
      label = parse_library_label(label),
      name = paste0("S__", reference),
      abundance = if_else(tax_abund_tad == 0, tax_abund_read, tax_abund_tad)
    )
}

# Subspecies (reference genomes) that pass the mapping filters.
annotate_references <- function(taxonomy, mapping) {
  taxonomy |>
    filter(rank == "subspecies") |>
    select(-n_reads, -abundance) |>
    inner_join(mapping, by = c("label", "name"), relationship = "one-to-one")
}

# A reference is damaged when its fit is good and A_b exceeds the threshold.
# Bad fits count as non-damaged with damage 0.
classify_damage <- function(references, fits, threshold) {
  references |>
    inner_join(
      fits |>
        rename(taxid = tax_name) |>
        mutate(damage = if_else(fit == "bad", 0, A_b)),
      by = c("label", "taxid"), relationship = "one-to-one"
    ) |>
    mutate(
      is_dmg = if_else(damage > threshold, "Damaged", "Non-damaged"),
      is_dmg = if_else(fit == "bad", "Non-damaged", is_dmg)
    ) |>
    split_tax_path()
}

# Library labels replaced by the sample name, as in the figures.
label_by_sample <- function(data, sample_key) {
  data |>
    inner_join(
      select(sample_key, label, internal_name_by_dom, label_fig, age),
      by = "label", relationship = "many-to-one"
    ) |>
    select(-label) |>
    rename(label = internal_name_by_dom)
}

community_detail <- function(damage_classes, sample_key) {
  damage_classes |>
    label_by_sample(sample_key) |>
    select(-name, -subspecies)
}

# Reads kept at each profiling step, by library. After reassignment each read
# is assigned to a single reference, so read counts add up across references.
# The LCA root holds every read of the filtered alignment, before control
# contaminants are removed. Profiled references are the damage-classified rows
# (Supplementary Table 4 for the libraries used in the paper); libraries
# without damage fits (removed replicates, controls) have no profiled values.
read_funnel <- function(sequencing, mapping, lca, damage_classes) {
  steps <- list(
    mapping |>
      mutate(label = parse_library_label(label)) |>
      summarise(reads_reassigned = sum(n_reads), .by = label),
    lca |>
      filter(name == "root") |>
      select(label, reads_filtered = n_reads),
    damage_classes |>
      summarise(reads_profiled = sum(n_reads), references_profiled = n(), .by = label)
  )
  purrr::reduce(steps, \(x, y) left_join(x, y, by = "label", relationship = "one-to-one"),
                .init = select(sequencing, label, num_seqs_derep)) |>
    mutate(
      across(c(reads_reassigned, reads_filtered), \(x) coalesce(x, 0)),
      across(
        c(reads_reassigned, reads_filtered, reads_profiled),
        \(x) if_else(num_seqs_derep > 0, 100 * x / num_seqs_derep, NA_real_),
        .names = "{.col}_percent"
      )
    ) |>
    select(-num_seqs_derep)
}

# Eukaryote species by library with their damage fit. Species without a fit
# are kept (status "no_damage_fit"); bad fits keep no damage value.
recover_eukaryote_damage <- function(taxonomy_euk, fits, sample_key) {
  species <- taxonomy_euk |>
    filter(rank == "species") |>
    rename(nreads = n_reads)
  fits <- rename(fits, taxid = tax_name)
  unknown <- anti_join(fits, species, by = c("label", "taxid"))
  if (nrow(unknown)) {
    cli::cli_abort("{nrow(unknown)} damage fit{?s} have no eukaryote species row.")
  }
  species |>
    left_join(fits, by = c("label", "taxid"), relationship = "one-to-one") |>
    mutate(
      damage = if_else(fit == "good", A_b, NA_real_, missing = NA_real_),
      damage_evidence_status = case_when(
        is.na(fit) ~ "no_damage_fit",
        fit == "bad" ~ "bad_fit",
        .default = "fitted"
      ),
      tax_path = sub("^root;", "", tax_path)
    ) |>
    tidyr::separate_wider_delim(
      tax_path,
      delim = ";", cols_remove = FALSE, too_few = "align_start", names = lineage_ranks
    ) |>
    left_join(sample_key, by = "label", relationship = "many-to-one") |>
    mutate(included_in_paper = !is.na(sample))
}

