# Viral references and their predicted hosts.

taxonomy_ranks <- c(
  "domain", "lineage", "kingdom", "phylum", "class", "order", "family", "genus", "species",
  "subspecies"
)

# Reference taxonomy of the mapping database.
read_reference_taxonomy <- function(path) {
  readr::read_tsv(
    path,
    col_names = c("reference", "tax_string"), col_types = "cc", progress = FALSE
  ) |>
    tidyr::separate_wider_delim(
      tax_string, ";", names = taxonomy_ranks, too_few = "align_start"
    )
}

# Giant viruses whose database lineage is out of date: twelve TARA NCLDV MAGs
# belong to Mirusviricota and two GVMAGs to Pimascovirales.
mirusviricota <- c(
  "TARA_MED_NCLDV_00107", "TARA_MED_NCLDV_00114", "TARA_PSE_NCLDV_00013",
  "TARA_MED_NCLDV_00048", "TARA_MED_NCLDV_00068", "TARA_MED_NCLDV_00083",
  "TARA_MED_NCLDV_00112", "TARA_PON_NCLDV_00012", "TARA_PSW_NCLDV_00026",
  "TARA_ARC_NCLDV_00027", "TARA_ARC_NCLDV_00128", "TARA_PSE_NCLDV_00015"
)
pimascovirales <- c("Schulz_GVMAG_M_3300025138_2", "Schulz_GVMAG_S_1096103_95")

fix_viral_taxonomy <- function(taxonomy) {
  mirus <- taxonomy$reference %in% mirusviricota
  pimas <- taxonomy$reference %in% pimascovirales
  taxonomy |>
    mutate(
      lineage = case_when(mirus ~ "l__Duplodnaviria", pimas ~ "l__Varidnaviria", .default = lineage),
      kingdom = case_when(mirus ~ "k__Heunggongvirae", pimas ~ "k__Bamfordvirae", .default = kingdom),
      phylum = case_when(
        mirus ~ "p__Mirusviricota", pimas ~ "p__Nucleocytoviricota", .default = phylum
      ),
      class = if_else(pimas, "c__Megaviricetes", class),
      order = if_else(pimas, "o__Pimascovirales", order)
    )
}

# Viral rows of the damage table, with the corrected taxonomy.
viral_references <- function(damage, taxonomy) {
  damage |>
    select(-all_of(taxonomy_ranks)) |>
    inner_join(fix_viral_taxonomy(taxonomy), by = "reference", relationship = "many-to-one") |>
    filter(domain == "d__Viruses") |>
    arrange(desc(breadth), desc(coverage_mean))
}

# iPHoP genus-level predictions. Each reference keeps its highest score; tied
# top scores are counted and the first row in the file is used.
read_iphop <- function(predictions) {
  predictions |>
    janitor::clean_names() |>
    rename(reference = virus) |>
    mutate(source_row = row_number())
}

top_score_hosts <- function(iphop) {
  iphop |>
    filter(confidence_score == max(confidence_score), .by = reference) |>
    mutate(n_top_score_rows = n(), .by = reference)
}

select_hosts <- function(top) {
  top |>
    slice_min(source_row, n = 1, with_ties = FALSE, by = reference) |>
    tidyr::separate_wider_delim(
      host_genus, ";", cols_remove = FALSE,
      names = c(
        "host_domain", "host_phylum", "host_class", "host_order", "host_family",
        "host_genus_name"
      )
    )
}

# Giant virus phyla infect eukaryotes; this is a taxonomy rule, not an iPHoP
# prediction.
eukaryote_virus_phyla <- c("p__Nucleocytoviricota", "p__Mirusviricota")

assign_hosts <- function(viruses, hosts) {
  viruses |>
    left_join(
      select(hosts, reference, host_domain, host_family, confidence_score, n_top_score_rows),
      by = "reference", relationship = "many-to-one"
    ) |>
    mutate(
      host_category = case_when(
        phylum %in% eukaryote_virus_phyla ~ "taxonomy_inferred_eukaryote",
        !is.na(host_domain) ~ "iPHoP_prokaryote",
        .default = "unresolved"
      ),
      host_evidence = case_match(
        host_category,
        "taxonomy_inferred_eukaryote" ~
          "Viral phylum infects eukaryotes; not an iPHoP prediction",
        "iPHoP_prokaryote" ~
          "Highest iPHoP confidence score; ties resolved by the first prediction listed",
        .default = "No selected host assignment"
      )
    )
}

host_crosswalk <- function(hosted) {
  crosswalk <- hosted |>
    distinct(
      reference, phylum, host_category, host_evidence, host_domain, host_family,
      confidence_score, n_top_score_rows
    )
  if (anyDuplicated(crosswalk$reference)) {
    cli::cli_abort("A viral reference has more than one host assignment.")
  }
  crosswalk
}

# Reference counts by host category in nested sets of samples.
host_universes <- function(hosted) {
  paper <- filter(hosted, !is.na(sample))
  sapropel <- filter(paper, specific_feature != "Non-sapropel")
  universes <- list(
    all_input = hosted,
    paper_intervals = paper,
    sapropel_intervals = sapropel,
    damaged_paper = filter(paper, is_dmg == "Damaged"),
    damaged_sapropel = filter(sapropel, is_dmg == "Damaged")
  )
  purrr::imap(universes, function(data, universe) {
    data |>
      distinct(reference, host_category) |>
      count(host_category, name = "n_references") |>
      mutate(
        universe = universe,
        total_unique_references = n_distinct(data$reference),
        percent_references = 100 * n_references / total_unique_references,
        .before = 1
      )
  }) |>
    purrr::list_rbind()
}
