# LCA abundance tables after removing control contaminants.

# Each contaminant is dropped and its reads and abundance are subtracted
# from every ancestor on its LCA path, within the same library.
remove_contaminants <- function(lca, contaminants) {
  lca <- filter(lca, !is.na(label))
  removed <- lca |>
    filter(name %in% contaminants) |>
    mutate(node = stringr::str_split(tax_path, ";")) |>
    tidyr::unnest_longer(node) |>
    summarise(
      reads_removed = sum(n_reads),
      abundance_removed = sum(abundance),
      .by = c(label, node)
    )
  lca |>
    filter(!name %in% contaminants) |>
    left_join(removed, by = c("label", "name" = "node"), relationship = "many-to-one") |>
    mutate(
      n_reads = n_reads - coalesce(reads_removed, 0),
      abundance = abundance - coalesce(abundance_removed, 0)
    ) |>
    select(-reads_removed, -abundance_removed)
}

# Split into eukaryote and non-eukaryote tables. In each, the root count is
# reduced by the eukaryote total so that it matches the rows kept. A library
# without a d__Eukaryota row has no root row in either table.
split_eukaryotes <- function(clean) {
  eukaryote_total <- clean |>
    filter(name == "d__Eukaryota") |>
    select(label, reads_euk = n_reads, abundance_euk = abundance)
  root <- clean |>
    filter(name == "root") |>
    inner_join(eukaryote_total, by = "label", relationship = "one-to-one") |>
    mutate(n_reads = n_reads - reads_euk, abundance = abundance - abundance_euk) |>
    select(-reads_euk, -abundance_euk)
  is_eukaryote <- stringr::str_detect(clean$tax_path, "d__Eukaryota")
  combine <- function(rows) {
    bind_rows(root, rows) |>
      relocate(label, name) |>
      arrange(label, tax_path)
  }
  list(
    noeuk = combine(filter(clean, !is_eukaryote, name != "root")),
    euk = combine(filter(clean, is_eukaryote, name != "root"))
  )
}
