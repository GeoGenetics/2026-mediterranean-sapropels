# Genome- and read-level carbon metabolism: SAP predictions, CAZy families,
# bulk pigments, the Dsr screen and oxygen-signature sensitivity.

# CAZy families reported, with their functional group and main substrate.
cazy_families <- tibble::tribble(
  ~family, ~group, ~substrate,
  "GH13", "hydrolase/lyase", "alpha-glucan (starch/glycogen)",
  "GH3", "hydrolase/lyase", "beta-glucosides",
  "GH2", "hydrolase/lyase", "beta-galactosides/mannosides",
  "GH5", "hydrolase/lyase", "cellulose/mannan (broad)",
  "GH10", "hydrolase/lyase", "xylan",
  "GH43", "hydrolase/lyase", "xylan/arabinan",
  "GH16", "hydrolase/lyase", "laminarin/beta-glucans",
  "GH17", "hydrolase/lyase", "beta-1,3-glucans",
  "GH30", "hydrolase/lyase", "beta-glucans/xylans",
  "GH29", "hydrolase/lyase", "fucose-containing polysaccharides",
  "GH95", "hydrolase/lyase", "fucose-containing polysaccharides",
  "GH107", "hydrolase/lyase", "fucoidan",
  "GH92", "hydrolase/lyase", "alpha-mannans",
  "GH109", "hydrolase/lyase", "N-acetylgalactosaminides",
  "PL1", "hydrolase/lyase", "pectin",
  "PL9", "hydrolase/lyase", "pectin",
  "PL6", "hydrolase/lyase", "alginate",
  "PL7", "hydrolase/lyase", "alginate",
  "GH18", "chitin", "chitin",
  "GH19", "chitin", "chitin",
  "GH20", "chitin", "chitin/hexosaminides",
  "CE4", "chitin", "chitin deacetylation",
  "GH23", "cell wall", "peptidoglycan",
  "GH24", "cell wall", "peptidoglycan (lysozyme)",
  "GH73", "cell wall", "peptidoglycan",
  "GT2", "biosynthesis", "glycan synthesis",
  "GT4", "biosynthesis", "glycan synthesis",
  "GT51", "biosynthesis", "peptidoglycan synthesis"
)

# SAP predictions of the references in the community table, in prediction order.
sap_references <- function(sap, community) {
  lineage <- distinct(
    community, reference, domain, lineage, kingdom, phylum, class, order, family, genus, species
  )
  inner_join(sap, lineage, by = "reference", relationship = "one-to-one")
}

# Damaged-read support for each family in one DART dbCAN summary. A target
# lists its families after "|"; subfamily suffixes are dropped and a target
# counts once per family. Families overlap, so support is not additive.
cazy_sample_support <- function(summary) {
  families <- strsplit(summary$target_id, "|", fixed = TRUE)
  targets <- tibble::tibble(
    target = rep(seq_along(families), lengths(families) - 1L),
    family = sub("_.*", "", unlist(lapply(families, `[`, -1L)))
  ) |>
    distinct() |>
    mutate(n_ancient = summary$n_ancient[target])
  targets |>
    filter(family %in% cazy_families$family) |>
    summarise(support = sum(n_ancient), targets = n(), .by = family) |>
    tidyr::complete(family = cazy_families$family, fill = list(support = 0, targets = 0L)) |>
    mutate(denominator = sum(summary$n_ancient), all_targets = nrow(summary))
}

# summaries: one tibble per sample hash, named by hash. samples: sample_hash,
# sample, event.
cazy_read_support <- function(summaries, samples) {
  purrr::imap(summaries, \(summary, hash) mutate(cazy_sample_support(summary), sample_hash = hash)) |>
    purrr::list_rbind() |>
    inner_join(samples, by = "sample_hash", relationship = "many-to-one") |>
    inner_join(cazy_families, by = "family", relationship = "many-to-one") |>
    mutate(per_mille = 1000 * support / denominator) |>
    arrange(
      factor(group, unique(cazy_families$group)), factor(family, cazy_families$family),
      event, sample
    ) |>
    select(group, family, substrate, event, sample, targets, support, denominator, all_targets, per_mille)
}

# Abundance-weighted CAZy copies of the damaged prokaryotic references of each
# sample. Abundance is renormalised over all prokaryotic references of the
# sample. These are imputed from reference genomes, not read evidence.
cazy_genome_estimates <- function(community, ref_families, samples) {
  community |>
    filter(domain %in% c("d__Archaea", "d__Bacteria")) |>
    summarise(abundance = sum(abundance), .by = c(label, reference, is_dmg)) |>
    mutate(abundance = abundance / sum(abundance), .by = label) |>
    filter(is_dmg == "Damaged") |>
    inner_join(samples, by = c(label = "sample"), relationship = "many-to-one") |>
    tidyr::crossing(family = cazy_families$family) |>
    left_join(ref_families, by = c("reference", "family"), relationship = "many-to-one") |>
    mutate(n_genes = dplyr::coalesce(n_genes, 0)) |>
    summarise(
      copies_per_genome = sum(abundance * n_genes) / sum(abundance),
      share_with_family = sum(abundance[n_genes > 0]) / sum(abundance),
      references = n(),
      .by = c(event, label, age_ka, family)
    ) |>
    arrange(event, label, factor(family, cazy_families$family)) |>
    rename(sample = label)
}

# Pathwise completeness of one module in the reference genomes.
module_completeness <- function(paths, module) {
  columns <- c("module", "genome_name", "pathwise_module_completeness", "enzyme_hits_in_module")
  completeness <- purrr::map(paths, function(path) {
    data.table::fread(
      cmd = sprintf("zcat '%s' | awk -F'\\t' 'NR == 1 || $1 == \"%s\"'", path, module),
      select = columns, colClasses = c(enzyme_hits_in_module = "character"), showProgress = FALSE
    )
  }) |>
    data.table::rbindlist() |>
    tibble::as_tibble() |>
    rename(reference = genome_name)
  if (anyDuplicated(completeness$reference)) {
    cli::cli_abort("A reference has more than one completeness value for {.val {module}}.")
  }
  completeness
}

# Pigment ratios to chlorophyll a and shares of the pigment sum, in percent.
bulk_pigments <- function(pigments) {
  pigments |>
    transmute(
      sample, event,
      bchl_a_to_chl_a = 100 * bchl_a_percent / chl_a_percent,
      dv_chl_a_to_chl_a = 100 * dv_chl_a_percent / chl_a_percent,
      bchl_a_percent, dv_chl_a_percent, chl_a_percent
    )
}

# DiSCo DsrA and DsrB calls of the screened references with their genus and
# M00596 completeness.
dsr_screen <- function(calls, completeness, community) {
  calls |>
    inner_join(select(completeness, reference, completeness = pathwise_module_completeness),
               by = "reference", relationship = "one-to-one", unmatched = c(x = "error", y = "drop")) |>
    inner_join(distinct(community, reference, genus), by = "reference",
               relationship = "one-to-one", unmatched = c(x = "error", y = "drop")) |>
    transmute(reference, genus, completeness, passes = completeness >= 0.9, disco_result, dsra, dsrb)
}

# Abundance of each selected oxidative Dsr reference (oxidative DsrA and DsrB,
# M00596 completeness >= 0.9) by sample and damage fraction, with its share of
# the archaeal and bacterial abundance of that fraction.
dsr_contributors <- function(community, screen) {
  selected <- filter(screen, passes, dsra == "Oxidative", dsrb == "Oxidative")$reference
  community |>
    filter(domain %in% c("d__Archaea", "d__Bacteria")) |>
    summarise(abundance = sum(abundance), .by = c(label, is_dmg, reference)) |>
    mutate(total = sum(abundance), .by = c(label, is_dmg)) |>
    filter(reference %in% selected) |>
    transmute(sample = label, fraction = is_dmg, reference, abundance, share = 100 * abundance / total)
}

# Share of each sample fraction contributed by the selected oxidative Dsr
# references, with the event, age and redox proxies of the sample.
dsr_shares <- function(community, contributors, key, geochemistry) {
  community |>
    filter(domain %in% c("d__Archaea", "d__Bacteria")) |>
    summarise(total = sum(abundance), .by = c(label, is_dmg)) |>
    rename(sample = label, fraction = is_dmg) |>
    left_join(summarise(contributors, abundance = sum(abundance), .by = c(sample, fraction)),
              by = c("sample", "fraction"), relationship = "one-to-one") |>
    mutate(abundance = coalesce(abundance, 0), share = 100 * abundance / total) |>
    inner_join(distinct(key, sample = internal_name_by_dom, event = specific_feature, age_ka = estimated_age_ka_bp),
               by = "sample", relationship = "many-to-one") |>
    inner_join(transmute(geochemistry, sample = sub(" ", "_", Sample), toc = `TOC (%)*`,
                         mo_al = `Mo/Al (x10000)`, v_al = `V/Al (x10000)`),
               by = "sample", relationship = "many-to-one") |>
    select(sample, fraction, abundance, total, share, event, age_ka, toc, mo_al, v_al) |>
    arrange(fraction, sample)
}
