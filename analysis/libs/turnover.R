# Taxonomic turnover and functional recurrence across the sapropel events, from
# the outputs of scripts 06b-06d (registered as inputs, so that script 05 does
# not rerun the permutations) and the carrier-genus turnover by guild (frozen
# result).

turnover_null_ranks <- c("none", "genus", "family", "order", "class", "phylum", "domain")

# Event-pair Bray-Curtis by rank, plus the module profile: species carrier
# fractions of complete modules (genome-inferred) or read-level modules.
turnover_between_events <- function(rank_pairs, dart_rank_pairs, event_pairs, rank_nulls) {
  n_modules <- unique(filter(rank_nulls, unit == "species", band == "all")$n_modules)
  modules <- event_pairs |>
    select(pair, bc = bc_module_species_carrier_fraction) |>
    tidyr::pivot_wider(names_from = pair, values_from = bc) |>
    mutate(rank = "module", units = n_modules, bc_mean = rowMeans(pick(starts_with("S"))), .before = 1)
  bind_rows(
    `Genome-inferred` = bind_rows(rank_pairs, modules),
    `Read-level` = dart_rank_pairs,
    .id = "profile"
  )
}

# Bray-Curtis between the two intervals of each event sampled twice.
turnover_within_events <- function(floors) {
  floors |>
    filter(type == "within") |>
    select(profile, event = event_a, bc) |>
    tidyr::pivot_wider(names_from = event, values_from = bc) |>
    mutate(mean = (S1 + S3 + S5) / 3)
}

# Rank-restricted permutation tests of the species-module gap, by number of
# abundance classes (the 13 abundance bins or five quintile levels).
turnover_nulls <- function(nulls) {
  nulls |>
    mutate(classes = if_else(abund == "bin5", 5L, 13L)) |>
    arrange(classes, match(rank, turnover_null_ranks)) |>
    select(rank, classes, observed = gap, null_mean = null_gap_mean, null_lo = null_gap_lo,
           null_hi = null_gap_hi, p = p_lower, any_of(c(expected_share_moved = "expected_count_share_moved")))
}

stage_turnover <- function(inputs) {
  rank_nulls <- read_input("rank_nulls", inputs)
  event_pairs <- read_input("event_pairs", inputs)
  list(
    turnover_between_events = supp_table(
      "turnover_between_events",
      turnover_between_events(read_input("rank_pairs", inputs), read_input("dart_rank_pairs", inputs),
                              event_pairs, rank_nulls),
      "Event-pair Bray-Curtis dissimilarity by rank and for modules",
      "derived", c("rank_pairs", "dart_rank_pairs", "event_pairs", "rank_nulls")
    ),
    turnover_within_events = supp_table(
      "turnover_within_events", turnover_within_events(read_input("replicate_floors", inputs)),
      "Within-event Bray-Curtis dissimilarity (replicate floor)",
      "derived", "replicate_floors"
    ),
    turnover_module_nulls = supp_table(
      "turnover_module_nulls", turnover_nulls(filter(rank_nulls, unit == "species", band == "all")),
      "Permutation tests of genome-inferred module composition",
      "derived", "rank_nulls"
    ),
    turnover_read_nulls = supp_table(
      "turnover_read_nulls",
      turnover_nulls(filter(read_input("dart_read_nulls", inputs),
                            read_set == "damaged", unit == "species", level == "module")),
      "Permutation tests of read-level module composition",
      "derived", "dart_read_nulls"
    ),
    turnover_domain_pairs = supp_table(
      "turnover_domain_pairs", read_input("domain_pairs", inputs),
      "Event-pair Bray-Curtis of module and species profiles by domain",
      "passthrough", "domain_pairs"
    ),
    turnover_covariates = supp_table(
      "turnover_covariates", read_input("sst_mantel", inputs),
      "Correlation of event-pair dissimilarity with age and SST differences",
      "passthrough", "sst_mantel", "Six event pairs; no P values."
    ),
    turnover_event_covariates = supp_table(
      "turnover_event_covariates", select(event_pairs, pair, d_age_ka, d_sst, d_sst_967),
      "Age and SST differences of each event pair",
      "passthrough", "event_pairs"
    ),
    carrier_turnover = supp_table(
      "carrier_turnover",
      select(read_input("carrier_turnover", inputs), function_key, set, compartment, within_event,
             between_events, statistic, p, q),
      "Jaccard turnover of carrier genera within and between events, by guild",
      "passthrough", "carrier_turnover"
    )
  )
}
