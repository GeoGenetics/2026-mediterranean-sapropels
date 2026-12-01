# Stage 2: community composition and damage.
#
# Damage fits are frozen inputs: the original permutation p-values were not
# seeded, so a refit cannot reproduce them. checks/refit-damage.R measures
# how much a seeded refit differs.

stage_community <- function(inputs, samples) {
  lca <- read_input("lca_summary", inputs) |>
    mutate(label = parse_library_label(label))
  taxonomy <- remove_contaminants(lca, samples$contaminants) |>
    split_eukaryotes()

  fits <- read_input("damage_fits_subspecies", inputs)
  mapping <- read_input("mapping_summary", inputs)
  references <- annotate_references(taxonomy$noeuk, filter_mapping(mapping))
  damage <- classify_damage(references, fits, damage_threshold(fits))
  paper_key <- filter(samples$sample_key, !label %in% samples$removed)
  funnel <- read_funnel(samples$tables$sequencing_summary$data, mapping, lca, damage)

  euk_key <- paper_key |>
    transmute(label, sample = internal_name_by_dom, age, specific_feature, label_fig)
  eukaryotes <- recover_eukaryote_damage(
    taxonomy$euk, read_input("damage_fits_euk_species", inputs), euk_key
  )

  prok_inputs <- c("lca_summary", "mapping_summary", "damage_fits_subspecies", "sample_metadata")
  euk_inputs <- c("lca_summary", "damage_fits_euk_species", "sample_metadata")
  list(
    damage_assignments = supp_table(
      "damage_assignments", damage,
      "Reference damage fits and damaged/non-damaged classes, all libraries",
      "derived", prok_inputs,
      "Damaged: good fit and A_b above the upper quartile of good fits in MED-2021-1."
    ),
    read_funnel = supp_table(
      "read_funnel", funnel,
      "Reads retained at each profiling step, by library",
      "derived", c(prok_inputs, "seqkit_derep"),
      "Percentages are of the dereplicated read count."
    ),
    community_detailed = supp_table(
      "community_detailed", fix_viral_taxonomy(community_detail(damage, paper_key)),
      "Reference-level community assignments and damage classes by sample",
      "derived", prok_inputs,
      "Rows are reference assignments, not species counts."
    ),
    eukaryote_damage_all = supp_table(
      "eukaryote_damage_all", eukaryotes,
      "Eukaryote species damage fits, all libraries",
      "derived", euk_inputs, "Bad and missing fits have no damage value."
    ),
    eukaryote_damage_paper = supp_table(
      "eukaryote_damage_paper", filter(eukaryotes, included_in_paper),
      "Eukaryote species damage fits, paper samples",
      "derived", euk_inputs, "Bad and missing fits have no damage value."
    ),
    eukaryote_damage_summary = supp_table(
      "eukaryote_damage_summary",
      count(eukaryotes, included_in_paper, damage_evidence_status, name = "n_species_library_rows"),
      "Eukaryote species-by-library records by damage-fit status",
      "derived", euk_inputs
    )
  )
}
