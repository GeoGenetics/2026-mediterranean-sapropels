# Stage 4: viruses.
#
# Viral references come from the damage table of stage 2. Hosts are iPHoP
# genus predictions; giant viruses are assigned to eukaryotes by phylum.
# DART authenticates references by sample and, separately, single genes.

read_inputs_like <- function(prefix, inputs) {
  ids <- grep(paste0("^", prefix), inputs$manifest$input_id, value = TRUE)
  purrr::map(ids, function(id) {
    read_input(id, inputs) |>
      mutate(sample_hash = sub(prefix, "", id))
  }) |>
    purrr::list_rbind()
}

read_imgvr <- function(inputs) {
  read_input(
    "imgvr_sequences", inputs,
    col_types = readr::cols_only(
      UVIG = "c", `Taxonomic classification` = "c",
      `Gene content (total genes;cds;tRNA;geNomad marker)` = "c",
      `Ecosystem classification` = "c", Length = "i"
    )
  ) |>
    imgvr_metadata()
}

read_dart_proteins <- function(inputs, dart, hosts) {
  genes <- authenticated_genes(read_inputs_like("dart_genes_", inputs), dart, hosts)
  protein_map <- read_input(
    "viral_protein_map", inputs, col_names = c("protein_id", "seq_n"), col_types = "cc"
  ) |>
    mutate(reference = sub("\\|.*", "", protein_id))
  # The index is fully quoted; a quoted "NA" is PHROG's label for proteins of
  # unknown function, not a missing value.
  phrog_index <- read_input("phrog_index", inputs, na = character()) |>
    janitor::clean_names() |>
    select(phrog_acc = number_phrog, annotation, category, host_domain)
  pfam_categories <- read_input("pfam_categories", inputs) |>
    select(-n, category_new = Category_refined) |>
    distinct()
  dart_proteins(
    protein_map, genes,
    read_filled(input_path("phrog_hits", inputs), phrog_columns),
    read_filled(input_path("pfam_hits", inputs), pfam_columns),
    phrog_index, pfam_categories
  )
}

stage_viruses <- function(inputs, samples, damage) {
  paper_key <- filter(samples$sample_key, !label %in% samples$removed)

  viruses <- viral_references(
    damage, read_reference_taxonomy(input_path("reference_taxonomy", inputs))
  )
  top_scores <- top_score_hosts(read_iphop(read_input("iphop_hosts", inputs)))
  hosts <- select_hosts(top_scores)
  hosted <- viruses |>
    left_join(
      select(paper_key, label, sample = internal_name_by_dom, specific_feature),
      by = "label", relationship = "many-to-one"
    ) |>
    assign_hosts(hosts)
  crosswalk <- host_crosswalk(hosted)
  paper_hosts <- semi_join(crosswalk, filter(hosted, !is.na(sample)), by = "reference")

  dart <- dart_samples(read_input("dart_sample_hashes", inputs), paper_key)
  emi <- read_inputs_like("dart_functional_", inputs) |>
    filter(level == "group") |>
    rename(reference = function_id, sample = sample_hash)
  authenticated <- authenticate_references(
    read_input("dart_reference_auth", inputs), emi, read_imgvr(inputs), dart
  )
  proteins <- read_dart_proteins(inputs, dart, hosts)
  same_interval <- distinct(authenticated, reference, short_label = as.character(short_label))

  host_inputs <- c("reference_taxonomy", "iphop_hosts", "sample_metadata")
  dart_inputs <- c(
    "dart_sample_hashes", "dart_reference_auth", "imgvr_sequences", "sample_metadata",
    grep("^dart_(functional|genes)_", inputs$manifest$input_id, value = TRUE)
  )
  protein_inputs <- c(
    dart_inputs, "iphop_hosts", "viral_protein_map", "phrog_hits", "pfam_hits",
    "phrog_index", "pfam_categories"
  )
  host_note <- "iPHoP predicts prokaryotic hosts; giant-virus hosts are inferred from viral taxonomy."
  list(
    viral_references = supp_table(
      "viral_references", viruses,
      "Viral references with damage classes, by library",
      "derived",
      c("reference_taxonomy", "lca_summary", "mapping_summary", "damage_fits_subspecies")
    ),
    viral_hosts = supp_table(
      "viral_hosts", crosswalk, "Host assignment of each viral reference",
      "derived", host_inputs, host_note
    ),
    viral_hosts_paper = supp_table(
      "viral_hosts_paper", paper_hosts,
      "Host assignment of viral references detected in the paper samples",
      "derived", host_inputs, host_note
    ),
    viral_hosts_iphop = supp_table(
      "viral_hosts_iphop", filter(paper_hosts, host_category == "iPHoP_prokaryote"),
      "Predicted prokaryotic hosts of viral references",
      "derived", host_inputs, host_note
    ),
    viral_host_universes = supp_table(
      "viral_host_universes", host_universes(hosted),
      "Viral reference counts by host category and sample set",
      "derived", host_inputs
    ),
    viral_host_ties = supp_table(
      "viral_host_ties", filter(top_scores, n_top_score_rows > 1),
      "iPHoP predictions with tied top confidence scores",
      "derived", "iphop_hosts"
    ),
    viral_selected_functions = supp_table(
      "viral_selected_functions", viral_selected_functions(proteins, authenticated, dart),
      "DART-authenticated viral proteins with selected functions, by host family",
      "derived", protein_inputs,
      "Gene-level and whole-reference authentication are different kinds of evidence."
    ),
    viral_authentication = supp_table(
      "viral_authentication", authenticated,
      "DART authentication of viral references by sample",
      "derived", dart_inputs
    ),
    viral_proteins = supp_table(
      "viral_proteins", proteins,
      "DART-authenticated viral genes with annotations and host family",
      "derived", protein_inputs
    ),
    viral_family_counts = supp_table(
      "viral_family_counts",
      bind_rows(
        family_counts(proteins, "gene_filtered_catalogue"),
        family_counts(
          semi_join(proteins, same_interval, by = c("reference", "short_label")),
          "gene_and_same_interval_reference_authentication"
        )
      ),
      "Viral reference and protein counts by host family",
      "derived", protein_inputs,
      "Gene-level and whole-reference authentication are different kinds of evidence."
    ),
    viral_authentication_crosswalk = supp_table(
      "viral_authentication_crosswalk", authentication_crosswalk(proteins, authenticated),
      "Gene-level against same-interval reference authentication",
      "derived", protein_inputs
    )
  )
}
