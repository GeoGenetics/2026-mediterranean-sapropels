# DART authentication of viral references and their proteins.

event_levels <- c("Non-sapropel", "Sapropel1", "Sapropel3", "Sapropel5", "Sapropel6")

# The parsed hhsuite files mix full hit rows with short per-query rows, so
# they are read with fill.
read_filled <- function(path, col_names) {
  data.table::fread(path, col.names = col_names, fill = TRUE, showProgress = FALSE) |>
    tibble::as_tibble()
}

# Samples are hashed in the DART cluster runs.
dart_samples <- function(hash_map, paper_key) {
  hash_map |>
    inner_join(
      transmute(
        paper_key, label, short_label = internal_name_by_dom, specific_feature,
        estimated_age_ka_bp, age
      ),
      by = "label", relationship = "one-to-one"
    ) |>
    mutate(event = factor(specific_feature, levels = event_levels), age_ka = estimated_age_ka_bp)
}

broad_ecosystem <- function(ecosystem) {
  has <- function(pattern) grepl(pattern, ecosystem, ignore.case = TRUE)
  case_when(
    is.na(ecosystem) | ecosystem == "" ~ "Unclassified",
    has("Freshwater|Floodplain|Groundwater") ~ "Freshwater",
    has("Aquatic;Thermal|Thermal springs|Hot spring|Hydrothermal|Tepid") ~ "Thermal",
    has("Marine|Oceanic|Intertidal") ~ "Marine",
    has("Terrestrial|Soil") ~ "Terrestrial",
    has("Host-associated") ~ "Host-associated",
    has("Non-marine Saline|Hypersaline|Saline|Alkaline") ~ "Saline/Alkaline",
    has("Sediment|Deep subsurface") ~ "Sediment",
    has("Engineered|Bioreactor|Wastewater|Landfill") ~ "Engineered",
    .default = "Unclassified"
  )
}

# IMG/VR sequence information, reduced to what the tables use.
imgvr_metadata <- function(imgvr) {
  imgvr |>
    janitor::clean_names() |>
    transmute(
      reference = uvig,
      phylum = sub(".*;p__", "p__", taxonomic_classification) |>
        (\(x) if_else(grepl("^p__", x), sub(";.*", "", x), NA_character_))(),
      n_cds = as.integer(
        sub("^[^;]+;([^;]+);.*", "\\1", gene_content_total_genes_cds_t_rna_ge_nomad_marker)
      ),
      ecosystem = ecosystem_classification,
      ecosystem_broad = broad_ecosystem(ecosystem_classification),
      genome_nt = length
    )
}

# Reference-by-sample authentication: DART q <= 0.05 and either no entropy
# estimate (-1) or entropy >= 0.3, then a known viral phylum and mean
# posterior >= 0.7. Damaged reads are normalised to reads per Mbp of genome.
# DART calls damaged reads "ancient"; the output columns use "damaged".
authenticate_references <- function(auth, emi, imgvr, samples,
                                    fdr = 0.05, min_entropy = 0.3, min_posterior = 0.7) {
  auth |>
    filter(qvalue <= fdr, entropy < 0 | entropy >= min_entropy) |>
    mutate(rank = "green") |>
    left_join(imgvr, by = "reference", suffix = c(".x", ".y"), relationship = "many-to-one") |>
    inner_join(
      select(samples, sample = sample_hash, short_label, event, age_ka),
      by = "sample", relationship = "many-to-one"
    ) |>
    filter(!is.na(phylum), mean_posterior >= min_posterior) |>
    left_join(
      distinct(emi, sample, reference, n_ancient),
      by = c("sample", "reference"), relationship = "one-to-one"
    ) |>
    mutate(
      n_ancient = coalesce(n_ancient, n_reads * ancient_frac),
      genome_nt = case_when(
        !is.na(genome_nt) & genome_nt != 0 ~ genome_nt,
        n_cds.x != 0 ~ n_cds.x * 300L,
        .default = n_genes * 300L
      ),
      reads_norm = n_ancient / genome_nt * 1e6,
      short_label = factor(short_label, levels = sample_order(samples))
    ) |>
    rename(damaged_frac = ancient_frac, n_damaged = n_ancient) |>
    arrange(sample, reference)
}

sample_order <- function(samples) {
  samples |>
    arrange(match(event, event_levels), age) |>
    pull(short_label)
}

# Best hit per protein: probability >= 90 and >= 40% coverage of query or
# target, ranked by probability then coverage.
best_hits <- function(hits) {
  hits |>
    filter(probability >= 90, q_cov >= 0.4 | t_cov >= 0.4) |>
    arrange(seq_n, desc(probability), desc(q_cov), desc(t_cov)) |>
    slice_head(n = 1, by = seq_n)
}

phrog_columns <- c(
  "phrog_acc", "seq_n", "probability", "evalue", "score", "cols", "q_start", "q_stop",
  "t_start", "t_stop", "q_len", "t_len", "q_cov", "t_cov", "db_ref"
)
pfam_columns <- c(
  "pfam_acc", "seq_n", "probability", "evalue", "score", "cols", "q_start", "q_stop",
  "t_start", "t_stop", "q_len", "t_len", "q_cov", "t_cov", "pfam_name", "pfam_description",
  "extra"
)

# Functional category from the PHROG annotation, falling back to the curated
# Pfam category. TA/RM systems are grouped with AMGs.
functional_category <- function(phrog_annotation, pfam_category) {
  category <- case_when(
    phrog_annotation %in% virus_structural_protein ~ "Virion structure and morphogenesis",
    phrog_annotation %in% dna_rna_transactions_processing ~ "DNA/RNA transactions/processing",
    phrog_annotation %in% lysis ~ "Lysis",
    phrog_annotation %in% c(ta_rm_systems, amg_and_other) ~ "AMG and other",
    !is.na(phrog_annotation) ~ "Other",
    .default = "Unknown"
  )
  category <- if_else(category == "Unknown" & !is.na(pfam_category), pfam_category, category)
  if_else(category == "TA/RM systems", "AMG and other", category)
}

annotate_proteins <- function(proteins, phrog, pfam, phrog_index, pfam_categories) {
  phrog_hits <- best_hits(phrog) |>
    inner_join(phrog_index, by = "phrog_acc") |>
    inner_join(select(proteins, seq_n, reference), by = "seq_n")
  pfam_hits <- best_hits(pfam) |>
    inner_join(select(proteins, seq_n, reference), by = "seq_n")
  proteins |>
    left_join(
      select(phrog_hits, seq_n, phrog_annotation = annotation, phrog_category = category),
      by = "seq_n"
    ) |>
    left_join(select(pfam_hits, seq_n, pfam_acc, pfam_name, pfam_description), by = "seq_n") |>
    left_join(select(pfam_categories, pfam_acc, category_new), by = "pfam_acc") |>
    mutate(functional_category = functional_category(phrog_annotation, category_new))
}

host_families <- c(
  "f__Cyanobiaceae", "f__Flavobacteriaceae", "f__Pelagibacteraceae", "f__Rhodobacteraceae"
)

# Genes that DART authenticates on their own (mean posterior >= 0.7, start
# diversity > 0.3, positional score > 0.5) in the paper samples, on references
# whose iPHoP host is one of the four bacterial families.
authenticated_genes <- function(genes, samples, hosts) {
  family_refs <- hosts |>
    filter(host_domain == "d__Bacteria", host_family %in% host_families) |>
    distinct(reference, host_family)
  genes |>
    rename(gene = target_id) |>
    mutate(reference = sub("\\|.*$", "", gene)) |>
    filter(mean_posterior >= 0.7, start_diversity > 0.3, positional_score > 0.5) |>
    inner_join(select(samples, sample_hash, short_label, event), by = "sample_hash") |>
    inner_join(family_refs, by = "reference")
}

dart_proteins <- function(protein_map, genes, phrog, pfam, phrog_index, pfam_categories) {
  protein_map |>
    filter(reference %in% genes$reference) |>
    annotate_proteins(phrog, pfam, phrog_index, pfam_categories) |>
    inner_join(
      select(genes, gene, short_label, host_family, depth_mean = abundance),
      by = c("protein_id" = "gene")
    )
}

# Reference, protein and interval counts by host family.
family_counts <- function(proteins, universe) {
  proteins |>
    summarise(
      references = n_distinct(reference), proteins = n_distinct(protein_id),
      gene_interval_rows = n(), intervals = n_distinct(short_label),
      .by = host_family
    ) |>
    arrange(host_family) |>
    mutate(universe = universe, .before = 1)
}

# Gene-filtered proteins against whole-reference authentication in the same
# interval: two different kinds of evidence.
authentication_crosswalk <- function(proteins, authenticated) {
  same_interval <- distinct(authenticated, reference, short_label = as.character(short_label))
  proteins |>
    distinct(reference, host_family, short_label) |>
    mutate(gene_filtered = TRUE) |>
    left_join(
      mutate(same_interval, same_interval_reference_authenticated = TRUE),
      by = c("reference", "short_label"), relationship = "one-to-one"
    ) |>
    mutate(
      same_interval_reference_authenticated = coalesce(same_interval_reference_authenticated, FALSE)
    )
}

# Pfam families of the selected viral functions, and PHROG annotations that
# contradict the Pfam family.
selected_viral_functions <- c(
  PF01701 = "Photosystem I subunit PsaJ", PF02468 = "Photosystem II protein PsbN",
  PF12689 = "Acid phosphatase (ambiguous annotation)", PF00124 = "Photosynthetic reaction-centre protein",
  PF00923 = "Transaldolase/fructose-6-phosphate aldolase family"
)
conflicting_phrog <- c(PF12689 = "phosphoheptose isomerase")

# Proteins with a selected function by host family, overall and for the subset
# whose reference is also authenticated in the same interval.
viral_selected_functions <- function(proteins, authenticated, samples) {
  same_interval <- distinct(authenticated, reference, short_label = as.character(short_label), also = TRUE)
  events <- distinct(samples, short_label, event = event_label(as.character(event)))
  joined_events <- function(event) if (length(event)) paste(sort(unique(event)), collapse = ";") else NA_character_
  proteins |>
    mutate(pfam = sub("\\.\\d+$", "", pfam_acc)) |>
    filter(pfam %in% names(selected_viral_functions)) |>
    left_join(same_interval, by = c("reference", "short_label"), relationship = "many-to-one") |>
    inner_join(events, by = "short_label", relationship = "many-to-one") |>
    mutate(
      also = coalesce(also, FALSE),
      conflict = coalesce(phrog_annotation == conflicting_phrog[pfam], FALSE)
    ) |>
    summarise(
      proteins = n_distinct(protein_id), references = n_distinct(reference),
      intervals = n_distinct(short_label), events = joined_events(event),
      protein_intervals = n_distinct(protein_id, short_label),
      proteins_also = n_distinct(protein_id[also]), references_also = n_distinct(reference[also]),
      intervals_also = n_distinct(short_label[also]), events_also = joined_events(event[also]),
      conflicting = n_distinct(protein_id[conflict]),
      .by = c(host_family, pfam)
    ) |>
    arrange(host_family, match(pfam, names(selected_viral_functions))) |>
    mutate(selected_function = unname(selected_viral_functions[pfam]), .after = pfam)
}
