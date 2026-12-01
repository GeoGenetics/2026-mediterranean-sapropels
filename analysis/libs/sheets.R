# Supplementary tables as printed in the workbooks: a title row, a legend row,
# a blank row, then readable headers. Values come unchanged from the tables;
# only columns are chosen, renamed and ordered, and codes spelled out.

event_label <- function(feature) {
  dplyr::case_match(feature, "Non-sapropel" ~ "NS", .default = sub("^Sapropel", "S", feature))
}

host_category_label <- function(category) {
  dplyr::case_match(
    category,
    "iPHoP_prokaryote" ~ "Prokaryote (iPHoP)",
    "taxonomy_inferred_eukaryote" ~ "Eukaryote (viral taxonomy)",
    "unresolved" ~ "Unresolved"
  )
}

damage_status_label <- function(status) {
  dplyr::case_match(
    status,
    "bad_fit" ~ "Bad fit", "fitted" ~ "Good fit", "no_damage_fit" ~ "No damage fit"
  )
}

strip_rank_prefix <- function(x) sub("^[a-zA-Z]__", "", x)

lineage_columns <- c(
  Domain = "domain", Lineage = "lineage", Kingdom = "kingdom", Phylum = "phylum",
  Class = "class", Order = "order", Family = "family", Genus = "genus", Species = "species"
)

damage_columns <- c(
  `A (damage amplitude)` = "A_b", `q (damage decay)` = "q_b", `c (background)` = "c_b",
  `phi (overdispersion)` = "phi_b", Fit = "fit", Damage = "damage"
)

community_columns <- c(
  Sample = "label", `Taxon ID` = "taxid", `Taxonomic rank` = "rank", lineage_columns,
  Reference = "reference", `Number of reads` = "n_reads", `Number of alignments` = "n_alns",
  `Mean read length` = "read_length_mean", `Read length SD` = "read_length_std",
  `Minimum read length` = "read_length_min", `Maximum read length` = "read_length_max",
  `Median read length` = "read_length_median", `Modal read length` = "read_length_mode",
  `GC content` = "gc_content", `Aligned read length` = "read_aligned_length",
  `Alignment score` = "read_aln_score",
  `Edit distance` = "edit_distances", `Mean read ANI` = "read_ani_mean",
  `Read ANI SD` = "read_ani_std", `Median read ANI` = "read_ani_median",
  `Bases covered` = "bases_covered", `Maximum covered bases` = "max_covered_bases",
  `Mean covered bases` = "mean_covered_bases", `Mean coverage` = "coverage_mean",
  `Mean coverage (truncated)` = "coverage_mean_trunc",
  `Truncated reference length (TAD80)` = "coverage_mean_trunc_len",
  `Mean coverage at covered positions` = "coverage_covered_mean",
  `Reference length` = "reference_length", `BAM reference length` = "bam_reference_length",
  Breadth = "breadth", `Expected breadth` = "exp_breadth",
  `Observed / expected breadth` = "breadth_exp_ratio", `Number of bins` = "n_bins",
  `Site density` = "site_density", Entropy = "entropy", `Normalised entropy` = "norm_entropy",
  Gini = "gini", `Normalised Gini` = "norm_gini", c_v = "c_v", d_i = "d_i",
  `Coverage evenness` = "cov_evenness", `Taxonomic abundance (reads)` = "tax_abund_read",
  `Taxonomic abundance (alignments)` = "tax_abund_aln",
  `Taxonomic abundance (TAD)` = "tax_abund_tad", `Number of reads (TAD)` = "n_reads_tad",
  Abundance = "abundance", damage_columns, `Damage classification` = "is_dmg",
  `Age (ka)` = "age_ka"
)

host_columns <- c(
  Reference = "reference", Phylum = "phylum", `Host category` = "host_category",
  `Host evidence` = "host_evidence", `Host domain` = "host_domain",
  `Host family` = "host_family", `Confidence score` = "confidence_score",
  `Number of top-score rows` = "n_top_score_rows"
)

label_hosts <- function(data) {
  dplyr::mutate(data, host_category = host_category_label(host_category))
}

universe_labels <- c(
  paper_intervals = "Study intervals",
  sapropel_intervals = "Sapropel intervals", damaged_paper = "Study intervals, damaged",
  damaged_sapropel = "Sapropel intervals, damaged",
  gene_filtered_catalogue = "Gene-filtered proteins",
  gene_and_same_interval_reference_authentication =
    "Gene-filtered proteins, reference also authenticated in the same interval"
)

sheet <- function(tab, table, title, legend, columns, prepare = identity) {
  list(tab = tab, table = table, title = title, legend = legend, columns = columns, prepare = prepare)
}

sheet_specs <- function(sample_key) {
  library_samples <- dplyr::select(sample_key, label, sample = internal_name_by_dom)
  list(
    sheet(
      "1 - Geochemistry", "geochemistry",
      "Supplementary Table 1. Geochemical characteristics",
      "TOC (total organic carbon) is a percentage of dry sediment; δ13Corg is relative to V-PDB; C/N is the molar carbon-to-nitrogen ratio. Elemental ratios use mass concentrations and the scales in the headings. NS, non-sapropel interval; SST, sea surface temperature. Age is the estimated age of the interval in thousand years before present. SST Site 967 values are event means, listed once per event; there are none for non-sapropel intervals. * TOC and δ13Corg values: Coffinet et al. (2020; doi:10.5194/bg-17-317-2020), citing Schmidt et al. (2017; doi:10.1016/j.gca.2017.03.005). ** Site 967 event means: Emeis et al. (2003; doi:10.1029/2000PA000617).",
      NULL,
      \(data) data |>
        dplyr::mutate(Sample = sub(" ", "_", Sample), Event = dplyr::coalesce(Event, "NS")) |>
        dplyr::rename(
          `Ba/Al (×100)` = `Ba/Al (x100)`, `Ti/Al (×100)` = `Ti/Al (x100)`,
          `Mo/Al (×10,000)` = `Mo/Al (x10000)`, `V/Al (×10,000)` = `V/Al (x10000)`
        )
    ),
    sheet(
      "1b - Core reflectance", "core_reflectance",
      "Supplementary Table 1b. Sediment luminosity and chlorin index (Extended Data Fig. 1)",
      "Sediment luminosity and chlorin index from reflectance colour scans of cores GeoB15103-1 and GeoB15103-2 measured onboard at 1-cm depth intervals, as shown in Extended Data Fig. 1. The chlorin index is the weighted mean reflectance at 580 and 730 nm divided by the minimum reflectance between 660 and 670 nm. Sampled interval names the event of the depths sampled for bulk geochemical, lipid biomarker and eDNA analyses (S1, S3, S5 and S6, sapropels; NS, non-sapropel interval) and is empty for depths that were not sampled.",
      NULL
    ),
    sheet(
      "1c - High-res organic matter", "hires_organic_matter",
      "Supplementary Table 1c. High-resolution bulk organic matter across S1, S3 and S5 in core GeoB15103-1 (Extended Data Fig. 2)",
      "TOC content, δ13Corg and C/N ratios of high-resolution (1.5 cm) samples across S1, S3 and S5 in core GeoB15103-1, as shown in Extended Data Fig. 2. TOC (total organic carbon) is a percentage of dry sediment; δ13Corg is relative to V-PDB; C/N is the carbon-to-nitrogen ratio.",
      NULL
    ),
    sheet(
      "2 - Sequencing", c("sequencing_summary", "read_funnel"),
      "Supplementary Table 2. Sequencing and read-processing summary",
      "One row per sequencing library. Sample gives the core and depth interval (GeoB station-core_top-bottom cm); libraries ending in NC or NL are negative controls. Read counts and lengths are given after initial processing, after read extension and after dereplication. Record reduction is the percentage decrease from the initial to the dereplicated read count; extension is the increase in mean read length. The last columns follow the dereplicated reads through taxonomic profiling, as counts and as percentages of the dereplicated read count. Reassigned reads aligned with Bowtie2 to references holding at least three reads, with a read ANI of at least 92%, after each read was reassigned to a single reference (filterBAM reassign). Filtered reads are the reads of the filtered alignment (filterBAM reference filters, including a read ANI of at least 94%) assigned taxonomically by LCA. Profiled reads belong to the prokaryotic and viral references that remained after removing control contaminants (Supplementary Table 3) and eukaryotic references (Supplementary Table 4b), that passed the coverage filters (normalised entropy > 0.6, breadth > 0.01, observed/expected breadth ≥ 0.75) and that have a damage fit; these are the references of Supplementary Table 4. Profiled columns are blank for libraries without damage fits: negative controls and replicate libraries replaced by a deeper library of the same sample.",
      c(
        Library = "label", Sample = "sample",
        `Initial read count` = "num_seqs_initial", `Initial total length (bp)` = "sum_len_initial",
        `Initial mean read length (bp)` = "avg_len_initial",
        `Extended read count` = "num_seqs_extension",
        `Extended total length (bp)` = "sum_len_extension",
        `Extended mean read length (bp)` = "avg_len_extension",
        `Dereplicated read count` = "num_seqs_derep",
        `Dereplicated total length (bp)` = "sum_len_derep",
        `Dereplicated mean read length (bp)` = "avg_len_derep",
        `Record reduction (%)` = "record_reduction_percent", `Extension (bp)` = "extension_bp",
        `Reassigned reads` = "reads_reassigned", `Reassigned reads (%)` = "reads_reassigned_percent",
        `Filtered reads` = "reads_filtered", `Filtered reads (%)` = "reads_filtered_percent",
        `Profiled reads` = "reads_profiled", `Profiled reads (%)` = "reads_profiled_percent",
        `Profiled references` = "references_profiled"
      ),
      \(data) data$sequencing_summary |>
        dplyr::left_join(data$read_funnel, by = "label", relationship = "one-to-one") |>
        dplyr::left_join(library_samples, by = "label", relationship = "many-to-one") |>
        dplyr::arrange(is.na(sample), sample, label) |>
        dplyr::mutate(sample = dplyr::coalesce(sample, "Negative control"))
    ),
    sheet(
      "3 - Controls", "control_contaminant_lineage",
      "Supplementary Table 3. References identified as control contaminants",
      "Reference genomes identified as contaminants from the negative-control libraries. Taxonomy follows GTDB. Taxonomic rank is subspecies in every row, the genome-level rank of the profiling taxonomy, whose node names are S__ followed by the reference accession. Profiling taxon ID is the node identifier in that taxonomy.",
      c(
        Reference = "name", `Taxonomic rank` = "rank", `Profiling taxon ID` = "taxid",
        lineage_columns[c("Domain", "Phylum", "Class", "Order", "Family", "Genus", "Species")]
      ),
      \(data) dplyr::mutate(data, dplyr::across(domain:species, strip_rank_prefix))
    ),
    sheet(
      "4 - Community", "community_detailed",
      "Supplementary Table 4. Taxonomic composition and DNA damage estimates by sample",
      "One row per reference genome and sample. Taxon ID is the node identifier in the profiling taxonomy, and Taxonomic rank is subspecies, the genome-level rank, in every row. Taxonomy follows GTDB for archaea and bacteria and ICTV rank names for viruses (d__ domain, l__ lineage, k__ kingdom, p__ phylum, c__ class, o__ order, f__ family, g__ genus, s__ species). A rank without a classification carries the name of the nearest classified rank above it; for example, p__Viruses marks viruses without a phylum, and p__Bamfordvirae a virus classified only to the kingdom Bamfordvirae. Twelve mirusvirus references (class Mirusviricetes) are placed in the phylum Mirusviricota (realm Duplodnaviria, kingdom Heunggongvirae), and two Pithoviridae references that lack higher ranks in the reference taxonomy are placed in Nucleocytoviricota (class Megaviricetes, order Pimascovirales). Read, alignment, identity (ANI) and coverage statistics come from the competitive read alignment. Reads were aligned end-to-end with Bowtie2; Alignment score is the mean alignment score, which is 0 for a perfect match and falls by 1 for each mismatch or gap position, and Edit distance is the mean number of mismatches and indels per read. Read ANI is (1 − edit distance/read length) × 100. Maximum and Mean covered bases are the longest and mean lengths of contiguous covered stretches. Mean coverage (truncated) is the mean depth after removing the 10% highest- and 10% lowest-coverage positions (TAD80); Mean coverage at covered positions excludes positions without reads. Truncated reference length (TAD80) is the reference length remaining after TAD80 truncation. BAM reference length is the length in the alignment header. Expected breadth is 1 − e^(−mean coverage). Number of bins is the number of histogram bins, chosen automatically, into which the read-coverage distribution is divided, and Site density is 1,000 × covered positions / BAM reference length. Entropy, Gini, c_v (coefficient of variation) and d_i (index of dispersion) describe the coverage distribution; Normalised entropy and Normalised Gini are their normalised forms, and Coverage evenness is the evenness score of Oexle (2016; doi:10.1038/jhg.2016.21). Taxonomic abundance (reads) and (alignments) are read and alignment counts divided by reference length; Taxonomic abundance (TAD) is the estimated number of reads in the TAD80 region, Number of reads (TAD), divided by the length of that region. A, q, c and phi are the parameters of the metaDMG damage model, and Fit is the metaDMG fit-quality class (good or bad); Damage equals A for good fits and is 0 for bad fits, which are classified as non-damaged. Damage classification uses the threshold given in Methods. Abundance is the TAD80-based abundance or, where the TAD80 estimate is zero, the length-normalised read count (Methods).",
      community_columns,
      \(data) dplyr::mutate(data, age_ka = age / 1000, species = gsub(" +", " ", species))
    ),
    sheet(
      "4b - Eukaryote damage", "eukaryote_damage_paper",
      "Supplementary Table 4b. Damage estimates for eukaryotic taxa by library",
      "One row per eukaryotic taxon assignment and library. Taxon name and Taxon ID are the name and identifier of the assigned taxon in the profiling taxonomy. Taxonomy follows GTDB-style rank prefixes. A rank without a classification carries the name of the nearest classified rank above it; for example, c__Amoebozoa marks taxa without a class assignment within Amoebozoa. A, q, c and phi are the parameters of the metaDMG damage model, reported for every fit; Fit is the metaDMG fit-quality class (good or bad) and is blank where no fit is available. Damage equals A for good fits and is blank for bad or missing fits. Damage fit status counts are in Supplementary Table 4c. Event is the sapropel (S1, S3, S5 or S6), or NS for non-sapropel intervals.",
      c(
        `Library label` = "label", Sample = "sample", `Taxon name` = "name",
        `Taxon ID` = "taxid", `Taxonomic rank` = "rank", `Number of reads` = "nreads",
        Abundance = "abundance", lineage_columns, damage_columns,
        `Damage fit status` = "damage_evidence_status", `Age (ka)` = "age_ka",
        Event = "event"
      ),
      \(data) dplyr::mutate(
        data,
        damage_evidence_status = damage_status_label(damage_evidence_status),
        age_ka = age / 1000, event = event_label(specific_feature)
      )
    ),
    sheet(
      "4c - Damage fit summary", "eukaryote_damage_summary",
      "Supplementary Table 4c. Eukaryotic taxon records by damage-fit status",
      "Number of eukaryotic taxon–library records in Supplementary Table 4b by damage-fit status.",
      c(`Damage fit status` = "damage_evidence_status", `Number of records` = "n_species_library_rows"),
      \(data) data |>
        dplyr::filter(included_in_paper) |>
        dplyr::mutate(damage_evidence_status = damage_status_label(damage_evidence_status))
    ),
    sheet(
      "5 - SourceTracker", "sourcetracker_s5",
      "Supplementary Table 5. SourceTracker mixing proportions by sample",
      "Proportion of each sample's community attributed by SourceTracker to each source environment; Unknown is the proportion not attributed to any source. Proportions in a row sum to 1. The 648 source metagenomes are listed in Supplementary Table 5b (Fig. 1d source = Yes).",
      NULL,
      \(data) dplyr::rename(data, Sample = sample)
    ),
    sheet(
      "5b - Source accessions", "sourcetracker_accessions",
      "Supplementary Table 5b. Public metagenomes used in Fig. 1d and Extended Data Fig. 3",
      "Public metagenomes used as SourceTracker sources in Fig. 1d (Fig. 1d source = Yes; 648 runs, 605 BioSamples, 107 studies) and in Extended Data Fig. 3 (Reference; 502 runs, 483 BioSamples, 73 studies), and as Mediterranean comparison samples in Extended Data Fig. 3 (49 runs, 39 BioSamples, 5 studies). Runs with the role Not used were used only as Fig. 1d sources. In total, the table lists 658 runs from 613 BioSamples and 108 studies. Environment is the GOLD ecosystem classification.",
      c(
        `Role in Extended Data Fig. 3` = "ed3_role", `Run accession` = "run",
        `BioSample accession` = "biosample", `Study accession` = "study",
        Environment = "environment", `Fig. 1d source` = "fig1d_source"
      ),
      \(data) dplyr::mutate(
        data,
        environment = gsub(":", " > ", sub("^root:", "", environment)),
        ed3_role = dplyr::case_match(
          mediterranean_panel,
          "Reference" ~ "Reference", "Comparison" ~ "Mediterranean comparison",
          .default = "Not used"
        ),
        fig1d_source = ifelse(global_panel %in% "Source", "Yes", "No")
      )
    ),
    sheet(
      "6 - Pigments", "bulk_pigments",
      "Supplementary Table 6. Bulk chlorophyll pigment composition",
      "Chlorophyll pigment composition of bulk sediment. BChl a, bacteriochlorophyll a; DV-Chl a, divinyl chlorophyll a; Chl a, chlorophyll a.",
      c(
        Sample = "sample", Event = "event", `BChl a/Chl a (%)` = "bchl_a_to_chl_a",
        `DV-Chl a/Chl a (%)` = "dv_chl_a_to_chl_a", `BChl a (% of pigment sum)` = "bchl_a_percent",
        `DV-Chl a (% of pigment sum)` = "dv_chl_a_percent", `Chl a (% of pigment sum)` = "chl_a_percent"
      )
    ),
    sheet(
      "7a - Dsr screen", "dsr_screen",
      "Supplementary Table 7a. Dsr classifications and pathway completeness for selected reference genomes",
      "Reference genomes of four selected sulphur-associated genera, screened with DiSCo for dissimilatory sulphite reductase (DsrA, DsrB). Pathway completeness is for KEGG module M00596 (dissimilatory sulphate reduction). Filtered DiSCo result states whether the reference is present (Found) or absent (Not found) in the filtered DiSCo output. The 15 references with oxidative DsrA and DsrB and M00596 completeness ≥ 0.9 are the selected oxidative Dsr references of Supplementary Tables 7b and 7c.",
      c(
        Reference = "reference", Genus = "genus", `M00596 pathwise completeness` = "completeness",
        `Completeness ≥ 0.9` = "passes", `Filtered DiSCo result` = "disco_result",
        `DsrA classification` = "dsra", `DsrB classification` = "dsrb"
      ),
      \(data) dplyr::mutate(
        data,
        genus = strip_rank_prefix(genus), passes = ifelse(passes, "Yes", "No"),
        dplyr::across(c(dsra, dsrb), \(x) dplyr::coalesce(x, "Not available"))
      )
    ),
    sheet(
      "7b - Dsr share", "dsr_shares",
      "Supplementary Table 7b. Share of selected oxidative Dsr references by sample",
      "Share of the damaged and non-damaged fractions of each sample contributed by the selected oxidative Dsr references of Supplementary Table 7a. NS, non-sapropel interval.",
      c(
        Sample = "sample", Fraction = "fraction", `Abundance of selected oxidative Dsr references` = "abundance",
        `Total abundance` = "total", `Selected oxidative Dsr references (%)` = "share", Event = "event",
        `Age (ka)` = "age_ka", `TOC (%)` = "toc", `Mo/Al (×10,000)` = "mo_al", `V/Al (×10,000)` = "v_al"
      ),
      \(data) dplyr::mutate(data, event = event_label(event))
    ),
    sheet(
      "7c - Dsr contributors", "dsr_contributors",
      "Supplementary Table 7c. Selected oxidative Dsr references by sample",
      "Abundance of each selected oxidative Dsr reference (Supplementary Table 7a) in the damaged and non-damaged fractions of each sample. Share of sample fraction is the reference's abundance as a percentage of the total abundance of that fraction (Supplementary Table 7b).",
      c(
        Sample = "sample", Fraction = "fraction", Reference = "reference", Abundance = "abundance",
        `Share of sample fraction (%)` = "share"
      )
    ),
    sheet(
      "8a - Viral hosts", "viral_hosts_iphop",
      "Supplementary Table 8a. Predicted prokaryotic hosts of viral references",
      "Viral references detected in the study intervals with a prokaryotic host predicted by iPHoP (host genus model). For each reference the prediction with the highest confidence score is given; references with tied top scores are listed in Supplementary Table 8i. Number of top-score rows is the number of iPHoP predictions that share the highest confidence score. p__Viruses marks viral references without a phylum assignment.",
      host_columns[names(host_columns) != "Host evidence"], label_hosts
    ),
    sheet(
      "8b - Selected functions", "viral_selected_functions",
      "Supplementary Table 8b. Selected viral functions and reference authentication",
      "Counts of DART-authenticated viral proteins with selected functions, by host family. Functions are named after their Pfam families (PF01701, PF02468, PF12689, PF00124 and PF00923). Columns with 'also' in the heading count the subset whose whole viral reference is also authenticated in the same interval (Supplementary Table 8h); Events also reference-authenticated is blank where there is no such subset. Proteins with conflicting annotations have a PHROG annotation that disagrees with the Pfam family; for the acid phosphatase family (PF12689), the PHROG annotation is phosphoheptose isomerase.",
      c(
        `Host family` = "host_family", `Selected function` = "selected_function",
        `Number of distinct proteins` = "proteins", `Number of distinct references` = "references",
        `Number of intervals` = "intervals", Events = "events", `Protein–interval pairs` = "protein_intervals",
        `Proteins also reference-authenticated` = "proteins_also", `References also authenticated` = "references_also",
        `Intervals also reference-authenticated` = "intervals_also",
        `Events also reference-authenticated` = "events_also",
        `Proteins with conflicting annotations` = "conflicting"
      )
    ),
    sheet(
      "8c - Viral authentication", "viral_authentication",
      "Supplementary Table 8c. Viral references authenticated as ancient by DART",
      "Viral references authenticated as ancient by DART in each sample, with DART statistics, IMG/VR phylum, ecosystem of origin and genome length. Ecosystem is blank, and Broad ecosystem is Unclassified, where IMG/VR gives none. Protein coverage is the fraction of CDSs (DART count) with assigned reads; damage-weighted protein coverage (DWPC) is the fraction of CDSs with damaged reads multiplied by the mean posterior. The noise floor (p_f) is the probability, estimated for each sample by expectation–maximisation, that a CDS is detected by chance; λ is the CDS count multiplied by p_f, the number of genes expected to be detected by chance. The P value is the Poisson probability of detecting at least the observed number of genes given λ. The Q value is the false-discovery-rate-adjusted P value reported by DART; the table lists references with Q ≤ 0.05. P and Q values shown as 0 were too small for DART to represent. Estimated ancient reads is the DART estimate of reads from ancient DNA (number of reads × estimated ancient fraction where DART gives no estimate); ancient reads per Mb of genome divides this by genome length and multiplies by 10⁶.",
      c(
        Sample = "short_label", Reference = "reference", `CDS count (DART)` = "n_cds.x",
        `Number of genes` = "n_genes", `Number of damaged genes` = "n_damaged_genes",
        `Protein coverage` = "prot_coverage",
        `Mean posterior` = "mean_posterior", `Damage-weighted protein coverage (DWPC)` = "dwpc",
        `Estimated ancient fraction` = "damaged_frac", `Number of reads` = "n_reads",
        `Mean coverage` = "coverage_mean", `Mean identity` = "avg_identity",
        `Mean read length` = "avg_read_length", `Noise floor (p_f)` = "p_f",
        `Genes expected by chance (λ)` = "lambda",
        `P value` = "pvalue", `Q value` = "qvalue", Phylum = "phylum", Ecosystem = "ecosystem",
        `Broad ecosystem` = "ecosystem_broad", `Genome length (nt)` = "genome_nt",
        Event = "event", `Age (ka)` = "age_ka", `Estimated ancient reads` = "n_damaged",
        `Ancient reads per Mb of genome` = "reads_norm"
      ),
      \(data) dplyr::mutate(
        data,
        short_label = as.character(short_label), event = event_label(event),
        ecosystem = dplyr::na_if(ecosystem, ";;;")
      )
    ),
    sheet(
      "8d - Viral proteins", "viral_proteins",
      "Supplementary Table 8d. Viral protein annotations by interval and host family",
      "DART-authenticated viral genes with PHROG and Pfam annotations, functional category, sample and host family of the viral reference. Genes pass the DART per-gene filter (mean posterior ≥ 0.7, start diversity > 0.3 and positional score > 0.5). Protein ID is the IMG/VR protein identifier, beginning with the viral reference, and Sequence number is the identifier used in the annotation searches. PHROG and Pfam annotations are the best hit per protein with probability ≥ 90% and query or target coverage ≥ 0.4; blank cells mean that no hit passed these thresholds. PHROG annotation is NA for hits to PHROGs without a functional annotation (PHROG category unknown function). Revised category is the category assigned to the protein's Pfam family in the study's Pfam-to-category mapping, which includes Unknown; it is blank where the protein has no Pfam hit or its family is not in the mapping. Functional category is taken from the PHROG annotation. Proteins whose PHROG hit falls outside the named categories (DNA/RNA transactions/processing, Virion structure and morphogenesis, Lysis, Translation, and AMG and other), including hits to PHROGs of unknown function, are Other. Proteins without a PHROG hit take their revised category, with toxin–antitoxin and restriction–modification (TA/RM) systems counted as AMG and other, or Unknown where there is no revised category. Mean read depth is the depth reported for the gene in that sample.",
      c(
        `Protein ID` = "protein_id", `Sequence number` = "seq_n", Reference = "reference",
        `PHROG annotation` = "phrog_annotation", `PHROG category` = "phrog_category",
        `Pfam accession` = "pfam_acc", `Pfam name` = "pfam_name",
        `Pfam description` = "pfam_description", `Revised category` = "category_new",
        `Functional category` = "functional_category", Sample = "short_label",
        `Host family` = "host_family", `Mean read depth` = "depth_mean"
      ),
      \(data) dplyr::mutate(data, short_label = as.character(short_label))
    ),
    sheet(
      "8e - Host provenance", "viral_hosts_paper",
      "Supplementary Table 8e. Viral host classifications and their sources",
      "One row per viral reference. Phylum follows Supplementary Table 4; p__Viruses marks references without a phylum assignment, and p__Bamfordvirae a reference classified only to the kingdom Bamfordvirae. Host category is Eukaryote (viral taxonomy) when the viral phylum infects eukaryotes, Prokaryote (iPHoP) when iPHoP predicts a host, and Unresolved otherwise. Host domain, host family and confidence score give the top iPHoP prediction wherever one exists, including for references classified from viral taxonomy. Number of top-score rows counts predictions tied at the highest confidence score (Supplementary Table 8i).",
      host_columns, label_hosts
    ),
    sheet(
      "8f - Host categories", "viral_host_universes",
      "Supplementary Table 8f. Viral reference counts by host category and sample set",
      "Distinct viral references per host category in nested reference sets: those detected in the study intervals, those in sapropel intervals, and the damaged subsets of each. Percent references is the share of the set total.",
      c(
        `Reference set` = "universe", `Total unique references` = "total_unique_references",
        `Percent references` = "percent_references", `Host category` = "host_category",
        `Number of references` = "n_references"
      ),
      # Inputs hold only the study's references, so all_input repeats paper_intervals.
      \(data) data |>
        dplyr::filter(universe != "all_input") |>
        label_hosts() |>
        dplyr::mutate(universe = unname(universe_labels[universe]))
    ),
    sheet(
      "8g - Protein counts", "viral_family_counts",
      "Supplementary Table 8g. Viral reference and protein counts by host family",
      "Counts by host family for gene-filtered viral proteins, and for the subset whose viral reference is also authenticated in the same interval. Gene-filtered proteins are DART-detected viral genes that pass the per-gene filter (mean posterior ≥ 0.7, start diversity > 0.3 and positional score > 0.5).",
      c(
        `Protein set` = "universe", `Host family` = "host_family",
        `Number of references` = "references", `Number of proteins` = "proteins",
        `Protein–interval pairs` = "gene_interval_rows", `Number of intervals` = "intervals"
      ),
      \(data) dplyr::mutate(data, universe = unname(universe_labels[universe]))
    ),
    sheet(
      "8h - Reference authentication", "viral_authentication_crosswalk",
      "Supplementary Table 8h. Viral reference authentication by sample and host family",
      "One row per viral reference, host family and sample with gene-filtered proteins, that is, DART-detected viral genes that pass the per-gene filter (mean posterior ≥ 0.7, start diversity > 0.3 and positional score > 0.5). The last column states whether the whole reference is also DART-authenticated in the same interval.",
      c(
        Reference = "reference", `Host family` = "host_family", Sample = "short_label",
        `Reference authenticated in same interval` = "same_interval_reference_authenticated"
      ),
      \(data) dplyr::mutate(
        data,
        short_label = as.character(short_label),
        same_interval_reference_authenticated = ifelse(same_interval_reference_authenticated, "Yes", "No")
      )
    ),
    sheet(
      "8i - Top-score ties", "viral_host_ties",
      "Supplementary Table 8i. iPHoP host predictions with tied confidence scores",
      "iPHoP host-genus predictions for viral references whose highest confidence score is shared by more than one prediction. The prediction listed first in the iPHoP output is the one used in Supplementary Tables 8a and 8e. Host genus gives the full host lineage to genus. Host taxonomy is given as in the iPHoP Aug_2023_pub_rw host database (Methods), so some phylum names differ from those used elsewhere in this study (for example, Cyanobacteriota for Cyanobacteria and Pseudomonadota for Proteobacteria). List of methods gives each supporting iPHoP method with its score (method;score), separated by spaces, and Order in iPHoP output is the position of the prediction in the iPHoP output. AAI is blank where iPHoP reports none.",
      c(
        Reference = "reference",
        `AAI to closest RaFAH reference` = "aai_to_closest_ra_fah_reference",
        `Host genus` = "host_genus", `Confidence score` = "confidence_score",
        `List of methods` = "list_of_methods", `Order in iPHoP output` = "source_row",
        `Number of top-score rows` = "n_top_score_rows"
      )
    ),
    sheet(
      "9 - SAP references", "sap_references",
      "Supplementary Table 9. Sugar–acid preference predictions for reference genomes",
      "Sugar–acid preference (SAP) predictions for reference genomes. Sugar and Acid are the genome's relative abundances of genes in sugar- and acid-degradation pathways, the inputs to the SAP model (Methods). Transformed is the model prediction, tanh(s × Sugar + a × Acid), where s and a are the model coefficients; the hyperbolic tangent keeps predictions between −1 and 1. SAP is the preference score used in the text and figures, a linear rescaling of Transformed. The model was trained on bacteria. Taxonomy follows GTDB; Lineage and Kingdom are not GTDB ranks, and for archaea and bacteria they carry the domain name (for example, l__Bacteria and k__Bacteria).",
      c(
        Reference = "reference", Sugar = "sugar", Acid = "acid", Transformed = "transformed",
        SAP = "SAP", lineage_columns
      )
    ),
    sheet(
      "10a - CAZy reads", "cazy_reads",
      "Supplementary Table 10a. CAZy evidence from translated reads",
      "Support for selected CAZy families from DART-translated reads annotated with dbCAN, by sample. Group is the functional class of the family. Family support is the sum of DART-estimated ancient reads on dbCAN targets annotated with the family, and Total support is the same sum over all dbCAN targets in the sample; a target annotated with several families counts towards each. Family targets and All dbCAN targets count the annotated targets, and Support per 1,000 is 1,000 × Family support / Total support.",
      c(
        Group = "group", Family = "family", Substrate = "substrate", Event = "event",
        Sample = "sample", `Family targets` = "targets", `Family support` = "support",
        `Total support` = "denominator", `All dbCAN targets` = "all_targets",
        `Support per 1,000` = "per_mille"
      ),
      \(data) dplyr::mutate(data, event = event_label(event), per_mille = round(per_mille, 3))
    ),
    sheet(
      "10b - CAZy genomes", "cazy_genomes",
      "Supplementary Table 10b. Abundance-weighted CAZy estimates from reference genomes",
      "Abundance-weighted CAZy family estimates from the annotated reference genomes detected in each sample. Copies per genome is the weighted mean number of family copies; Share with family is the weighted share of genomes that carry the family; References is the number of reference genomes.",
      c(
        Event = "event", Sample = "sample", `Age (ka)` = "age_ka", Family = "family",
        `Copies per genome` = "copies_per_genome", `Share with family` = "share_with_family",
        References = "references"
      ),
      \(data) dplyr::mutate(data, event = event_label(event))
    ),
    sheet(
      "11 - Oxygen sensitivity", "oxygen_sensitivity",
      "Supplementary Table 11. Oxygen-signature sensitivity within bacterial and archaeal domains",
      "Abundance of references carrying the selected oxygen-oxidase signatures (Methods) as a percentage of their domain's abundance, in the damaged fraction of each sample. Domain share is the domain's percentage of the damaged fraction's total abundance.",
      c(
        Sample = "sample", Fraction = "fraction", Domain = "domain", Abundance = "abundance",
        `Oxygen-signature abundance` = "O_abundance",
        `Oxygen signature within domain (%)` = "O_within_domain_percent",
        `Domain share (%)` = "domain_share_percent"
      )
    ),
    turnover_sheet()
  )
}

# A tab drawn from several tables gets them as a named list.
sheet_data <- function(spec, tables) {
  data <- if (length(spec$table) == 1) {
    tables[[spec$table]]$data
  } else {
    purrr::map(purrr::set_names(spec$table), \(id) tables[[id]]$data)
  }
  data <- spec$prepare(data)
  if (is.null(spec$columns)) data else dplyr::select(data, dplyr::all_of(spec$columns))
}

# Tables of a tab: one, or one per block of a stacked tab.
sheet_tables <- function(spec) {
  if (is.null(spec$blocks)) spec$table else purrr::map_chr(spec$blocks, "table")
}

# One TSV per workbook tab, laid out as the tab: title, legend, blank, header,
# rows. A stacked tab repeats subtitle, header, rows, note and a blank line for
# each block, and ends with a footer.
write_sheets <- function(tables, dir) {
  dir.create(dir)
  specs <- sheet_specs(tables$sample_key$data)
  purrr::map(specs, function(spec) {
    path <- file.path(dir, paste0(spec$tab, ".tsv"))
    writeLines(c(spec$title, spec$legend, ""), path)
    if (is.null(spec$blocks)) {
      readr::write_tsv(sheet_data(spec, tables), path, na = "", append = TRUE, col_names = TRUE)
    } else {
      for (block in spec$blocks) {
        write(block$subtitle, path, append = TRUE)
        readr::write_tsv(sheet_data(block, tables), path, na = "", append = TRUE, col_names = TRUE)
        write(c(block$note, ""), path, append = TRUE)
      }
      write(spec$footer, path, append = TRUE)
    }
    tibble::tibble(tab = spec$tab, table_id = paste(sheet_tables(spec), collapse = ";"),
                   file = file.path("sheets", basename(path)))
  }) |>
    purrr::list_rbind()
}

# Supplementary Table 12: stacked blocks 12a-12g, rounded to three decimals.
event_pair_label <- function(x) sub("-", "–", x, fixed = TRUE)

rank_label <- function(rank) {
  dplyr::case_match(rank, "none" ~ "None (unrestricted)", "module" ~ "KEGG module", .default = tools::toTitleCase(rank))
}

round_sheet <- function(data) {
  dplyr::mutate(data, dplyr::across(dplyr::where(is.double), \(x) round(x, 3)))
}

pair_columns <- c(`S1–S3` = "S1-S3", `S1–S5` = "S1-S5", `S1–S6` = "S1-S6", `S3–S5` = "S3-S5", `S3–S6` = "S3-S6",
                  `S5–S6` = "S5-S6")

null_columns <- c(
  `Permutation restricted within` = "rank", `Abundance classes` = "classes",
  `Observed (species − module)` = "observed", `Null mean` = "null_mean", `Null 2.5%` = "null_lo",
  `Null 97.5%` = "null_hi", P = "p"
)

block <- function(table, subtitle, columns, prepare, note) {
  list(table = table, subtitle = subtitle, columns = columns, prepare = \(data) round_sheet(prepare(data)), note = note)
}

turnover_sheet <- function() {
  list(
    tab = "12 - Turnover and recurrence",
    title = "Supplementary Table 12. Taxonomic turnover and functional recurrence across sapropel events",
    legend = "Results of the taxonomic turnover and functional recurrence analyses described in Supplementary Methods 1.10 and Supplementary Discussion 2.9, in blocks 12a–12h.",
    blocks = list(
      block(
        "turnover_between_events", "12a. Bray–Curtis dissimilarity between events",
        c(Profile = "profile", Level = "rank", Units = "units", Mean = "bc_mean", pair_columns),
        \(data) dplyr::mutate(data, rank = rank_label(rank)),
        "Damaged fraction, rarefied to the smallest interval total (1,290,233) and averaged over 20 draws. Units is the number of taxa or KEGG modules at each level. Genome-inferred module composition uses species carrier fractions of 261 complete KEGG modules. Read-level values use DART-supported reads with a KEGG orthologue that also mapped to a GTDB reference; the read-level module value (459 modules) is a mean over event pairs only."
      ),
      block(
        "turnover_within_events", "12b. Within-event Bray–Curtis dissimilarity (replicate floor)",
        c(Level = "profile", S1 = "S1", S3 = "S3", S5 = "S5", Mean = "mean"),
        \(data) dplyr::mutate(data, profile = dplyr::case_match(
          profile,
          "module" ~ "KEGG module (species carrier fraction)", "module_all" ~ "KEGG module (all references)",
          "module_bacteria" ~ "KEGG module (bacterial references)",
          "module_archaea" ~ "KEGG module (archaeal references)", .default = tools::toTitleCase(profile)
        )),
        "Dissimilarity between the two intervals of each event sampled twice."
      ),
      block(
        "turnover_module_nulls", "12c. Permutation test, genome-inferred module composition",
        c(null_columns, `Expected share of abundance reassigned` = "expected_share_moved"),
        \(data) dplyr::mutate(data, rank = rank_label(rank)),
        "Module content permuted among species within abundance classes, 1,000 permutations applied to all 20 draws. One-sided P = (1 + number of permuted values ≤ observed)/1,001. Expected share of abundance reassigned is the abundance-weighted expected proportion of counts that receive the module content of another species, Σ w(1 − 1/k) over permutation strata with abundance share w and k species."
      ),
      block(
        "turnover_read_nulls", "12d. Permutation test, read-level module composition", null_columns,
        \(data) dplyr::mutate(data, rank = rank_label(rank)),
        "Damaged DART-supported reads with a KEGG orthologue that also mapped to a GTDB reference; same test as 12c."
      ),
      block(
        "turnover_domain_pairs", "12e. Between-event dissimilarity by domain",
        c(References = "subset", Profile = "profile", `References (n)` = "references", pair_columns),
        \(data) dplyr::mutate(data, subset = dplyr::case_match(subset, "all" ~ "All", "bacteria" ~ "Bacteria", "archaea" ~ "Archaea"), profile = rank_label(profile)),
        "Data for Fig. 2c. Damaged fraction, rarefied to the smallest interval total and averaged over 20 draws, as in 12a. KEGG module values use the module content of all, bacterial or archaeal references rather than species carrier fractions (12a); the replicate floor of each subset is in 12b."
      ),
      block(
        "turnover_covariates", "12f. Correlation of between-event dissimilarity with age and SST differences",
        c(Dissimilarity = "distance", Covariate = "covariate", `Pearson r` = "r", `Event pairs` = "pairs"),
        \(data) dplyr::mutate(
          data,
          distance = dplyr::case_match(
            distance,
            "bc_genus" ~ "Genus", "bc_species" ~ "Species",
            "bc_module_genus_carrier_fraction" ~ "KEGG module, genus carrier fraction",
            "bc_module_genus_whole_unit" ~ "KEGG module, genus whole unit",
            "bc_module_species_carrier_fraction" ~ "KEGG module, species carrier fraction (main)",
            "bc_module_carrier_exact" ~ "KEGG module, exact carriers",
            "bc_guild_carrier_exact" ~ "Guild carriers, exact"
          ),
          covariate = dplyr::case_match(
            covariate,
            "d_sst" ~ "Alkenone SST difference (GeoB15103)", "d_sst_967" ~ "SST difference (ODP Site 967)",
            "d_age_ka" ~ "Age difference (kyr)"
          )
        ),
        "Reported without P values: six event pairs allow only 24 permutations of event labels. Age and SST differences covary."
      ),
      block(
        "turnover_event_covariates", "12f (continued). Event-pair covariates",
        c(`Event pair` = "pair", `Age difference (kyr)` = "d_age_ka", `Alkenone SST difference (°C)` = "d_sst",
          `SST difference, ODP Site 967 (°C)` = "d_sst_967"),
        \(data) dplyr::mutate(data, pair = event_pair_label(pair)),
        NULL
      ),
      block(
        "carrier_turnover", "12g. Turnover of carrier genera by guild",
        c(Guild = "function_key", Compartment = "compartment", `Jaccard, within events` = "within_event",
          `Jaccard, between events` = "between_events", `Between − within` = "statistic", P = "p", q = "q"),
        \(data) dplyr::mutate(
          data,
          function_key = dplyr::case_match(
            function_key,
            "oxygenic_photosynthesis" ~ "Oxygenic photosynthesis",
            "anoxygenic_photosynthesis" ~ "Anoxygenic photosynthesis",
            "nitrogen_fixation" ~ "Nitrogen fixation", "nitrification" ~ "Nitrification",
            "denitrification" ~ "Denitrification", "nitrate_reduction" ~ "Dissimilatory nitrate reduction",
            "assimilatory_nitrate_reduction" ~ "Assimilatory nitrate reduction",
            "sulfate_reduction" ~ "Dsr-associated sulphur cycling (oxidative)",
            "methanogenesis" ~ "Methane-route (MCR) metabolism", "community" ~ "Whole community",
            "compartment:water_column" ~ "Water-column guilds", "compartment:sediment" ~ "Sediment guilds",
            "core (median, guild modules excluded)" ~ "Core modules (median, guild modules excluded)"
          ),
          compartment = dplyr::case_match(
            compartment,
            "water_column" ~ "Water column", "sediment" ~ "Sediment", "unassigned" ~ "Unassigned"
          )
        ),
        "Carrier genera retained at least one damaged count after rarefaction (100 draws). Intervals of S1, S3 and S5; the null distribution is formed by the 15 pairings of these six intervals, so the smallest attainable P is 0.067. q, Benjamini–Hochberg; q is blank for the four summary rows, and P is blank for core modules. Methane-route (MCR) carriers include Methanoperedens."
      )
    ),
    footer = "Values are rounded to three decimal places."
  )
}
