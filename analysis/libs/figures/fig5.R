# Fig. 5a, b and d: viral references by phylum, ecosystem, lifestyle marker and
# host, and the functions of DART-authenticated genes of phages of four
# bacterial families. Samples are in the clustering order of Fig. 1.

phylum_colours <- c(
  p__Uroviricota = "#D35400", p__Nucleocytoviricota = "#F39C12", p__Mirusviricota = "#16A085",
  p__Preplasmiviricota = "#8E44AD", p__Bamfordvirae = "#C0392B", p__Viruses = "#2980B9"
)
ecosystem_colours <- c(
  Other = "#505050", `Host-associated` = "#E6E6FA", `Deep sea` = "#7CA8A2",
  Coastal = "#F08080", Marine = "#93C572"
)
lifestyle_colours <- c(Temperate = "#3A7B72", Lytic = "#89364B")
host_colours <- c(Known = "#F39C12", Eukaryota = "#16A085", Unknown = "#2C3E50")
functional_colours <- c(
  Unknown = "#54555499", `AMG and other` = "#BC3C2999",
  `DNA/RNA transactions/processing` = "#6F99AD99",
  `Virion structure and morphogenesis` = "#20854E99", Translation = "#E1872799",
  Lysis = "#0072B599", Other = "#99999999"
)
go_colours <- c(
  Photosynthesis = "#91D1C299", `Carbohydrate Metabolism` = "#DC000099",
  `Nucleotide and Nucleoside Metabolism` = "#00A08799",
  `Aromatic and Nitrogen Compound Metabolism` = "#B4888499",
  `Protein Processing and Modification` = "#F39B7F99", `Lipid Processes` = "#3C548899",
  `Transport Processes` = "#4DBBD599", `Secondary and Tetrapyrrole Biosynthesis` = "#F086C299"
)
compact_legend <- function() {
  theme(
    legend.key.size = unit(2.5, "mm"), legend.text = element_text(size = 6),
    legend.title = element_text(size = 6.5, face = "bold"), legend.margin = margin(0, 0, 0, 0)
  )
}

fig5_host_families <- c(
  "f__Pelagibacteraceae", "f__Rhodobacteraceae", "f__Flavobacteriaceae", "f__Cyanobiaceae"
)

# Pfam domains that mark temperate phages (doi:10.1186/s40168-021-01010-3).
# References without them are labelled lytic, as in the published figure.
temperate_pfams <- c(
  "PF07508", "PF00589", "PF01609", "PF03184", "PF02914", "PF01797", "PF04986", "PF00665",
  "PF07825", "PF00239", "PF13009", "PF16795", "PF01526", "PF03400", "PF01610", "PF03050",
  "PF04693", "PF07592", "PF12762", "PF13359", "PF13586", "PF13610", "PF13612", "PF13701",
  "PF13737", "PF13751", "PF13808", "PF13843", "PF13358"
)

# The reference protein hits list the protein before the Pfam accession.
reference_pfam_columns <- c("seq_n", "pfam_acc", pfam_columns[-(1:2)])

temperate_references <- function(pfam_hits) {
  best_hits(pfam_hits) |>
    filter(sub("\\..*", "", pfam_acc) %in% temperate_pfams) |>
    distinct(reference = sub("\\|.*", "", seq_n))
}

# IMG/VR ecosystems grouped as in the figure. References from outside IMG/VR
# (TARA and GVMAG giant viruses) are marine.
ecosystem_group <- function(reference, ecosystem) {
  has <- function(pattern) grepl(pattern, ecosystem)
  group <- case_when(
    is.na(ecosystem) ~ "Other",
    has("Coastal|Intertidal") ~ "Coastal",
    has("Epipelagic|Pelagic") ~ "Marine",
    has("Ocean trench|Cold seeps|Strait|Volcanic") ~ "Deep sea",
    has("Oceanic") ~ "Marine",
    has("Sediment") ~ "Marine Sediment",
    has("Marine;Unclassified") ~ "Marine",
    has("Host-associated") ~ "Host-associated",
    .default = "Other"
  )
  if_else(grepl("IMG", reference), group, "Marine")
}

# One row per sample and reference with the four groupings of panels a and b.
fig5_references <- function(viruses, hosts, imgvr, temperate, key) {
  viruses |>
    inner_join(select(key, label, sample), by = "label", relationship = "many-to-one") |>
    left_join(select(imgvr, reference, ecosystem), by = "reference", relationship = "many-to-one") |>
    left_join(select(hosts, reference, host_category), by = "reference", relationship = "many-to-one") |>
    transmute(
      sample, reference, abundance, is_dmg, phylum,
      ecosystem = ecosystem_group(reference, ecosystem),
      lifestyle = if_else(
        reference %in% temperate$reference, "Temperate", "Lytic"
      ),
      host = case_match(
        host_category,
        "taxonomy_inferred_eukaryote" ~ "Eukaryota", "iPHoP_prokaryote" ~ "Known", .default = "Unknown"
      )
    )
}

# The references of each sample shared among groups in proportion to their
# abundance. Groups below min_share of the sample are pooled as Other.
reference_shares <- function(references, group, min_share = 0) {
  references |>
    mutate(group = {{ group }}, total_references = n(), .by = sample) |>
    summarise(
      abundance = sum(abundance), total_references = first(total_references),
      .by = c(sample, is_dmg, group)
    ) |>
    mutate(share = abundance / sum(abundance), .by = sample) |>
    mutate(group = if_else(share >= min_share, group, "Other")) |>
    summarise(references = sum(share * total_references), .by = c(sample, is_dmg, group))
}

fig5_signed <- function(shares, colours, order) {
  missing <- setdiff(shares$group, names(colours))
  if (length(missing)) {
    cli::cli_abort("No colour for group{?s} {.val {missing}}.")
  }
  shares |>
    mutate(
      sample = factor(sample, levels = order),
      group = factor(group, levels = names(colours)),
      references = if_else(is_dmg == "Damaged", references, -references)
    ) |>
    mutate(midpoint = sum(references) / 2, .by = c(sample, is_dmg))
}

butterfly_limit <- function(shares) {
  1.05 * max(summarise(shares, references = sum(references), .by = c(sample, is_dmg))$references)
}

butterfly_panel <- function(shares, colours, title, order, limit, font, labels = NULL,
                            legend = names(colours)) {
  data <- fig5_signed(shares, colours, rev(order))
  ggplot(data, aes(references, sample, fill = group)) +
    geom_col(width = 1, colour = "black", linewidth = 0.3, orientation = "y") +
    geom_segment(aes(x = 0, xend = midpoint, yend = sample), linetype = "dashed", linewidth = 0.3) +
    scale_x_continuous(
      labels = function(x) scales::comma(abs(x)), limits = c(-limit, limit),
      sec.axis = dup_axis(breaks = c(-limit, limit) / 2, labels = c("Non damaged", "Damaged"), name = NULL)
    ) +
    scale_fill_manual(values = colours, breaks = legend, name = title,
                      labels = function(x) sub("^p__", "", x)) +
    scale_y_discrete(labels = labels, expand = expansion(add = 0.5)) +
    labs(x = "References", y = NULL, title = title) +
    fig1_theme(font) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 7),
          axis.ticks.x.top = element_blank(), legend.position = "bottom",
          legend.justification = "left") +
    compact_legend() +
    theme(legend.title = element_blank()) +
    guides(fill = guide_legend(ncol = 1)) +
    if (is.null(labels)) theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
}

dendrogram_left <- function(tree) {
  segments <- ggdendro::segment(ggdendro::dendro_data(tree))
  n <- length(labels(tree))
  ggplot(segments) +
    geom_segment(aes(x = -y, y = n + 1 - x, xend = -yend, yend = n + 1 - xend), linewidth = 0.4) +
    scale_y_continuous(limits = c(0.5, n + 0.5), expand = c(0, 0)) +
    theme_void()
}

draw_fig5a <- function(references, key, tree, out) {
  font <- paper_font()
  order <- labels(tree)
  shares <- list(
    Phylum = reference_shares(references, phylum),
    Ecosystem = reference_shares(references, ecosystem, min_share = 0.01),
    Lifestyle = reference_shares(references, lifestyle)
  )
  colours <- list(Phylum = phylum_colours, Ecosystem = ecosystem_colours, Lifestyle = lifestyle_colours)
  colours$Phylum <- colours$Phylum[names(colours$Phylum) %in% shares$Phylum$group]
  # The published legend names the two phyla visible at this scale.
  legend_phyla <- c("p__Uroviricota", "p__Nucleocytoviricota")
  limit <- butterfly_limit(shares$Phylum)
  axis_labels <- setNames(key$axis_label, key$sample)
  panels <- purrr::imap(shares, function(data, title) {
    butterfly_panel(data, colours[[title]], title, order, limit, font,
                    if (title == "Phylum") axis_labels, if (title == "Phylum") legend_phyla else names(colours[[title]]))
  })
  figure <- dendrogram_left(tree) + panels$Phylum + panels$Ecosystem + panels$Lifestyle +
    plot_layout(widths = c(0.35, 1, 1, 1))
  save_figure(figure, out, width = 183, height = 100)
}

draw_fig5b <- function(references, key, tree, out) {
  font <- paper_font()
  order <- labels(tree)
  shares <- reference_shares(references, host)
  limit <- butterfly_limit(shares)
  data <- fig5_signed(shares, host_colours, order)
  axis_labels <- setNames(key$axis_label, key$sample)
  bars <- ggplot(data, aes(sample, references, fill = group)) +
    geom_col(width = 1, colour = "black", linewidth = 0.3) +
    geom_segment(aes(xend = sample, y = 0, yend = midpoint), linetype = "dashed", linewidth = 0.3) +
    scale_x_discrete(expand = expansion(add = 0.5)) +
    scale_y_continuous(
      labels = function(x) scales::comma(abs(x)), limits = c(-limit, limit),
      sec.axis = dup_axis(breaks = c(-limit, limit) / 2, labels = c("Non damaged", "Damaged"), name = NULL)
    ) +
    scale_fill_manual(values = host_colours, name = NULL) +
    labs(x = NULL, y = "References") +
    fig1_theme(font) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "top",
          axis.text.y.right = element_text(angle = 270, hjust = 0.5), axis.ticks.y.right = element_blank()) +
    compact_legend()
  label_panel <- ggplot(tibble::tibble(sample = factor(order, levels = order))) +
    geom_text(aes(sample, 1, label = axis_labels[as.character(sample)]),
              angle = 90, hjust = 1, size = 2.2, family = font) +
    scale_x_discrete(expand = expansion(add = 0.5)) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    theme_void()
  figure <- bars / label_panel / dendrogram_panel(tree) + plot_layout(heights = c(1, 0.75, 0.3))
  save_figure(figure, out, width = 75, height = 110)
}

# Proteins of each sample and host family shared among functional categories
# (or, for AMG proteins with a curated Pfam domain, biological processes) in
# proportion to their DART read depth.
functional_stacks <- function(proteins) {
  proteins |>
    summarise(abundance = sum(depth_mean), n = n(), .by = c(short_label, host_family, functional_category)) |>
    mutate(proportion = abundance / sum(abundance) * sum(n), .by = c(short_label, host_family))
}

go_stacks <- function(proteins, pfam_go) {
  proteins |>
    filter(functional_category == "AMG and other", !is.na(pfam_acc)) |>
    summarise(abundance = sum(depth_mean), n = n(), .by = c(short_label, host_family, pfam_acc)) |>
    inner_join(select(pfam_go, pfam_acc, go_category), by = "pfam_acc", relationship = "many-to-one") |>
    mutate(proportion = abundance / sum(abundance) * sum(n), .by = c(short_label, host_family)) |>
    summarise(proportion = sum(proportion), .by = c(short_label, host_family, go_category))
}

stack_panel <- function(data, fill, colours, order, labels, font) {
  data <- mutate(data, sample = factor(short_label, levels = order), group = factor(.data[[fill]], levels = names(colours)))
  totals <- summarise(data, total = sum(proportion), .by = sample)
  ggplot(data, aes(sample, proportion)) +
    geom_col(aes(fill = group), width = 0.98, colour = "#333333", linewidth = 0.18) +
    geom_segment(data = totals, aes(xend = sample, y = total / 4, yend = 3 * total / 4),
                 linetype = "dashed", linewidth = 0.22) +
    geom_point(data = totals, aes(y = total / 2), size = 0.5) +
    scale_x_discrete(limits = order, labels = labels, expand = expansion(add = 0.5)) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 3), labels = scales::comma,
                       expand = expansion(mult = c(0, 0.2))) +
    labs(x = NULL, y = "Proteins") +
    fig1_theme(font) +
    theme(axis.ticks.x = element_blank(), axis.text.x = element_text(face = "bold"),
          legend.position = "none")
}

bottom_legend <- function(plot) {
  grob <- ggplotGrob(plot + theme(legend.position = "bottom") + compact_legend())
  grob$grobs[[which(grob$layout$name == "guide-box-bottom")]]
}

draw_fig5d <- function(proteins, pfam_go, key, tree, out) {
  font <- paper_font()
  order <- labels(tree)
  events <- setNames(coalesce(key$event, ""), key$sample)[order]
  functional <- functional_stacks(proteins)
  go <- go_stacks(proteins, pfam_go)
  counts <- summarise(proteins, references = n_distinct(reference), proteins = n_distinct(protein_id),
                      .by = host_family)
  columns <- purrr::imap(fig5_host_families, function(family, i) {
    family_counts <- filter(counts, host_family == family)
    amg <- stack_panel(filter(go, host_family == family), "go_category", go_colours, order,
                       rep("", length(order)), font) +
      scale_fill_manual(values = go_colours, name = "AMG biological process", drop = FALSE) +
      labs(title = paste(i, sub("f__", "", family))) +
      theme(plot.title = element_text(face = "bold.italic", size = 7))
    functions <- stack_panel(filter(functional, host_family == family), "functional_category",
                       functional_colours, order, events, font) +
      scale_fill_manual(values = functional_colours, name = "Functional category", drop = FALSE) +
      annotate("text", x = 0.6, y = Inf, hjust = 0, vjust = 1.2, size = 1.9, family = font, colour = "#666666",
               label = sprintf("References: %s\nProteins: %s",
                               scales::comma(family_counts$references), scales::comma(family_counts$proteins)))
    if (i > 1) {
      amg <- amg + labs(y = NULL)
      functions <- functions + labs(y = NULL)
    }
    amg / functions / dendrogram_panel(tree) + plot_layout(heights = c(0.45, 1, 0.2))
  })
  functional_legend <- stack_panel(functional, "functional_category", functional_colours, order, events, font) +
    scale_fill_manual(values = functional_colours, name = "Functional category") +
    guides(fill = guide_legend(ncol = 2, title.position = "top"))
  go_legend <- stack_panel(go, "go_category", go_colours, order, events, font) +
    scale_fill_manual(values = go_colours, name = "AMG biological process") +
    guides(fill = guide_legend(ncol = 3, title.position = "top"))
  legends <- wrap_elements(full = bottom_legend(functional_legend)) +
    wrap_elements(full = bottom_legend(go_legend)) + plot_layout(widths = c(1, 1.6))
  figure <- wrap_plots(columns, nrow = 1) / legends + plot_layout(heights = c(1, 0.18))
  save_figure(figure, out, width = 183, height = 105)
}
