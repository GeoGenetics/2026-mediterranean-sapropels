# Fig. 1a, b and d: damaged and non-damaged species by domain, read identity
# against damage, and SourceTracker sources, with samples in clustering order.

domain_colours <- c(Viruses = "#EECC66", Archaea = "#9D443C", Bacteria = "#74AFB8")

# Paper samples with their axis labels, e.g. "GeoB15103-1 | 19–34 cm | S1".
fig1_samples <- function(samples) {
  samples$sample_key |>
    filter(!label %in% samples$removed) |>
    distinct(label, sample = internal_name_by_dom, specific_feature, age) |>
    mutate(
      event = if_else(grepl("^Sapropel", specific_feature), sub("Sapropel", "S", specific_feature), NA),
      core = sub("_.*", "", sample),
      depth = sub("^.*_(\\d+)-(\\d+)cm$", "\\1–\\2 cm", sample),
      axis_label = paste(core, depth, sep = " | ") |> paste0(if_else(is.na(event), "", paste0(" | ", event)))
    )
}

# Ward clustering of square-root Bray-Curtis distances between samples, on
# reference abundances scaled to the median sample total, keeping references
# with more than 3 counts in over 20% of samples, a coefficient of variation
# above the median and a mean proportion of at least 1e-5.
community_clustering <- function(assignments, key) {
  counts <- assignments |>
    inner_join(distinct(key, label, sample), by = "label") |>
    tidyr::pivot_wider(id_cols = subspecies, names_from = sample, values_from = abundance, values_fill = 0) |>
    tibble::column_to_rownames("subspecies") |>
    as.matrix()
  counts <- round(sweep(counts, 2, colSums(counts), "/") * median(colSums(counts)))
  counts <- counts[rowSums(counts > 3) > 0.2 * ncol(counts), ]
  nonzero_cv <- apply(counts, 1, function(x) sd(x[x > 0]) / mean(x[x > 0]))
  counts <- counts[apply(counts, 1, function(x) sd(x) / mean(x)) > median(nonzero_cv, na.rm = TRUE), ]
  counts <- counts[rowMeans(sweep(counts, 2, colSums(counts), "/")) >= 1e-5, ]
  as.dendrogram(cluster::agnes(sqrt(vegan::vegdist(t(counts), "bray")), method = "ward"))
}

dendrogram_panel <- function(tree) {
  segments <- ggdendro::segment(ggdendro::dendro_data(tree))
  ggplot(segments) +
    geom_segment(aes(x = x, y = y, xend = xend, yend = yend), linewidth = 0.4) +
    scale_x_continuous(limits = c(0.5, length(labels(tree)) + 0.5), expand = c(0, 0)) +
    scale_y_reverse() +
    theme_void()
}

fig1_theme <- function(font) {
  theme_bw(base_size = 7, base_family = font) +
    theme(
      panel.grid = element_blank(), strip.background = element_blank(),
      axis.text = element_text(colour = "black"), legend.title = element_text(face = "bold")
    )
}

# Species per sample split by domain in proportion to the abundance of each
# domain, damaged above zero and non-damaged below.
fig1a_data <- function(assignments, key) {
  community <- inner_join(assignments, select(key, label, sample), by = "label")
  species <- community |> distinct(sample, species) |> count(sample, name = "n_species")
  community |>
    summarise(abundance = sum(abundance), .by = c(sample, domain, is_dmg)) |>
    mutate(abundance = abundance / sum(abundance), .by = sample) |>
    left_join(species, by = "sample", relationship = "many-to-one") |>
    mutate(domain = sub("d__", "", domain), species = abundance * n_species)
}

# Deduplicated reads per sample: the mean over its libraries.
fig1a_reads <- function(sequencing, key) {
  sequencing |>
    inner_join(select(key, label, sample), by = "label") |>
    summarise(reads = janitor::round_half_up(mean(num_seqs_derep)), .by = sample)
}

draw_fig1a <- function(data, reads, key, tree, out) {
  font <- paper_font()
  order <- labels(tree)
  axis_labels <- setNames(key$axis_label, key$sample)
  data <- data |>
    mutate(
      sample = factor(sample, levels = order),
      domain = factor(domain, levels = c("Bacteria", "Archaea", "Viruses")),
      species = if_else(is_dmg == "Damaged", species, -species)
    ) |>
    mutate(midpoint = sum(species) / 2, .by = c(sample, is_dmg))
  limit <- max(abs(summarise(data, s = sum(species), .by = c(sample, is_dmg))$s))
  reads_panel <- ggplot(mutate(reads, sample = factor(sample, levels = order)), aes(sample, reads)) +
    geom_col(fill = "#323232", colour = "black", linewidth = 0.3, alpha = 0.8, width = 1) +
    scale_y_continuous(labels = scales::label_number(suffix = "M", scale = 1e-6)) +
    labs(x = NULL, y = "# reads") +
    fig1_theme(font) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  species_panel <- ggplot(data, aes(sample, species, fill = domain)) +
    geom_col(position = "stack", colour = "black", linewidth = 0.3, width = 1) +
    geom_segment(aes(xend = sample, y = 0, yend = midpoint), linetype = "dashed", linewidth = 0.3) +
    scale_x_discrete(labels = axis_labels) +
    scale_y_continuous(labels = function(x) scales::comma(abs(x)), limits = c(-limit, limit),
                       sec.axis = dup_axis(breaks = c(-limit, limit) / 2, labels = c("Non damaged", "Damaged"), name = NULL)) +
    scale_fill_manual(values = domain_colours, breaks = names(domain_colours), name = "Domain") +
    labs(x = NULL, y = "Species") +
    fig1_theme(font) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "top",
          axis.text.y.right = element_text(angle = 270, hjust = 0.5), axis.ticks.y.right = element_blank())
  label_panel <- ggplot(tibble::tibble(sample = factor(order, levels = order))) +
    geom_text(aes(sample, 1, label = axis_labels[as.character(sample)]),
              angle = 90, hjust = 1, size = 2.2, family = font) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    theme_void()
  figure <- species_panel / reads_panel / label_panel / dendrogram_panel(tree) +
    plot_layout(heights = c(1, 0.3, 0.75, 0.3))
  save_figure(figure, out, width = 65, height = 130)
}

fig1b_data <- function(assignments, key) {
  assignments |>
    inner_join(select(key, label, sample, event, age, core, depth), by = "label") |>
    filter(!is.na(event)) |>
    transmute(sample, event, age, core, depth, domain = sub("d__", "", domain),
              ani = read_ani_mean / 100, damage)
}

draw_fig1b <- function(data, threshold, out) {
  font <- paper_font()
  data <- data |>
    arrange(age, sample) |>
    mutate(
      column = factor(paste0(core, "\n", depth), levels = unique(paste0(core, "\n", depth))),
      event = factor(event, levels = unique(event)),
      domain = factor(domain, levels = names(domain_colours))
    )
  figure <- ggplot(data, aes(damage, ani, fill = domain)) +
    ggdensity::geom_hdr(probs = c(0.99, 0.95, 0.8, 0.5)) +
    geom_vline(xintercept = threshold, linetype = "dashed", alpha = 0.5) +
    ggh4x::facet_nested(domain ~ event + column, nest_line = element_line(colour = "black")) +
    scale_fill_manual(values = domain_colours, guide = "none") +
    scale_x_continuous(breaks = seq(0, 0.8, 0.2), labels = function(x) sub("\\.0$", "", format(x))) +
    scale_y_continuous(labels = scales::label_percent(accuracy = 1)) +
    labs(x = "Damage", y = expression(ANI^R), alpha = "Highest density region") +
    fig1_theme(font) +
    theme(legend.position = "bottom", strip.text = element_text(size = 7))
  save_figure(figure, out, width = 125, height = 95)
}

# SourceTracker proportions rounded to the 100 squares of each waffle. The 15
# sources with the highest mean proportion are kept and the rest are pooled as
# Other; squares lost or gained by rounding are reassigned at random (seed 42).
source_colours <- c(
  "Unknown" = "#DCDCDC",
  "Aquatic:Marine:Mediterranean sea" = "#3D85C6",
  "Aquatic:Marine:Sediment" = "#FF794A",
  "Aquatic:Marine:Atlantic ocean South" = "#74C475",
  "Aquatic:Marine:Atlantic ocean Central" = "#9275D0",
  "Aquatic:Marine:Atlantic ocean North" = "#506578",
  "Aquatic:Marine:Salt marsh" = "#FFCB45",
  "Aquatic:Marine:Coastal" = "#F8C9D0",
  "Aquatic:Marine:Sargasso Sea" = "#EDE49A",
  "Aquatic:Freshwater:Sediment" = "#F25889",
  "Aquatic:Freshwater:Lake:Boreal shield" = "#3D3D3D",
  "Aquatic:Freshwater:Lake" = "#D4E464",
  "Aquatic:Estuary" = "#D2A398",
  "Terrestrial:Soil:Temperate" = "#9C8479",
  "Terrestrial:Soil:Grasslands" = "#8AA1AC",
  "Other" = "#D3D3D3"
)
source_labels <- c(
  "Unknown" = "Unknown",
  "Aquatic:Marine:Mediterranean sea" = "Mediterranean Sea",
  "Aquatic:Marine:Sediment" = "Marine sediment",
  "Aquatic:Marine:Atlantic ocean South" = "Atlantic Ocean (South)",
  "Aquatic:Marine:Atlantic ocean Central" = "Atlantic Ocean (Central)",
  "Aquatic:Marine:Atlantic ocean North" = "Atlantic Ocean (North)",
  "Aquatic:Marine:Salt marsh" = "Salt marsh",
  "Aquatic:Marine:Coastal" = "Coastal",
  "Aquatic:Marine:Sargasso Sea" = "Sargasso Sea",
  "Aquatic:Freshwater:Sediment" = "Freshwater sediment",
  "Aquatic:Freshwater:Lake:Boreal shield" = "Lake, Boreal Shield",
  "Aquatic:Freshwater:Lake" = "Lake",
  "Aquatic:Estuary" = "Estuary",
  "Terrestrial:Soil:Temperate" = "Soil, temperate",
  "Terrestrial:Soil:Grasslands" = "Grasslands",
  "Other" = "Other"
)

round_to_hundred <- function(percent) {
  rounded <- round(percent)
  while ((gap <- 100 - sum(rounded)) != 0) {
    step <- sign(gap)
    candidates <- if (step > 0) which(rounded < floor(percent + 0.5)) else which(rounded > ceiling(percent - 0.5))
    if (!length(candidates)) candidates <- which(if (step > 0) rounded < percent else rounded > percent)
    i <- candidates[sample.int(length(candidates), 1)]
    rounded[i] <- rounded[i] + step
  }
  rounded
}

fig1d_data <- function(global) {
  global <- mutate(global, biome = sub("root:Environmental:", "", biome))
  top <- global |>
    group_by(biome) |>
    summarise(mean = mean(proportion), .groups = "drop") |>
    arrange(desc(mean)) |>
    slice_head(n = 15)
  levels <- c(top$biome, "Other")
  withr::with_seed(42, {
    global |>
      mutate(biome = if_else(biome %in% top$biome, biome, "Other")) |>
      group_by(sample, biome) |>
      summarise(percent = 100 * sum(proportion), .groups = "drop") |>
      mutate(squares = round_to_hundred(percent), .by = sample)
  }) |>
    filter(squares > 0) |>
    mutate(biome = factor(biome, levels = intersect(levels, biome)))
}

draw_fig1d <- function(data, key, tree, out) {
  font <- paper_font()
  order <- labels(tree)
  squares <- data |>
    arrange(sample, desc(biome)) |>
    tidyr::uncount(squares) |>
    mutate(square = row_number() - 1, x = 10 - square %% 10, y = square %/% 10, .by = sample) |>
    mutate(sample = factor(sample, levels = order))
  axis_labels <- setNames(sub(" \\| ", "\n", sub(" \\| S\\d$", "", key$axis_label)), key$sample)
  waffles <- ggplot(squares, aes(x, y, fill = biome)) +
    geom_tile(colour = "white", linewidth = 0.1, alpha = 0.8) +
    facet_wrap(~sample, nrow = 1, labeller = as_labeller(axis_labels), strip.position = "bottom") +
    coord_fixed() +
    scale_fill_manual(values = source_colours, labels = source_labels, name = NULL) +
    theme_void(base_size = 7, base_family = font) +
    theme(legend.position = "bottom", legend.key.size = unit(3, "mm"),
          strip.text = element_text(size = 6, angle = 90, hjust = 1)) +
    guides(fill = guide_legend(nrow = 3, byrow = FALSE))
  figure <- waffles / dendrogram_panel(tree) / guide_area() +
    plot_layout(heights = c(1, 0.4, 0.35), guides = "collect")
  save_figure(figure, out, width = 183, height = 70)
}

save_figure <- function(figure, out, width, height) {
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  ggsave(paste0(out, ".pdf"), figure, width = width, height = height, units = "mm", device = cairo_pdf)
  ggsave(paste0(out, ".png"), figure, width = width, height = height, units = "mm", dpi = 400, bg = "white")
}
