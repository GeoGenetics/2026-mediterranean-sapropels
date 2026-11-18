# Fig. 3: damaged picocyanobacteria that carry oxygenic photosynthesis
# (KEGG M00611), as log2 fold change of each sapropel against the species
# median over the sapropels, and the divinyl chlorophyll a ratio.

photosynthesis_colours <- c(
  g__Synechococcus_E = "#87C2D4", g__Synechococcus_C = "#D487C1",
  g__RCC307 = "#87D499", g__Prochlorococcus_A = "#D49987"
)

# Synechococcus clades (Cyanorak), placed by species and event.
synechococcus_clades <- tibble::tribble(
  ~species, ~event, ~clade,
  "s__Synechococcus_E sp000012505", "S6", "IV",
  "s__Synechococcus_E sp014279755", "S6", "II",
  "s__Synechococcus_C sp000153285", "S6", "VI",
  "s__Synechococcus_C sp014279835", "S5", "I",
  "s__Synechococcus_C sp001040845", "S5", "I"
)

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

sapropel_key <- function(samples) {
  samples$sample_key |>
    filter(!label %in% samples$removed, grepl("^Sapropel", specific_feature)) |>
    distinct(label, sample = internal_name_by_dom, age, label_fig,
             event = sub("Sapropel", "S", specific_feature))
}

# Damaged abundance of each taxon of the given genera in each sapropel (median
# over its samples) and its log2 ratio to the taxon median over the sapropels,
# on references whose module completeness reaches the minimum. Taxa are
# species or genera.
damaged_lfc <- function(damage, completeness, key, genera, min_completeness, rank = c("species", "genus")) {
  taxon <- switch(match.arg(rank), species = c("genus", "species"), genus = "genus")
  damage |>
    filter(domain %in% c("d__Archaea", "d__Bacteria"), genus %in% genera, is_dmg == "Damaged") |>
    inner_join(select(key, label, sample, age, event), by = "label", relationship = "many-to-one") |>
    inner_join(completeness, by = "reference", relationship = "many-to-one") |>
    filter(pathwise_module_completeness >= min_completeness) |>
    summarise(abundance = sum(abundance), .by = all_of(c("sample", "age", "event", taxon))) |>
    summarise(n_samples = n(), abundance = median(abundance), .by = all_of(c("age", "event", taxon))) |>
    mutate(log2_fold_change = log2(abundance / median(abundance)), .by = all_of(taxon)) |>
    arrange(across(all_of(taxon)), desc(age))
}

# damaged_lfc() for one KEGG module, optionally on references whose module
# hits include one of the given KOs.
module_lfc <- function(damage, paths, key, module, genera, min_completeness, genes = NULL, rank = "species") {
  completeness <- module_completeness(paths, module)
  if (!is.null(genes)) {
    completeness <- filter(completeness, grepl(paste(genes, collapse = "|"), enzyme_hits_in_module))
  }
  damaged_lfc(damage, completeness, key, genera, min_completeness, rank)
}

# The n species of each genus with the largest absolute change.
largest_changes <- function(lfc, n = 3) {
  lfc |>
    summarise(change = max(abs(log2_fold_change)), .by = c(genus, species)) |>
    slice_max(change, n = n, by = genus) |>
    pull(species)
}

draw_fig3_photosynthesis <- function(lfc, out) {
  font <- paper_font()
  events <- arrange(distinct(lfc, event, age), desc(age))$event
  shown <- largest_changes(lfc)
  data <- lfc |>
    filter(species %in% shown) |>
    mutate(event = factor(event, levels = events),
           genus = factor(genus, levels = names(photosynthesis_colours)))
  clades <- inner_join(synechococcus_clades, data, by = c("species", "event"), relationship = "one-to-one")
  if (nrow(clades) != nrow(synechococcus_clades)) {
    cli::cli_abort("A Synechococcus clade label has no point to mark.")
  }
  figure <- ggplot(data, aes(event, log2_fold_change, colour = genus)) +
    geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.5) +
    geom_line(aes(group = species, linetype = species), linewidth = 0.8) +
    geom_point(aes(fill = genus), shape = 21, size = 1.7, colour = "black") +
    geom_text(aes(label = clade), data = clades, colour = "black", size = 2.8, family = font,
              hjust = 0, vjust = -0.2, nudge_x = 0.12) +
    scale_colour_manual(values = photosynthesis_colours) +
    scale_fill_manual(values = photosynthesis_colours) +
    scale_linetype_manual(values = setNames(rep(c("solid", "dashed", "dotted"), length.out = length(shown)), shown)) +
    scale_y_continuous(labels = scales::label_number(accuracy = 0.1)) +
    coord_cartesian(clip = "off") +
    facet_grid(genus ~ ., scales = "free", labeller = as_labeller(function(x) sub("^g__", "", x))) +
    labs(x = NULL, y = "Log2 fold change") +
    theme_bw(base_size = 8, base_family = font) +
    theme(
      panel.border = element_blank(), panel.grid = element_blank(), legend.position = "none",
      axis.line = element_line(colour = "black"), axis.text = element_text(colour = "black"),
      strip.background = element_blank(), strip.clip = "off",
      strip.text.y.right = element_text(angle = 0, face = "italic", hjust = 0),
      plot.margin = margin(5.5, 60, 5.5, 5.5)
    )
  save_figure(figure, out, width = 114, height = 102)
}

# One tile per sample, grouped by sapropel from the oldest.
draw_fig3_chlorophyll <- function(ratio, out) {
  font <- paper_font()
  gaps <- c(S6 = 0, S5 = 1.5, S3 = 4, S1 = 6.5)
  data <- ratio |>
    mutate(event = factor(event, levels = names(gaps))) |>
    arrange(event, sample) |>
    mutate(x = row_number() + gaps[as.character(event)], .by = event)
  figure <- ggplot(data, aes(x, "DV-Chl a/Chl a", fill = dv_chl_a_to_chl_a)) +
    geom_tile(colour = "black", linewidth = 0.3, width = 1, height = 1) +
    scale_fill_gradient(low = "#FFFFFF", high = "#9D443C", name = "DV-Chl a/Chl a",
                        limits = c(0, max(data$dv_chl_a_to_chl_a))) +
    scale_y_discrete(expand = c(0, 0)) +
    coord_fixed() +
    theme_void(base_size = 8, base_family = font) +
    theme(
      axis.text.y = element_text(colour = "black", hjust = 1, face = "italic"),
      legend.position = "top", legend.key.height = unit(3, "mm"), legend.key.width = unit(6, "mm")
    )
  save_figure(figure, out, width = 114, height = 30)
}
