# Extended Data Fig. 3: Mediterranean-labelled public metagenomes projected on
# the non-Mediterranean SourceTracker reference categories.

ed3_categories <- tibble::tribble(
  ~biome, ~label,
  "root:Environmental:Aquatic:Estuary", "Estuary",
  "root:Environmental:Aquatic:Freshwater", "Freshwater",
  "root:Environmental:Aquatic:Freshwater:Lake", "Freshwater lake",
  "root:Environmental:Aquatic:Freshwater:Lake:Boreal shield", "Boreal shield lake",
  "root:Environmental:Aquatic:Freshwater:Sediment", "Freshwater sediment",
  "root:Environmental:Aquatic:Marine:Atlantic ocean Central", "Central Atlantic",
  "root:Environmental:Aquatic:Marine:Atlantic ocean North", "North Atlantic",
  "root:Environmental:Aquatic:Marine:Atlantic ocean South", "South Atlantic",
  "root:Environmental:Aquatic:Marine:Coastal", "Marine coastal",
  "root:Environmental:Aquatic:Marine:Salt marsh", "Salt marsh",
  "root:Environmental:Aquatic:Marine:Sargasso Sea", "Sargasso Sea",
  "root:Environmental:Aquatic:Marine:Sediment", "Marine sediment",
  "root:Environmental:Aquatic:Marine:brackish water", "Marine brackish water",
  "root:Host-associated:Plants", "Plant-associated",
  "Unknown", "Unknown (model component)"
)

# Query runs are grouped by study (A-E in accession order) and then by run.
ed_fig3_data <- function(mixing, accessions) {
  queries <- accessions |>
    filter(mediterranean_panel == "Comparison") |>
    arrange(study, run) |>
    mutate(study_group = LETTERS[match(study, sort(unique(study)))], run_index = row_number())
  references <- accessions |>
    filter(mediterranean_panel == "Reference") |>
    count(biome = environment, name = "reference_runs")
  categories <- ed3_categories |>
    left_join(references, by = "biome", relationship = "one-to-one") |>
    mutate(label = factor(label, levels = rev(label)))
  cells <- mixing |>
    inner_join(select(queries, sample = run, study_group, run_index),
               by = "sample", relationship = "many-to-one", unmatched = "error") |>
    inner_join(select(categories, biome, label), by = "biome", relationship = "many-to-one", unmatched = "error") |>
    mutate(run_index = factor(run_index, levels = seq_len(nrow(queries))))
  list(cells = cells, categories = categories)
}

draw_ed_fig3 <- function(mixing, accessions, out) {
  data <- ed_fig3_data(mixing, accessions)
  font <- paper_font()
  base <- theme_minimal(base_family = font, base_size = 7) +
    theme(panel.grid = element_blank(), plot.title = element_text(size = 8),
          strip.text.x = element_text(size = 7, face = "bold"),
          axis.text = element_text(color = "black"),
          axis.title = element_text(size = 7), legend.title = element_text(size = 7),
          plot.margin = margin(5, 3, 5, 3))
  n_runs <- nlevels(data$cells$run_index)
  heatmap <- ggplot(data$cells, aes(run_index, label)) +
    geom_tile(aes(fill = proportion), width = 0.95, height = 0.93) +
    facet_grid(~study_group, scales = "free_x", space = "free_x") +
    scale_x_discrete(breaks = as.character(c(1, seq(5, n_runs - 1, 5), n_runs)), drop = TRUE) +
    scale_y_discrete(drop = FALSE) +
    scale_fill_gradientn(colors = c("#f7fbff", "#c6dbef", "#6baed6", "#2171b5", "#08306b"),
      limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1),
      labels = scales::label_percent(accuracy = 1), name = "Assigned fraction",
      guide = guide_colorbar(direction = "horizontal", barwidth = unit(35, "mm"),
                             barheight = unit(2.5, "mm"), title.position = "top")) +
    labs(title = "Mediterranean query runs", x = "Run index, grouped by study (A–E)", y = NULL) +
    base + theme(legend.position = "bottom", panel.spacing.x = unit(1.8, "mm"))
  covered <- filter(data$categories, !is.na(reference_runs))
  coverage <- ggplot(data$categories, aes(reference_runs, label)) +
    geom_col(data = covered, width = 0.55, fill = "#667b8b") +
    geom_text(data = covered, aes(label = reference_runs), hjust = -0.2, size = 2.2, family = font) +
    geom_text(data = filter(data$categories, is.na(reference_runs)),
              aes(x = 0, label = "n/a"), hjust = 0, size = 2.2, family = font) +
    scale_x_continuous(limits = c(0, 230), breaks = c(0, 100, 200), expand = expansion(mult = c(0, 0))) +
    scale_y_discrete(drop = FALSE) +
    labs(title = "Reference coverage", x = "Reference runs", y = NULL) +
    base + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  figure <- heatmap + coverage + plot_layout(widths = c(4.1, 1)) + plot_annotation(tag_levels = "a")
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  ggsave(paste0(out, ".pdf"), figure, width = 183, height = 135, units = "mm", device = cairo_pdf)
  ggsave(paste0(out, ".png"), figure, width = 183, height = 135, units = "mm", dpi = 240, bg = "white")
}
