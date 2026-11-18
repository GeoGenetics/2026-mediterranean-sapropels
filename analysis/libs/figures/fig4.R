# Fig. 4: nitrogen fixers and their eukaryote hosts as log2 fold change across
# the sapropels, heterocyst glycolipids (HG) with TOC against depth, and
# summed HG against d15N.

nitrogen_fixer_genera <- c("g__Atelocyanobacterium", "g__Richelia")

nitrogen_fixer_colours <- c(
  "UCYN-A host" = "#F29849", "UCYN-A1" = "#45BFBF", "UCYN-A2" = "#034873",
  "Richelia host" = "#544C4C", "Richelia intracellularis" = "#FC7164"
)

nitrogen_fixer_names <- c(
  "s__Atelocyanobacterium thalassa" = "UCYN-A1",
  "s__Atelocyanobacterium thalassa_A" = "UCYN-A2",
  "s__Richelia intracellularis" = "Richelia intracellularis"
)

# Host series are eukaryote genera at the LCA level, not confirmed hosts:
# Chrysochromulina (recruited by the C. parva plastid) for UCYN-A, and the
# diatoms Hemiaulus and Rhizosolenia for Richelia.
host_genera <- c(
  g__Chrysochromulina = "UCYN-A host", g__Hemiaulus = "Richelia host", g__Rhizosolenia = "Richelia host"
)

sapropel_colours <- c(S5 = "#034873", S3 = "#45BFBF", S1 = "#FC7164")

hg_colours <- c("C6 HG (Free living)" = "#1EA6A0", "C5 HG (Symbiont)" = "#EEB92F")

# Depth intervals of the aDNA samples in each high-resolution sapropel record.
adna_intervals <- tibble::tribble(
  ~event, ~depth_min, ~depth_max,
  "S1", 19, 34,
  "S3", 308, 320,
  "S5", 453, 466
)

# Abundance of each host proxy in each sapropel (median over its samples) and
# its log2 ratio to the proxy median over the sapropels, on species with a
# damage fit.
host_lfc <- function(eukaryotes, key) {
  eukaryotes |>
    filter(genus %in% names(host_genera), damage_evidence_status != "no_damage_fit") |>
    inner_join(distinct(key, sample, event), by = "sample", relationship = "many-to-one") |>
    mutate(species = unname(host_genera[genus])) |>
    summarise(abundance = sum(abundance), .by = c(sample, age, event, species)) |>
    summarise(n_samples = n(), abundance = median(abundance), .by = c(age, event, species)) |>
    mutate(log2_fold_change = log2(abundance / median(abundance)), .by = species) |>
    arrange(species, desc(age))
}

nitrogen_fixer_lfc <- function(fixers, hosts) {
  bind_rows(
    mutate(fixers, species = unname(nitrogen_fixer_names[species])),
    hosts
  ) |>
    mutate(partner = if_else(grepl("Richelia", species), "Richelia", "UCYN-A")) |>
    select(partner, species, event, age, n_samples, abundance, log2_fold_change)
}

nitrogen_fixer_panel <- function(data, events, font) {
  species <- intersect(names(nitrogen_fixer_colours), data$species)
  ggplot(data, aes(factor(event, levels = events), log2_fold_change, colour = species, group = species)) +
    geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.5) +
    geom_line(aes(linetype = species), linewidth = 0.6) +
    geom_point(aes(fill = species), shape = 21, size = 1.5, colour = "black", show.legend = FALSE) +
    scale_colour_manual(values = nitrogen_fixer_colours, breaks = species, name = NULL) +
    scale_fill_manual(values = nitrogen_fixer_colours, breaks = species, name = NULL) +
    scale_linetype_manual(values = setNames(if_else(grepl("host", species), "dashed", "solid"), species),
                          breaks = species, name = NULL) +
    scale_x_discrete(limits = events, drop = FALSE) +
    scale_y_continuous(breaks = scales::breaks_width(1)) +
    expand_limits(y = -1) +
    labs(x = NULL, y = "Log2 fold change") +
    theme_classic(base_size = 8, base_family = font) +
    theme(
      axis.text = element_text(colour = "black"), axis.line.x = element_blank(),
      axis.ticks.x = element_blank(), legend.position = "top", legend.justification = "right",
      legend.direction = "vertical", legend.key.height = unit(3, "mm"),
      legend.margin = margin(0, 0, 0, 0)
    )
}

draw_fig4_nitrogen_fixers <- function(lfc, out) {
  font <- paper_font()
  events <- arrange(distinct(lfc, event, age), desc(age))$event
  upper <- nitrogen_fixer_panel(filter(lfc, partner == "UCYN-A"), events, font) +
    theme(axis.text.x = element_blank())
  lower <- nitrogen_fixer_panel(filter(lfc, partner == "Richelia"), events, font)
  figure <- upper / lower + plot_layout(axis_titles = "collect")
  save_figure(figure, out, width = 68, height = 62)
}

draw_fig4_biomarkers <- function(hg, out) {
  font <- paper_font()
  events <- names(sapropel_colours)
  hg <- mutate(hg, event = factor(event, levels = events))
  peaks <- hg |>
    tidyr::pivot_longer(c(c6_hg_free_living, c5_hg_symbiont), names_to = "type", values_to = "peak_area") |>
    filter(peak_area > 0) |>
    mutate(type = factor(type, levels = c("c6_hg_free_living", "c5_hg_symbiont"), labels = names(hg_colours)))
  toc <- filter(hg, !is.na(toc_percent))
  scale_factor <- max(peaks$peak_area / 1e7) / max(toc$toc_percent)
  figure <- ggplot() +
    geom_rect(aes(xmin = depth_min, xmax = depth_max, ymin = 0, ymax = Inf),
              data = mutate(adna_intervals, event = factor(event, levels = events)),
              fill = "#ECECEC", colour = NA) +
    geom_col(aes(depth_cmbsf, peak_area / 1e7, fill = type), data = peaks,
             position = position_stack(reverse = TRUE), width = 0.68, colour = "black", linewidth = 0.15) +
    geom_line(aes(depth_cmbsf, toc_percent * scale_factor), data = toc, colour = "#1A1A1A", linewidth = 0.42) +
    geom_point(aes(depth_cmbsf, toc_percent * scale_factor), data = toc,
               colour = "#1A1A1A", fill = "white", shape = 21, size = 1.15, stroke = 0.32) +
    scale_fill_manual(values = hg_colours, name = NULL) +
    scale_y_continuous(name = expression("Peak area (×10"^7 * " / g OC)"), expand = expansion(mult = c(0, 0.09)),
                       sec.axis = sec_axis(~ . / scale_factor, name = "TOC (%)")) +
    scale_x_continuous(name = "Depth (cmbsf)", expand = expansion(mult = 0.015)) +
    facet_wrap(~event, scales = "free_x", nrow = 1) +
    theme_bw(base_size = 7, base_family = font) +
    theme(
      axis.text = element_text(colour = "black"), panel.grid = element_blank(),
      panel.border = element_rect(colour = "grey45", linewidth = 0.28, fill = NA),
      legend.position = "top", legend.key.size = unit(2.6, "mm"),
      strip.background = element_blank(), strip.text = element_text(size = 8, face = "bold"),
      axis.title.y.right = element_text(colour = "#555555", size = 6.5)
    )
  save_figure(figure, out, width = 124, height = 62)
}

draw_fig4_d15n <- function(d15n, out) {
  font <- paper_font()
  figure <- ggplot(mutate(d15n, event = factor(event, levels = names(sapropel_colours))),
                   aes(d15n_permil, sum_hg / 1e7)) +
    geom_hline(yintercept = 0, colour = "#DCDCDC", linewidth = 0.25) +
    geom_vline(xintercept = 0, colour = "#DCDCDC", linewidth = 0.25) +
    geom_point(aes(fill = event), shape = 21, size = 1.85, colour = "#111111", stroke = 0.22, alpha = 0.88) +
    scale_fill_manual(values = sapropel_colours, name = NULL) +
    scale_x_continuous(name = expression(delta^{15} * "N (‰)"), expand = expansion(mult = 0.07)) +
    scale_y_continuous(name = expression("Sum HG (×10"^7 * " peak area / g OC)"),
                       expand = expansion(mult = c(0.03, 0.09))) +
    theme_classic(base_size = 7, base_family = font) +
    theme(
      axis.text = element_text(colour = "black"), axis.line = element_line(colour = "#222222", linewidth = 0.28),
      legend.position = c(0.83, 0.86), legend.key.size = unit(2.6, "mm"), legend.background = element_blank()
    )
  save_figure(figure, out, width = 51, height = 64)
}
