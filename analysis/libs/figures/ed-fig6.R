# Extended Data Fig. 6: sugar-acid preference (SAP) of damaged and non-damaged
# references, respiratory signatures and sediment geochemistry by sample, in
# community clustering order.

sap_colours <- c("#AD4B46", "#FBFAFA", "#303030")
respiration_colours <- c("O without N" = "#3F7782", "O + N" = "#78A99C",
                         "N without O" = "#D6A648", "Neither selected" = "#DEDFDD")

# Archaeal and bacterial abundance in ten SAP bins over [-1, 1], as a share of
# the sample total scaled by the number of species with a SAP prediction;
# non-damaged abundance is negative.
sap_bins <- function(community, sap) {
  references <- community |>
    filter(domain %in% c("d__Archaea", "d__Bacteria")) |>
    summarise(abundance = sum(abundance), .by = c(label, species, reference, is_dmg)) |>
    mutate(abundance = abundance / sum(abundance), .by = label) |>
    inner_join(select(sap, reference, SAP), by = "reference", relationship = "many-to-one")
  richness <- count(distinct(references, label, species), label, name = "n_species")
  references |>
    mutate(bin = as.integer(cut(SAP, seq(-1, 1, length.out = 11), include.lowest = TRUE))) |>
    summarise(abundance = sum(abundance), .by = c(label, is_dmg, bin)) |>
    inner_join(richness, by = "label", relationship = "many-to-one") |>
    mutate(
      abundance = abundance * n_species * if_else(is_dmg == "Damaged", 1, -1),
      midpoint = -0.9 + 0.2 * (bin - 1)
    ) |>
    rename(sample = label) |>
    arrange(sample, is_dmg, bin)
}

# Sample axis labels with the sapropel in bold.
ed_fig6_labels <- function(key) {
  setNames(sub(" \\| (S\\d)$", " | **\\1**", key$axis_label), key$sample)
}

ed_fig6_theme <- function(font) {
  theme_classic(base_size = 6, base_family = font) +
    theme(
      axis.text = element_text(colour = "black"), axis.line.x = element_blank(), axis.ticks.x = element_blank(),
      axis.text.x = element_blank(), axis.line = element_line(linewidth = 0.25),
      plot.title = element_text(size = 7), plot.subtitle = element_text(size = 5.8, colour = "#444444"),
      plot.title.position = "plot", plot.tag = element_text(size = 9, face = "bold"),
      legend.title = element_blank(), legend.key.size = unit(2.5, "mm"), legend.text = element_text(size = 5.5)
    )
}

sample_axis <- function(order) {
  scale_x_continuous(limits = c(0.5, length(order) + 0.5), expand = c(0, 0))
}

ed_fig6_sap_panel <- function(bins, order, font) {
  bins <- bins |>
    mutate(x = match(sample, order)) |>
    arrange(sample, is_dmg, bin) |>
    mutate(ymax = cumsum(abundance), ymin = ymax - abundance, .by = c(sample, is_dmg))
  totals <- summarise(bins, total = sum(abundance), .by = c(x, is_dmg))
  ggplot() +
    geom_rect(aes(xmin = x - 0.365, xmax = x + 0.365, ymin = ymin, ymax = ymax, fill = midpoint), data = bins) +
    geom_rect(aes(xmin = x - 0.365, xmax = x + 0.365, ymin = pmin(0, total), ymax = pmax(0, total)),
              data = totals, fill = NA, colour = "#292929", linewidth = 0.2) +
    geom_segment(aes(x = x, xend = x, y = 0, yend = total / 2), data = totals,
                 colour = "#262626", linewidth = 0.25, linetype = "22") +
    geom_point(aes(x, total / 2), data = totals, colour = "#262626", size = 0.5) +
    geom_hline(yintercept = 0, colour = "#333333", linewidth = 0.2) +
    annotate("text", x = 0.6, y = 1050, label = "Damaged", hjust = 0, vjust = 1, size = 6 / .pt, family = font) +
    annotate("text", x = 0.6, y = -1050, label = "Non-damaged", hjust = 0, vjust = 0, size = 6 / .pt, family = font) +
    scale_fill_gradientn(colours = sap_colours, limits = c(-1, 1), breaks = c(-1, 1), labels = c("Acid", "Sugar"),
                         guide = guide_colourbar(direction = "horizontal", title.position = "top",
                                                 barwidth = unit(36, "mm"), barheight = unit(1.4, "mm"))) +
    scale_y_continuous(limits = c(-1100, 1100), breaks = c(-1000, -500, 0, 500, 1000),
                       labels = function(x) scales::comma(abs(x))) +
    sample_axis(order) +
    labs(x = NULL, y = "Abundance scaled\nby species richness", title = "Sugar–acid preference", tag = "a") +
    ed_fig6_theme(font) +
    theme(legend.position = c(0.85, 1.12), legend.text = element_text(margin = margin(0, 0, 1, 0)),
          legend.text.position = "top")
}

ed_fig6_respiration_panel <- function(respiration, order, font) {
  data <- respiration |>
    tidyr::pivot_longer(c(o_without_n, o_and_n, n_without_o, neither_selected), names_to = "signature") |>
    mutate(
      signature = factor(signature, levels = c("o_without_n", "o_and_n", "n_without_o", "neither_selected"),
                         labels = names(respiration_colours)),
      x = match(sample, order) + if_else(fraction == "Damaged", -0.19, 0.19)
    )
  ggplot(data, aes(x, value, fill = signature)) +
    geom_col(width = 0.34, position = position_stack(reverse = TRUE)) +
    geom_rect(aes(xmin = x - 0.17, xmax = x + 0.17, ymin = 0, ymax = 100), data = distinct(data, x),
              inherit.aes = FALSE, fill = NA, colour = "#343938", linewidth = 0.15) +
    scale_fill_manual(values = respiration_colours) +
    scale_y_continuous(breaks = c(0, 50, 100), expand = c(0, 0)) +
    sample_axis(order) +
    coord_cartesian(ylim = c(0, 100)) +
    guides(fill = guide_legend(ncol = 2)) +
    labs(x = NULL, y = "Reference abundance (%)", title = "Respiratory signatures",
         subtitle = "Damaged | non-damaged", tag = "b") +
    ed_fig6_theme(font) +
    theme(legend.position = c(0.88, 1.18))
}

tile_label <- function(value, digits = 2) {
  if_else(value > 0 & value < 0.01, "<0.01", formatC(value, format = "f", digits = digits))
}

ed_fig6_feature_panel <- function(respiration, order, font) {
  features <- c(methane_mcr = "Methane route + MCR", sulfur_m00596 = "Selected sulfur taxa + M00596")
  data <- respiration |>
    tidyr::pivot_longer(names(features), names_to = "feature") |>
    mutate(
      feature = factor(features[feature], levels = rev(features)),
      x = match(sample, order) + if_else(fraction == "Damaged", -0.23, 0.23),
      shade = pmin(pmax(value, 0), 1),
      fill = if_else(fraction == "Damaged", scales::seq_gradient_pal("#F4F8F7", "#3F7782")(shade),
                     scales::seq_gradient_pal("#F8F8F7", "#777777")(shade))
    )
  ggplot(data, aes(x, feature)) +
    geom_tile(aes(fill = fill), width = 0.44, height = 0.76, colour = "white", linewidth = 0.2) +
    geom_text(aes(label = tile_label(value), colour = shade > 0.65), size = 5 / .pt, family = font) +
    scale_fill_identity() +
    scale_colour_manual(values = c("TRUE" = "white", "FALSE" = "#273231"), guide = "none") +
    sample_axis(order) +
    labs(x = NULL, y = NULL) +
    ed_fig6_theme(font) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.y = element_text(size = 5.3))
}

geochemistry_rows <- c(toc = "TOC (%)", ba_al = "Ba/Al (×100)", mo_al = "Mo/Al (×10,000)", v_al = "V/Al (×10,000)")
geochemistry_colours <- list(toc = c("#F2F6F3", "#427963"), ba_al = c("#F1F6F6", "#386F80"),
                             mo_al = c("#F8F3ED", "#A5653E"), v_al = c("#F8F3ED", "#A5653E"))

# TOC and element ratios of the paper samples, as in the curated compilation.
ed_fig6_geochemistry <- function(geochemistry) {
  geochemistry |>
    transmute(sample = sub(" ", "_", Sample), toc = `TOC (%)*`, ba_al = `Ba/Al (x100)`,
              mo_al = `Mo/Al (x10000)`, v_al = `V/Al (x10000)`)
}

ed_fig6_geochemistry_panel <- function(geochemistry, order, labels, font) {
  data <- geochemistry |>
    filter(sample %in% order) |>
    tidyr::pivot_longer(names(geochemistry_rows), names_to = "ratio") |>
    mutate(scaled = (value - min(value)) / (max(value) - min(value)), .by = ratio) |>
    mutate(
      fill = purrr::map2_chr(ratio, scaled, function(r, s) scales::seq_gradient_pal(geochemistry_colours[[r]][1],
                                                                                    geochemistry_colours[[r]][2])(s)),
      row = factor(geochemistry_rows[ratio], levels = rev(geochemistry_rows)),
      x = match(sample, order)
    )
  ggplot(data, aes(x, row)) +
    geom_tile(aes(fill = fill), width = 0.92, height = 0.76, colour = "white", linewidth = 0.2) +
    geom_text(aes(label = formatC(value, format = "f", digits = 2), colour = scaled > 0.73),
              size = 5 / .pt, family = font) +
    scale_fill_identity() +
    scale_colour_manual(values = c("TRUE" = "white", "FALSE" = "#202020"), guide = "none") +
    scale_x_continuous(limits = c(0.5, length(order) + 0.5), expand = c(0, 0),
                       breaks = seq_along(order), labels = labels[order]) +
    labs(x = NULL, y = NULL, title = "Sediment geochemistry", tag = "c") +
    ed_fig6_theme(font) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.y = element_text(size = 5.8),
          axis.text.x = ggtext::element_markdown(angle = 90, hjust = 1, vjust = 0.5, size = 5.4,
                                                 margin = margin(t = 4)))
}

draw_ed_fig6 <- function(bins, respiration, geochemistry, key, tree, out) {
  font <- paper_font()
  order <- labels(tree)
  figure <- ed_fig6_sap_panel(bins, order, font) /
    ed_fig6_respiration_panel(respiration, order, font) /
    ed_fig6_feature_panel(respiration, order, font) /
    ed_fig6_geochemistry_panel(geochemistry, order, ed_fig6_labels(key), font) /
    dendrogram_panel(tree) +
    plot_layout(heights = c(0.185, 0.17, 0.065, 0.065, 0.034))
  save_figure(figure, out, width = 180, height = 170)
}
