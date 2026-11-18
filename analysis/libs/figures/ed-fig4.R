# Extended Data Fig. 4: log2 ratio of damaged abundance to its temporal median
# for selected taxa with photosynthesis (M00611), anoxygenic photosynthesis
# (M00612), Dsr-associated sulfur cycling (M00596) and MCR-associated (W00013)
# potential, one facet per genus.

trajectory_events <- c("S6", "S5", "S3", "S1")

ed_fig4_colours <- list(
  a = c(g__Synechococcus_E = "#87C2D4", g__Synechococcus_C = "#D487C1",
        g__RCC307 = "#D49987", g__Prochlorococcus_A = "#87D499"),
  b = c("g__MED-G52" = "#2BAF90", g__LGRT01 = "#F1A512", g__CACIIZ01 = "#DD4111", g__CACIJG01 = "#8C0027"),
  c = c(g__CACLCV01 = "#C46318", "g__GCA-2705445" = "#DCA947", "g__REDSEA-S09-B13" = "#947661",
        g__UBA868 = "#557767"),
  d = c(g__Methanoperedens = "#91AEB7", g__Methanobacterium_D = "#BA5E62")
)

ed_fig4a_linetypes <- c(
  "s__Synechococcus_E sp000012505" = "dashed", "s__Synechococcus_E sp002170825" = "dotted",
  "s__Synechococcus_E sp014279755" = "solid", "s__Synechococcus_C sp000153285" = "solid",
  "s__Synechococcus_C sp001040845" = "dotted", "s__Synechococcus_C sp014279835" = "dashed",
  "s__RCC307 sp000063525" = "solid", "s__Prochlorococcus_A pastoris" = "solid",
  "s__Prochlorococcus_A sp003210285" = "dashed", "s__Prochlorococcus_A sp902535175" = "dotted"
)

# Consecutive observed events of a taxon share a run, so lines do not bridge
# a missing event.
event_runs <- function(lfc, taxon) {
  lfc |>
    mutate(event = factor(event, levels = trajectory_events)) |>
    arrange(event) |>
    mutate(run = paste(.data[[taxon]], as.integer(event) - row_number()), .by = all_of(taxon))
}

draw_ed_fig4_trajectories <- function(lfc, colours, out, height, linetypes = NULL) {
  font <- paper_font()
  data <- event_runs(lfc, "species") |>
    mutate(genus = factor(genus, levels = names(colours)))
  if (is.null(linetypes)) linetypes <- setNames(rep("solid", n_distinct(data$species)), unique(data$species))
  figure <- ggplot(data, aes(event, log2_fold_change, colour = genus)) +
    geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.5) +
    geom_line(aes(group = run, linetype = species), linewidth = 0.6) +
    geom_point(aes(fill = genus), shape = 21, size = 1.4, colour = "black", stroke = 0.25) +
    scale_colour_manual(values = colours) +
    scale_fill_manual(values = colours) +
    scale_linetype_manual(values = linetypes) +
    scale_x_discrete(limits = trajectory_events, drop = FALSE) +
    coord_cartesian(clip = "off") +
    facet_grid(genus ~ ., scales = "free", labeller = as_labeller(function(x) sub("^g__", "", x))) +
    labs(x = NULL, y = "Log2 ratio to temporal median") +
    theme_classic(base_size = 8, base_family = font) +
    theme(
      legend.position = "none", axis.text = element_text(colour = "black"),
      strip.background = element_blank(), strip.clip = "off",
      strip.text.y.right = element_text(angle = 0, face = "italic", hjust = 0, size = 8),
      plot.margin = margin(5.5, 5.5, 5.5, 5.5)
    )
  save_figure(figure, out, width = 90, height = height)
}
