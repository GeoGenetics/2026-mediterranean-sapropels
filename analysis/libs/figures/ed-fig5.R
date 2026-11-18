# Extended Data Fig. 5: log2 ratio of damaged abundance to its temporal median
# for selected taxa with ammonia oxidation (M00528), assimilatory nitrate
# reduction (M00531), dissimilatory nitrate reduction (M00530) and
# denitrification (M00529) potential. Uses event_runs() from ed-fig4.R.

ed_fig5_colours <- list(
  a = c(g__Nitrosopelagicus = "#544C4C", g__Nitrosopumilus = "#66D9AF", g__Nitrososphaera = "#EB554A"),
  b = c("s__CADCWO01 sp902806435" = "#3B3B3B", "s__Dinoroseobacter sp013215265" = "#43A96F",
        "s__TMED123 sp002170165" = "#EAC11D", s__UBA7985 = "#AE4740"),
  c = c(g__Nocardia = "#E66C60", g__Streptomyces = "#27505F", g__Vibrio = "#F7D1A8"),
  d = c("s__Thiopontia autotrophica" = "#544C4C")
)

draw_ed_fig5_trajectories <- function(lfc, taxon, colours, legend_position, out, height = 50) {
  font <- paper_font()
  data <- event_runs(lfc, taxon)
  figure <- ggplot(data, aes(event, log2_fold_change, colour = .data[[taxon]])) +
    geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.5) +
    geom_line(aes(group = run), linewidth = 0.5) +
    geom_point(aes(fill = .data[[taxon]]), shape = 21, size = 1.3, colour = "black", stroke = 0.25) +
    scale_colour_manual(values = colours, labels = function(x) sub("^[gs]__", "", x), name = NULL) +
    scale_fill_manual(values = colours, labels = function(x) sub("^[gs]__", "", x), name = NULL) +
    scale_x_discrete(limits = trajectory_events, drop = FALSE) +
    guides(colour = guide_legend(ncol = 1), fill = guide_legend(ncol = 1)) +
    labs(x = NULL, y = "Log2 ratio to temporal median") +
    theme_classic(base_size = 8, base_family = font) +
    theme(
      axis.text = element_text(colour = "black"),
      legend.position = legend_position, legend.justification = c(0, 0.5), legend.background = element_blank(),
      legend.key.height = unit(3, "mm"), legend.key.width = unit(4, "mm"), legend.margin = margin(0, 0, 0, 0)
    )
  save_figure(figure, out, width = 75, height = height)
}
