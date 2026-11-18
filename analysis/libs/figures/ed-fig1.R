# Extended Data Fig. 1: Supplementary Table 1b, colour scans of cores GeoB15103-1
# and GeoB15103-2. One block per core; luminosity (black) and chlorin index (blue)
# side by side on a shared depth axis, x ranges shared across cores. Grey band =
# sampled interval (Supplementary Table 1), labelled with its event. Writes
# <out>.pdf and <out>.png, 183 x 140 mm.
draw_ed_fig1 <- function(table, out) {
  d <- data.frame(core = table$Core, depth = table$`Depth (cm)`, L = table$`Luminosity (L*)`,
                  chlorin = table$`Chlorin index`, sampled = dplyr::coalesce(table$`Sampled interval`, ""))
  fam <- paper_font()
  vars <- data.frame(key = c("L", "chlorin"), lab = c("Luminosity (L*)", "Chlorin index"),
                     col = c("#1a1a1a", "#1f77d4"), stringsAsFactors = FALSE)
  vars$lab <- factor(vars$lab, levels = vars$lab)
  pad <- function(r) r + c(-0.04, 0.04) * diff(r)
  lims <- list(L = pad(range(d$L)), chlorin = pad(range(d$chlorin)))
  ymax <- max(d$depth) + 8  # keeps the deepest scan off the x axis
  band <- "#efefef"; grey_txt <- "#8a8a8a"
  # Sampled intervals: contiguous runs of the same event per core.
  iv <- do.call(rbind, lapply(split(d, d$core), function(s) {
    s <- s[order(s$depth), ]; r <- rle(s$sampled); e <- cumsum(r$lengths); b <- e - r$lengths + 1
    k <- r$values != ""
    data.frame(core = s$core[1], ev = r$values[k], top = s$depth[b[k]], bot = s$depth[e[k]])
  }))

  block <- function(cr, first) {
    s <- d[d$core == cr, ]
    long <- do.call(rbind, lapply(seq_len(nrow(vars)), function(i)
      data.frame(depth = s$depth, var = vars$lab[i], value = s[[vars$key[i]]])))
    lim <- data.frame(var = rep(vars$lab, each = 2), value = unlist(lims[vars$key]), depth = 0)
    b <- iv[iv$core == cr, ]
    lab <- data.frame(var = vars$lab[2], value = lims$chlorin[2], depth = (b$top + b$bot) / 2, ev = b$ev)
    ggplot(long, aes(value, depth)) +
      annotate("rect", xmin = -Inf, xmax = Inf, ymin = b$top, ymax = b$bot, fill = band) +
      geom_blank(data = lim) +
      geom_path(aes(colour = var), linewidth = 0.35) +
      geom_text(data = lab, aes(label = ev), hjust = -0.25, size = 7 / .pt, colour = grey_txt, family = fam) +
      scale_colour_manual(values = setNames(vars$col, vars$lab), guide = "none") +
      scale_y_reverse(limits = c(ymax, 0), expand = c(0, 0), breaks = seq(0, floor(ymax / 100) * 100, 100),
                      name = if (first) "Depth (cm below seafloor)" else NULL) +
      scale_x_continuous(expand = c(0, 0), breaks = scales::breaks_pretty(3), name = NULL) +
      facet_wrap(~ var, nrow = 1, scales = "free_x", labeller = label_value, strip.position = "bottom") +
      labs(title = cr) + coord_cartesian(clip = "off") +
      theme_classic(base_size = 8, base_family = fam) +
      theme(axis.line = element_line(colour = "black", linewidth = 0.4),
            axis.ticks = element_line(colour = "black", linewidth = 0.4), axis.ticks.length = unit(2.5, "pt"),
            axis.text = element_text(colour = "black", size = 7), axis.title.y = element_text(colour = "black", size = 8.5),
            strip.background = element_blank(), strip.placement = "outside", strip.clip = "off",
            strip.text = element_text(colour = "black", size = 8.5, margin = margin(3, 0, 0, 0)),
            panel.spacing.x = unit(12, "pt"),
            plot.title = element_text(colour = "black", face = "bold", size = 10, hjust = 0.5, margin = margin(0, 0, 5, 0)),
            plot.margin = margin(3, 22, 3, 4))
  }

  cores <- sort(unique(d$core))
  draw <- function() {
    grid.newpage()
    pushViewport(viewport(layout = grid.layout(1, length(cores), widths = unit(c(1.1, rep(1, length(cores) - 1)), "null"))))
    for (i in seq_along(cores)) print(block(cores[i], i == 1), vp = viewport(layout.pos.row = 1, layout.pos.col = i))
    upViewport()
  }
  dir.create(dirname(out), showWarnings = FALSE)
  wd <- 183 / 25.4; ht <- 140 / 25.4
  png(paste0(out, ".png"), width = wd, height = ht, units = "in", res = 400, bg = "white"); draw(); invisible(dev.off())
  cairo_pdf(paste0(out, ".pdf"), width = wd, height = ht, family = fam); draw(); invisible(dev.off())
}
