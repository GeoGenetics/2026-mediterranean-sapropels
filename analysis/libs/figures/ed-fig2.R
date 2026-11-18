# Extended Data Fig. 2: Supplementary Table 1c (core GeoB15103-1) down core.
# One block per sapropel (S1, S3, S5); variables side by side on a shared depth
# axis (TOC, d13Corg, and C/N once measured). TOC is scaled per sapropel; d13Corg
# and C/N share one range across blocks. Grey band = bulk sample interval
# (Supplementary Table 1). Writes <out>.pdf and <out>.png, 183 x 95 mm.
draw_ed_fig2 <- function(table, out) {
  d <- table |>
    dplyr::transmute(core = Core, event = Event, depth = `Depth (cm)`, toc = `TOC (%)`,
                     d13c = `δ13Corg (‰)`, cn = `C/N`) |>
    as.data.frame()
  has_cn <- any(!is.na(d$cn))
  fam <- paper_font()

  vars <- data.frame(key = c("toc", "d13c", "cn"),
    lab  = c("TOC~('%')", "delta^{13}*C[org]~('‰')", "C/N"),
    line = c("#1a1a1a", "#1f77d4", "#1aa67a"),
    fill = c("#1a1a1a", "white", "#1aa67a"), stringsAsFactors = FALSE)
  vars <- vars[if (has_cn) 1:3 else 1:2, ]
  shared <- list(d13c = c(-21.8, -15.6))
  if (has_cn) { r <- range(d$cn, na.rm = TRUE); shared$cn <- r + c(-0.06, 0.06) * diff(r) }
  blocks <- list(S1 = list(depth = c(7, 53),    bulk = c(19, 34)),
                 S3 = list(depth = c(297, 355), bulk = c(308, 320)),
                 S5 = list(depth = c(437, 505), bulk = c(453, 466)))
  band <- "#efefef"; grey_txt <- "#9a9a9a"
  line_cols <- setNames(vars$line, vars$lab); fill_cols <- setNames(vars$fill, vars$lab)

  block <- function(ev, first) {
    b <- blocks[[ev]]; s <- d[d$event == ev, ]
    long <- do.call(rbind, lapply(seq_len(nrow(vars)), function(i)
      data.frame(depth = s$depth, var = vars$lab[i], value = s[[vars$key[i]]])))
    long <- long[!is.na(long$value), ]; long$var <- factor(long$var, levels = vars$lab)
    lim <- lapply(vars$key, function(k) if (!is.null(shared[[k]])) shared[[k]] else c(0, max(s[[k]], na.rm = TRUE) * 1.1))
    lims <- data.frame(var = factor(rep(vars$lab, each = 2), levels = vars$lab), value = unlist(lim), depth = b$depth[1])
    p <- ggplot(long, aes(value, depth)) +
      annotate("rect", xmin = -Inf, xmax = Inf, ymin = b$bulk[1], ymax = b$bulk[2], fill = band) +
      geom_blank(data = lims) +
      geom_path(aes(colour = var), linewidth = 0.45) +
      geom_point(aes(colour = var, fill = var), shape = 21, size = 1.25, stroke = 0.45) +
      scale_colour_manual(values = line_cols, guide = "none") +
      scale_fill_manual(values = fill_cols, guide = "none") +
      scale_y_reverse(limits = rev(b$depth), expand = c(0, 0), breaks = scales::breaks_pretty(5),
                      name = if (first) "Depth (cm below seafloor)" else NULL) +
      scale_x_continuous(expand = c(0, 0), name = NULL,
                       breaks = function(l) if (max(l) < 0) c(-20, -16) else scales::breaks_pretty(3)(l),
                       labels = scales::label_number(style_negative = "minus", drop0trailing = TRUE)) +
      facet_wrap(~ var, nrow = 1, scales = "free_x", labeller = label_parsed, strip.position = "bottom") +
      labs(title = ev) + coord_cartesian(clip = "off") +
      theme_classic(base_size = 8, base_family = fam) +
      theme(axis.line = element_line(colour = "black", linewidth = 0.4),
            axis.ticks = element_line(colour = "black", linewidth = 0.4), axis.ticks.length = unit(2.5, "pt"),
            axis.text = element_text(colour = "black", size = 7), axis.title.y = element_text(colour = "black", size = 8.5),
            strip.background = element_blank(), strip.placement = "outside",
            strip.text = element_text(colour = "black", size = if (has_cn) 8 else 8.5, margin = margin(3, 0, 0, 0)),
            strip.clip = "off", panel.spacing.x = unit(if (has_cn) 14 else 10, "pt"),
            plot.title = element_text(colour = "black", face = "bold", size = 10, hjust = 0.5, margin = margin(0, 0, 5, 0)),
            plot.margin = margin(3, 10, 3, 4))
    if (first) p <- p + geom_text(data = data.frame(var = factor(vars$lab[2], levels = vars$lab),
                                    value = shared$d13c[2], depth = mean(b$bulk)),
                                  label = if (has_cn) "Bulk\nsample" else "Bulk sample", hjust = 1.05, lineheight = 0.9, size = 7 / .pt, colour = grey_txt, family = fam)
    p
  }

  draw <- function() {
    grid.newpage()
    pushViewport(viewport(layout = grid.layout(1, 3, widths = unit(c(1.1, 1, 1), "null"))))
    for (i in seq_along(blocks)) print(block(names(blocks)[i], i == 1), vp = viewport(layout.pos.row = 1, layout.pos.col = i))
    upViewport()
  }
  dir.create(dirname(out), showWarnings = FALSE)
  wd <- 183 / 25.4; ht <- 95 / 25.4
  png(paste0(out, ".png"), width = wd, height = ht, units = "in", res = 400, bg = "white"); draw(); invisible(dev.off())
  cairo_pdf(paste0(out, ".pdf"), width = wd, height = ht, family = fam); draw(); invisible(dev.off())
}
