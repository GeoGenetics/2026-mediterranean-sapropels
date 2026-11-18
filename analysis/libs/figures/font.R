# Figure font: Helvetica, else the first installed metric-compatible substitute.
paper_font <- function() {
  fam <- intersect(c("Helvetica", "Arial", "Nimbus Sans", "Liberation Sans"), systemfonts::system_fonts()$family)[1]
  if (is.na(fam)) stop("No Helvetica-compatible font installed.", call. = FALSE)
  fam
}
