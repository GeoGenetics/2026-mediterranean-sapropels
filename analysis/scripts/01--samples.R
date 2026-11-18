# 01 - Samples, sequencing and controls: sample key and dating, removed replicate
# libraries, read-processing summary (Supplementary Table 2), control taxa and
# contaminants (Supplementary Table 3), geochemistry (Supplementary Table 1),
# core colour scans (Supplementary Table 1b) and high-resolution organic matter
# of core GeoB15103-1 (Supplementary Table 1c), with Extended Data Figs 1 and 2.
#
# Outputs: output/01-samples/, figures/ed_fig1_core_reflectance.{pdf,png},
#   figures/ed_fig2_organic_matter.{pdf,png}
#
# Run from analysis/: Rscript scripts/01--samples.R [--data-dir PATH] [--out PATH]
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(grid)})
for (file in list.files("libs", "\\.R$", full.names = TRUE)) source(file)
for (file in c("font.R", "ed-fig1.R", "ed-fig2.R")) source(file.path("libs/figures", file))
run <- script_run()

samples <- stage_samples(run$inputs)
write_build(samples$tables, run$inputs, file.path(run$out, "01-samples"))
draw_ed_fig1(samples$tables$core_reflectance$data, "figures/ed_fig1_core_reflectance")
draw_ed_fig2(samples$tables$hires_organic_matter$data, "figures/ed_fig2_organic_matter")
