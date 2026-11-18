# 05 - Carbon metabolism: SAP predictions of reference genomes (Supplementary
# Table 9), damaged-read CAZy support (Supplementary Table 10a),
# abundance-weighted CAZy copies of reference genomes (Supplementary Table 10b)
# and the photosynthesis panels of Fig. 3.
#
# Outputs: output/05-carbon-metabolism/, figures/
#
# Run from analysis/: Rscript scripts/05--carbon-metabolism.R [--data-dir PATH] [--out PATH]
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(patchwork)})
for (file in list.files("libs", "\\.R$", full.names = TRUE)) source(file)
for (file in c("font.R", "fig1.R", "fig3.R")) source(file.path("libs/figures", file))
run <- script_run()

samples <- stage_samples(run$inputs)
community <- stage_community(run$inputs, samples)
write_build(stage_function(run$inputs, samples, community), run$inputs, file.path(run$out, "05-carbon-metabolism"))

completeness <- module_completeness(
  c(input_path("kegg_modules_gtdb", run$inputs), input_path("kegg_modules_other", run$inputs)), "M00611"
)
lfc <- photosynthesis_lfc(community$damage_assignments$data, completeness, sapropel_key(samples))
draw_fig3_photosynthesis(lfc, "figures/fig3_photosynthesis")
draw_fig3_chlorophyll(read_input("dv_chlorophyll_ratio", run$inputs), "figures/fig3_chlorophyll_ratio")
