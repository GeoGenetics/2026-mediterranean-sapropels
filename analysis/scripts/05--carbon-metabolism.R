# 05 - Carbon metabolism: SAP predictions of reference genomes (Supplementary
# Table 9), damaged-read CAZy support (Supplementary Table 10a),
# abundance-weighted CAZy copies of reference genomes (Supplementary Table 10b)
# the photosynthesis panels of Fig. 3 and the nitrogen-fixation panels of Fig. 4.
#
# Outputs: output/05-carbon-metabolism/, figures/
#
# Run from analysis/: Rscript scripts/05--carbon-metabolism.R [--data-dir PATH] [--out PATH]
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(patchwork)})
for (file in list.files("libs", "\\.R$", full.names = TRUE)) source(file)
for (file in c("font.R", "fig1.R", "fig3.R", "fig4.R")) source(file.path("libs/figures", file))
run <- script_run()

samples <- stage_samples(run$inputs)
community <- stage_community(run$inputs, samples)
write_build(stage_function(run$inputs, samples, community), run$inputs, file.path(run$out, "05-carbon-metabolism"))

completeness <- module_completeness(
  c(input_path("kegg_modules_gtdb", run$inputs), input_path("kegg_modules_other", run$inputs)), "M00611"
)
key <- sapropel_key(samples)
lfc <- damaged_species_lfc(community$damage_assignments$data, completeness, key,
                           names(photosynthesis_colours), min_completeness = 0.9)
draw_fig3_photosynthesis(lfc, "figures/fig3_photosynthesis")
draw_fig3_chlorophyll(read_input("dv_chlorophyll_ratio", run$inputs), "figures/fig3_chlorophyll_ratio")

nitrogen_completeness <- module_completeness(
  c(input_path("kegg_modules_gtdb", run$inputs), input_path("kegg_modules_other", run$inputs)), "M00175"
) |>
  filter(grepl("K02586|K02591", enzyme_hits_in_module))
fixers <- damaged_species_lfc(community$damage_assignments$data, nitrogen_completeness, key,
                              nitrogen_fixer_genera, min_completeness = 0.6)
nitrogen_lfc <- nitrogen_fixer_lfc(fixers, host_lfc(community$eukaryote_damage_paper$data, key))
draw_fig4_nitrogen_fixers(nitrogen_lfc, "figures/fig4_nitrogen_fixers")
draw_fig4_biomarkers(read_input("hg_biomarkers", run$inputs), "figures/fig4_heterocyst_glycolipids")
draw_fig4_d15n(read_input("hg_d15n", run$inputs), "figures/fig4_glycolipids_d15n")
