# 05 - Carbon metabolism: bulk pigments (Supplementary Table 6), the Dsr screen
# and selected oxidative Dsr references (Supplementary Tables 7a-7c), SAP
# predictions of reference genomes (Supplementary Table 9), damaged-read CAZy
# support (Supplementary Table 10a),
# abundance-weighted CAZy copies of reference genomes (Supplementary Table 10b),
# oxygen-signature sensitivity (Supplementary Table 11), taxonomic turnover and
# functional recurrence (Supplementary Table 12, from the outputs of 06b-06d),
# the photosynthesis panels of Fig. 3, the nitrogen-fixation panels of Fig. 4 and
# the trajectory panels of Extended Data Figs 4 and 5 and Extended Data Fig. 6.
#
# Outputs: output/05-carbon-metabolism/, figures/
#
# Run from analysis/: Rscript scripts/05--carbon-metabolism.R [--data-dir PATH] [--out PATH]
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(patchwork)})
for (file in list.files("libs", "\\.R$", full.names = TRUE)) source(file)
for (file in c("font.R", "fig1.R", "fig3.R", "fig4.R", "ed-fig4.R", "ed-fig5.R", "ed-fig6.R")) source(file.path("libs/figures", file))
run <- script_run()

samples <- stage_samples(run$inputs)
community <- stage_community(run$inputs, samples)
write_build(c(stage_function(run$inputs, samples, community), stage_turnover(run$inputs)), run$inputs,
            file.path(run$out, "05-carbon-metabolism"))

damage <- community$damage_assignments$data
modules <- c(input_path("kegg_modules_gtdb", run$inputs), input_path("kegg_modules_other", run$inputs))
key <- sapropel_key(samples)

lfc <- module_lfc(damage, modules, key, "M00611", names(photosynthesis_colours), min_completeness = 0.9)
draw_fig3_photosynthesis(lfc, "figures/fig3_photosynthesis")
draw_fig3_chlorophyll(read_input("dv_chlorophyll_ratio", run$inputs), "figures/fig3_chlorophyll_ratio")

fixers <- module_lfc(damage, modules, key, "M00175", nitrogen_fixer_genera, min_completeness = 0.6,
                     genes = c("K02586", "K02591"))
nitrogen_lfc <- nitrogen_fixer_lfc(fixers, host_lfc(community$eukaryote_damage_paper$data, key))
draw_fig4_nitrogen_fixers(nitrogen_lfc, "figures/fig4_nitrogen_fixers")
draw_fig4_biomarkers(read_input("hg_biomarkers", run$inputs), "figures/fig4_heterocyst_glycolipids")
draw_fig4_d15n(read_input("hg_d15n", run$inputs), "figures/fig4_glycolipids_d15n")

# Extended Data Fig. 4: the species of each genus with the largest change;
# Dsr species need more than two sapropels and MCR species more than one.
ed4 <- list(
  a = filter(lfc, species %in% largest_changes(lfc)),
  b = module_lfc(damage, modules, key, "M00612", names(ed_fig4_colours$b), min_completeness = 0.9),
  c = module_lfc(damage, modules, key, "M00596", names(ed_fig4_colours$c), min_completeness = 0.9),
  d = module_lfc(damage, modules, key, "W00013", names(ed_fig4_colours$d), min_completeness = 1)
)
ed4$b <- filter(ed4$b, species %in% largest_changes(ed4$b))
ed4$c <- filter(ed4$c, species %in% largest_changes(ed4$c)) |> filter(n() > 2, .by = species)
ed4$d <- filter(ed4$d, n() > 1, .by = species)
draw_ed_fig4_trajectories(ed4$a, ed_fig4_colours$a, "figures/ed_fig4a_photosynthesis", 70, ed_fig4a_linetypes)
draw_ed_fig4_trajectories(ed4$b, ed_fig4_colours$b, "figures/ed_fig4b_anoxygenic_photosynthesis", 70)
draw_ed_fig4_trajectories(ed4$c, ed_fig4_colours$c, "figures/ed_fig4c_dsr_sulfur_cycling", 70)
draw_ed_fig4_trajectories(ed4$d, ed_fig4_colours$d, "figures/ed_fig4d_mcr", 45)

ed5 <- list(
  a = module_lfc(damage, modules, key, "M00528", names(ed_fig5_colours$a), min_completeness = 0.5,
                 genes = "K10944", rank = "genus"),
  b = module_lfc(damage, modules, key, "M00531", c("g__CADCWO01", "g__Dinoroseobacter", "g__TMED123", "g__UBA7985"),
                 min_completeness = 0.9),
  c = module_lfc(damage, modules, key, "M00530", names(ed_fig5_colours$c), min_completeness = 0.9, rank = "genus"),
  d = module_lfc(damage, modules, key, "M00529", "g__Thiopontia", min_completeness = 0.75,
                 genes = c("K15864", "K00368", "K00376"))
)
draw_ed_fig5_trajectories(ed5$a, "genus", ed_fig5_colours$a, c(0.65, 0.3), "figures/ed_fig5a_ammonia_oxidation")
draw_ed_fig5_trajectories(ed5$b, "species", ed_fig5_colours$b, "top",
                          "figures/ed_fig5b_assimilatory_nitrate_reduction", height = 62)
draw_ed_fig5_trajectories(ed5$c, "genus", ed_fig5_colours$c, c(0.05, 0.25), "figures/ed_fig5c_dissimilatory_nitrate_reduction")
draw_ed_fig5_trajectories(ed5$d, "species", ed_fig5_colours$d, c(0.05, 0.1), "figures/ed_fig5d_denitrification")

fig1_key <- fig1_samples(samples)
draw_ed_fig6(
  sap_bins(community$community_detailed$data, read_input("sap_predictions", run$inputs)),
  read_input("respiratory_signatures", run$inputs),
  ed_fig6_geochemistry(read_input("geochemistry_compilation", run$inputs)),
  fig1_key, community_clustering(damage, fig1_key), "figures/ed_fig6_community_synthesis"
)
