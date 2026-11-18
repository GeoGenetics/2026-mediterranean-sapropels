# 02 - Damage and community: damage assignment of every reference,
# reference-level community (Supplementary Table 4) and eukaryote damage
# (Supplementary Tables 4b and 4c), and Fig. 1a,b.
#
# Outputs: output/02-community-damage/, figures/
#
# Run from analysis/: Rscript scripts/02--community-damage.R [--data-dir PATH] [--out PATH]
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(patchwork)})
for (file in list.files("libs", "\\.R$", full.names = TRUE)) source(file)
for (file in c("font.R", "fig1.R")) source(file.path("libs/figures", file))
run <- script_run()

samples <- stage_samples(run$inputs)
community <- stage_community(run$inputs, samples)
write_build(community, run$inputs, file.path(run$out, "02-community-damage"))

assignments <- community$damage_assignments$data
key <- fig1_samples(samples)
tree <- community_clustering(assignments, key)
draw_fig1a(fig1a_data(assignments, key), fig1a_reads(samples$tables$sequencing_summary$data, key),
           key, tree, "figures/fig1a_damage_by_domain")
draw_fig1b(fig1b_data(assignments, key), damage_threshold(read_input("damage_fits_subspecies", run$inputs)),
           "figures/fig1b_ani_damage")
