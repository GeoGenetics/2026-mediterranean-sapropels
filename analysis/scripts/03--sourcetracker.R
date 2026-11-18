# 03 - Source tracking: SourceTracker mixing proportions for the global and
# Mediterranean source panels (Supplementary Table 5), ranges by event, the
# public source and comparison metagenomes (Supplementary Table 5b), Fig. 1d
# and Extended Data Fig. 3.
#
# Outputs: output/03-sourcetracker/, figures/
#
# Run from analysis/: Rscript scripts/03--sourcetracker.R [--data-dir PATH] [--out PATH]
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(patchwork)})
for (file in list.files("libs", "\\.R$", full.names = TRUE)) source(file)
for (file in c("font.R", "fig1.R", "ed-fig3.R")) source(file.path("libs/figures", file))
run <- script_run()

samples <- stage_samples(run$inputs)
tables <- stage_sourcetracker(run$inputs, samples)
write_build(tables, run$inputs, file.path(run$out, "03-sourcetracker"))

draw_ed_fig3(tables$sourcetracker_mediterranean$data, tables$sourcetracker_accessions$data,
             "figures/ed_fig3_sourcetracker_projection")
key <- fig1_samples(samples)
tree <- community_clustering(stage_community(run$inputs, samples)$damage_assignments$data, key)
draw_fig1d(fig1d_data(tables$sourcetracker_global$data), key, tree, "figures/fig1d_sourcetracker")
