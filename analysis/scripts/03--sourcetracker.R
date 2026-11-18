# 03 - Source tracking: SourceTracker mixing proportions for the global and
# Mediterranean source panels (Supplementary Table 5), ranges by event, the
# public source and comparison metagenomes (Supplementary Table 5b) and
# Extended Data Fig. 3.
#
# Outputs: output/03-sourcetracker/, figures/
#
# Run from analysis/: Rscript scripts/03--sourcetracker.R [--data-dir PATH] [--out PATH]
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(patchwork)})
for (file in list.files("libs", "\\.R$", full.names = TRUE)) source(file)
for (file in c("font.R", "ed-fig3.R")) source(file.path("libs/figures", file))
run <- script_run()

tables <- stage_sourcetracker(run$inputs, stage_samples(run$inputs))
write_build(tables, run$inputs, file.path(run$out, "03-sourcetracker"))
draw_ed_fig3(tables$sourcetracker_mediterranean$data, tables$sourcetracker_accessions$data,
             "figures/ed_fig3_sourcetracker_projection")
