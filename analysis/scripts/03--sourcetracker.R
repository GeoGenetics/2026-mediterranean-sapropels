# 03 - Source tracking: SourceTracker mixing proportions for the global and
# Mediterranean source panels (Supplementary Table 5), ranges by event, and the
# public source and comparison metagenomes (Supplementary Table 5b).
#
# Outputs: output/03-sourcetracker/
#
# Run from analysis/: Rscript scripts/03--sourcetracker.R [--data-dir PATH] [--out PATH]
suppressPackageStartupMessages(library(dplyr))
for (file in list.files("libs", "\\.R$", full.names = TRUE)) source(file)
run <- script_run()

tables <- stage_sourcetracker(run$inputs, stage_samples(run$inputs))
write_build(tables, run$inputs, file.path(run$out, "03-sourcetracker"))
