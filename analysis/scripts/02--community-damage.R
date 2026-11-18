# 02 - Damage and community: damage assignment of every reference,
# reference-level community (Supplementary Table 4) and eukaryote damage
# (Supplementary Tables 4b and 4c).
#
# Outputs: output/02-community-damage/
#
# Run from analysis/: Rscript scripts/02--community-damage.R [--data-dir PATH] [--out PATH]
suppressPackageStartupMessages(library(dplyr))
for (file in list.files("libs", "\\.R$", full.names = TRUE)) source(file)
run <- script_run()

community <- stage_community(run$inputs, stage_samples(run$inputs))
write_build(community, run$inputs, file.path(run$out, "02-community-damage"))
