# 04 - Viruses: viral references and iPHoP hosts (Supplementary Tables 8a, 8e,
# 8f, 8i), DART authentication (8c), authenticated proteins (8d), host-family
# counts (8g) and the authentication crosswalk (8h).
#
# Outputs: output/04-viruses/
#
# Run from analysis/: Rscript scripts/04--viruses.R [--data-dir PATH] [--out PATH]
suppressPackageStartupMessages(library(dplyr))
for (file in list.files("libs", "\\.R$", full.names = TRUE)) source(file)
run <- script_run()

samples <- stage_samples(run$inputs)
damage <- stage_community(run$inputs, samples)$damage_assignments$data
write_build(stage_viruses(run$inputs, samples, damage), run$inputs, file.path(run$out, "04-viruses"))
