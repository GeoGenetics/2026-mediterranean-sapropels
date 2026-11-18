# 05 - Carbon metabolism: SAP predictions of reference genomes (Supplementary
# Table 9), damaged-read CAZy support (Supplementary Table 10a) and
# abundance-weighted CAZy copies of reference genomes (Supplementary Table 10b).
#
# Outputs: output/05-carbon-metabolism/
#
# Run from analysis/: Rscript scripts/05--carbon-metabolism.R [--data-dir PATH] [--out PATH]
suppressPackageStartupMessages(library(dplyr))
for (file in list.files("libs", "\\.R$", full.names = TRUE)) source(file)
run <- script_run()

samples <- stage_samples(run$inputs)
community <- stage_community(run$inputs, samples)
write_build(stage_function(run$inputs, samples, community), run$inputs, file.path(run$out, "05-carbon-metabolism"))
