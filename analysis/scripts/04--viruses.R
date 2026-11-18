# 04 - Viruses: viral references and iPHoP hosts (Supplementary Tables 8a, 8e,
# 8f, 8i), DART authentication (8c), authenticated proteins (8d), host-family
# counts (8g), the authentication crosswalk (8h) and Fig. 5a, b and d.
#
# Outputs: output/04-viruses/, figures/
#
# Run from analysis/: Rscript scripts/04--viruses.R [--data-dir PATH] [--out PATH]
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(patchwork)})
for (file in list.files("libs", "\\.R$", full.names = TRUE)) source(file)
for (file in c("font.R", "fig1.R", "fig5.R")) source(file.path("libs/figures", file))
run <- script_run()

samples <- stage_samples(run$inputs)
damage <- stage_community(run$inputs, samples)$damage_assignments$data
tables <- stage_viruses(run$inputs, samples, damage)
write_build(tables, run$inputs, file.path(run$out, "04-viruses"))

key <- fig1_samples(samples)
tree <- community_clustering(damage, key)
temperate <- temperate_references(
  read_filled(input_path("viral_reference_pfam_hits", run$inputs), reference_pfam_columns)
)
references <- fig5_references(
  tables$viral_references$data, tables$viral_hosts$data, read_imgvr(run$inputs), temperate, key
)
draw_fig5a(references, key, tree, "figures/fig5a_viral_references")
draw_fig5b(references, key, tree, "figures/fig5b_viral_hosts")

# Panel d shows the genes authenticated in all samples; Supplementary Table 8d
# keeps those of the sapropel samples.
paper_key <- filter(samples$sample_key, !label %in% samples$removed)
dart <- dart_samples(read_input("dart_sample_hashes", run$inputs), paper_key)
hosts <- select_hosts(top_score_hosts(read_iphop(read_input("iphop_hosts", run$inputs))))
proteins <- read_dart_proteins(run$inputs, dart, hosts, events = event_levels)
draw_fig5d(proteins, read_input("pfam_go_categories", run$inputs), key, tree,
           "figures/fig5d_viral_gene_functions")
