# 06a - Damaged prokaryote abundance and read table for all cores.
#
# Applies the taxonomic-profiling mapping filters and damage gate to every library of
# the cores in libs/figures/cores.R. Stops unless the South of Cyprus rows reproduce
# data/function/cazy-reference-20261105/filtered_refs_abundance.tsv.
#
# Outputs (results/):
#   damaged_samples.tsv      per-sample settings, age, TOC, Mo/Al, porewater HS
#   damaged_abundance.tsv.gz label, reference, is_dmg, abundance, total_abundance
#                            (same layout as filtered_refs_abundance.tsv)
#   damaged_read_table.tsv   reads and references per sample and blank, with
#                            the damage floor grid
#   damaged_abundance_provenance.tsv  input sha256, damage gate, R version
# Also writes config/sample_design.tsv (libs/figures/cores.R get_sample_design()), the
# reviewed library table that selects the samples and blanks used here.
#
# Run from analysis/: Rscript scripts/06a--damaged-abundance.R

library(tidyverse)

source("libs/figures/get-metadata.R")
source("libs/figures/cdata.R")
source("libs/figures/cores.R")

label_id <- function(x) str_extract(x, "MED-\\d+-(\\d+|NC\\d+|NL\\d+)")
inputs <- c(
    taxonomy = "./results/taxonomy_clean_noeuk.tsv.gz",
    mapping = "./data/taxonomy/lca/mapping-summary.tsv.gz",
    damage = "./results/damage_subspecies_lite.tsv.gz",
    reads_initial = "./data/sequencing/stats-initial.tsv.gz",
    reads_derep = "./data/sequencing/stats-derep.tsv.gz",
    samples = "./data/metadata/samples.xlsx",
    removed = "./results/samples_to_remove.tsv.gz",
    reference_abundance = "./data/function/cazy-reference-20261105/filtered_refs_abundance.tsv",
    design = "./config/sample_design.tsv"
)

design <- get_sample_design(file = inputs[["design"]])
samples <- design |>
    filter(used) |>
    select(label, sample, core, basin, damage_gate, geographic_location, age_ka, toc, mo_al, hs, sapropel, setting,
        water_column, event, young) |>
    arrange(match(core, core_basins$core), age_ka)

# Mapping filters and damage gate of the taxonomic profiling ----------------------------

tax_data <- read_tsv(inputs[["taxonomy"]]) |>
    filter(rank == "subspecies") |>
    rename(nreads = n_reads)

mapping <- read_tsv(inputs[["mapping"]]) |>
    mutate(label = label_id(label))

tax_data_stats <- mapping |>
    filter(norm_entropy > 0.6, breadth > 0.01, breadth_exp_ratio >= 0.75) |>
    mutate(name = paste0("S__", reference)) |>
    mutate(abundance = ifelse(tax_abund_tad == 0, tax_abund_read, tax_abund_tad))

tax_data <- tax_data |>
    select(-nreads, -abundance) |>
    inner_join(tax_data_stats)

dmg_lca <- read_tsv(inputs[["damage"]]) |>
    rename(taxid = tax_name) |>
    mutate(damage = ifelse(fit == "bad", 0, A_b))

gate <- dmg_lca |>
    filter(label == damage_reference_label, fit == "good") |>
    pull(A_b) |>
    quantile(0.75, names = FALSE)

# Per-core gate from libs/figures/cores.R; NA means the global damage gate.
samples <- mutate(samples, damage_gate = coalesce(damage_gate, gate))

tax_data_dmg <- tax_data |>
    inner_join(dmg_lca) |>
    ungroup() |>
    inner_join(select(samples, label, sample, damage_gate), by = "label") |>
    mutate(is_dmg = ifelse(damage > damage_gate, "Damaged", "Non-damaged")) |>
    mutate(is_dmg = ifelse(fit == "bad", "Non-damaged", is_dmg)) |>
    mutate(tax_path = gsub("root;", "", tax_path)) |>
    separate(
        col = tax_path, sep = ";",
        into = c("domain", "lineage", "kingdom", "phylum", "class", "order", "family", "genus", "species", "subspecies")
    )

prokaryotes <- filter(tax_data_dmg, domain %in% c("d__Archaea", "d__Bacteria"))

# Species-level abundance table (without the sapropel filter) --------

abundance <- prokaryotes |>
    summarise(abundance = sum(abundance), .by = c(sample, reference, is_dmg)) |>
    mutate(total_abundance = sum(abundance), .by = sample) |>
    mutate(abundance = abundance / total_abundance) |>
    rename(label = sample) |>
    arrange(label, reference, is_dmg)

archived <- read_tsv(inputs[["reference_abundance"]])
ours <- filter(abundance, label %in% archived$label)
check <- full_join(archived, ours, by = c("label", "reference", "is_dmg"), suffix = c("_ref", "_new"))
mismatch <- check |>
    filter(is.na(abundance_ref) | is.na(abundance_new) |
        abs(abundance_ref - abundance_new) > 1e-12 | total_abundance_ref != total_abundance_new)
if (nrow(mismatch) > 0 || n_distinct(ours$label) != n_distinct(archived$label)) {
    print(mismatch)
    stop("South of Cyprus abundance does not reproduce filtered_refs_abundance.tsv: ", nrow(mismatch), " rows differ")
}
message("Reproduction check passed: ", nrow(archived), " rows, ", n_distinct(archived$label), " samples")

# Read table ---------------------------------------------------------------------

reads <- function(path, column) {
    read_tsv(path) |>
        transmute(label = label_id(label), "{column}" := num_seqs)
}
damaged_at <- function(d, floor, name) {
    d |>
        filter(fit == "good", damage > floor) |>
        summarise("refs_{name}" := n(), "reads_{name}" := sum(n_reads), .by = label)
}
blanks <- design |>
    filter(role == "negative control") |>
    transmute(label, sample = NA_character_, setting = "blank")

floors <- c(global = gate, setNames(damage_floor_grid, paste0("floor_", damage_floor_grid)))
read_table <- bind_rows(select(samples, label, sample, core, basin, damage_gate, setting, water_column, event, age_ka, young, toc, mo_al, hs), blanks) |>
    left_join(reads(inputs[["reads_initial"]], "reads_total"), by = "label") |>
    left_join(reads(inputs[["reads_derep"]], "reads_derep"), by = "label") |>
    left_join(summarise(mapping, reads_mapped = sum(n_reads), .by = label), by = "label") |>
    left_join(summarise(tax_data_stats, reads_filtered = sum(n_reads), .by = label), by = "label") |>
    left_join(summarise(prokaryotes, refs_prokaryote = n(), reads_prokaryote = sum(n_reads), .by = label), by = "label") |>
    left_join(summarise(dmg_lca, fits_good = sum(fit == "good"), a_b_q3_good = quantile(A_b[fit == "good"], 0.75, names = FALSE), .by = label),
        by = "label") |>
    left_join(
        tax_data_dmg |>
            filter(domain != "d__Viruses") |>
            summarise(abundance_nonviral = sum(abundance), .by = label),
        by = "label"
    ) |>
    left_join(
        prokaryotes |>
            filter(is_dmg == "Damaged") |>
            summarise(refs_gate = n(), reads_gate = sum(n_reads), abundance_damaged = sum(abundance), .by = label),
        by = "label"
    )
for (f in names(floors)) read_table <- left_join(read_table, damaged_at(prokaryotes, floors[[f]], f), by = "label")
read_table <- read_table |>
    mutate(
        across(c(starts_with("refs_"), starts_with("reads_prokaryote"), matches("^reads_(gate|global|floor)")),
            \(x) if_else(setting == "blank", x, replace_na(x, 0))),
        pass_min_counts = abundance_nonviral >= 10000
    )

# Outputs -------------------------------------------------------------------------

write_tsv(samples, "./results/damaged_samples.tsv", na = "")
write_tsv(abundance, "./results/damaged_abundance.tsv.gz")
write_tsv(read_table, "./results/damaged_read_table.tsv", na = "")
hashes <- system2("sha256sum", unname(inputs), stdout = TRUE)
tibble(
    item = c(names(inputs), "damage_gate_global", paste0("damage_gate_", core_basins$core), "damage_floor_grid", "R"),
    value = c(sub(" .*", "", hashes), format(gate, digits = 10), format(coalesce(core_basins$damage_gate, gate), digits = 10),
        paste(damage_floor_grid, collapse = ","), R.version.string),
    path = c(unname(inputs), damage_reference_label, core_basins$basin, "", "")
) |>
    write_tsv("./results/damaged_abundance_provenance.tsv")
message("Damage gate (Q3 of A_b in ", damage_reference_label, "): ", format(gate, digits = 6))
