# 06d - Fig. 2: taxonomic turnover and functional recurrence across the GeoB15103
# sapropels (S1, S3, S5 two libraries each; S6 one), with the distances it
# needs that no earlier script writes.
#
# Computed here on the script 06b draws (damaged counts rarefied to the S6 depth, the
# first 20 draws, seed + d, so the draws equal those of script 06b):
#   - event-pair Bray-Curtis of the composition at each GTDB rank (reference,
#     species to domain; unclassified references stay their own unit);
#   - library-pair Bray-Curtis for every profile (within-event pairs give the
#     replicate floor): each rank, the module profile (species unit, carrier
#     fraction, all modules, as the script 06b omnibus) and the module profile of all,
#     bacterial and archaeal carrier counts, renormalised (as the script 06b domain
#     split).
# Figure (180 mm, three panels):
#   a  event-pair Bray-Curtis by rank and for modules (genome-inferred, script 06b;
#      read-level DART: composition of damaged DART reads with a KO at each
#      rank, computed here, species and genus equal to script 06c; modules from script 06c),
#      with replicate floors;
#   b  scripts 06b and 06c rank-stratified trait-label nulls (species unit, five abundance
#      levels, all modules; read-level: damaged reads, modules): observed gap vs
#      null mean and 95% interval;
#   c  module Bray-Curtis per event pair for all, bacterial and archaeal
#      carrier counts (script 06b domain split), with each subset's replicate floor.
#
# Outputs:
#   results/rank_pairs.tsv         per rank: event-pair Bray-Curtis
#   results/replicate_floors.tsv   per profile and library pair: Bray-Curtis, within/between
#   results/dart_rank_pairs.tsv    read-level (damaged DART reads with a KO) event-pair
#                                      Bray-Curtis per rank; module row = script 06c species bc_function
#                                      (mean only), units = modules
#   results/fig2_provenance.tsv         input sha256
#   figures/fig2_turnover_function.pdf, .png
#
# Run from analysis/: Rscript scripts/06d--fig2-turnover-function.R

suppressMessages({library(tidyverse); library(patchwork)})
source("libs/figures/rarefy.R")

inputs <- c(
    design = "./config/sample_design.tsv",
    abundance = "./results/damaged_abundance.tsv.gz",
    taxonomy = "./results/taxonomy_clean_noeuk.tsv.gz",
    kegg_gtdb = "./data/taxonomy/kegg/modules-gtdb207-rep.tsv.gz",
    kegg_other = "./data/taxonomy/kegg/modules-non-gtdb207-rep.tsv.gz",
    event_pairs = "./results/event_pairs.tsv",
    rank_nulls = "./results/rank_nulls.tsv",
    domain_pairs = "./results/domain_pairs.tsv",
    dart_nulls = "./results/dart_read_nulls.tsv",
    dart = "./data/function/dart-read-ref-ko-20261108/dart_ref_ko_counts.tsv.gz"
)
seed <- 20261108L
n_draws <- 20L

libraries <- read_tsv(inputs[["design"]], show_col_types = FALSE) |>
    filter(used, core == "GeoB15103", role == "event") |>
    select(label, sample, event)
stopifnot(nrow(libraries) == 7)
damaged <- read_tsv(inputs[["abundance"]], show_col_types = FALSE) |> filter(abundance > 0, is_dmg == "Damaged")
refs <- sort(unique(damaged$reference))
counts_long <- damaged |>
    filter(label %in% libraries$sample) |>
    summarise(n = round(sum(abundance * total_abundance)), .by = c(reference, label))
counts <- matrix(0L, length(refs), nrow(libraries), dimnames = list(refs, libraries$sample))
counts[cbind(match(counts_long$reference, refs), match(counts_long$label, libraries$sample))] <- as.integer(counts_long$n)
target_depth <- min(colSums(counts))
total <- rowSums(counts)

path_of <- read_tsv(inputs[["taxonomy"]], show_col_types = FALSE) |>
    filter(rank == "subspecies") |>
    transmute(reference = sub("^S__", "", name), tax_path) |>
    distinct(reference, .keep_all = TRUE) |>
    (\(t) t$tax_path[match(refs, t$reference)])()
rank_of <- \(p) {
    v <- str_extract(path_of, paste0(p, "__[^;]*"))
    bad <- is.na(v) | v == paste0(p, "__")
    v[bad] <- paste0("unclassified:", refs[bad])
    v
}
ranks <- c(reference = NA, species = "s", genus = "g", family = "f", order = "o", class = "c", phylum = "p", domain = "d")
groupings <- imap(ranks, \(p, nm) if (is.na(p)) refs else rank_of(p))
species_of <- groupings$species
domain_of <- groupings$domain

kegg <- map(inputs[c("kegg_gtdb", "kegg_other")], \(f) {
    read_tsv(f, col_select = c(module, genome_name, pathwise_module_is_complete), col_types = cols(.default = "c")) |>
        filter(genome_name %in% refs)
}) |>
    list_rbind()
complete <- kegg |>
    filter(toupper(pathwise_module_is_complete) == "TRUE", genome_name %in% refs[total > 0]) |>
    distinct(module, genome_name)
module_carriers <- split(match(complete$genome_name, refs), complete$module)
domain_subsets <- list(all = rep(TRUE, length(refs)), bacteria = domain_of == "d__Bacteria", archaea = domain_of == "d__Archaea")

event_factor <- factor(libraries$event, unique(libraries$event))
event_pairs <- combn(nlevels(event_factor), 2, simplify = FALSE)
pair_names <- map_chr(event_pairs, \(e) paste(levels(event_factor)[e], collapse = "-"))
event_mean <- \(m) t(rowsum(t(m) * 1, event_factor, reorder = FALSE) / as.vector(table(event_factor)))
bc <- \(a, b) sum(abs(a - b)) / sum(a + b)
pair_bc <- \(m) map_dbl(event_pairs, \(e) bc(m[, e[1]], m[, e[2]]))
lib_pairs <- combn(nrow(libraries), 2, simplify = FALSE)
lib_bc <- \(m) map_dbl(lib_pairs, \(e) bc(m[, e[1]], m[, e[2]]))
species_total <- rowsum(total, species_of, reorder = FALSE)[, 1]
module_fraction <- \(y) {
    ys <- rowsum(y, species_of, reorder = FALSE)
    t(sapply(module_carriers, \(r) {
        w <- rowsum(total[r], species_of[r], reorder = FALSE)[, 1]
        colSums(ys[names(w), , drop = FALSE] * (w / species_total[names(w)]))
    }))
}
renorm <- \(m) sweep(m, 2, colSums(m), "/")

draws <- map(seq_len(n_draws), \(d) {
    set.seed(seed + d)
    y <- apply(counts, 2, rarefy_col, target_depth)
    rank_profiles <- map(groupings, \(g) rowsum(y, g, reorder = FALSE))
    domain_profiles <- map(domain_subsets, \(keep) {
        yk <- y * keep
        renorm(t(vapply(module_carriers, \(r) colSums(yk[r, , drop = FALSE]), numeric(ncol(y)))))
    }) |>
        set_names(paste0("module_", names(domain_subsets)))
    list(rank_pairs = map(rank_profiles, \(m) pair_bc(event_mean(m))),
        lib = map(c(rank_profiles, list(module = module_fraction(y)), domain_profiles), lib_bc))
})

rank_pairs <- imap(groupings, \(g, nm) {
    m <- sapply(draws, \(d) d$rank_pairs[[nm]])
    tibble(rank = nm, units = n_distinct(g[total > 0]), bc_mean = mean(m), !!!set_names(as.list(rowMeans(m)), pair_names))
}) |>
    list_rbind()
floors <- imap(draws[[1]]$lib, \(x, nm) {
    tibble(profile = nm, a = map_chr(lib_pairs, \(e) libraries$sample[e[1]]), b = map_chr(lib_pairs, \(e) libraries$sample[e[2]]),
        event_a = map_chr(lib_pairs, \(e) libraries$event[e[1]]), event_b = map_chr(lib_pairs, \(e) libraries$event[e[2]]),
        bc = rowMeans(sapply(draws, \(d) d$lib[[nm]])))
}) |>
    list_rbind() |>
    mutate(type = if_else(event_a == event_b, "within", "between"))
write_tsv(rank_pairs, "./results/rank_pairs.tsv")
write_tsv(floors, "./results/replicate_floors.tsv")
tibble(input = names(inputs), path = unname(inputs),
    sha256 = sub(" .*", "", system2("sha256sum", unname(inputs), stdout = TRUE))) |>
    write_tsv("./results/fig2_provenance.tsv")

# Figure ------------------------------------------------------------------------------

ink <- "#1F2328"; muted <- "#8A8F98"; accent <- "#2a78d6"
rank_label <- c(species = "Species", genus = "Genus", family = "Family", order = "Order", class = "Class",
    phylum = "Phylum", domain = "Domain", module = "Modules")
levels_a <- unname(rank_label)
pairs <- bind_rows(
    rank_pairs |> filter(rank != "reference") |> select(rank, all_of(pair_names)) |>
        pivot_longer(-rank, names_to = "pair", values_to = "bc"),
    read_tsv(inputs[["event_pairs"]], show_col_types = FALSE) |>
        transmute(rank = "module", pair, bc = bc_module_species_carrier_fraction)) |>
    mutate(x = factor(rank_label[rank], levels_a))
means <- summarise(pairs, bc = mean(bc), .by = x)
floor_means <- floors |> filter(type == "within") |> summarise(bc = mean(bc), .by = profile)
floor_a <- floor_means |> filter(profile %in% names(rank_label)) |> mutate(x = factor(rank_label[profile], levels_a))
f18 <- read_tsv(inputs[["dart_nulls"]], show_col_types = FALSE) |>
    filter(read_set == "damaged", rank == "none", abund == "bin5", level == "module")
# Read-level composition at every rank: damaged DART reads with a KO, references as in script 06c.
dart_refs <- intersect(damaged$reference[damaged$label %in% libraries$sample], refs[!is.na(path_of)])
dart_counts <- read_tsv(inputs[["dart"]], show_col_types = FALSE) |>
    filter(is_damaged == 1, label %in% libraries$label, reference %in% dart_refs) |>
    summarise(n = sum(n), .by = c(reference, label))
dart_lib <- factor(match(dart_counts$label, libraries$label), seq_len(nrow(libraries)))
dart_pairs <- imap(groupings[names(rank_label)[1:7]], \(g, nm) {
    a <- tapply(dart_counts$n, list(g[match(dart_counts$reference, refs)], dart_lib), sum, default = 0)
    bc <- pair_bc(event_mean(renorm(a)))
    tibble(rank = nm, units = nrow(a), bc_mean = mean(bc), !!!set_names(as.list(bc), pair_names))
}) |>
    list_rbind() |>
    bind_rows(f18 |> filter(unit == "species") |> transmute(rank = "module", units = features, bc_mean = bc_function))
write_tsv(dart_pairs, "./results/dart_rank_pairs.tsv", na = "")
dart_bc <- set_names(dart_pairs$bc_mean, dart_pairs$rank)[names(rank_label)[1:7]]
stopifnot(isTRUE(all.equal(unname(dart_bc[c("species", "genus")]), f18$bc_unit[match(c("species", "genus"), f18$unit)])))
dart <- bind_rows(
    tibble(x = factor(rank_label[names(dart_bc)], levels_a), bc = dart_bc),
    f18 |> filter(unit == "species") |> transmute(x = factor("Modules", levels_a), bc = bc_function))

pt <- 1 / .pt
# Helvetica, else the first installed metric-compatible substitute.
fam <- intersect(c("Helvetica", "Arial", "Nimbus Sans", "Liberation Sans"), systemfonts::system_fonts()$family)[1]
stopifnot(!is.na(fam))
src_cols <- c(`Genome-inferred` = ink, `Read-level` = accent)
theme_nat <- theme_classic(base_size = 6.5, base_family = fam) +
    theme(axis.line = element_line(linewidth = 0.5 * pt, colour = ink), axis.ticks = element_line(linewidth = 0.5 * pt, colour = ink),
        axis.ticks.length = unit(1.5, "pt"), axis.text = element_text(size = 5, colour = ink),
        axis.title = element_text(size = 6.5, colour = ink), plot.tag = element_text(size = 8, face = "bold", family = fam),
        plot.tag.position = c(0, 1), legend.text = element_text(size = 5.5, colour = ink), legend.title = element_blank(),
        legend.key.size = unit(7, "pt"), legend.background = element_blank(), legend.margin = margin(0, 0, 0, 0),
        plot.margin = margin(6, 4, 2, 4))

xpos <- \(x) c(1:7, 8.6)[as.numeric(x)]
marks <- bind_rows(mutate(means, source = "Genome-inferred", nudge = 0), mutate(dart, source = "Read-level", nudge = 0.25)) |>
    mutate(source = factor(source, names(src_cols)), xn = xpos(x) + nudge)
pa <- ggplot(pairs, aes(xpos(x), bc)) +
    annotate("rect", xmin = 8.05, xmax = 9.2, ymin = -Inf, ymax = Inf, fill = "grey95") +
    geom_segment(data = floor_a, aes(x = xpos(x) - 0.32, xend = xpos(x) + 0.32, y = bc, yend = bc),
        colour = muted, linewidth = 0.75 * pt, linetype = "22") +
    geom_point(colour = "grey72", size = 0.7, position = position_jitter(width = 0.07, seed = 1)) +
    geom_line(data = filter(marks, x != "Modules"), aes(xn, bc, colour = source, group = source), linewidth = 0.75 * pt) +
    geom_point(data = marks, aes(xn, bc, colour = source, shape = source), size = 1.7, stroke = 0.6, fill = "white") +
    annotate("text", x = 4.5, y = 0.135, label = "Replicate floor", colour = muted, size = 5.5 * pt, family = fam, hjust = 0) +
    scale_colour_manual(values = src_cols) +
    scale_shape_manual(values = c(16, 21)) +
    scale_x_continuous(breaks = c(1:7, 8.6), labels = c(levels_a[1:7], "Modules"), expand = expansion(add = c(0.5, 0.1))) +
    scale_y_continuous(limits = c(0, 0.85), breaks = seq(0, 0.8, 0.2), expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = "Bray–Curtis dissimilarity", tag = "a") +
    theme_nat + theme(legend.position = c(0.6, 1), legend.justification = c(0.5, 1),
        axis.text.x = element_text(size = 5, margin = margin(t = 2)))

levels_b <- c("genus", "family", "order", "class", "phylum", "domain", "none")
lab_b <- c(none = "None", domain = "Domain", phylum = "Phylum", class = "Class", order = "Order", family = "Family", genus = "Genus")
nulls <- bind_rows(
    read_tsv(inputs[["rank_nulls"]], show_col_types = FALSE) |>
        filter(unit == "species", abund == "bin5", band == "all") |>
        transmute(source = "Genome-inferred", rank, gap, null_gap_mean, null_gap_lo, null_gap_hi, p_lower),
    read_tsv(inputs[["dart_nulls"]], show_col_types = FALSE) |>
        filter(read_set == "damaged", unit == "species", level == "module", abund == "bin5") |>
        transmute(source = "Read-level", rank, gap, null_gap_mean, null_gap_lo, null_gap_hi, p_lower)) |>
    filter(rank %in% levels_b) |>
    mutate(rank = factor(rank, levels_b), source = factor(source, names(src_cols)))
obs <- distinct(nulls, source, gap)
dodge <- position_dodge(width = 0.45)
pb <- ggplot(nulls, aes(rank, null_gap_mean, colour = source, shape = source)) +
    geom_hline(data = obs, aes(yintercept = gap, colour = source, linetype = source), linewidth = 0.75 * pt) +
    geom_linerange(aes(ymin = null_gap_lo, ymax = null_gap_hi), position = dodge, linewidth = 1.1 * pt) +
    geom_point(position = dodge, size = 1.5, stroke = 0.6, fill = "white") +
    annotate("segment", x = 0.8, xend = 1.4, y = 0.511, yend = 0.511, colour = ink, linewidth = 0.75 * pt) +
    annotate("text", x = 1.55, y = 0.511, label = "Observed", hjust = 0, colour = ink, size = 5.5 * pt, family = fam) +
    annotate("segment", x = 1.1, xend = 1.1, y = 0.4985, yend = 0.5065, colour = ink, linewidth = 1.1 * pt) +
    annotate("point", x = 1.1, y = 0.5025, colour = ink, size = 1.5) +
    annotate("text", x = 1.55, y = 0.5025, label = "Permuted: mean, 95% interval", hjust = 0, colour = ink,
        size = 5.5 * pt, family = fam) +
    scale_colour_manual(values = src_cols) +
    scale_shape_manual(values = c(16, 21)) +
    scale_linetype_manual(values = c("solid", "22")) +
    scale_x_discrete(labels = lab_b) +
    scale_y_continuous(breaks = seq(0.42, 0.50, 0.02), labels = scales::label_number(accuracy = 0.01)) +
    labs(x = "Permuted within", y = "Species − module dissimilarity", tag = "b") +
    theme_nat + theme(legend.position = "none", axis.text.x = element_text(size = 5, margin = margin(t = 2)))

domain_cols <- c(All = ink, Bacteria = "#1baf7a", Archaea = "#eb6834")
domains <- read_tsv(inputs[["domain_pairs"]], show_col_types = FALSE) |>
    filter(profile == "module") |>
    pivot_longer(`S1-S3`:`S5-S6`, names_to = "pair", values_to = "bc") |>
    mutate(subset = factor(str_to_title(subset), names(domain_cols)))
pair_order <- domains |> filter(subset == "All") |> arrange(bc) |> pull(pair)
domains <- mutate(domains, pair = factor(sub("-", "–", pair), sub("-", "–", pair_order)))
floor_c <- floor_means |> filter(str_starts(profile, "module_")) |>
    mutate(subset = factor(str_to_title(sub("module_", "", profile)), names(domain_cols)))
pc <- ggplot(domains, aes(pair, bc, colour = subset, shape = subset)) +
    geom_hline(data = floor_c, aes(yintercept = bc, colour = subset), linewidth = 0.75 * pt, linetype = "22",
        show.legend = FALSE) +
    geom_line(aes(group = pair), colour = "grey85", linewidth = 0.75 * pt) +
    geom_point(size = 1.6, stroke = 0.5) +
    scale_colour_manual(values = domain_cols) +
    scale_shape_manual(values = c(All = 16, Bacteria = 15, Archaea = 17)) +
    scale_y_continuous(limits = c(0, 0.5), breaks = seq(0, 0.5, 0.1), expand = expansion(mult = c(0, 0.02))) +
    labs(x = "Event pair", y = "Module dissimilarity", tag = "c") +
    theme_nat + theme(legend.position = c(0.02, 1), legend.justification = c(0, 1),
        axis.text.x = element_text(size = 5, margin = margin(t = 2)))

p <- pa + pb + pc + plot_layout(widths = c(1.3, 1, 0.85))
mm <- 1 / 25.4
dir.create("figures", showWarnings = FALSE)
ggsave("./figures/fig2_turnover_function.pdf", p, width = 180 * mm, height = 62 * mm, device = cairo_pdf)
ggsave("./figures/fig2_turnover_function.png", p, width = 180 * mm, height = 62 * mm, dpi = 600)
print(as.data.frame(mutate(floor_means, bc = round(bc, 3))))
