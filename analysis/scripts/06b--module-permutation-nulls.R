# 06b - Full KEGG module repertoire of the seven GeoB15103 sapropel libraries
# (four events: S1, S3, S5 two libraries each; S6 one), on the script 06a damaged
# counts rarefied to the S6 depth (the first 20 of its draws, seed + d).
#
# Carriers: references with damaged counts in the seven libraries whose module
# is complete (pathwise_module_is_complete, the "module complete" rule of the
# core set). Counts are summed per unit (genus, the main unit; species, the
# zoom) and averaged within each event; the four events are the units.
#
# 1. Omnibus (after Louca et al. 2016): mean over the six event pairs of
#    Bray-Curtis(unit profile) - Bray-Curtis(module profile), absolute counts.
#    Null: 1000 joint trait-label permutations (the module vector of each unit
#    moves to another unit of the same abundance bin: zero, then deciles of
#    non-zero unit totals with the top decile split at 92/94/96/98%; fixed
#    permutations and seeds). Memberships: carrier_fraction (main; each unit
#    weighted by the share of its damaged counts in carrier references, weights
#    moving with the labels) and whole_unit (sensitivity; any carrier makes the
#    unit a carrier). carrier_exact is the observed Bray-Curtis on carrier
#    references only, as the figures sum them; it has no null.
#    Module bands by carrier share of the damaged counts over the seven
#    libraries: all, < 0.5, 0.10-0.90, 0.05-0.95 (near-universal modules make
#    the module profile track total counts). p_upper = (1 + #null >= obs) / 1001;
#    p_lower the same for <= (modules track taxa more than random labels).
#    Three nulls: bin (labels move within abundance bins), class_bin (labels
#    move only among units of the same GTDB class and abundance bin, so
#    shared ancestry is kept in the null and a remaining
#    gap reflects redundancy beyond it) and class_bin5 (same, with five
#    abundance levels: zero, then quintiles of non-zero unit totals, so more
#    units share a stratum). Units alone in their stratum keep their labels;
#    units_permutable, counts_permutable and expected_count_share_moved (sum of
#    count shares times 1 - 1/stratum size) give how much each null shuffles.
# 2. Per module (genus unit, descriptive, nominal p from the same permutations):
#    event recurrence (sum over events of the share of the event's libraries in
#    which a carrier genus passes the figure-rule floor, 0-4; whole_unit)
#    [upper tail] and share CV across the four event means [lower tail].
# 3. Event pairs: Bray-Curtis of genus, species, module and guild (carrier
#    references, config/function_sets.tsv guilds) profiles against the SST
#    difference (event mean of the GeoB15103 alkenone SST per library; Site 967
#    SST as sensitivity) and the age difference. Pearson r over the six pairs,
#    descriptive only: S6 is both the coldest and the oldest event.
# 4. Rank-stratified nulls: as the omnibus (carrier_fraction), with labels
#    moving only among units of the same GTDB rank (genus to domain, or none)
#    and abundance stratum (bin: the 13 bins; bin5: the five levels). The
#    shallowest rank whose null no longer reproduces the gap (p_lower < 0.05)
#    bounds the phylogenetic depth of module conservation.
# 5. Domain split: module and species event-pair Bray-Curtis on carrier counts
#    of all, bacterial and archaeal references, each profile renormalised to
#    one, to ask whether a functional shift is carried by one domain.
#
# Outputs (results/):
#   module_omnibus.tsv        per null, unit, membership and band: gap vs permutations
#   module_stability.tsv      per module, metric and membership: observed,
#                              permutation mean, nominal p (descriptive)
#   event_pairs.tsv           per event pair: distances and covariates
#   sst_mantel.tsv            per distance and covariate: r (descriptive)
#   rank_nulls.tsv            per unit, stratifying rank, abundance strata and band:
#                              gap vs permutations, share of counts moved
#   domain_pairs.tsv          per domain subset and profile: event-pair Bray-Curtis
#   module_nulls_provenance.tsv  input sha256, seeds, draws, permutations
#
# Run from analysis/: Rscript scripts/06b--module-permutation-nulls.R

library(tidyverse)
source("libs/figures/rarefy.R")

inputs <- c(
    design = "./config/sample_design.tsv",
    function_sets = "./config/function_sets.tsv",
    abundance = "./results/damaged_abundance.tsv.gz",
    taxonomy = "./results/taxonomy_clean_noeuk.tsv.gz",
    kegg_gtdb = "./data/taxonomy/kegg/modules-gtdb207-rep.tsv.gz",
    kegg_other = "./data/taxonomy/kegg/modules-non-gtdb207-rep.tsv.gz",
    sst = "./curated/geochemistry.tsv"
)
seed <- 20261108L
n_draws <- 20L
n_perm <- 1000L

design <- read_tsv(inputs[["design"]]) |> filter(used, core == "GeoB15103")
libraries <- design |>
    filter(role == "event") |>
    select(label, sample, event, age_ka)
stopifnot(nrow(libraries) == 7, setequal(libraries$event, c("S1", "S3", "S5", "S6")))

# Damaged counts and figure-rule floor --------------------------------------

abundance <- read_tsv(inputs[["abundance"]]) |> filter(abundance > 0)
damaged <- filter(abundance, is_dmg == "Damaged")
refs <- sort(unique(damaged$reference))
counts_long <- damaged |>
    filter(label %in% libraries$sample) |>
    summarise(n = round(sum(abundance * total_abundance)), .by = c(reference, label))
counts <- matrix(0L, length(refs), nrow(libraries), dimnames = list(refs, libraries$sample))
counts[cbind(match(counts_long$reference, refs), match(counts_long$label, libraries$sample))] <- as.integer(counts_long$n)
target_depth <- min(colSums(counts))
damaged_fraction <- abundance |>
    filter(label %in% libraries$sample) |>
    summarise(f = sum(abundance[is_dmg == "Damaged"]) / sum(abundance), .by = label)
fig_floor <- unname(5e-5 * target_depth / set_names(damaged_fraction$f, damaged_fraction$label)[libraries$sample])
stopifnot(!anyNA(fig_floor))

lineage <- read_tsv(inputs[["taxonomy"]]) |>
    filter(rank == "subspecies") |>
    transmute(reference = sub("^S__", "", name), class = str_extract(tax_path, "c__[^;]*"),
        genus = str_extract(tax_path, "g__[^;]*"), species = str_extract(tax_path, "s__[^;]*")) |>
    distinct(reference, .keep_all = TRUE)
genus_of <- lineage$genus[match(refs, lineage$reference)]
genus_of[is.na(genus_of) | genus_of == "g__"] <- paste0("unclassified:", refs[is.na(genus_of) | genus_of == "g__"])
species_of <- lineage$species[match(refs, lineage$reference)]
stopifnot(!anyNA(species_of))
class_of <- lineage$class[match(refs, lineage$reference)]
class_of[is.na(class_of) | class_of == "c__"] <- "c__unclassified"

total <- rowSums(counts)
bin_probs <- c(seq(0.1, 0.9, 0.1), 0.92, 0.94, 0.96, 0.98)
abundance_binner <- \(x) {
    breaks <- quantile(x[x > 0], bin_probs, names = FALSE)
    \(v) if_else(v > 0, findInterval(v, breaks, left.open = TRUE) + 1L, 0L)
}

# Module carriers ---------------------------------------------------------------------

kegg <- map(inputs[c("kegg_gtdb", "kegg_other")], \(f) {
    read_tsv(f, col_select = c(module, genome_name, module_name, module_category, pathwise_module_completeness,
        pathwise_module_is_complete, enzyme_hits_in_module), col_types = cols(.default = "c")) |>
        filter(genome_name %in% refs)
}) |>
    list_rbind()
module_info <- distinct(kegg, module, module_name, module_category) |> distinct(module, .keep_all = TRUE)
complete <- kegg |>
    filter(toupper(pathwise_module_is_complete) == "TRUE", genome_name %in% refs[total > 0]) |>
    distinct(module, genome_name)
module_carriers <- split(match(complete$genome_name, refs), complete$module)
modules <- names(module_carriers)
carrier_share <- map_dbl(module_carriers, \(r) sum(total[r])) / sum(total)
bands <- list(all = modules, lt_0.50 = modules[carrier_share < 0.5],
    `0.10-0.90` = modules[carrier_share >= 0.1 & carrier_share <= 0.9],
    `0.05-0.95` = modules[carrier_share >= 0.05 & carrier_share <= 0.95])

guilds <- read_tsv(inputs[["function_sets"]], col_types = cols(completeness_min = "d", .default = "c")) |>
    filter(set == "guild")
guild_carriers <- pmap(list(guilds$ids, guilds$completeness_min, guilds$genes), \(m, c, g) {
    k <- kegg[kegg$module == m & as.numeric(kegg$pathwise_module_completeness) >= c, ]
    r <- match(unique(k$genome_name[is.na(g) | grepl(g, k$enzyme_hits_in_module)]), refs)
    r[total[r] > 0]
}) |>
    set_names(guilds$`function`)

# Events, units, permutations ----------------------------------------------------------

event_factor <- factor(libraries$event, unique(libraries$event))
event_size <- as.vector(table(event_factor))
event_pairs <- combn(nlevels(event_factor), 2, simplify = FALSE)
event_mean <- \(m) t(rowsum(t(m) * 1, event_factor, reorder = FALSE) / event_size)
pair_bc <- \(m) map_dbl(event_pairs, \(e) sum(abs(m[, e[1]] - m[, e[2]])) / sum(m[, e[1]] + m[, e[2]]))
row_cv <- \(m) {
    mu <- rowMeans(m)
    out <- sqrt(rowSums((m - mu)^2) / (ncol(m) - 1)) / mu
    out[mu == 0] <- NA_real_
    out
}

# Omnibus permutations per unit, over modules; fixed seeds per unit, so the
# genus and species permutations are reproducible.
module_unit <- \(unit_of, seed_offset) {
    unit_total <- rowsum(total, unit_of, reorder = FALSE)[, 1]
    levels <- names(unit_total)
    bins <- abundance_binner(unit_total)(unit_total)
    carrier_fraction <- vapply(module_carriers, \(r) {
        w <- rowsum(total[r], unit_of[r], reorder = FALSE)[, 1]
        out <- set_names(numeric(length(levels)), levels)
        out[names(w)] <- w / unit_total[names(w)]
        out
    }, numeric(length(levels)))
    permute_within <- \(strata, offset) {
        set.seed(seed + offset)
        map(seq_len(n_perm), \(j) {
            p <- seq_along(levels)
            for (b in unique(strata)) {
                i <- which(strata == b)
                p[i] <- i[sample.int(length(i))]
            }
            order(p)
        })
    }
    # A unit's class is that of its first reference (genera and species sit in
    # one GTDB class).
    stopifnot(all(tapply(class_of, unit_of, n_distinct) == 1))
    unit_class <- class_of[match(levels, unit_of)]
    # Five abundance levels: zero, then quintiles of the non-zero unit totals.
    bins5 <- if_else(unit_total > 0,
        findInterval(unit_total, quantile(unit_total[unit_total > 0], c(0.2, 0.4, 0.6, 0.8), names = FALSE), left.open = TRUE) + 1L, 0L)
    strata <- list(bin = as.character(bins), class_bin = paste(unit_class, bins), class_bin5 = paste(unit_class, bins5))
    w <- unit_total / sum(unit_total)
    # crossprod(m[p, ], x) == crossprod(m, x[order(p), ])
    list(unit_of = unit_of, levels = levels,
        memberships = list(carrier_fraction = carrier_fraction, whole_unit = (carrier_fraction > 0) * 1),
        orders = list(bin = permute_within(bins, seed_offset), class_bin = permute_within(strata$class_bin, seed_offset + 1000L),
            class_bin5 = permute_within(strata$class_bin5, seed_offset + 2000L)),
        # A unit in a stratum of k moves with probability 1 - 1/k per permutation.
        strata = imap(strata, \(s, nm) {
            k <- as.vector(table(s)[s])
            tibble(null = nm, units = length(levels), strata = n_distinct(s), units_permutable = sum(k > 1),
                counts_permutable = sum(w[k > 1]), expected_count_share_moved = sum(w * (1 - 1 / k)))
        }) |>
            list_rbind())
}
units <- list(genus = module_unit(genus_of, 80000L), species = module_unit(species_of, 90000L))
band_bc <- \(prof) map_dbl(bands, \(b) mean(pair_bc(prof[b, , drop = FALSE])))

# Draws -------------------------------------------------------------------------------

draws <- map(seq_len(n_draws), \(d) {
    set.seed(seed + d)
    y <- apply(counts, 2, rarefy_col, target_depth)
    exact_lib <- vapply(module_carriers, \(r) colSums(y[r, , drop = FALSE]), numeric(ncol(y)))
    exact <- event_mean(t(exact_lib))
    g <- rowsum(y, genus_of, reorder = FALSE)[units$genus$levels, , drop = FALSE]
    above <- sweep(g, 2, fig_floor, ">") * 1
    # Recurrence of permuted labels: rows of `above` reordered, as the profiles.
    recurrence <- \(m, o = seq_len(nrow(m))) rowSums(event_mean(crossprod(m > 0, above[o, , drop = FALSE]) > 0))
    exact_present <- vapply(module_carriers, \(r) colSums(sweep(rowsum(y[r, , drop = FALSE], genus_of[r]), 2, fig_floor, ">")) > 0, logical(ncol(y)))
    list(
        exact = list(bc_pairs = pair_bc(exact), bc = band_bc(exact), cv = row_cv(exact),
            recurrence = rowSums(event_mean(t(exact_present * 1)))),
        bc_guild_exact = pair_bc(event_mean(t(vapply(guild_carriers, \(r) colSums(y[r, , drop = FALSE]), numeric(ncol(y)))))),
        units = imap(units, \(u, un) {
            eu <- event_mean(rowsum(y, u$unit_of, reorder = FALSE)[u$levels, , drop = FALSE])
            list(bc_unit_pairs = pair_bc(eu), bc_unit = mean(pair_bc(eu)),
                memberships = imap(u$memberships, \(m, v) {
                    prof <- crossprod(m, eu)
                    perm <- map(u$orders$bin, \(o) {
                        pp <- crossprod(m, eu[o, , drop = FALSE])
                        list(bc = band_bc(pp), cv = if (un == "genus") row_cv(pp))
                    })
                    list(bc_pairs = pair_bc(prof), bc = band_bc(prof),
                        perm_bc = c(list(bin = do.call(cbind, map(perm, "bc"))),
                            map(u$orders[c("class_bin", "class_bin5")], \(os) vapply(os, \(o) band_bc(crossprod(m, eu[o, , drop = FALSE])), numeric(length(bands))))),
                        cv = if (un == "genus") row_cv(prof),
                        perm_cv = if (un == "genus") do.call(cbind, map(perm, "cv")),
                        recurrence = if (un == "genus" && v == "whole_unit") recurrence(m),
                        perm_recurrence = if (un == "genus" && v == "whole_unit")
                            vapply(u$orders$bin, \(o) recurrence(m, o), numeric(length(modules))))
                }))
        })
    )
})

# Omnibus -----------------------------------------------------------------------------

module_omnibus <- expand_grid(null = c("bin", "class_bin", "class_bin5"), unit = names(units), membership = c("carrier_fraction", "whole_unit"),
    band = names(bands)) |>
    pmap(\(null, unit, membership, band) {
        bc_unit_draws <- map_dbl(draws, \(d) d$units[[unit]]$bc_unit)
        bc_module_draws <- map_dbl(draws, \(d) d$units[[unit]]$memberships[[membership]]$bc[[band]])
        gap_draws <- bc_unit_draws - bc_module_draws
        null_gap <- rowMeans(sapply(draws, \(d) d$units[[unit]]$bc_unit - d$units[[unit]]$memberships[[membership]]$perm_bc[[null]][band, ]))
        tibble(null = null, unit = unit, membership = membership, band = band,
            role = if (membership == "carrier_fraction") "main" else "sensitivity",
            n_modules = length(bands[[band]]), n_draws = n_draws, n_permutations = n_perm,
            bc_unit = mean(bc_unit_draws), bc_module = mean(bc_module_draws),
            bc_module_carrier_exact = mean(map_dbl(draws, \(d) d$exact$bc[[band]])),
            gap = mean(gap_draws), gap_draw_sd = sd(gap_draws),
            null_gap_mean = mean(null_gap), null_gap_sd = sd(null_gap),
            null_gap_lo = quantile(null_gap, 0.025), null_gap_hi = quantile(null_gap, 0.975),
            p_upper = (1 + sum(null_gap >= mean(gap_draws) - 1e-12)) / (1 + length(null_gap)),
            p_lower = (1 + sum(null_gap <= mean(gap_draws) + 1e-12)) / (1 + length(null_gap)))
    }) |>
    list_rbind() |>
    left_join(imap(units, \(u, un) mutate(u$strata, unit = un)) |> list_rbind(), by = c("null", "unit"))

# Per module (genus, descriptive) --------------------------------------------------------

mean_over_draws <- \(f) Reduce(`+`, map(draws, f)) / n_draws
genus_draw <- \(d, v) d$units$genus$memberships[[v]]
per_module <- \(metric, membership, observed, null, tail) {
    p <- if (tail == "upper") rowMeans(null >= observed - 1e-12, na.rm = TRUE) else rowMeans(null <= observed + 1e-12, na.rm = TRUE)
    tibble(module = modules, metric = metric, membership = membership, tail = tail,
        observed = observed, null_mean = rowMeans(null, na.rm = TRUE),
        null_sets_defined = rowSums(is.finite(null)), p_nominal = if_else(is.finite(observed), p, NA_real_))
}
module_stability <- bind_rows(
    per_module("event_recurrence", "whole_unit", mean_over_draws(\(d) genus_draw(d, "whole_unit")$recurrence),
        mean_over_draws(\(d) genus_draw(d, "whole_unit")$perm_recurrence), "upper"),
    map(c("carrier_fraction", "whole_unit"), \(v) per_module("share_cv", v, mean_over_draws(\(d) genus_draw(d, v)$cv),
        mean_over_draws(\(d) genus_draw(d, v)$perm_cv), "lower")) |>
        list_rbind()
) |>
    left_join(tibble(module = modules, carrier_share = carrier_share,
        carrier_references = lengths(module_carriers), carrier_genera = colSums(units$genus$memberships$whole_unit),
        carrier_species = colSums(units$species$memberships$whole_unit),
        carrier_exact_recurrence = mean_over_draws(\(d) d$exact$recurrence),
        carrier_exact_share_cv = mean_over_draws(\(d) d$exact$cv)), by = "module") |>
    left_join(module_info, by = "module") |>
    relocate(module_name, module_category, .after = module) |>
    arrange(metric, membership, p_nominal)

# Event pairs and SST ------------------------------------------------------------------

sst <- read_tsv(inputs[["sst"]]) |>
    transmute(sample = sub(" ", "_", Sample), sst = `SST (°C)`, sst_967 = `SST Site 967 (°C)**`)
event_cov <- libraries |>
    left_join(sst, by = "sample", relationship = "one-to-one") |>
    summarise(sst = mean(sst), sst_967 = mean(sst_967, na.rm = TRUE), age_ka = mean(age_ka), .by = event)
stopifnot(identical(event_cov$event, levels(event_factor)), !anyNA(event_cov))
pair_names <- map_chr(event_pairs, \(e) paste(levels(event_factor)[e], collapse = "-"))
pair_diff <- \(x) map_dbl(event_pairs, \(e) abs(x[e[1]] - x[e[2]]))
pair_mean <- \(f) rowMeans(sapply(draws, f))
event_pairs_tbl <- tibble(
    pair = pair_names,
    d_sst = pair_diff(event_cov$sst), d_sst_967 = pair_diff(event_cov$sst_967), d_age_ka = pair_diff(event_cov$age_ka),
    bc_genus = pair_mean(\(d) d$units$genus$bc_unit_pairs),
    bc_species = pair_mean(\(d) d$units$species$bc_unit_pairs),
    bc_module_genus_carrier_fraction = pair_mean(\(d) d$units$genus$memberships$carrier_fraction$bc_pairs),
    bc_module_genus_whole_unit = pair_mean(\(d) d$units$genus$memberships$whole_unit$bc_pairs),
    bc_module_species_carrier_fraction = pair_mean(\(d) d$units$species$memberships$carrier_fraction$bc_pairs),
    bc_module_carrier_exact = pair_mean(\(d) d$exact$bc_pairs),
    bc_guild_carrier_exact = pair_mean(\(d) d$bc_guild_exact)
)
sst_mantel <- expand_grid(distance = names(event_pairs_tbl)[startsWith(names(event_pairs_tbl), "bc_")],
    covariate = c("d_sst", "d_sst_967", "d_age_ka")) |>
    mutate(r = map2_dbl(distance, covariate, \(dist, cov) cor(event_pairs_tbl[[dist]], event_pairs_tbl[[cov]])), pairs = length(event_pairs))

# Rank-stratified nulls and domain split ------------------------------------------------
# After all other permutations, so their random streams are unchanged.

tax_path <- read_tsv(inputs[["taxonomy"]]) |>
    filter(rank == "subspecies") |>
    transmute(reference = sub("^S__", "", name), tax_path) |>
    distinct(reference, .keep_all = TRUE)
path_of <- tax_path$tax_path[match(refs, tax_path$reference)]
rank_of <- \(p) {
    v <- str_extract(path_of, paste0(p, "__[^;]*"))
    v[is.na(v) | v == paste0(p, "__")] <- paste0(p, "__unclassified")
    v
}
strat_ranks <- c(genus = "g", family = "f", order = "o", class = "c", phylum = "p", domain = "d")
rank_strata <- map(units, \(u) {
    unit_total <- rowsum(total, u$unit_of, reorder = FALSE)[u$levels, 1]
    q <- \(p) quantile(unit_total[unit_total > 0], p, names = FALSE)
    list(w = unit_total / sum(unit_total),
        bin = if_else(unit_total > 0, findInterval(unit_total, q(bin_probs), left.open = TRUE) + 1L, 0L),
        bin5 = if_else(unit_total > 0, findInterval(unit_total, q(c(0.2, 0.4, 0.6, 0.8)), left.open = TRUE) + 1L, 0L))
})
rank_nulls <- expand_grid(unit = names(units), rank = c("none", names(strat_ranks)), abund = c("bin", "bin5")) |>
    filter(!(unit == "genus" & rank == "genus")) |>
    mutate(id = row_number())
eu_draws <- map(seq_len(n_draws), \(d) {
    set.seed(seed + d)
    y <- apply(counts, 2, rarefy_col, target_depth)
    map(units, \(u) event_mean(rowsum(y, u$unit_of, reorder = FALSE)[u$levels, , drop = FALSE]))
})
rank_null_tbl <- pmap(rank_nulls, \(unit, rank, abund, id) {
    u <- units[[unit]]
    lab <- if (rank == "none") "" else {
        r <- rank_of(strat_ranks[[rank]])
        stopifnot(all(tapply(r, u$unit_of, n_distinct) == 1))
        r[match(u$levels, u$unit_of)]
    }
    s <- paste(lab, rank_strata[[unit]][[abund]])
    k <- as.vector(table(s)[s])
    moved <- sum(rank_strata[[unit]]$w * (1 - 1 / k))
    set.seed(seed + 300000L + 1000L * id)
    orders <- map(seq_len(n_perm), \(j) {
        p <- seq_along(s)
        for (b in unique(s)) {
            i <- which(s == b)
            p[i] <- i[sample.int(length(i))]
        }
        order(p)
    })
    m <- u$memberships$carrier_fraction
    per_draw <- map(eu_draws, \(e) {
        eu <- e[[unit]]
        bu <- mean(pair_bc(eu))
        list(gap = bu - band_bc(crossprod(m, eu)),
            null = bu - vapply(orders, \(o) band_bc(crossprod(m, eu[o, , drop = FALSE])), numeric(length(bands))))
    })
    gap <- rowMeans(sapply(per_draw, "[[", "gap"))
    null_gap <- Reduce(`+`, map(per_draw, "null")) / n_draws
    tibble(unit = unit, rank = rank, abund = abund, band = names(bands), n_modules = lengths(bands),
        gap = gap, null_gap_mean = rowMeans(null_gap),
        null_gap_lo = apply(null_gap, 1, quantile, 0.025), null_gap_hi = apply(null_gap, 1, quantile, 0.975),
        p_upper = (1 + rowSums(null_gap >= gap - 1e-12)) / (1 + n_perm),
        p_lower = (1 + rowSums(null_gap <= gap + 1e-12)) / (1 + n_perm),
        strata = n_distinct(s), expected_count_share_moved = moved)
}) |>
    list_rbind()

domain_of <- rank_of("d")
domain_subsets <- list(all = rep(TRUE, length(refs)), bacteria = domain_of == "d__Bacteria", archaea = domain_of == "d__Archaea")
domain_draws <- map(seq_len(n_draws), \(d) {
    set.seed(seed + d)
    y <- apply(counts, 2, rarefy_col, target_depth)
    map(domain_subsets, \(keep) {
        yk <- y * keep
        mod <- event_mean(t(vapply(module_carriers, \(r) colSums(yk[r, , drop = FALSE]), numeric(ncol(y)))))
        sp <- event_mean(rowsum(yk, species_of, reorder = FALSE))
        rbind(module = pair_bc(sweep(mod, 2, colSums(mod), "/")), species = pair_bc(sweep(sp, 2, colSums(sp), "/")))
    })
})
domain_pairs <- imap(domain_subsets, \(keep, nm) {
    bc <- Reduce(`+`, map(domain_draws, nm)) / n_draws
    tibble(subset = nm, profile = rownames(bc), references = sum(keep & total > 0)) |>
        bind_cols(as_tibble(set_names(as.data.frame(bc), pair_names)))
}) |>
    list_rbind()

# Outputs -----------------------------------------------------------------------------

write_tsv(module_omnibus, "./results/module_omnibus.tsv", na = "")
write_tsv(module_stability, "./results/module_stability.tsv", na = "")
write_tsv(event_pairs_tbl, "./results/event_pairs.tsv", na = "")
write_tsv(sst_mantel, "./results/sst_mantel.tsv", na = "")
write_tsv(rank_null_tbl, "./results/rank_nulls.tsv", na = "")
write_tsv(domain_pairs, "./results/domain_pairs.tsv", na = "")
hashes <- system2("sha256sum", unname(inputs), stdout = TRUE)
tibble(
    item = c(names(inputs), "seed", "draws", "permutations", "target_depth", "modules", "R"),
    value = c(sub(" .*", "", hashes), seed, n_draws, n_perm, target_depth, length(modules), R.version.string),
    path = c(unname(inputs), rep("", 6))
) |>
    write_tsv("./results/module_nulls_provenance.tsv")
print(module_omnibus, width = Inf)
print(event_pairs_tbl, width = Inf)
print(sst_mantel, n = Inf, width = Inf)
print(count(filter(module_stability, p_nominal < 0.05), metric, membership))
