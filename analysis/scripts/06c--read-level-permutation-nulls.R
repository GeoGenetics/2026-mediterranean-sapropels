# 06c - Read-level version of the script 06b trait-label nulls. Function comes from
# DART KEGG calls on the reads themselves, not from reference genomes: each
# damaged-ranked read that DART assigned to a KEGG gene (best hit, KO from the
# KEGG gene list) and that the taxonomic profiling mapped to a GTDB reference
# (dedup.filtered BAM) gives one reference x KO count. Seven GeoB15103 sapropel
# libraries, four events.
#
# Units: species (main) and genus, damaged prokaryotic references of script 06a as in
# script 06b. Read sets: reads DART calls damaged (main) and all joined reads.
# Taxon profile A (unit x event): library shares of joined reads averaged within
# events. Trait f (unit x KO): the unit's KO read shares pooled over the seven
# libraries. Function profile = t(f) A, for KOs and for KEGG modules (a KO
# counts once in each module that lists it). gap = mean event-pair Bray-Curtis
# of A minus that of the function profile. bc_reads is the Bray-Curtis of the
# read KO (module) profiles themselves, without pooling traits.
# Nulls (1000 permutations): trait vectors move among units of the same
# abundance stratum (bin: zero then the script 06b deciles; bin5: zero then quintiles)
# and, if given, the same GTDB rank (genus to domain). p_lower = (1 + #null gap
# <= obs) / 1001: function tracks taxa more than shuffled traits allow, i.e.
# traits are conserved within the rank. moved = sum of unit shares x (1 - 1/k).
#
# Outputs (results/):
#   dart_read_nulls.tsv      per read set, feature level, unit, rank and strata
#   read_nulls_provenance.tsv  input sha256, seed, permutations
#
# Run from analysis/: OPENBLAS_NUM_THREADS=1 Rscript scripts/06c--read-level-permutation-nulls.R

library(tidyverse)

inputs <- c(
    design = "./config/sample_design.tsv",
    abundance = "./results/damaged_abundance.tsv.gz",
    taxonomy = "./results/taxonomy_clean_noeuk.tsv.gz",
    dart = "./data/function/dart-read-ref-ko-20261108/dart_ref_ko_counts.tsv.gz",
    ko_modules = "./data/function/dart-read-ref-ko-20261108/ko_modules.tsv"
)
seed <- 20261108L
n_perm <- 1000L
cores <- 26L

libraries <- read_tsv(inputs[["design"]]) |>
    filter(used, core == "GeoB15103", role == "event") |>
    select(label, sample, event)
stopifnot(nrow(libraries) == 7)

refs <- read_tsv(inputs[["abundance"]]) |>
    filter(abundance > 0, is_dmg == "Damaged", label %in% libraries$sample) |>
    distinct(reference) |>
    pull()
lineage <- read_tsv(inputs[["taxonomy"]]) |>
    filter(rank == "subspecies") |>
    transmute(reference = sub("^S__", "", name), tax_path) |>
    distinct(reference, .keep_all = TRUE) |>
    filter(reference %in% refs)
rank_of <- \(path, r) {
    x <- str_extract(path, paste0(r, "__[^;]*"))
    if_else(is.na(x) | x == paste0(r, "__"), paste0(r, "__unclassified"), x)
}

dart <- read_tsv(inputs[["dart"]]) |>
    filter(label %in% libraries$label) |>
    inner_join(lineage, by = "reference", relationship = "many-to-one")
ko_modules <- read_tsv(inputs[["ko_modules"]])

events <- unique(libraries$event)
event_pairs <- combn(length(events), 2, simplify = FALSE)
pair_bc <- \(m) mean(map_dbl(event_pairs, \(e) sum(abs(m[, e[1]] - m[, e[2]])) / sum(m[, e[1]] + m[, e[2]])))
event_mean <- \(m) sapply(events, \(e) rowMeans(m[, libraries$label[libraries$event == e], drop = FALSE]))
bin_probs <- c(seq(0.1, 0.9, 0.1), 0.92, 0.94, 0.96, 0.98)
strata_of <- \(x, probs) if_else(x > 0, findInterval(x, quantile(x[x > 0], probs, names = FALSE), left.open = TRUE) + 1L, 0L)
ranks <- c(none = NA, genus = "g", family = "f", order = "o", class = "c", phylum = "p", domain = "d")

set_up <- \(d, unit_rank) {
    d <- mutate(d, unit = rank_of(tax_path, unit_rank),
        unit = if_else(str_ends(unit, "__unclassified"), paste0("unclassified:", reference), unit))
    lin <- distinct(d, unit, tax_path) |> distinct(unit, .keep_all = TRUE)
    units <- sort(unique(d$unit))
    kos <- sort(unique(d$ko))
    n_lib <- d |> summarise(n = sum(n), .by = c(unit, label))
    a <- matrix(0, length(units), nrow(libraries), dimnames = list(units, libraries$label))
    a[cbind(match(n_lib$unit, units), match(n_lib$label, libraries$label))] <- n_lib$n
    n_ko <- d |> summarise(n = sum(n), .by = c(unit, ko))
    f <- matrix(0, length(units), length(kos), dimnames = list(units, kos))
    f[cbind(match(n_ko$unit, units), match(n_ko$ko, kos))] <- n_ko$n
    total <- rowSums(f)
    f <- f / total
    m <- table(factor(ko_modules$ko, kos), ko_modules$module)
    m <- matrix(m, nrow(m), dimnames = dimnames(m))
    m <- m[, colSums(m) > 0, drop = FALSE]
    lib_ko <- d |> summarise(n = sum(n), .by = c(ko, label))
    r <- matrix(0, length(kos), nrow(libraries), dimnames = list(kos, libraries$label))
    r[cbind(match(lib_ko$ko, kos), match(lib_ko$label, libraries$label))] <- lib_ko$n
    list(units = units, lineage = lin$tax_path[match(units, lin$unit)], total = total,
        A = event_mean(sweep(a, 2, colSums(a), "/")),
        traits = list(ko = f, module = f %*% m),
        reads = list(ko = event_mean(sweep(r, 2, colSums(r), "/")), module = event_mean(sweep(crossprod(m, r), 2, colSums(crossprod(m, r)), "/"))))
}

null_row <- \(s, level, rank, abund, id) {
    strata <- paste(if (is.na(ranks[[rank]])) "" else rank_of(s$lineage, ranks[[rank]]),
        strata_of(s$total, if (abund == "bin") bin_probs else c(0.2, 0.4, 0.6, 0.8)))
    k <- as.vector(table(strata)[strata])
    w <- s$total / sum(s$total)
    f <- s$traits[[level]]
    bc_unit <- pair_bc(s$A)
    gap <- bc_unit - pair_bc(crossprod(f, s$A))
    groups <- split(seq_along(strata), strata)
    set.seed(seed + id)
    null <- vapply(seq_len(n_perm), \(j) {
        p <- seq_along(strata)
        for (i in groups) p[i] <- i[sample.int(length(i))]
        bc_unit - pair_bc(crossprod(f[p, , drop = FALSE], s$A))
    }, numeric(1))
    tibble(level = level, rank = rank, abund = abund, units = length(s$units), features = ncol(f),
        bc_unit = bc_unit, bc_function = bc_unit - gap, bc_reads = pair_bc(s$reads[[level]]), gap = gap,
        null_gap_mean = mean(null), null_gap_lo = quantile(null, 0.025, names = FALSE),
        null_gap_hi = quantile(null, 0.975, names = FALSE),
        p_lower = (1 + sum(null <= gap)) / (n_perm + 1), p_upper = (1 + sum(null >= gap)) / (n_perm + 1),
        moved = sum(w * (1 - 1 / k)))
}

grid <- expand_grid(read_set = c("damaged", "all"), unit = c("species", "genus"),
    level = c("ko", "module"), rank = names(ranks), abund = c("bin", "bin5")) |>
    mutate(id = row_number() * 1000L)
setups <- expand_grid(read_set = c("damaged", "all"), unit = c("species", "genus")) |>
    mutate(s = map2(read_set, unit, \(rs, u) set_up(if (rs == "damaged") filter(dart, is_damaged == 1) else dart,
        c(species = "s", genus = "g")[[u]])))
res <- parallel::mclapply(seq_len(nrow(grid)), \(i) {
    g <- grid[i, ]
    s <- setups$s[[which(setups$read_set == g$read_set & setups$unit == g$unit)]]
    bind_cols(select(g, read_set, unit), null_row(s, g$level, g$rank, g$abund, g$id))
}, mc.cores = cores)
stopifnot(!map_lgl(res, inherits, "try-error"))
write_tsv(list_rbind(res), "./results/dart_read_nulls.tsv")

tibble(input = names(inputs), path = unname(inputs),
    sha256 = sub(" .*", "", system2("sha256sum", unname(inputs), stdout = TRUE))) |>
    bind_rows(tibble(input = c("seed", "n_perm"), path = as.character(c(seed, n_perm)), sha256 = NA)) |>
    write_tsv("./results/read_nulls_provenance.tsv")
