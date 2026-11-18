# Damage curve fits and the damaged/non-damaged split.

# metaDMG rows for one rank, restricted to taxa kept in the cleaned LCA table.
select_damage_rows <- function(lca_damage, taxonomy, libraries, rank, min_reads = 100) {
  lca_damage |>
    mutate(label = parse_library_label(label)) |>
    filter(label %in% libraries) |>
    inner_join(
      distinct(taxonomy, label, taxid, name, rank),
      by = c("label", "taxid"), relationship = "one-to-one"
    ) |>
    filter(.data$rank == .env$rank, nreads >= min_reads) |>
    rename(tax_name = taxid, n_reads = nreads)
}

# Observed C→T frequency (fwf) and fitted decay (fwdx) by position.
damage_curves <- function(damage) {
  damage |>
    select(label, tax_name, matches("^fwf\\d+$"), matches("^fwdx\\d+$")) |>
    tidyr::pivot_longer(
      -c(label, tax_name),
      names_to = c(".value", "x"), names_pattern = "^(fwf|fwdx)(\\d+)$"
    ) |>
    mutate(x = as.numeric(x)) |>
    arrange(label, tax_name, x)
}

# Concordance between observed and fitted curves, with a permutation p-value.
# The permutations are seeded per library so that a run can be repeated.
fit_damage_concordance <- function(curves, nperm = 100, seed = 20261107, workers = 1) {
  future::plan(future::multisession, workers = workers)
  on.exit(future::plan(future::sequential), add = TRUE)
  by_library <- split(curves, curves$label)
  furrr::future_map(
    by_library,
    function(library) {
      library |>
        summarise(
          ccc = list(DescTools::CCC(fwf, fwdx, ci = "asymptotic")),
          perm = list(
            perk::perk_test(fwf, fwdx, B = nperm, method = "ccc", alternative = "greater")
          ),
          .by = c(tax_name, label)
        ) |>
        mutate(
          rho_c = purrr::map_dbl(ccc, \(x) x$rho.c$est),
          C_b = purrr::map_dbl(ccc, "C.b"),
          rho_c_perm_pval = purrr::map_dbl(perm, "p.value")
        ) |>
        select(-ccc, -perm)
    },
    .options = furrr::furrr_options(seed = seed, globals = "nperm", packages = "dplyr"),
    .progress = FALSE
  ) |>
    purrr::list_rbind()
}

# Damaged means A_b above the upper quartile of well-fitted references in the
# youngest library (MED-2021-1, 0.675 ka).
damage_threshold <- function(fits, reference = "MED-2021-1") {
  good <- filter(fits, label == reference, fit == "good")
  unname(stats::quantile(good$A_b, 0.75))
}

# A fit is good when the fitted curve follows the observed C-to-T frequencies
# (concordance, bias and permutation p-value), and bad whenever the q interval
# reaches 1 or the c interval reaches 0.
classify_damage_fit <- function(fits) {
  fits |>
    mutate(
      fit = if_else(
        rho_c >= 0.85 & C_b > 0.9 & round(rho_c_perm_pval, 3) < 0.1 & !is.na(rho_c),
        "good", "bad"
      ),
      fit = if_else(q_CI_h >= 1 | c_CI_l <= 0, "bad", fit)
    )
}
