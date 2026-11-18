#!/usr/bin/env Rscript
# Refit the damage concordance with seeded permutations and compare the fit
# classes with the frozen fits used in the paper.
#
#   Rscript checks/refit-damage.R --out NEW_DIR [--data-dir PATH] [--workers N]

suppressPackageStartupMessages(library(dplyr))

script <- sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))
root <- dirname(dirname(normalizePath(script)))
for (file in list.files(file.path(root, "libs"), pattern = "\\.R$", full.names = TRUE)) {
  source(file)
}

args <- commandArgs(trailingOnly = TRUE)
arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i)) default else args[[i + 1L]]
}
out <- arg("--out")
workers <- as.integer(arg("--workers", "8"))
if (is.null(out) || file.exists(out)) stop("--out must name a new directory", call. = FALSE)
dir.create(out, recursive = TRUE)

inputs <- input_context(arg("--data-dir", root), file.path(root, "inputs.tsv"))
metadata <- read_sample_metadata(input_path("sample_metadata", inputs))
stats <- purrr::map(
  c(initial = "seqkit_initial", derep = "seqkit_derep"),
  \(id) read_sequence_stats(read_input(id, inputs))
)
removed <- select_replicate_removals(build_sample_key(metadata), stats$initial, stats$derep)
libraries <- setdiff(build_library_key(metadata)$label, removed$label)

lca <- read_input("lca_summary", inputs) |>
  mutate(label = parse_library_label(label))
contaminants <- find_control_taxa(lca, control_libraries(metadata)) |>
  list_control_contaminants()
taxonomy <- split_eukaryotes(remove_contaminants(lca, contaminants$name))
lca_damage <- read_input("lca_damage", inputs)

sets <- list(
  prokaryote_subspecies = list(
    taxonomy = taxonomy$noeuk, rank = "subspecies", frozen = "damage_fits_subspecies"
  ),
  eukaryote_species = list(
    taxonomy = taxonomy$euk, rank = "species", frozen = "damage_fits_euk_species"
  )
)

comparison <- purrr::imap(sets, function(set, name) {
  damage <- select_damage_rows(lca_damage, set$taxonomy, libraries, set$rank)
  fits <- damage_curves(damage) |>
    fit_damage_concordance(workers = workers) |>
    inner_join(
      select(damage, label, tax_name, A_b, q_CI_h, c_CI_l),
      by = c("label", "tax_name"), relationship = "one-to-one"
    ) |>
    classify_damage_fit()
  readr::write_tsv(fits, file.path(out, paste0(name, "-refit.tsv.gz")))

  frozen <- read_input(set$frozen, inputs)
  joined <- full_join(
    select(frozen, label, tax_name, fit_frozen = fit),
    select(fits, label, tax_name, fit_refit = fit),
    by = c("label", "tax_name"), relationship = "one-to-one"
  )
  tibble::tibble(
    set = name,
    frozen_fits = nrow(frozen),
    refit_fits = nrow(fits),
    only_frozen = sum(is.na(joined$fit_refit)),
    only_refit = sum(is.na(joined$fit_frozen)),
    good_frozen = sum(joined$fit_frozen == "good", na.rm = TRUE),
    good_refit = sum(joined$fit_refit == "good", na.rm = TRUE),
    changed_class = sum(joined$fit_frozen != joined$fit_refit, na.rm = TRUE),
    threshold_frozen = damage_threshold(frozen),
    threshold_refit = damage_threshold(fits)
  )
}) |>
  purrr::list_rbind()

readr::write_tsv(comparison, file.path(out, "comparison.tsv"))
writeLines(capture.output(sessioninfo::session_info()), file.path(out, "session-info.txt"))
print(comparison, width = Inf)
