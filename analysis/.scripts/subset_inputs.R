#!/usr/bin/env Rscript
# Restrict project-wide inputs to this study: the South of Cyprus libraries
# (11 intervals and their replicates), the negative controls, and the viral
# references detected in them. Text files are filtered line by line, so the
# kept lines are byte-identical to the source.
#
#   Rscript .scripts/subset_inputs.R SOURCE DEST

suppressPackageStartupMessages(library(dplyr))

script <- sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))
root <- dirname(dirname(normalizePath(script)))
for (file in list.files(file.path(root, "libs"), pattern = "\\.R$", full.names = TRUE)) {
  source(file)
}

args <- commandArgs(trailingOnly = TRUE)
source_dir <- normalizePath(args[[1]], mustWork = TRUE)
dest <- args[[2]]
if (file.exists(dest)) stop("DEST must not exist", call. = FALSE)

from <- function(path) file.path(source_dir, path)
to <- function(path) {
  dir.create(dirname(file.path(dest, path)), recursive = TRUE, showWarnings = FALSE)
  file.path(dest, path)
}
copy <- function(path) invisible(file.copy(from(path), to(path)))

# Keep the header and the lines whose `field` (by name) is in `keep`;
# `pattern` extracts the key from the field first.
filter_lines <- function(path, field, keep, pattern = NULL, sep = "\t") {
  keys <- tempfile()
  writeLines(keep, keys)
  read <- if (grepl("\\.gz$", path)) "gzip -dc" else "cat"
  write <- if (grepl("\\.gz$", path)) "gzip -n" else "cat"
  extract <- if (is.null(pattern)) "k = $col" else
    sprintf('k = ""; if (match($col, /%s/)) k = substr($col, RSTART, RLENGTH)', pattern)
  program <- sprintf(
    paste(
      'NR == FNR { keep[$0]; next }',
      'FNR == 1 { for (i = 1; i <= NF; i++) if ($i == "%s") col = i; print; next }',
      '{ %s; if (k in keep) print }'
    ),
    field, extract
  )
  status <- system(sprintf(
    "%s %s | awk -F'%s' '%s' %s - | %s > %s",
    read, shQuote(from(path)), sep, program, shQuote(keys), write, shQuote(to(path))
  ))
  if (status != 0) stop("Filtering failed: ", path, call. = FALSE)
}

lines_kept <- function(path) {
  read <- if (grepl("\\.gz$", path)) "gzip -dc" else "cat"
  as.integer(system(sprintf("%s %s | wc -l", read, shQuote(path)), intern = TRUE)) - 1L
}

# Libraries and samples of this study.
metadata_path <- "data/metadata/samples.xlsx"
metadata <- read_sample_metadata(from(metadata_path))
study <- build_sample_key(metadata)
libraries <- c(study$label, control_libraries(metadata))
samples <- unique(study$internal_name_by_dom)

label_files <- c(
  "data/sequencing/stats-initial.tsv.gz", "data/sequencing/stats-extension.tsv.gz",
  "data/sequencing/stats-derep.tsv.gz", "data/taxonomy/lca/lca-summary.tsv.gz",
  "data/taxonomy/lca/mapping-summary.tsv.gz", "data/taxonomy/damage/lca-damage.tsv.gz",
  "results/04_damage_subspecies_lite.tsv.gz", "results/04_damage_euk_species_lite.tsv.gz"
)
label_regex <- "MED-[0-9]+-([0-9]+|NC[0-9]+|NL[0-9]+)"
for (path in label_files) filter_lines(path, "label", libraries, label_regex)

# Sample metadata: the sheets the analysis reads, rows of this study only.
sheets <- list(
  med_metadata_cgg = \(x) filter(x, `Unique Sample ID` %in% libraries),
  med_metadata_basic = \(x) filter(x, `Internal name by DOM` %in% samples),
  med_metadata_extra = \(x) filter(x, `Internal name by DOM` %in% samples),
  med_metadata_dating = \(x) filter(x, `Internal name by DOM` %in% samples),
  med_metadata_geochemistry = \(x) {
    x |>
      filter(`Internal name by DOM` %in% samples) |>
      select(
        `Sample ID`, `Internal name by DOM`, `d13C TOC`, TOC, `C/N mol`,
        `Al t`, `Ba t`, `Mg t`, HS, `Ti t`, `Mo t`, `V t`
      )
  }
)
workbook <- purrr::imap(sheets, \(keep, sheet) keep(readxl::read_xlsx(from(metadata_path), sheet)))
openxlsx::write.xlsx(workbook, to(metadata_path))

# SourceTracker: the global sinks are this study's samples; the Mediterranean
# panel is fitted on public metagenomes.
for (panel in c("global", "mediterranean")) {
  for (kind in c("mixing-proportions", "mixing-proportions-stds")) {
    copy(file.path("data/sourcetracker/results", panel, paste0(kind, ".txt")))
  }
}

# DART runs cover only this study's samples.
in_dir <- function(dir, pattern) {
  file.path(dir, list.files(from(dir), pattern = pattern, recursive = TRUE))
}
dart_files <- c(
  "data/virome/sample_hash_map.tsv", "results/virome/viral_auth.per_sample.tsv",
  in_dir("results/virome/functional", "viral_emi\\.functional\\.tsv$"),
  in_dir("results/virome/dart-viral-damage", "gene_summary\\.tsv$")
)
purrr::walk(dart_files, copy)

# Viral references detected here: mapped in the study libraries or seen by DART.
read_dest <- function(path, ...) readr::read_tsv(to(path), show_col_types = FALSE, ...)
mapped <- read_dest("data/taxonomy/lca/mapping-summary.tsv.gz", col_select = "reference")
dart_refs <- c(
  read_dest("results/virome/viral_auth.per_sample.tsv", col_select = "reference")$reference,
  purrr::map(
    grep("viral_emi", dart_files, value = TRUE),
    \(path) read_dest(path, col_select = "function_id")$function_id
  ),
  purrr::map(
    grep("gene_summary", dart_files, value = TRUE),
    \(path) sub("\\|.*$", "", read_dest(path, col_select = "target_id")$target_id)
  )
) |>
  unlist() |>
  unique()
references <- unique(c(mapped$reference, dart_refs))

filter_lines("data/cdata/IMGVR_all_Sequence_information-high_confidence.tsv.gz", "UVIG", references)
filter_lines("data/virome/host-prediction.csv", "Virus", references, sep = ",")

# Proteins of DART references, and their annotation hits. These files have
# no header, so a header-free filter is used.
filter_no_header <- function(path, column, keep, pattern = NULL) {
  keys <- tempfile()
  writeLines(keep, keys)
  extract <- if (is.null(pattern)) sprintf("k = $%d", column) else
    sprintf('k = $%d; sub(/%s/, "", k)', column, pattern)
  program <- sprintf("NR == FNR { keep[$0]; next } { %s; if (k in keep) print }", extract)
  status <- system(sprintf(
    "awk -F'\\t' '%s' %s %s > %s", program, shQuote(keys), shQuote(from(path)), shQuote(to(path))
  ))
  if (status != 0) stop("Filtering failed: ", path, call. = FALSE)
}
protein_map <- "data/virome/med_viral_hits.map.tsv"
filter_no_header(protein_map, 1, dart_refs, "\\|.*$")
kept_seqs <- readr::read_tsv(to(protein_map), col_names = c("protein_id", "seq_n"),
  col_types = "cc")$seq_n
filter_no_header("data/virome/phrog_res_parsed.tsv", 2, kept_seqs)
filter_no_header("data/virome/pfamA_res_parsed.tsv", 2, kept_seqs)

# SourceTracker source and sink maps of both panels, and the public metadata
# of the runs they name.
st_maps <- c("results/07_st_biome_subclass.map", "results/07_st_biome_subclass_med.map")
purrr::walk(st_maps, copy)
st_runs <- unique(unlist(purrr::map(st_maps, \(path) read_dest(path)[[1]])))
filter_lines("data/sourcetracker/biomes-download.txt", "run_accession", st_runs)

# Genome-level predictions for the references mapped here.
filter_lines("data/taxonomy/sap/sap-predictions_2024-10-03.tsv.gz", "reference", mapped$reference)
filter_lines("data/function/cazy-reference-20261105/ref_cazy_family.tsv", "reference", mapped$reference)

# Damaged-read dbCAN summaries of the sapropel samples (DART runs, snapshot of
# 2026-11-03), published under a stable path.
sapropel_libraries <- study$label[grepl("^Sapropel", study$specific_feature)]
dbcan_hashes <- read_dest("data/virome/sample_hash_map.tsv") |>
  filter(label %in% sapropel_libraries) |>
  pull(sample_hash)
dbcan_snapshot <- "dbcan-snapshot/inputs"
for (hash in dbcan_hashes) {
  file.copy(
    from(file.path(dbcan_snapshot, paste0(hash, ".gene_summary.tsv"))),
    to(file.path("data/function/dbcan-damaged", paste0(hash, ".gene_summary.tsv")))
  )
}

# Published references and indexes are copied whole.
copy("data/taxonomy/db/hires-organelles-viruses-smags.tax.tsv")
copy("data/taxonomy/viruses/phrog-index.csv")

# Published names of the frozen results carry no script number.
published <- c(
  "results/04_damage_subspecies_lite.tsv.gz" = "results/damage_subspecies_lite.tsv.gz",
  "results/04_damage_euk_species_lite.tsv.gz" = "results/damage_euk_species_lite.tsv.gz",
  "results/07_st_biome_subclass.map" = "results/st_biome_subclass.map",
  "results/07_st_biome_subclass_med.map" = "results/st_biome_subclass_med.map"
)
file.rename(to(names(published)), to(published))

cli::cli_alert_success(
  "{length(libraries)} libraries, {length(samples)} samples and {length(references)} viral references kept in {.path {dest}}."
)
