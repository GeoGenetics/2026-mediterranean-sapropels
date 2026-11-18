# Inputs are read only through inputs.tsv. A missing file or a hash
# mismatch stops the build.

sha256_file <- function(path) {
  if (!file.exists(path)) {
    return(NA_character_)
  }
  digest::digest(file = path, algo = "sha256", serialize = FALSE)
}

read_input_manifest <- function(path) {
  manifest <- readr::read_tsv(
    path,
    col_types = readr::cols(.default = readr::col_character(), bytes = readr::col_double()),
    progress = FALSE
  )
  required <- c("input_id", "path", "sha256", "bytes", "kind", "description")
  missing <- setdiff(required, names(manifest))
  if (length(missing)) {
    cli::cli_abort("Input manifest lacks column{?s} {.field {missing}}.")
  }
  if (anyDuplicated(manifest$input_id)) {
    cli::cli_abort("Input manifest has duplicated {.field input_id} values.")
  }
  kinds <- c("primary", "curated", "pipeline_output", "frozen_result")
  bad_kind <- setdiff(manifest$kind, kinds)
  if (length(bad_kind)) {
    cli::cli_abort("Unknown input kind{?s}: {.val {bad_kind}}.")
  }
  manifest
}

input_path <- function(id, inputs) {
  row <- dplyr::filter(inputs$manifest, .data$input_id == id)
  if (nrow(row) != 1L) {
    cli::cli_abort("Input {.val {id}} is not in the manifest.")
  }
  # Author-curated tables are small and kept in the repository.
  root <- if (startsWith(row$path, "curated/")) inputs$repo_data_dir else inputs$data_dir
  path <- file.path(root, row$path)
  verify_input(id, path, row$sha256, inputs$verified)
  path
}

verify_input <- function(id, path, expected, verified) {
  if (exists(id, envir = verified, inherits = FALSE)) {
    return(invisible(TRUE))
  }
  observed <- sha256_file(path)
  if (is.na(observed)) {
    cli::cli_abort("Input {.val {id}} is missing: {.path {path}}.")
  }
  if (!identical(observed, expected)) {
    cli::cli_abort(c(
      "Input {.val {id}} differs from the manifest.",
      "i" = "expected {expected}",
      "x" = "observed {observed}"
    ))
  }
  assign(id, observed, envir = verified)
  invisible(TRUE)
}

input_context <- function(data_dir, manifest_path) {
  list(
    data_dir = normalizePath(data_dir, mustWork = TRUE),
    repo_data_dir = dirname(normalizePath(manifest_path, mustWork = TRUE)),
    manifest = read_input_manifest(manifest_path),
    verified = new.env(parent = emptyenv())
  )
}

# Types are guessed from the whole file; parsing problems are an error.
read_input <- function(id, inputs, sheet = NULL, ...) {
  path <- input_path(id, inputs)
  if (grepl("\\.rds$", path)) {
    return(readRDS(path))
  }
  if (grepl("\\.xlsx$", path)) {
    return(readxl::read_xlsx(path, sheet = sheet, ...))
  }
  read <- if (grepl("\\.csv$", path)) readr::read_csv else readr::read_tsv
  data <- read(path, guess_max = Inf, progress = FALSE, show_col_types = FALSE, ...)
  if (nrow(readr::problems(data))) {
    cli::cli_abort("Parsing problems in input {.val {id}}.")
  }
  data
}

used_inputs <- function(inputs) {
  dplyr::filter(inputs$manifest, .data$input_id %in% ls(inputs$verified))
}
