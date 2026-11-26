# Each table script writes <out>/<part>/; a build goes to <dir>.partial-<pid>
# and is renamed only once complete. Existing output is never overwritten.

write_build <- function(tables, inputs, out_dir) {
  ids <- purrr::map_chr(tables, "id")
  if (anyDuplicated(ids)) {
    cli::cli_abort("Duplicated table IDs: {.val {unique(ids[duplicated(ids)])}}.")
  }
  stage <- stage_dir(out_dir)
  dir.create(file.path(stage, "tables"))
  files <- purrr::map(tables, \(table) write_table_files(table, file.path(stage, "tables"))) |>
    purrr::list_rbind()
  readr::write_tsv(table_index(tables), file.path(stage, "tables.tsv"), na = "")
  readr::write_tsv(files, file.path(stage, "files.tsv"), na = "")
  readr::write_tsv(used_inputs(inputs), file.path(stage, "inputs.tsv"), na = "")
  writeLines(capture.output(sessioninfo::session_info()), file.path(stage, "session-info.txt"))
  finish_dir(stage, out_dir)
  cli::cli_alert_success("{length(tables)} tables written to {.path {out_dir}}.")
}

# Workbook tabs from the tables every script wrote under out_root.
write_supplement <- function(out_root, out_dir) {
  index <- list.files(out_root, "^tables\\.tsv$", recursive = TRUE, full.names = TRUE)
  tables <- purrr::map(index, function(path) {
    ids <- readr::read_tsv(path, col_types = readr::cols(.default = "c"), progress = FALSE)$table_id
    rds <- file.path(dirname(path), "tables", paste0(purrr::map_chr(ids, table_file_stem), ".rds"))
    purrr::set_names(purrr::map(rds, \(file) list(data = readRDS(file))), ids)
  }) |>
    unlist(recursive = FALSE)
  needed <- unlist(purrr::map(sheet_specs(tables$sample_key$data), sheet_tables))
  if (!all(needed %in% names(tables))) {
    cli::cli_abort("Missing tables {.val {setdiff(needed, names(tables))}}: run scripts 01-05 first.")
  }
  stage <- stage_dir(out_dir)
  readr::write_tsv(write_sheets(tables, file.path(stage, "sheets")), file.path(stage, "sheets.tsv"))
  finish_dir(stage, out_dir)
  cli::cli_alert_success("Workbook tabs written to {.path {out_dir}}.")
}

stage_dir <- function(out_dir) {
  if (file.exists(out_dir)) {
    cli::cli_abort("Refusing to overwrite existing output {.path {out_dir}}.")
  }
  stage <- paste0(out_dir, ".partial-", Sys.getpid())
  dir.create(stage, recursive = TRUE)
  stage
}

finish_dir <- function(stage, out_dir) {
  if (!file.rename(stage, out_dir)) {
    cli::cli_abort("Could not move {.path {stage}} to {.path {out_dir}}.")
  }
  invisible(out_dir)
}

# RDS keeps types and NA vs "". The TSV is for readers without R, so it is
# read back and compared. Missing values are empty fields: PHROG labels
# proteins of unknown function with the literal string "NA".
write_table_files <- function(table, dir) {
  rds <- file.path(dir, paste0(table_file_stem(table$id), ".rds"))
  tsv <- file.path(dir, paste0(table_file_stem(table$id), ".tsv.gz"))
  saveRDS(table$data, rds, compress = "xz", version = 3)
  readr::write_tsv(table$data, tsv, na = "")
  check_tsv_readback(table$data, tsv, table$id)
  tibble::tibble(
    table_id = table$id,
    file = file.path("tables", basename(c(rds, tsv))),
    sha256 = purrr::map_chr(c(rds, tsv), sha256_file)
  )
}

check_tsv_readback <- function(data, path, id) {
  types <- purrr::map_chr(data, function(x) {
    if (is.logical(x)) "l" else if (is.numeric(x)) "d" else "c"
  })
  back <- readr::read_tsv(
    path,
    col_types = paste(types, collapse = ""), na = "", progress = FALSE
  )
  same <- purrr::map2_lgl(data, back, function(x, y) {
    if (is.numeric(x)) {
      identical(is.na(x), is.na(y)) && isTRUE(all.equal(x, y, tolerance = 1e-14))
    } else {
      identical(as.character(x), as.character(y))
    }
  })
  if (!all(same) || !identical(dim(data), dim(back))) {
    cli::cli_abort("TSV readback differs for {.val {id}}: {.field {names(data)[!same]}}.")
  }
  invisible(TRUE)
}
