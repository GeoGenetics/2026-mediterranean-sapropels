suppressPackageStartupMessages(library(dplyr))

for (file in list.files(test_path("..", "..", "libs"), pattern = "\\.R$", full.names = TRUE)) {
  source(file)
}

data_dir <- Sys.getenv("SAPROPEL_DATA_DIR")
expected_dir <- Sys.getenv("SAPROPEL_EXPECTED_DIR")
supplement_dir <- Sys.getenv("SAPROPEL_SUPPLEMENT_DIR")

skip_without <- function(dir, variable) {
  skip_if_not(nzchar(dir) && dir.exists(dir), paste(variable, "not set"))
}

test_inputs <- function() {
  skip_without(data_dir, "SAPROPEL_DATA_DIR")
  input_context(data_dir, test_path("..", "..", "inputs.tsv"))
}

# The build is slow, so the test files share one.
built_tables <- local({
  tables <- NULL
  function() {
    if (is.null(tables)) {
      tables <<- purrr::map(build_tables(test_inputs()), "data")
    }
    tables
  }
})

# Supplementary workbooks: title, legend, then the header row and data rows.
read_supplement_sheet <- function(path, sheet) {
  cells <- readxl::read_xlsx(path, sheet, col_names = FALSE, .name_repair = "minimal")
  header <- which(rowSums(!is.na(cells)) > 1)[1]
  readxl::read_xlsx(path, sheet, skip = header - 1, .name_repair = "minimal")
}

# Columns that are entirely NA lose their type in a TSV round trip, and
# factors are written as text.
drop_empty_types <- function(data) {
  data[] <- lapply(data, function(x) {
    if (all(is.na(x))) rep(NA, length(x)) else if (is.factor(x)) as.character(x) else x
  })
  data
}

# Same rows (in any order), same columns, same values.
expect_same_table <- function(object, expected) {
  object <- drop_empty_types(as.data.frame(object))
  expected <- drop_empty_types(as.data.frame(expected))
  expect_identical(names(object), names(expected))
  expect_identical(nrow(object), nrow(expected))
  sort_rows <- function(x) x[do.call(order, unname(as.list(x))), , drop = FALSE]
  expect_equal(
    sort_rows(object), sort_rows(expected),
    ignore_attr = TRUE, tolerance = 1e-12
  )
}
