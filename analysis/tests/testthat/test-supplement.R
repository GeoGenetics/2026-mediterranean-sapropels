# Every workbook tab built here must match the supplementary workbooks.

test_that("tabs match the supplementary workbooks", {
  skip_without(supplement_dir, "SAPROPEL_SUPPLEMENT_DIR")
  tables <- purrr::map(built_tables(), \(data) list(data = data))
  specs <- sheet_specs(tables$sample_key$data)
  books <- list.files(supplement_dir, "^sup_table_.*\\.xlsx$", full.names = TRUE)
  tabs <- purrr::map(books, \(book) tibble::tibble(book = book, tab = readxl::excel_sheets(book))) |>
    purrr::list_rbind()
  for (spec in purrr::keep(specs, \(s) is.null(s$blocks))) {
    book <- tabs$book[tabs$tab == spec$tab]
    expect_length(book, 1)
    if (length(book) != 1) next
    object <- sheet_data(spec, tables)
    expected <- read_supplement_sheet(book, spec$tab)
    expect_identical(names(expected), names(object), label = spec$tab)
    expect_same_table(object, expected)
  }
})

test_that("short source names cover every source", {
  mixing <- tibble::tibble(biome = c("Unknown", "not a source"))
  expect_error(label_biomes(mixing), "not a source")
})
