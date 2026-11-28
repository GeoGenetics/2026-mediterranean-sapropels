# Sheets of the sample metadata workbook (data/metadata/samples.xlsx).

get_metadata <- function(file) {
  sheets <- c(basic = "basic", extra = "extra", cgg = "cgg", dating = "dating", geochem = "geochemistry")
  purrr::map(sheets, \(sheet) {
    readxl::read_xlsx(file, sheet = paste0("med_metadata_", sheet)) |>
      janitor::clean_names(replace = c("µ" = "ug"))
  }) |>
    rlang::set_names(paste0("med_cdata_", names(sheets)))
}
