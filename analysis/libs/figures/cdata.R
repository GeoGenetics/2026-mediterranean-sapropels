# Non-blank libraries of all cores with their metadata, without the libraries
# removed in quality control (script 06a).

library(tidyverse)

get_cdata_all_cores <- function() {
    med_cdata <- get_metadata(file = "./data/metadata/samples.xlsx")
    cdata <- med_cdata$med_cdata_cgg |>
        select(sample_id, internal_name_by_dom, cgg_id, unique_sample_id, is_blank) |>
        inner_join(med_cdata$med_cdata_basic) |>
        inner_join(med_cdata$med_cdata_extra) |>
        inner_join(med_cdata$med_cdata_dating) |>
        mutate(label = unique_sample_id) |>
        filter(is_blank == "false" | is_blank == FALSE) |>
        separate(core_id, into = c("core", "c_id"), remove = FALSE) |>
        mutate(age = estimated_age_ka_bp * 1000)
    to_rm <- read_tsv("./results/samples_to_remove.tsv.gz")
    cdata |> filter(!label %in% to_rm$label)
}
