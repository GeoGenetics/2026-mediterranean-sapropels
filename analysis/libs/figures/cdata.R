library(tidyverse)

get_cdata <- function(remove_cherry_picks = TRUE) {
    med_cdata <- get_metadata(file = "./data/metadata/samples.xlsx")
    cdata <- med_cdata$med_cdata_cgg |>
        select(sample_id, internal_name_by_dom, cgg_id, unique_sample_id, is_blank) |>
        inner_join(med_cdata$med_cdata_basic) |>
        inner_join(med_cdata$med_cdata_extra) |>
        inner_join(med_cdata$med_cdata_dating) |>
        mutate(label = unique_sample_id) |>
        filter(is_blank == "false" | is_blank == FALSE) |>
        separate(core_id, into = c("core", "c_id"), remove = FALSE) |>
        mutate(age = estimated_age_ka_bp * 1000) |>
        filter(geographic_location == "South of Cyprus") |>
        mutate(
            specific_feature = ifelse(is.na(specific_feature), "Non-sapropel", specific_feature),
            label_fig = paste0(specific_feature, " - ", estimated_age_ka_bp, " ka")
        )
    if (remove_cherry_picks) {
        to_rm <- read_tsv("./results/samples_to_remove.tsv.gz")
        cdata <- cdata |> filter(!label %in% to_rm$label)
    }
    cdata
}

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

get_sample_groups <- function(cdata) {
    sapropel <- cdata |>
        filter(specific_feature != "Non-sapropel") |>
        pull(internal_name_by_dom)
    nonsapropel <- cdata |>
        filter(specific_feature == "Non-sapropel") |>
        pull(internal_name_by_dom)
    list(
        sapropel = sapropel,
        nonsapropel = nonsapropel,
        analysis = c("GeoB15103-3_2-4cm", sapropel)
    )
}
