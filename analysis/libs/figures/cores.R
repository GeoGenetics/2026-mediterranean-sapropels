# Cores, sample settings and the damage gate for the all-core analyses
# (script 06a). Every choice here is fixed before any guild result is
# seen. Run from analysis/ after sourcing libs/figures/get-metadata.R and libs/figures/cdata.R.

# The Rhone prodelta and shelf cores (GeoB17306/07/08) are not used.
#
# Damage gate per basin. NA means the global gate: A_b above the third
# quartile of A_b over the good fits in the South of Cyprus core-top sample
# (0.143). The Black Sea gate is lower because its colder bottom water (~9 C
# vs ~13-14 C) slows damage: its 2.6-5.3 ka layers have hundreds of good fits
# whose A_b sits below 0.143. Fixed by basin before any guild result.
core_basins <- tribble(
    ~core, ~basin, ~damage_gate,
    "GeoB15103", "Eastern Mediterranean", NA,
    "GeoB15104", "Marmara Sea", NA,
    "GeoB15105", "Black Sea", 0.10,
    "GeoB17302", "Western Mediterranean", NA,
    "GeoB17304", "Western Mediterranean", NA
)

# The floors are a sensitivity grid only.
damage_reference_label <- "MED-2021-1"
damage_floor_grid <- c(0.03, 0.05, 0.10)

# Samples younger than this may carry living cells.
young_ka <- 1

# Lake layers below the marine transgression (Black Sea 7.84 and 15.13 ka,
# Marmara 14.99 and 19.87 ka): negative controls, never pooled with marine
# samples.
lake_layers <- c(
    "GeoB15105-2_420-435cm", "GeoB15105-2_596-613cm",
    "GeoB15104-2_360-375cm", "GeoB15104-2_620-635cm"
)
# Turbidite and ancient delta: reported separately, not used as oxic baseline.
redeposited_layers <- c("GeoB17304-3_52-63cm", "GeoB17304-3_175-185cm")

# Setting and water column per sample:
# - sapropels: oxygen-depleted;
# - Black Sea marine layers above the sapropel: euxinic;
# - eastern and western Mediterranean non-sapropel layers: oxic;
# - Marmara marine non-sapropel layers and lake layers: not assigned.
get_cores_samples <- function() {
    geochem <- get_metadata(file = "./data/metadata/samples.xlsx")$med_cdata_geochem |>
        select(internal_name_by_dom, mo_t, al_t, hs)
    get_cdata_all_cores() |>
        inner_join(core_basins, by = "core") |>
        left_join(geochem, by = "internal_name_by_dom") |>
        transmute(
            label, sample = internal_name_by_dom, core, basin, damage_gate, geographic_location,
            age_ka = estimated_age_ka_bp, toc, mo_al = 1e4 * mo_t / al_t, hs,
            sapropel = grepl("^Sapropel", specific_feature),
            setting = case_when(
                sapropel ~ "sapropel",
                sample %in% lake_layers ~ "lake",
                sample %in% redeposited_layers ~ "redeposited",
                TRUE ~ "marine non-sapropel"
            ),
            water_column = case_when(
                setting == "sapropel" ~ "oxygen-depleted",
                setting == "marine non-sapropel" & core == "GeoB15105" ~ "euxinic",
                setting == "marine non-sapropel" & core != "GeoB15104" ~ "oxic",
                TRUE ~ NA_character_
            ),
            event = case_when(
                sapropel & core == "GeoB15103" ~ sub("Sapropel", "S", specific_feature),
                sapropel ~ paste(basin, "sapropel"),
                TRUE ~ NA_character_
            ),
            young = age_ka < young_ka
        ) |>
        arrange(match(core, core_basins$core), age_ka)
}

# Design table: one row per library in the sample sheet (samples and negative
# controls), written to config/sample_design.tsv for review. Settings for the
# libraries used here come from get_cores_samples(); every other library keeps
# a role and an exclusion reason. Scripts select samples from this table.
#   layer_class   sapropel, oxic marine, euxinic marine, marine (O2 not
#                 assigned), lacustrine, redeposited, surface (non-sapropel,
#                 < young_ka), negative control
#   role          event (E Med sapropels), case test (other sapropels),
#                 within-core contrast, oxic reference, context, negative
#                 control, excluded
#   used          TRUE for the libraries of the all-core analyses (script 06a)
#   q2_contrast   Black Sea and Marmara recurrent-enrichment test (not part of this study):
#                 sapropel, lake, dysoxic post-sapropel marine (Marmara 4.76 ka;
#                 below the halocline, dysoxic through the Holocene, Kaminski &
#                 Aksu 2002), or euxinic marine context (Black Sea, descriptive
#                 only); Marmara layers < young_ka are not used
q2_cores <- c("GeoB15104", "GeoB15105")
get_sample_design <- function(file = "./config/sample_design.tsv") {
    sheet <- get_metadata(file = "./data/metadata/samples.xlsx")
    removed <- read_tsv("./results/samples_to_remove.tsv.gz", show_col_types = FALSE)$label
    used <- get_cores_samples()
    sample_info <- sheet$med_cdata_extra |>
        select(sample = internal_name_by_dom, geographic_location, toc) |>
        left_join(select(sheet$med_cdata_dating, sample = internal_name_by_dom, age_ka = estimated_age_ka_bp), by = "sample") |>
        distinct()
    cores_with_sapropel <- unique(used$core[used$sapropel])
    design <- sheet$med_cdata_cgg |>
        transmute(label = unique_sample_id, sample = internal_name_by_dom, batch = str_extract(label, "^MED-[0-9]{4}"),
            control = is_blank %in% c("true", TRUE), negative_control_extraction, negative_control_library) |>
        left_join(transmute(sheet$med_cdata_basic, sample = internal_name_by_dom, core_sheet = sub("-.*", "", core_id)), by = "sample") |>
        left_join(select(used, -sample), by = "label") |>
        left_join(rename(sample_info, geographic_location_sheet = geographic_location, age_sheet = age_ka, toc_sheet = toc), by = "sample") |>
        mutate(
            used = !is.na(core),
            core = coalesce(core, core_sheet),
            geographic_location = coalesce(geographic_location, geographic_location_sheet),
            age_ka = coalesce(age_ka, age_sheet),
            toc = coalesce(toc, toc_sheet),
            young = coalesce(young, age_ka < young_ka),
            layer_class = case_when(
                control ~ "negative control",
                !used ~ NA_character_,
                setting == "sapropel" ~ "sapropel",
                setting == "lake" ~ "lacustrine",
                setting == "redeposited" ~ "redeposited",
                young ~ "surface",
                water_column == "oxic" ~ "oxic marine",
                water_column == "euxinic" ~ "euxinic marine",
                TRUE ~ "marine (O2 not assigned)"
            ),
            role = case_when(
                control ~ "negative control",
                !used ~ "excluded",
                sapropel & core == "GeoB15103" ~ "event",
                sapropel ~ "case test",
                core %in% cores_with_sapropel ~ "within-core contrast",
                setting == "redeposited" ~ "context",
                TRUE ~ "oxic reference"
            ),
            exclusion_reason = case_when(
                control | used ~ NA_character_,
                label %in% removed ~ "duplicate library of the same sample, removed in sample QC (samples_to_remove)",
                !core %in% core_basins$core ~ "core not used in the all-core analyses (libs/cores.R)"
            ),
            q2_contrast = case_when(
                !used | !core %in% q2_cores ~ NA_character_,
                sapropel ~ "sapropel",
                setting == "lake" ~ "lake",
                core == "GeoB15105" ~ "euxinic marine context",
                core == "GeoB15104" & !young ~ "dysoxic post-sapropel marine"
            )
        ) |>
        select(label, sample, batch, core, basin, geographic_location, layer_class, water_column, setting, sapropel, event,
            toc, mo_al, hs, age_ka, young, damage_gate, role, q2_contrast, used, exclusion_reason,
            negative_control_extraction, negative_control_library) |>
        arrange(role == "negative control", !used, match(core, core_basins$core), core, age_ka)
    if (!is.null(file)) write_tsv(design, file, na = "")
    design
}
