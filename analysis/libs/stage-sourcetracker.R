# Stage 3: SourceTracker.
#
# The SourceTracker2 fits are frozen inputs: the Gibbs sampling seed was not
# recorded, so a rerun gives different proportions.

stage_sourcetracker <- function(inputs, samples) {
  mixing <- function(panel) {
    tidy_mixing(
      read_input(paste0("sourcetracker_", panel, "_proportions"), inputs),
      read_input(paste0("sourcetracker_", panel, "_sd"), inputs)
    )
  }
  events <- distinct(samples$sample_key, sample = internal_name_by_dom, label_fig)
  global <- label_biomes(mixing("global")) |>
    left_join(events, by = "sample", relationship = "many-to-one")

  global_inputs <- c("sourcetracker_global_proportions", "sourcetracker_global_sd")
  note <- "Proportions describe resemblance to the source panel, not geographic provenance."
  list(
    sourcetracker_global = supp_table(
      "sourcetracker_global", global,
      "SourceTracker mixing proportions and standard deviations, global source panel",
      "passthrough", c(global_inputs, "sample_metadata"), note
    ),
    sourcetracker_s5 = supp_table(
      "sourcetracker_s5", mixing_wide(global),
      "SourceTracker mixing proportions by sample",
      "passthrough", global_inputs, note
    ),
    sourcetracker_event_ranges = supp_table(
      "sourcetracker_event_ranges", mixing_ranges(global),
      "Range of SourceTracker percentages across the samples of each event",
      "derived", c(global_inputs, "sample_metadata"), note
    ),
    sourcetracker_mediterranean = supp_table(
      "sourcetracker_mediterranean", mixing("mediterranean"),
      "SourceTracker mixing proportions and standard deviations, Mediterranean source panel",
      "passthrough",
      c("sourcetracker_mediterranean_proportions", "sourcetracker_mediterranean_sd"), note
    ),
    sourcetracker_accessions = supp_table(
      "sourcetracker_accessions",
      source_accessions(
        read_input("sourcetracker_global_map", inputs),
        read_input("sourcetracker_mediterranean_map", inputs),
        read_input("sourcetracker_public_metadata", inputs)
      ),
      "Public metagenomes used as SourceTracker sources and comparison samples",
      "derived",
      c("sourcetracker_global_map", "sourcetracker_mediterranean_map", "sourcetracker_public_metadata")
    )
  )
}
