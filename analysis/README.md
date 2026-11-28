# Analysis

R code that rebuilds the figures and supplementary tables from versioned
inputs, one script per part of the paper. Run from this directory, in order,
after extracting `data.tar.gz` and `results.tar.gz` here (see the top-level
README).

| Script | Part of the paper | Outputs |
|---|---|---|
| `01--samples.R` | Samples, sequencing and controls | Supplementary Tables 1, 1b, 1c, 2 and 3; Extended Data Figs 1 and 2 |
| `02--community-damage.R` | Damage and community | Supplementary Tables 4, 4b and 4c; Fig. 1a,b |
| `03--sourcetracker.R` | Source tracking | Supplementary Tables 5 and 5b; Fig. 1d; Extended Data Fig. 3 |
| `04--viruses.R` | Viruses | Supplementary Tables 8a–8i; Fig. 5a, b and d |
| `05--carbon-metabolism.R` | Carbon metabolism | Supplementary Tables 6, 7a–7c, 9, 10a, 10b, 11 and 12; Figs 3 and 4; Extended Data Figs 4–6 |
| `06a`–`06d` | Taxonomic turnover and functional recurrence | Fig. 2; the results behind Supplementary Table 12 |
| `07--supplementary-tables.R` | Supplementary workbooks | one TSV per workbook tab |

## Scripts 01–05: tables by part

```sh
for s in scripts/0[1-5]--*.R; do Rscript "$s"; done
```

`--data-dir` (default: this directory, or `$SAPROPEL_DATA_DIR`) holds the
files listed in `inputs.tsv`; `--out` is the output root (default: `output`).
Every input is checked against its SHA-256 before use; a missing or changed
file stops the build. Each script writes `output/<NN>-<part>/`, which must
not exist, with:

- `tables/Table_<N>_<id>.rds` and `.tsv.gz`, one pair per table, where `<N>` is the Supplementary Table number cited in the manuscript (`libs/tables.R`); tables not cited are named `<id>` only
- `tables.tsv`: title, kind, size and inputs of each table
- `files.tsv`: SHA-256 of every file written
- `inputs.tsv`: the inputs used, with their SHA-256
- `session-info.txt`

A script rebuilds in memory the earlier parts it depends on (samples for all;
damage assignments for viruses and carbon metabolism) and writes only its own
tables. Script 01 also draws Extended Data Fig. 1 from Supplementary Table 1b
(`figures/ed_fig1_core_reflectance.pdf` and `.png`) and Extended Data Fig. 2 from Supplementary Table 1c
to `figures/ed_fig2_organic_matter.pdf` and `.png`. Script 02 draws Fig. 1a,b
(`figures/fig1a_damage_by_domain` and `figures/fig1b_ani_damage`), and script 03 draws
Fig. 1d (`figures/fig1d_sourcetracker`) and Extended Data Fig. 3
(`figures/ed_fig3_sourcetracker_projection`). Script 05 draws the photosynthesis and
DV-Chl a/Chl a panels of Fig. 3 (`figures/fig3_photosynthesis` and
`figures/fig3_chlorophyll_ratio`), and the nitrogen-fixer, heterocyst glycolipid and
d15N panels of Fig. 4 (`figures/fig4_nitrogen_fixers`,
`figures/fig4_heterocyst_glycolipids` and `figures/fig4_glycolipids_d15n`), and the
trajectory panels of Extended Data Figs 4 and 5 (`figures/ed_fig4a`–`d_*` and
`figures/ed_fig5a`–`d_*`) and Extended Data Fig. 6
(`figures/ed_fig6_community_synthesis`). Script 04 draws Fig. 5a, b and d
(`figures/fig5a_viral_references`, `figures/fig5b_viral_hosts` and
`figures/fig5d_viral_gene_functions`). Each figure is written as PDF and PNG.
The samples in Figs 1 and 5 are ordered by Ward clustering of their community
composition. The panels were arranged into the published figures by hand.

## Scripts 06a–06d: Fig. 2

```sh
Rscript scripts/06b--module-permutation-nulls.R
OPENBLAS_NUM_THREADS=1 Rscript scripts/06c--read-level-permutation-nulls.R
Rscript scripts/06d--fig2-turnover-function.R
```

Each script states its inputs and outputs in its header. Helpers are in
`libs/figures/` and the function guilds in `config/function_sets.tsv`.
Inputs are listed with their SHA-256 in `figure-inputs.tsv`. Script 06a
computed the damaged abundance (`results/damaged_*`) and the library table
(`config/sample_design.tsv`) from project-wide inputs covering other cores;
only their rows for the libraries and negative controls of this study are
distributed, so the figure is rebuilt from script 06b. The seven sapropel
libraries (S1, S3 and S5 two each, S6 one) are the units of comparison.
`scripts/extra/06c-a`–`06c-d` record how the DART read-level counts were made
from the DART output and the read mappings; set the directory variables
they name before running them. Scripts 06b and 06c use 1000 permutations with
fixed seeds; each script writes its input SHA-256, seeds and R version to
`results/*_provenance.tsv`. The figure is written to
`figures/fig2_turnover_function.pdf` and `.png`.

## Script 07: supplementary workbooks

```sh
Rscript scripts/07--supplementary-tables.R
```

Reads the tables of scripts 01–05 and writes `output/supplementary-tables/`:
`sheets/<tab>.tsv`, one per supplementary workbook tab, laid out as printed
(title, legend, a blank line, readable headers, then rows; `libs/sheets.R`),
and `sheets.tsv`, the table behind each tab. Values are those of the tables,
with codes spelled out (events S1–S6/NS, host categories, damage-fit status)
and age in ka.

## Inputs

`inputs.tsv` lists each input with a `kind`:

- `primary`: sample and site metadata, taken as is
- `curated`: tables compiled by the authors, taken as is and kept in
  `curated/`
- `pipeline_output`: products of the Snakemake workflows in `../wf/`
- `frozen_result`: earlier analysis results that cannot be recomputed
  exactly (see below)

Recalculation starts from these files. Read mapping and gene prediction are
not rerun here.

The damage-curve fits are frozen. Their permutation p-values were computed
without a seed, so a refit gives slightly different classes near the
p = 0.1 cutoff. `checks/refit-damage.R` refits with a fixed seed and reports
how many fits change class and how far the damage threshold moves.

The SourceTracker2 mixing proportions are frozen for the same reason: the
Gibbs sampling seed was not recorded.

The SAP predictions and the per-genome CAZy gene counts (dbCAN consensus of
two of three tools) are frozen per-genome results; the model and the
annotation searches are not rerun here. The tables weight them by the
community abundances computed here.

The DiSCo DsrA and DsrB calls (Supplementary Table 7a), the oxygen-signature
abundances (Supplementary Table 11) and the carrier-genus turnover by guild
(Supplementary Table 12g) are frozen results. Supplementary Table 12a–12f is
formatted from the outputs of scripts 06b–06d. Those outputs are registered
under the `frozen_result` kind so that script 05 does not depend on the
permutation runs; rerunning scripts 06b–06d with their fixed seeds rewrites
the same files.

## Tables

Each table records whether it is computed here (`derived`), copied from a
pipeline output (`passthrough`) or taken as supplied (`curated`).

| Script | Tables |
|---|---|
| 01 Samples and controls | sample key, removed libraries, sequencing summary, control taxa, control contaminants, geochemistry, core colour scans, high-resolution organic matter, Extended Data Figs 1 and 2 |
| 02 Damage and community | damage assignments, reference-level community, eukaryote damage (all libraries, paper samples, summary), Fig. 1a, b |
| 03 Source tracking | mixing proportions for the global and Mediterranean source panels, Supplementary Table 5, ranges by event, public source and comparison metagenomes (Supplementary Table 5b), Fig. 1d, Extended Data Fig. 3 |
| 04 Viruses | viral references, iPHoP hosts (Supplementary Tables 8a, 8e, 8f, 8i), DART authentication (Supplementary Table 8c), authenticated proteins (Supplementary Table 8d), selected viral functions (Supplementary Table 8b), host-family counts (Supplementary Table 8g), authentication crosswalk (Supplementary Table 8h), Fig. 5a, b and d |
| 05 Carbon metabolism | bulk pigments (Supplementary Table 6), DiSCo Dsr screen and the selected oxidative Dsr references (Supplementary Tables 7a–7c), SAP predictions of reference genomes (Supplementary Table 9), damaged-read CAZy support (Supplementary Table 10a), abundance-weighted CAZy copies of reference genomes (Supplementary Table 10b), oxygen-signature sensitivity (Supplementary Table 11), taxonomic turnover and functional recurrence (Supplementary Table 12), Figs 3 and 4, Extended Data Figs 4–6 |

## Tests

```sh
SAPROPEL_DATA_DIR=$PWD \
SAPROPEL_EXPECTED_DIR=/path/to/expected/tables \
SAPROPEL_SUPPLEMENT_DIR=/path/to/supplementary/workbooks \
  Rscript -e 'testthat::test_dir("tests/testthat")'
```

Unit tests run without data. With the data, each table is compared with
`<table id>.rds` in `SAPROPEL_EXPECTED_DIR`, and the tables printed in the
supplementary workbooks (`sup_table_*.xlsx`) with their sheets in
`SAPROPEL_SUPPLEMENT_DIR`. Tests whose directory is not set are skipped.

## Packaging

`.scripts/subset_inputs.R SOURCE DEST` restricts project-wide inputs to the
libraries and viral references of this study, keeping kept lines byte-identical.
`.scripts/hash_inputs.sh DATA_DIR` rewrites the SHA-256 and size columns of
`inputs.tsv`. `.scripts/build-archives.sh SOURCE DEST` copies every file in `inputs.tsv` and
`figure-inputs.tsv` from
`SOURCE`, checks its SHA-256 and writes `data.tar.gz` and `results.tar.gz`.
