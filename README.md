# Mediterranean sapropel microbial communities

Analysis code and workflows for Fernandez-Guerra et al. 2026: sedimentary
DNA from eastern Mediterranean sapropels, authenticated by DNA damage.

## Repository structure

```
.
├── analysis/
│   ├── scripts/            # one R script per part of the paper (01-07)
│   │   └── extra/          # DART read-to-KO extraction behind the read-level profiles of Fig. 2
│   ├── libs/               # R functions, one file per topic; libs/figures/ for the figures
│   ├── config/             # library design and function guilds used by Fig. 2
│   ├── curated/            # tables compiled by the authors (geochemistry, core colour scans, high-resolution organic matter, Pfam categories and their biological processes, chlorophyll ratios and bulk pigments, heterocyst glycolipids and d15N)
│   ├── checks/             # checks that are not part of the build (seeded damage refit)
│   ├── tests/              # unit and parity tests
│   ├── inputs.tsv          # every input of the supplementary tables with its SHA-256
│   ├── figure-inputs.tsv   # every input of Fig. 2 with its SHA-256
│   ├── package-versions.tsv
│   ├── environment.yml     # R 4.2.2 and system libraries (conda)
│   └── .scripts/           # packaging utilities (build-archives.sh, subset_inputs.R, hash_inputs.sh, install-packages.R)
└── wf/
    ├── taxonomy/           # read preprocessing, Bowtie2 mapping, filterBAM, metaDMG-cpp LCA and damage
    ├── derep/              # fqdup read dereplication, input of the function workflow
    └── function/           # DART gene prediction and damage, MMseqs2 KEGG, dbCAN and IMG/VR, anvi'o modules
```

## Data

Raw reads are deposited at the European Nucleotide Archive under accession
`PRJEB_TBD`.

Input data and intermediate results are available as two archives:

- http://files.metagenomics.eu/2026-mediterranean-sapropels/data.tar.gz
- http://files.metagenomics.eu/2026-mediterranean-sapropels/results.tar.gz

Extract both into the `analysis/` directory:

```bash
cd analysis
wget http://files.metagenomics.eu/2026-mediterranean-sapropels/data.tar.gz
wget http://files.metagenomics.eu/2026-mediterranean-sapropels/results.tar.gz
tar xzf data.tar.gz
tar xzf results.tar.gz
```

Every file is listed with its SHA-256 in `analysis/inputs.tsv` (supplementary
tables) and `analysis/figure-inputs.tsv` (Fig. 2).

The taxonomic reference database (`hires-organelles-viruses-smags`) used by
`wf/taxonomy/` is available at https://doi.org/10.17894/ucph.8d3d3ae4-5fe7-45c7-b300-0d09b1bae77d (`tax-db.tar.gz`).

The results can also be browsed at https://sapropels.paleogenomics.eu.

## R analysis scripts

One script per part of the paper, run in order from the `analysis/`
directory. See [`analysis/README.md`](analysis/README.md) for inputs,
outputs and tests.

| Script | Part of the paper | Outputs |
|---|---|---|
| `01--samples.R` | Samples, sequencing and controls | Supplementary Tables 1, 1b, 1c, 2 and 3; Extended Data Figs 1 and 2 |
| `02--community-damage.R` | Damage and community | Supplementary Tables 4, 4b and 4c; Fig. 1a,b |
| `03--sourcetracker.R` | Source tracking | Supplementary Tables 5 and 5b; Fig. 1d; Extended Data Fig. 3 |
| `04--viruses.R` | Viruses | Supplementary Tables 8a–8i; Fig. 5a, b and d |
| `05--carbon-metabolism.R` | Carbon metabolism | Supplementary Tables 6, 7a–7c, 9, 10a, 10b, 11 and 12; Figs 3 and 4; Extended Data Figs 4–6 |
| `06a--damaged-abundance.R` | Taxonomic turnover and functional recurrence | damaged prokaryote abundance per library (outputs distributed, see below) |
| `06b--module-permutation-nulls.R` | | KEGG module trait-label permutation tests and event-pair distances (Supplementary Table 12c, e, f) |
| `06c--read-level-permutation-nulls.R` | | read-level (DART KEGG) version of the 06b tests (Supplementary Table 12d) |
| `06d--fig2-turnover-function.R` | | Fig. 2 (and Supplementary Table 12a, b) |
| `07--supplementary-tables.R` | Supplementary workbooks | one TSV per workbook tab, from the tables of scripts 01–05 |

```bash
cd analysis
for s in scripts/0[1-5]--*.R; do Rscript "$s"; done
Rscript scripts/06b--module-permutation-nulls.R
OPENBLAS_NUM_THREADS=1 Rscript scripts/06c--read-level-permutation-nulls.R
Rscript scripts/06d--fig2-turnover-function.R
Rscript scripts/07--supplementary-tables.R
```

Script 06a computed the damaged prokaryote abundance of every library from
project-wide inputs that also cover other cores. Its outputs for the
libraries of this study are distributed in `results.tar.gz`
(`results/damaged_*`, and `config/sample_design.tsv` in this repository), so
Fig. 2 is rebuilt from script 06b onwards. Permutation seeds are fixed in the
scripts and recorded in `results/*_provenance.tsv`.

## Workflows

Snakemake pipelines with the settings of the study run in `wf/*/config/`
(replace the `/path/to` placeholders). See [`wf/README.md`](wf/README.md) for
tool versions and outputs.

### Taxonomic profiling (`wf/taxonomy/`)
Read renaming, extension and dereplication, Bowtie2 mapping to the
`hires-organelles-viruses-smags` database, filterBAM reassign and filter, and
metaDMG-cpp LCA and damage. Produces the sequencing statistics, mapping
summary, LCA summary and damage tables listed in `analysis/inputs.tsv`.

### Read dereplication (`wf/derep/`)
fqdup extension-aware dereplication of the renamed reads of `wf/taxonomy/`.

### Functional profiling (`wf/function/`)
DART gene prediction and damage annotation on the dereplicated reads, MMseqs2
search against KEGG, dbCAN and IMG/VR, and anvi'o module estimation on the
damaged KEGG proteins.

## Requirements

- R 4.2.2 with the package versions in `analysis/package-versions.tsv`.
  From `analysis/`: `mamba env create -f environment.yml`, `conda activate
  mediterranean-sapropels`, then `Rscript .scripts/install-packages.R`.
- Snakemake ≥ 6.0, conda/mamba
- DART: <https://github.com/genomewalker/dart>
- fqdup: <https://github.com/genomewalker/fqdup>
- metaDMG-cpp: <https://github.com/metaDMG-dev/metaDMG-cpp>

## License

MIT (see `LICENSE`).

## Citation

Fernandez-Guerra A. et al. (2026). Manuscript in preparation.
