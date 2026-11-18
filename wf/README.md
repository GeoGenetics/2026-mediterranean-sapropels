# Workflows

Snakemake pipelines that produce the intermediates consumed by the R code in
`../analysis/`.

| Dir | Pipeline |
|-----|----------|
| `taxonomy/` | Read preprocessing, Bowtie2 mapping, filterBAM reassign and filter, metaDMG-cpp LCA and damage |
| `derep/` | fqdup dereplication of the renamed reads of `taxonomy/` |
| `function/` | DART gene prediction and damage annotation, MMseqs2 KEGG/dbCAN/IMG-VR search, anvi'o modules |

Run in this order: `taxonomy`, `derep`, `function`.

```bash
cd taxonomy  # then derep, then function
snakemake --configfile config/config.yaml --use-conda --cores <N>
```

`wdir` is an empty working directory for the run. The sample sheet
(`sample_file_read`) has the columns `label` and `file`; `file` is the read
file name inside `sdir`.

## Taxonomy

`taxonomy/config/config.yaml` holds the settings of the study run; replace the
`/path/to` placeholders. With them the workflow writes the six files of
`analysis/data/sequencing/` and `analysis/data/taxonomy/{lca,damage}/`:

| Output | Analysis input |
|---|---|
| `stats/all.stats-{initial,extension,derep}-summary.tsv.gz` | `data/sequencing/stats-*.tsv.gz` |
| `taxonomic-profiling-reassign-summary/standard/k1000/94/tp-lca.summary.tsv.gz` | `data/taxonomy/lca/lca-summary.tsv.gz` |
| `taxonomic-profiling-reassign-summary/standard/k1000/94/tp-mapping.summary.tsv.gz` | `data/taxonomy/lca/mapping-summary.tsv.gz` |
| `taxonomic-profiling-reassign-damage-lca/standard/k1000/94/tp-damage.tsv.gz` | `data/taxonomy/damage/lca-damage.tsv.gz` |

The analysis inputs keep the rows of the study libraries; the `file` column of
the read statistics keeps the file name only.

Reference database: `hires-organelles-viruses-smags` (`tax-db.tar.gz`, see the
main README). Point `bowtie2_tp_db`, `tp_sizes`, `tp_*` and `ngsdmg_*` at the
extracted archive.

Tools of the study run:

| Tool | Version | Source |
|---|---|---|
| Bowtie2 | 2.5.0 | set `bowtie2_bin` |
| filterBAM (bam-filter) | 1.4.3 | install separately (see below); set `filter_bam_bin` |
| metaDMG-cpp | v0.4-57-gbf646e6 | <https://github.com/metaDMG-dev/metaDMG-cpp>, built from source; set `ngsdmg_bin` |
| Picard | MarkDuplicates | set `picard_jar` |
| samtools, seqkit (mapping) | 1.16.1, 2.3.1 | `envs/bam-filter.linux-64.pin.txt` |
| BBTools (tadpole, loglog), seqkit, vsearch | 39.01, 2.3.1, 2.22.1 | `envs/qc.linux-64.pin.txt` |

The `*.linux-64.pin.txt` files list the exact packages of the conda
environments of the study run; Snakemake installs them instead of resolving
the `.yaml` files. bam-filter 1.4.3 does not pin its dependencies, and some of
them no longer build from source, so it is not installed by the workflow.
Its declared dependency `python-datatable` has no build for Python 3.9 and
does not compile with current compilers; install the dependencies from conda
(`datatable` 1.1.0 from conda-forge in its place) and bam-filter without
dependencies:

```bash
conda env create -n filterbam -f taxonomy/envs/filterbam.yaml
conda run -n filterbam pip install --no-deps bam-filter==1.4.3
# filter_bam_bin: <conda prefix>/envs/filterbam/bin/filterBAM
```

Main settings: Bowtie2 `-k 1000` with `tp_bowtie2_parms`; filterBAM reassign
`-A 92 -i 0 -n 3`; filterBAM filter `-a 94 -A 92 -e 0.6 -n 3`; metaDMG-cpp `lca`
at genus rank (`--how_many 25 --sim_score_low 0 --sim_score_high 1.0
--weight_type 1`) followed by `dfit` (`--nbootstrap 20 --doboot 1 --lib ds
--seed 1234`) and `aggregate`.

## Dereplication

`derep/` runs `fqdup extend --no-damage`, `fqdup sort --fast` of the reads and
of their extended copies, `fqdup derep_pairs` and `fqdup derep` on each renamed
read file of `taxonomy/` (`results/read-renamed/<label>.fq.gz`). It writes
`<label>.derep.fq.gz` and `<label>.clusters.tsv.gz`.

fqdup: <https://github.com/genomewalker/fqdup>, commit bd77417, built from
source; set `fqdup_bin`.

## Function

`function/` reads `<label>.derep.fq.gz` from `derep/`. The sample sheet has the
columns `label` and `file`; outputs are named by the first ten characters of the
MD5 of the label. With the settings in `config/config.yaml` it writes:

| Output | Analysis input |
|---|---|
| `dart-dbcan-damage/<hash>.gene_summary.tsv` | `data/function/dbcan-damaged/` |
| `dart-kegg-anvio-damaged/<hash>_modules.txt` | `data/function/dart-kegg-anvio-damaged/` |
| `dart-viral-damage/<hash>.gene_summary.tsv`, `dart-viral-damage/<hash>/viral_emi.functional.tsv` | `results/virome/` |
| `dart-kegg/<hash>.hits.tsv.gz` | input of `analysis/scripts/extra/` (read-level KO counts of Fig. 2) |

Tools of the study run:

| Tool | Version | Source |
|---|---|---|
| DART | 1.0.4-59-g30ed794 | <https://github.com/genomewalker/dart>, built from source; set `dart_bin` |
| MMseqs2 | 14.7e284 | bioconda; set `mmseqs_bin` |
| anvi'o | 8 | `envs/anvio.yaml` |

Databases: KEGG genes clustered at 90% identity and 80% coverage
(`kegg_genes-i0.9-c0.8`) with its KO list, dbCAN CAZyDB.08062022 and IMG/VR v4
high-confidence proteins (`IMGVR_all_proteins-high_confidence_derepG`), each as
an MMseqs2 database, and the VTML20 substitution matrix.
