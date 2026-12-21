# CLAUDE.md

Concise guide for working in this repo. Keep this file minimal.

## What this is
`gmaio` — one Nextflow DSL2 pipeline, four `--mode` tracks:
`illumina_metagenome`, `nanopore_metagenome`, `illumina_isolate`,
`nanopore_isolate`. nf-core-*style* but standalone. Containers only.

## Repo map
- `main.nf` — entry; routes on `params.mode` to a `workflows/*.nf`.
- `workflows/` — one file per mode.
- `subworkflows/local/` — reusable step groups (qc, profiling, assembly, binning, …).
- `modules/local/` — bespoke tool wrappers (Aviary, autocycler, myloasm, dorado, sylph, cleanifier, DRAM, chewbacca, checkv_cluster, …).
- `modules/nf-core/` — installed via `nf-core modules install`.
- `bin/` — helper scripts (python/R), on `PATH` inside processes.
- `conf/` — `base`, `modules` (ext.args + publishDir), `containers`, `bunya`, `bunya_gpu`, `local`, `test`.
- `assets/schema_*.json` — samplesheet validation (main + `--comparison_reads` /
  `--comparison_assemblies`). `nextflow_schema.json` — params.

## Run
Use Nextflow **26.10.x** (`manifest.nextflowVersion = '!>=26.10.0'`), pinned with `export NXF_VER=26.10.8` and the Nextflow launcher (not a site module).
Scripts and config follow the strict syntax: keep `nextflow lint .` free of errors (top-level helpers are functions, not closures; no `switch`; `channel.`, not `Channel.`).
Parameters: defaults in `nextflow.config` (and profiles), types in the `params {}` block of `main.nf`, docs in `nextflow_schema.json`.
A new parameter goes in all three; the typed block is what converts command-line values (`--skip_x false` to a real `false`) and rejects unknown ones.
```bash
# wiring check, no real tools (needs DB params set, e.g. on a server)
nextflow run . -profile test,local --mode illumina_metagenome \
  --input assets/samplesheets/illumina_metagenome.csv -stub
# laptop check without databases: skip the steps that require reference DBs
nextflow run . -profile test,local --mode illumina_metagenome \
  --input assets/samplesheets/illumina_metagenome.csv -stub \
  --skip_host_removal true --skip_assembly true --skip_binning true \
  --skip_gene_catalogue true --skip_mobile_elements true --skip_rpkm true
# laptop/Codex local check: avoid the Nextflow 23.10.1 wrapper + Java 21 issue
NXF_PLUGINS_MODE=prod NXF_PLUGINS_DIR=$HOME/.nextflow/plugins \
  java -jar $HOME/.nextflow/framework/24.10.5/nextflow-24.10.5-one.jar run . \
  -profile test,local --mode illumina_metagenome \
  --input assets/samplesheets/illumina_metagenome.csv -stub \
  --skip_host_removal true --skip_assembly true --skip_binning true \
  --skip_gene_catalogue true --skip_mobile_elements true --skip_rpkm true
# real
nextflow run . -profile bunya --mode <mode> --input samplesheet.csv --outdir results
```

## Output directory numbering (`conf/modules.config`)
All `publishDir` paths use an `NN_name` prefix in execution order. A process used by
several modes looks its dir up per mode: `[illumina_metagenome: '01_fastp', ...][params.mode]`.
Numbers must be unique **within each mode** (a family like `08_dereplicated_bins` /
`08_dereplicated_hq_bins` shares one number). Each metagenome mode has its own numbering;
the two isolate modes share one scheme. After adding or renaming any `publishDir`,
stub-run each affected mode and check the published numbers:
```bash
ls results_test | grep -oE '^[0-9]+_[a-z]+' | sed 's/_.*//' | sort | uniq -c | awk '$1>1'
```
Inspect any repeated number (it is fine only for one family). Update
`docs/output.md` to match whenever numbers change.

## Conventions
- Tool flags live in `conf/modules.config` as `ext.args`, never hard-coded in process bodies.
- Containers set per-process in `conf/containers.config` (biocontainer URI or local `.sif`).
- Steps are toggled with `--skip_*` / `--run_*` params; subworkflows guarded by `if`.
- Cross-sample steps (dereplication, GTDB-Tk, gene catalogue, pangenome, ANI) use
  `.collect()`; group-scoped comparisons use `groupTuple()` on the `group` column.
- Hybrid: a Nanopore sample may also have `fastq_1/2`; `meta.has_short_reads` gates
  short-read-dependent steps (e.g. polypolish) per-sample.

## Setup before a real run (see docs/)
- Provide `.sif` paths for bespoke tools — `docs/containers.md`.
- Set DB params (GTDB-Tk, CheckM2, singlem, bakta, DRAM, geNomad, CheckV, host) or
  run `--mode download_dbs` — `docs/databases.md`.
- On Bunya: run Nextflow in a Slurm head job (no apptainer on login nodes); account/QoS via `--slurm_account`/`--slurm_qos` - `docs/bunya.md`.
