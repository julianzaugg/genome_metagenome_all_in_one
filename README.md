# gmaio — genome & metagenome all-in-one

> Personal pipeline for my own metagenomics/genomics work, built around ACE's
> Bunya HPC setup. Not an officially maintained or supported tool - expect it
> to change without notice.

A single Nextflow (DSL2) pipeline consolidating four analysis tracks:

| `--mode`               | Platform | Sample type | Status (v1)        |
|------------------------|----------|-------------|--------------------|
| `illumina_metagenome`  | Illumina | metagenome  | **built end-to-end** |
| `nanopore_metagenome`  | Nanopore | metagenome  | **built end-to-end** |
| `illumina_isolate`     | Illumina | isolate     | **built end-to-end** |
| `nanopore_isolate`     | Nanopore | isolate     | **built end-to-end** |

It is **nf-core-style but standalone** — modules/subworkflows layout, samplesheet
schema, `nf-schema` param validation — without nf-core governance. Reuses
nf-core/modules where they exist; bespoke tools (Aviary, autocycler, myloasm,
dorado, sylph, cleanifier, DRAM, chewbacca, …) are custom local modules.

**Containers only.** Reused nf-core modules and most bespoke wrappers pull
biocontainers from a registry; the few unpackaged tools use local `.sif` images
on a shared path. See
[docs/containers.md](docs/containers.md).

## Quick start

```bash
# Stub dry-run (no real tools, validates wiring)
nextflow run . -profile test --mode illumina_metagenome \
  --input assets/samplesheets/illumina_metagenome.csv -stub

# Real run on the local /srv server; host removal is enabled by default
nextflow run . -profile local --mode illumina_metagenome \
  --input samplesheet.csv --outdir results \
  --host_ref /srv/db/host/host.fa.gz

# Real run on Bunya: inside a Slurm head job, never on a login node
# (template: assets/bunya/run_gmaio.slurm; see docs/bunya.md)
sbatch assets/bunya/run_gmaio.slurm
```

## Profiles

- `bunya` - Bunya HPC, SLURM executor (primary target); account and QoS from `--slurm_account` (default `a_ace`) and `--slurm_qos` (default `normal`). See [docs/bunya.md](docs/bunya.md).
- `bunya_gpu` - adds GPU jobs for the dorado steps (`gpu_cuda`, `gpu` QoS; GPU request from `--bunya_gpu_options`).
- `local` — the `/srv` Linux server (local executor).
- `test` — tiny resources + bundled mini data for development.

## Documentation

- [docs/configuration.md](docs/configuration.md) — what each config file is and what to edit for setup.
- [docs/usage.md](docs/usage.md) — per-mode usage and the samplesheet spec (incl. hybrid long+short).
- [docs/parameters.md](docs/parameters.md) — every parameter, grouped and broken down by `--mode`.
- [docs/databases.md](docs/databases.md) — DB params and the optional download workflow.
- [docs/containers.md](docs/containers.md) — `.sif` image checklist.
- [docs/output.md](docs/output.md) — output layout (mirrors the numbered-dir convention).

See [CLAUDE.md](CLAUDE.md) for a concise repo map and conventions.
