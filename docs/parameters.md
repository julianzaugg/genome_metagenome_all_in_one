# Parameters

Every parameter is also documented via `nextflow run . --help` (rendered from
`nextflow_schema.json`). This doc adds the context `--help` can't show: which
of the four `--mode` tracks each flag applies to, what a step toggle
concretely skips or enables, and the requirements/conflicts between flags
that would otherwise surprise you at runtime. For database setup see
[databases.md](databases.md); for invocation/samplesheet basics see
[usage.md](usage.md).

## General / pipeline-level params

| Param | Default | What it does |
|-------|---------|---------------|
| `--mode` | — (required) | Which track to run: `illumina_metagenome`, `nanopore_metagenome`, `illumina_isolate`, `nanopore_isolate`, or `download_dbs`. |
| `--input` | — | Samplesheet CSV path. Not required for `--mode download_dbs`. |
| `--comparison_reads` | — | Samplesheet CSV of external reads to QC/host-remove and map against this run's final dereplicated bin representatives (and, for `illumina_metagenome`, the gene catalogue), for cross-cohort comparison; never assembled or binned. Columns: `sample`, `fastq_1`, `fastq_2` (`illumina_metagenome`) or `sample`, `long_reads` (`nanopore_metagenome`). Requires `--skip_binning false --skip_dereplication false`. Sample IDs must not collide with `--input`'s or `--comparison_assemblies`'s. See `docs/output.md`. |
| `--comparison_assemblies` | — | Samplesheet CSV (`sample`, `assembly`) of external, pre-binned assemblies whose predicted genes are folded into the expanded gene catalogue, for cross-cohort comparison — never binned. Both metagenome modes. Requires `--skip_gene_catalogue false`. Sample IDs must not collide with `--input`'s or `--comparison_reads`'s. See `docs/output.md`. |
| `--outdir` | `results` | Output directory. |
| `--publish_dir_mode` | `copy` | Nextflow `publishDir` mode (`symlink`, `link`, `copy`, `move`, …). |
| `--container_base` | — | Directory holding local `.sif` images for bespoke tools (Aviary, Dorado, GenomeSPOT). See [containers.md](containers.md). |
| `--aviary_container` | — | Optional explicit Aviary `.sif` path; if unset, `${container_base}/aviary_0.14.0.sif` is used. |
| `--tracs_container` | — | Optional TRACS image URI or `.sif` path; if unset the quay.io `tracs:1.1.4` biocontainer is used. Use TRACS >= 1.1.2: older builds were compiled with `-march=native` and crash with exit 132 on older CPUs. See [containers.md](containers.md). |

## Step toggles, by mode

All `--skip_*`/`--run_*` flags are booleans. A `--skip_*` flag defaults to
`false` (the step runs) unless noted; `--run_*` flags list their actual
default.

### Shared across all 4 modes

| Param | Default | What it skips/enables |
|-------|---------|------------------------|
| `--skip_qc` | `false` | FASTP (Illumina) or FASTPLONG (Nanopore, via long-read QC) read trimming. |
| `--skip_assembly` | `false` | Assembly: metaSPAdes (`illumina_metagenome`), Shovill (`illumina_isolate`), myloasm (`nanopore_metagenome`), Autocycler (`nanopore_isolate`). Downstream binning/mapping/gene-catalogue steps get an empty assembly channel if skipped. |
| `--skip_checkm` | `false` | CheckM2 completeness/contamination prediction. Required to be `false` when using `--reference_genomes`. |
| `--skip_taxonomy` | `false` | GTDB-Tk classification (+ name restoration for reference genomes). Must be `false` for `--reference_genomes_taxonomy`, `--marker_tree_include_references`, and `--run_marker_tree` to take effect. |
| `--skip_annotation` | `false` | Metagenome modes: DRAM annotation of the gene catalogue (`--dram_db` is not needed when this is skipped and `--run_dram_bins` is false). Isolate modes: Bakta + MLST + AMRFinderPlus + ISEScan together — these four can't be toggled independently in isolate modes. Conflicts with `--skip_comparative false` in isolate modes (comparative analysis needs Bakta's GFF/FAA output). |
| `--skip_mobile_elements` | `false` | The whole mobile-elements subworkflow: geNomad virus/plasmid prediction, CheckV quality assessment, and ANI-based clustering of both. |
| `--skip_read_mapping` | `false` | CoverM contig-level read mapping to sample assemblies (all modes), and in metagenome modes, CoverM genome-level mapping to representative/HQ/dereplicated genome sets. |
| `--skip_mapping_assessment` | `false` | The bases-mapped / percent-of-sequenced-bases metrics (`MAPPING_ASSESS`) computed alongside every CoverM read-mapping step above. Has no effect if `--skip_read_mapping` is set (there is nothing to assess). See `docs/output.md` for the metrics themselves. |
| `--run_checkm1` | `true` | CheckM1 `lineage_wf`, run alongside CheckM2. Feeds `--hq_quality_source` HQ classification. Requires `--checkm1_db`. |
| `--run_genomespot` | `true` | GenomeSPOT genome-trait prediction on every genome: all bins (metagenome, before dereplication) or each assembly (isolate). |
| `--run_barrnap` | `true` | Barrnap rRNA prediction on every genome: all bins (metagenome, before dereplication) or each assembly (isolate). |
| `--run_dram_bins` | `false` | Per-genome DRAM annotation + distillation on every bin (metagenome) or assembly (isolate), in addition to gene-catalogue DRAM annotation. |

### Metagenome-only (`illumina_metagenome` + `nanopore_metagenome`)

| Param | Default | What it skips/enables |
|-------|---------|------------------------|
| `--skip_sylph` | `false` | sylph read-level taxonomic profiling of raw reads. |
| `--skip_singlem` | `false` | SingleM community profiling of raw reads. |
| `--skip_host_removal` | `false` | Cleanifier host-read removal. Requires `--cleanifier_db` or `--host_ref` when enabled (errors otherwise). |
| `--skip_binning` | `false` | The entire Aviary binning block — and, because they're nested inside it, everything downstream too: CheckM, dereplication, genome read-mapping, taxonomy/QC, and the marker-gene tree. |
| `--skip_dereplication` | `false` | Cross-sample dereplication (`COVERM_CLUSTER`/`_HQ`/`_HQ_REF`); all bins are used as "representatives" instead. Must be `false` (with `--skip_binning false`) for `--reference_genomes`, `marker_tree_genome_source=hq_representatives`, and `--within_sample_dereplication` other than `none`. |
| `--skip_gene_catalogue` | `false` | Gene prediction (Pyrodigal on scaffolds) and the whole gene-catalogue subworkflow (CD-HIT clustering, CDS extraction, membership tabulation, optional DRAM annotation, and the expanded catalogue when `--reference_genomes`/`--comparison_assemblies` contribute proteins). Must be `false` when `--comparison_assemblies` is set. |
| `--skip_rpkm` | `false` | The RPKM subworkflow (gene coverage relative to single-copy SingleM marker coverage x100, via DIAMOND blastx of each sample's clean **R1** reads only; a gene present once per genome reads about 100). `illumina_metagenome` only. Requires `--skip_qc false` and either `--skip_assembly false` or `--skip_gene_catalogue false` (hard error otherwise). |
| `--within_sample_dereplication` | `none` | `sample`/`group` enables an independent within-sample or within-group dereplication path, reusing the pooled CheckM reports but clustering only that unit's own bins. Requires `--skip_binning false`. Independent of `--skip_dereplication` — see the schema description for the four across/within combinations. |
| `--run_nonpareil` | `true` (illumina) / `false` (nanopore) | Nonpareil sequencing-coverage/diversity estimation on host-removed clean reads (R1 only for paired reads). Off by default for `nanopore_metagenome`, since Nonpareil's redundancy model assumes low-error short reads; pass `--run_nonpareil true` to run it anyway. |
| `--run_marker_tree` | `false` | The marker-gene tree subworkflow (bac120/ar53 marker-protein alignment + closest/related GTDB reference selection + IQTree or VeryFastTree). Requires `--skip_taxonomy false`. See the `marker_tree_*` family below for tuning. |
| `--run_instrain` | `false` | inStrain strain-level comparison of samples against the shared cross-sample dereplicated reference set (bowtie2 -> profile -> compare -> summary), answering whether two samples carry the same strain. Requires `--skip_binning false --skip_dereplication false`. `illumina_metagenome` only. See the `strain_*` family below. |
| `--run_tracs` | `false` | TRACS strain/transmission comparison against the same shared reference set (build-db -> align -> combine -> distance -> cluster), giving pairwise SNP distances and transmission clusters. Builds its reference database from the pipeline's own MAGs, so no GTDB download is needed. Requires `--skip_binning false --skip_dereplication false`. Both metagenome modes; the only option for nanopore. |
| `--reference_genomes_taxonomy` | `false` | Classify `--reference_genomes` with GTDB-Tk alongside the MAGs. Requires `--reference_genomes` and `--skip_taxonomy false`. |
| `--marker_tree_include_references` | `false` | Place `--reference_genomes` in the marker-gene tree alongside the MAGs. Requires `--reference_genomes` and `--skip_taxonomy false`. |
| `--reference_genomes_in_catalogue` | `true` | Include `--reference_genomes` proteins in the expanded gene catalogue. Set `false` to keep references dereplication/strain-comparison-only (e.g. when they were themselves derived from `--comparison_assemblies`, to avoid double-counting the same genes). Only meaningful when `--reference_genomes` is set. |

### Isolate-only (`illumina_isolate` + `nanopore_isolate`)

| Param | Default | What it skips/enables |
|-------|---------|------------------------|
| `--skip_comparative` | `false` | The entire isolate-comparative subworkflow (FastANI, ParSNP+Gubbins, Panaroo(+IQTree), chewBBACA) across sample/reference comparison groups. |
| `--run_fastani` | `true` | FastANI within isolate-comparative. Only takes effect when `--skip_comparative false`. |
| `--run_parsnp` | `true` | ParSNP+Gubbins core-genome alignment within isolate-comparative. Only takes effect when `--skip_comparative false`. |
| `--run_panaroo` | `true` | Panaroo pangenome analysis within isolate-comparative. Only takes effect when `--skip_comparative false`. |
| `--run_chewbbaca` | `true` | chewBBACA cgMLST within isolate-comparative. Only takes effect when `--skip_comparative false`. |
| `--run_tree` | `true` | IQTree tree built from the Panaroo core-gene alignment. Only takes effect when `--run_panaroo` is also `true`. |

### Nanopore-only (`nanopore_metagenome` + `nanopore_isolate`)

| Param | Default | What it skips/enables |
|-------|---------|------------------------|
| `--skip_porechop` | `false` | Porechop adapter trimming inside long-read QC. |
| `--skip_dorado_polish` | `false` | Dorado long-read consensus polishing with its bacterial model (`--bacteria`) after assembly (Autocycler in isolate mode, myloasm in metagenome mode). |
| `--force_dorado_basecalling` | `false` | Forces POD5 → Dorado basecalling even when direct long-read FASTQ is also supplied for a sample. |
| `--skip_polypolish` | `false` | Polypolish short-read polishing of the long-read assembly, for samples that also carry `fastq_1`/`fastq_2` (others pass through). `nanopore_isolate`: after Dorado polish, before DNAapler. `nanopore_metagenome`: after Dorado polish, before Aviary, with `--careful`; short reads are used for nothing else in that mode. |

### HQ classification (shared, conditional on CheckM steps)

| Param | Default | What it does |
|-------|---------|---------------|
| `--hq_quality_source` | `either` | Which CheckM report(s) classify a bin as HQ (completeness − 3×contamination ≥ 50): `either` (passes in CheckM1 or CheckM2, whichever ran), `both` (passes in CheckM1 and CheckM2; needs `--run_checkm1 true --skip_checkm false`), `checkm1` or `checkm2`. Also used by the strain-reference filter. |

## Database / reference-path params

Most database paths (`--gtdbtk_db`, `--checkm2_db`, `--checkm1_db`,
`--singlem_metapackage`, `--sylph_db`, `--bakta_db`, `--dram_db`,
`--genomad_db`, `--checkv_db`, `--eggnog_db`, `--amrfinder_db`, `--host_ref`,
`--cleanifier_db`, `--cleanifier_nobjects`, `--genomespot_models`) are
documented with their tool and default in [databases.md](databases.md) — see
that table rather than duplicating it here.

Params not in that table:

| Param | Default | What it does |
|-------|---------|---------------|
| `--reference_genomes` | — | Directory of external reference genome FASTAs (metagenome modes). When set, references are dereplicated together with the HQ MAGs, reads are mapped to that combined set, and reference proteins are added to an expanded gene catalogue (+DRAM+RPKM). Requires `--skip_checkm false` and `--skip_dereplication false`. |
| `--reference_genome_extension` | `fasta,fa,fna,fasta.gz,fa.gz,fna.gz` | Comma-separated file extensions to glob under `--reference_genomes`. |
| `--reference_genomes_checkm2` | — | Optional CheckM2 `quality_report.tsv` covering the reference genomes; every reference must appear in it or the run fails. If unset, CheckM2 is run on the references directly. |
| `--download_db` | — | Comma-list of DB names to download (or `all`), written under `--db_outdir`. Only used with `--mode download_dbs`. |
| `--db_outdir` | `databases` | Where `--mode download_dbs` writes. |

## Tool-choice / algorithm params

| Param | Default | What it does |
|-------|---------|---------------|
| `--catalogue_identities` | `1.0,0.9` | Comma-separated CD-HIT identities for the gene catalogue; the first is the primary catalogue (used for CDS/membership/DRAM). |
| `--metaspades_singletons` | `false` | Also give metaSPAdes fastp's unpaired reads (a read whose mate failed QC; R1 + R2 combined) as `-s`, after their own single-end host removal, as `run_metaspades.sh` did with trimmomatic singletons. `illumina_metagenome` only; needs `--skip_qc false`. Samples with no singletons assemble paired-only. |
| `--rpkm_min_read_length` | `140` | Minimum selected R1 read length retained for RPKM DIAMOND blastx. This filtered R1 stream is also the per-sample total `N` used for both gene and marker RPKM. |
| `--sylph_profile_args` | — | Optional extra arguments for `sylph profile`. |
| `--marker_tree_builder` | `veryfasttree` | Tree builder for the metagenome marker-gene tree (`veryfasttree` or `iqtree`). |
| `--marker_tree_genome_source` | `representatives` | Which user genomes to place in the marker-gene tree: `representatives`, `hq_representatives` (HQ-first-then-dereplicated set, bypasses the completeness/contamination filter below), or `all_bins`. |
| `--marker_tree_min_completeness` | `90` | CheckM2 completeness threshold for genomes placed in the marker-gene tree. |
| `--marker_tree_max_contamination` | `5` | CheckM2 contamination threshold for genomes placed in the marker-gene tree. |
| `--marker_tree_use_closest` | `true` | Select closest reference genomes by GTDB-Tk tree topology. |
| `--marker_tree_use_related` | `true` | Select one reference per order sharing a bin's order but not its family. |
| `--marker_tree_closest_n` | `2` | Number of closest reference leaves per genome. |
| `--marker_tree_related_per_order` | `1` | Related references kept per order. |
| `--marker_tree_exclude_pattern` | — | Extra regex to exclude leaf names when selecting closest references. |
| `--marker_tree_reference_accessions` | — | Optional file of GB_/RS_ accessions to add to the marker-gene tree verbatim. |
| `--strain_genome_source` | `hq_representatives` | Which cross-sample genome set both strain tools map to: `hq_representatives` (HQ MAGs extracted from the full bin set then dereplicated), `hq_representatives_direct` (dereplicate first, then keep HQ representatives), `representatives` (any quality), `hq_ref_representatives` (HQ MAGs dereplicated with external `--reference_genomes`), or `references` (only the `--reference_genomes`, dereplicated among themselves at 95% ANI; no MAGs act as decoys, so prefer `hq_ref_representatives` unless you only care about known strains). All `hq_*` options need a CheckM report. |
| `--strain_include_comparison_reads` | `false` | Also map the `--comparison_reads` samples to the strain reference set and compare them pairwise with the main samples. Needs `--comparison_reads` and strain comparison enabled. |
| `--strain_min_completeness` | `90` | CheckM completeness threshold for the strain reference set (MIMAG high-quality), applied on top of `--strain_genome_source`. Incompleteness biases calls toward "same strain", the conservative direction. External `--reference_genomes` are scored against their own CheckM2 report; a genome absent from every report is kept. |
| `--strain_max_contamination` | `5` | CheckM contamination threshold for the strain reference set. Stricter than the pipeline HQ filter (`completeness - 3*contamination >= 50`) on purpose: contaminating contigs collect reads from unrelated populations and produce spurious SNPs, i.e. false "different strain" calls. |
| `--aviary_extra_binners` | — | Extra binner name(s) passed to Aviary recover's `--extra-binners` (e.g. `comebin` or `comebin maxbin2`). Metagenome modes only. |
| `--aviary_long_read_type` | `ont_hq` | Aviary `--long-read-type`. Only takes effect in `nanopore_metagenome` (no-op in `illumina_metagenome`, which always uses the paired-end read path). |
| `--long_read_type` | `ont_r10` | Autocycler read type. Used only by `nanopore_isolate`. |
| `--dorado_model` | `dna_r10.4.1_e8.2_400bps_sup@v5.2.0` | Dorado basecalling model, used when basecalling POD5 input. |
| `--dorado_barcode_kit` | — | Optional Dorado barcode kit name for POD5 basecalling/demux. |
| `--dorado_device` | `auto` | Dorado `--device` value (`auto`, `cuda:0`, `cpu`, …). |
| `--dorado_models_dir` | - | Folder of pre-downloaded Dorado models, passed as `--models-directory` to basecaller and polish. Unset: each task downloads its model (needs internet on the GPU node). See [containers.md](containers.md#dorado-models). |
| `--comparison_manifest` | — | Optional manifest assigning sample/reference rows to comparison groups. See [usage.md](usage.md#isolate-comparison-manifest). Isolate modes only. |
| `--samples_include` | — | Optional sample id list used only for fallback samplesheet-group comparisons. Isolate modes only. |
| `--chewbbaca_training_file` | — | Optional chewBBACA/Prodigal training file. Isolate modes only. |
| `--chewbbaca_cgmlst_thresholds` | `0.90 0.95 0.99 1` | Space-separated thresholds passed to chewBBACA `ExtractCgMLST`. Isolate modes only. |

### Not currently implemented

These three are accepted (they validate and won't error) but have no effect
— the pipeline always uses the first listed tool regardless of the value set:

| Param | Enum | Currently always uses |
|-------|------|------------------------|
| `--catalogue_clusterer` | `cdhit` / `mmseqs` | CD-HIT (no MMseqs2 path exists in the gene-catalogue subworkflow) |
| `--core_alignment` | `parsnp` / `snippy` | ParSNP, gated by `--run_parsnp` (no Snippy path exists) |
| `--tree_builder` | `iqtree` / `raxml` | IQTree, gated by `--run_tree` (no RAxML path exists; not to be confused with `--marker_tree_builder`, which is wired up) |

## Resource params

| Param | Default | What it does |
|-------|---------|---------------|
| `--max_cpus` | `16` | CPU ceiling applied to every process via `process.resourceLimits`. |
| `--max_memory` | `128.GB` | Memory ceiling applied to every process. |
| `--max_time` | `72.h` | Time ceiling applied to every process. |
| `--task_scratch` | `false` (`bunya`: `true`) | Where each task runs while working: `true` = the job's `$TMPDIR`, copying only declared outputs back to the work directory; `false` = directly in its work directory; or a path, in which each task gets a temporary folder. |

Finer-grained tuning (per-label CPU/memory in `conf/base.config`, or
tool-specific `ext.args` in `conf/modules.config` that aren't exposed as a
`--param`, e.g. dereplication ANI threshold, read-mapping identity
thresholds) isn't controlled by a flag — edit those config files directly.
See the "I want to change X" table in [configuration.md](configuration.md).

## Worked examples

```bash
# Metagenome run skipping SingleM/mobile-elements profiling, and disabling RPKM
nextflow run . -profile bunya --mode illumina_metagenome \
  --input samplesheet.csv --outdir results \
  --skip_singlem true --skip_mobile_elements true --skip_rpkm true

# Isolate run with only FastANI + chewBBACA in the comparative step
# (ParSNP and Panaroo, and the tree that depends on Panaroo, turned off)
nextflow run . -profile bunya --mode illumina_isolate \
  --input samplesheet.csv --outdir results \
  --run_parsnp false --run_panaroo false

# Follow-up cohort: map its reads against this run's bins/gene catalogue, and fold a
# prior study's assemblies' genes into the expanded catalogue -- without assembling
# or binning either external dataset. References here were derived from the same
# comparison assemblies, so they're excluded from the catalogue to avoid double-counting.
nextflow run . -profile bunya --mode illumina_metagenome \
  --input samplesheet.csv --outdir results \
  --reference_genomes refs/ --reference_genomes_in_catalogue false \
  --comparison_reads comparison_reads.csv \
  --comparison_assemblies comparison_assemblies.csv
```
