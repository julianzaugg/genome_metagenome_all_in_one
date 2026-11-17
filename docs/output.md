# Output

Outputs are published under `--outdir` in numbered directories mirroring the
bash-pipeline convention.
Numbers follow execution order and are unique within a mode.
Each metagenome mode has its own numbering.
The two isolate modes share one scheme, so each has a few gaps (for example
`illumina_isolate` has no `01`-`03`, which belong to nanopore read QC).
`conf/modules.config` holds the same layout as a per-mode lookup on every
`publishDir`; keep the two in sync.

Illumina metagenome layout:

```
00_read_stats/          # seqkit stats --tabular --all per stage + read_stat_report.tsv + mapping_assessment.tsv (long-format)
01_fastp/               # QC'd reads + reports (+ *_R{1,2}.fail.fastq.gz unpaired reads and *.paired.fail.fastq.gz failed reads if --metaspades_singletons)
02_sylph/               # sylph combined profile (raw reads)
03_singlem/             # multi-sample SingleM profile + OTU table (raw reads)
04_host_removed/        # host-filtered reads (+ singletons/ if --metaspades_singletons)
05_metaspades/          # metaSPAdes output; <sample>.scaffolds.fasta is the >= 500 bp scaffold set every later step uses
06_aviary/              # Aviary recovery; all_aviary_bins/ is the renamed canonical bin set
07_checkm2/             # CheckM2 on all bins (drives dereplication + HQ selection)
08_dereplicated_bins/   # CoverM cluster: representatives/ + high_quality_representatives/ + cluster_definition.tsv
08_dereplicated_hq_bins/ # CoverM cluster on HQ-first bins: HQ MAGs extracted from the FULL bin set, THEN dereplicated
08_dereplicated_hq_ref_bins/ # HQ MAGs (extracted from the FULL bin set, independently of 08_dereplicated_hq_bins) dereplicated TOGETHER with external reference genomes (if --reference_genomes)
08_within_sample_dereplicated_bins/<id>/    # per-sample(or -group) dereplicated representatives (if --within_sample_dereplication sample|group)
08_within_sample_dereplicated_hq_bins/<id>/ # per-sample(or -group) HQ-first-then-dereplicated MAGs
09_coverm_bins/         # per-sample abundance + bam + mapping_assessment.tsv[_per_genome] vs all dereplicated representatives
09_coverm_hq_bins/      # per-sample abundance + bam + mapping_assessment.tsv[_per_genome] vs high_quality_representatives/ only (no competing siblings)
09_coverm_hq_derep_bins/ # per-sample abundance + bam + mapping_assessment.tsv[_per_genome] vs the HQ-first-then-dereplicated set (08_dereplicated_hq_bins)
09_coverm_hq_ref_bins/  # per-sample abundance + bam + mapping_assessment.tsv[_per_genome] vs the HQ-MAGs+references set (08_dereplicated_hq_ref_bins; if --reference_genomes)
09_coverm_within_sample_derep_bins/ # each sample's reads + mapping_assessment.tsv[_per_genome] vs its own within-sample(or -group) dereplicated bins
09_coverm_within_sample_hq_bins/     # each sample's reads + mapping_assessment.tsv[_per_genome] vs its own within-sample(or -group) HQ MAGs
10_coverm_scaffolds/    # per-sample coverage/counts + bam + mapping_assessment.tsv[_per_genome] vs assembled scaffolds
11_pyrodigal/           # predicted proteins/genes per sample assembly (feeds the gene catalogue)
11_pyrodigal_bins/      # predicted proteins/genes per bin, all bins (if --run_genomespot or --run_dram_bins)
12_gene_catalogue/      # cd-hit catalogue(s) + nucleotide CDS + membership (provenance)
12_gene_catalogue_expanded/ # as 12_gene_catalogue but scaffold proteins + reference-genome and/or comparison-assembly proteins (if --reference_genomes and reference_genomes_in_catalogue, and/or --comparison_assemblies)
13_dram/                # DRAM functional annotation of the catalogue (annotated in parallel chunks, merged)
13_dram_expanded/       # DRAM functional annotation of the expanded catalogue (if the expanded catalogue is built)
14_dram_bins/           # per-bin DRAM annotation, all bins, + combined cross-MAG distillate in all_bins/ (if --run_dram_bins)
15_gtdbtk/              # GTDB-Tk classification of all bins (+ references if --reference_genomes_taxonomy / --marker_tree_include_references)
16_checkm1/             # CheckM1 on all bins (if --run_checkm1); also feeds HQ selection
17_nonpareil/           # coverage redundancy from clean R1 reads (if --run_nonpareil)
18_genomespot/          # growth predictions, all bins (if --run_genomespot)
19_barrnap/             # rRNA / 16S, all bins (if --run_barrnap)
20_genomad/             # virus/plasmid prediction + pooled seqs/proteins/genes/summary
21_checkv/              # CheckV quality of pooled viruses
22_checkv_clustering/   # ANI clusters (virus + plasmid)
23_rpkm/                # SingleM-normalized RPKM for the gene catalogue (clean R1 reads)
23_rpkm_expanded/       # RPKM for the expanded catalogue; reuses 23_rpkm's SingleM marker blast (if the expanded catalogue is built)
24_marker_tree/         # MAG + GTDB-reference marker-gene tree (if --run_marker_tree)
25_reference_genomes/   # normalised reference FASTAs, their CheckM2 report, predicted proteins, USERREF_-prefixed copies for GTDB-Tk (if --reference_genomes)
26_strain_reference/    # genomes used for strain comparison, audit table, sample/cohort table (if --run_instrain / --run_tracs); combined FASTA and .stb (--run_instrain only)
27_instrain/            # inStrain profiles, compare output, and strain-sharing summary tables (if --run_instrain)
28_tracs/               # TRACS reference db, pairwise SNP/transmission distances, strain clusters (if --run_tracs)
29_comparison_reads/    # external reads (--comparison_reads): QC/host-removed reads, sylph/singlem profiles, mapping vs the final bin representatives, RPKM vs the gene catalogue (if --comparison_reads)
30_comparison_assemblies/ # predicted proteins/genes per external assembly, feeding the expanded gene catalogue (if --comparison_assemblies)
pipeline_info/          # timeline / report / trace / dag
```

GTDB-Tk, GenomeSPOT, Barrnap and DRAM-bins all run on **every bin** from
`06_aviary/all_aviary_bins/`, before any dereplication, so each bin has its own
taxonomy and traits whichever representative set you later analyse.

For paired Illumina reads, RPKM (`23_rpkm/`, and comparison reads'
`gene_catalogue_mapping/`) and Nonpareil (`17_nonpareil/`) use **R1 only**. Their
read counts are therefore read counts, not pair counts, and about half the
`Cleanifier_count` in the read-stat report (which sums both mates). Everything else
(assembly, binning, every CoverM mapping) uses both mates.

Nanopore metagenome layout. The QC front-end has three long-read steps plus
fastp for the short reads of hybrid samples, and assembly has up to three steps
(myloasm → Dorado polish → Polypolish), so the numbers differ from Illumina:

```
00_read_stats/
01_dorado_basecall/     # Dorado basecalling + demultiplexing (if --force_dorado_basecalling, or a POD5 sample has no long_reads)
02_porechop/            # adapter-trimmed reads (unless --skip_porechop)
03_fastplong/           # length/quality-filtered reads (unless --skip_qc)
04_fastp/               # QC'd short reads of hybrid samples, used only for Polypolish (unless --skip_polypolish)
05_sylph/               # sylph combined profile (QC'd long reads)
06_singlem/             # multi-sample SingleM profile + OTU table (QC'd long reads)
07_host_removed/        # host-filtered reads
08_myloasm/             # assemblies
09_dorado_polish/       # Dorado-polished assemblies (unless --skip_dorado_polish)
10_polypolish/          # short-read-polished assemblies, hybrid samples only (unless --skip_polypolish)
11_aviary/              # Aviary recovery; all_aviary_bins/ is the renamed canonical bin set
12_checkm2/             # CheckM2 on all bins
13_dereplicated_bins/ / 13_dereplicated_hq_bins/ / 13_dereplicated_hq_ref_bins/ / 13_within_sample_dereplicated_[hq_]bins/<id>/
14_coverm_bins/ / 14_coverm_hq_bins/ / 14_coverm_hq_derep_bins/ / 14_coverm_hq_ref_bins/ / 14_coverm_within_sample_{derep,hq}_bins/   # minimap2-ont, 90% identity, + bam
15_coverm_scaffolds_nanopore/ # per-sample coverage/counts + bam + mapping_assessment.tsv[_per_genome] vs assembled scaffolds
16_pyrodigal/ / 16_pyrodigal_bins/
17_gene_catalogue/ / 17_gene_catalogue_expanded/
18_dram/ / 18_dram_expanded/
19_dram_bins/
20_gtdbtk/
21_checkm1/
22_nonpareil/           # off by default for this mode (--run_nonpareil true to enable)
23_genomespot/
24_barrnap/
25_genomad/
26_checkv/
27_checkv_clustering/
28_marker_tree/         # (if --run_marker_tree)
29_reference_genomes/   # (if --reference_genomes)
30_strain_reference/    # (if --run_tracs; --run_instrain errors out for this mode)
31_instrain/            # never populated in this mode
32_tracs/               # (if --run_tracs)
33_comparison_reads/    # external long reads (--comparison_reads): porechop/, fastplong/, host_removed/, sylph/, singlem/, bin_mapping/ (no gene-catalogue mapping)
34_comparison_assemblies/ # (if --comparison_assemblies)
pipeline_info/
```

RPKM is Illumina-only, so there is no RPKM directory in this mode.
See the Illumina descriptions above for what each directory's contents mean;
they are identical, only the numbering differs.

Short reads on hybrid nanopore metagenome rows (`fastq_1`/`fastq_2` next to
`long_reads`) are used for one thing only: Polypolish (`--careful`) of that
sample's assembly before Aviary. Profiling, host removal, binning and every
read mapping use the long reads.

`24_marker_tree/` (opt-in via `--run_marker_tree`) holds, per domain
(`bac120`/`ar53`): `<domain>.marker_msa.fasta` (placed genomes + selected
references, from the GTDB-Tk marker alignment), `<domain>.treefile` (VeryFastTree
by default, or IQ-TREE via `--marker_tree_builder iqtree`), and the
`<domain>.reference_genomes.tsv` / `<domain>.closest_references.tsv` selection
tables. Placed genomes are the `--marker_tree_genome_source` set
(`representatives` — the default, `hq_representatives` — the HQ-first-then-
dereplicated set (HQ bins, `completeness − 3×contamination ≥ 50`, extracted
from the full bin set and clustered among themselves), or `all_bins`) filtered by CheckM2
`--marker_tree_min_completeness` / `--marker_tree_max_contamination` (the numeric
filter is skipped for `hq_representatives`, which is already high-quality). GTDB
*database* references come from closest-by-topology (`--marker_tree_use_closest`)
and/or same-order-different-family (`--marker_tree_use_related`) selection, plus any
`--marker_tree_reference_accessions`; disable both selection modes for a
genomes-only tree. With `--marker_tree_include_references`, the external
`--reference_genomes` are classified by GTDB-Tk (renamed `USERREF_*` internally to
avoid GCA_/GCF_ accession collisions) and placed in the tree alongside the MAGs,
regardless of their CheckM2 quality; their leaf labels and the published GTDB-Tk
summary show the original names. `--reference_genomes_taxonomy` classifies the
references without placing them in a tree.

`high_quality_representatives/` holds bins passing completeness − 3×contamination ≥ 50.
With the default `--hq_quality_source either`, a bin passes if it meets that in CheckM1
**or** CheckM2 (whichever ran). `both` requires a pass in CheckM1 **and** CheckM2 (both
must run), and `checkm1` / `checkm2` use only that report. The same setting decides HQ
for HQ-first dereplication and the strain-reference filter. CoverM uses CheckM2 to pick
representatives, falling back to CheckM1 if CheckM2 is skipped.

`00_read_stats/read_stat_report.tsv` tracks per-sample read counts through every
step that ran. Counts are summed across mate files (paired reads = forward +
reverse), and **every `*_percent` column is relative to the raw input**.
`Cleanifier_count`/`Cleanifier_percent` (when host removal runs) are the reads
kept after host removal, which is the read set that assembly, binning and every
CoverM mapping start from. CoverM's own relative abundances
(`*_abundances.tsv`, including the `unmapped` row) are therefore relative to the
host-removed reads, not the raw input, so they can be far higher than the
matching `Reads_mapped_*_percent` when host removal discards most reads.
Column shape depends on the mode:

- **Metagenome**: `Sample_ID, GBbp, Raw_count`, then a `<Tool>_count`/`<Tool>_percent`
  pair per QC stage (Fastp / Porechop / Fastplong / Cleanifier — whichever ran),
  then `Reads_mapped_Scaffolds`, `Reads_mapped_Dereplicated_Bins`,
  `Reads_mapped_HQ_MAGs`, `Reads_mapped_HQ_MAGs_direct`, and
  `Reads_mapped_HQ_Derep_MAGs` count/percent (from the CoverM `Count` method).
  `Dereplicated_Bins` is the full set of cluster representatives of any quality;
  `MAGs` is reserved for the high-quality subset. The HQ columns can differ:
  `_HQ_MAGs` is the subset of the full `09_coverm_bins/` mapping whose genome
  matches `high_quality_representatives/`, while `_HQ_MAGs_direct` comes from a
  separate `09_coverm_hq_bins/` mapping against the HQ MAGs only. When
  dereplication leaves redundant near-identical lower-quality bins alongside an
  HQ rep, competitive mapping in the full-set run splits reads across those
  siblings and the subset count undercounts — the direct mapping doesn't have
  that problem. `_HQ_Derep_MAGs` is the `09_coverm_hq_derep_bins/` mapping
  against the HQ-first-then-dereplicated set (`08_dereplicated_hq_bins/`; see
  below). With `--reference_genomes`, a `Reads_mapped_HQ_Ref_MAGs` count/percent
  pair is also added — the `09_coverm_hq_ref_bins/` mapping against the HQ MAGs
  dereplicated together with the external reference genomes
  (`08_dereplicated_hq_ref_bins/`). This HQ extraction is its own independent
  pass over the full pre-dereplication bin set — it does not reuse the HQ MAGs
  from `08_dereplicated_hq_bins/` — so it re-applies the same HQ filter before
  adding the references and clustering.

  `09_coverm_hq_derep_bins/` is a third HQ mapping against a **differently
  constructed** set (`08_dereplicated_hq_bins/`). The `_HQ_MAGs*` sets above
  dereplicate the full bin set first and then keep the representatives that pass
  the HQ filter, so a cluster whose chosen representative isn't HQ contributes no
  HQ MAG. `08_dereplicated_hq_bins/` reverses the order — HQ MAGs are extracted
  from the FULL pre-dereplication bin set first, then those are dereplicated — so
  every HQ cluster is represented by an HQ genome. Which CheckM report(s) decide
  "HQ" is controlled by `--hq_quality_source` (`either` (default): pass in CheckM1 or
  CheckM2; `both`: pass in CheckM1 and CheckM2; `checkm1` | `checkm2`: that report only).

  With `--within_sample_dereplication sample` (or `group`), two more pairs appear:
  `Reads_mapped_PerSample_Derep_MAGs` and `Reads_mapped_PerSample_HQ_MAGs`. These
  map each sample's reads to bins dereplicated **within that sample (or group)
  only** (`09_coverm_within_sample_derep_bins/` and `09_coverm_within_sample_hq_bins/`),
  rather than across all samples. This scope is independent of `--skip_dereplication`
  (across-all): run either alone, or both together.
- **Isolate**: same QC-stage columns, then CoverM mapping stats against the
  sample's own assembly — `Covered_fraction, Mean_coverage, Read_count,
  Read_count_percent` (with `_SR` variants when a hybrid nanopore isolate also
  has short reads mapped).

`GBbp` is the raw total bases (forward + reverse) in gigabasepairs.

### Bases-mapped metrics (unless `--skip_mapping_assessment`)

A read count is a fine proxy for "how much data is represented" only when every
read is roughly the same length. For nanopore reads, which span three orders of
magnitude in length, it is not: the *number* of reads that mapped says little
about the *fraction of sequenced bases* a genome set accounts for. Alongside
every `Reads_mapped_<Label>_count/percent` pair above, the report also carries
three base-level metrics, computed by `MAPPING_ASSESS`
(`bin/assess_mapping.py`) from the same CoverM-cached BAM, re-filtered with
`coverm filter` at the same identity/aligned-percent thresholds so these
numbers describe the same alignment set as the `Count` column:

| Column | Metric | Definition |
| --- | --- | --- |
| `Bases_mapped_A_<Label>_count/percent` | **A** | Full SEQ length of every primary mapped read (a read counted once at its full length — "how much read data mapped somewhere"). The number to lead with for long reads. |
| `Bases_mapped_B_<Label>_count/percent` | **B** | Aligned bases (CIGAR `M`/`I`/`=`/`X`) of **primary alignments only** — a stricter, lower-bound figure that excludes soft-clipped/unaligned tails. |
| `Bases_mapped_C_<Label>_count/percent` | **C** | Aligned bases of primary **and supplementary** alignments — the honest total for a long read that splits across a contig/genome boundary or is chimeric. A read whose primary lands on one genome but has a supplementary segment aligning to another contributes bases to both genomes' per-genome tables (see below), even though `Count` credits the whole read to the primary's genome only. |

All three divide by the **raw sequenced bases** (the same total `GBbp` is
derived from) — a different denominator from the `_percent` columns next to
`Count`, which divide by raw *reads*. `Bases_mapped_*_HQ_MAGs` (the subset
column, alongside `Reads_mapped_HQ_MAGs`) is summed from the `Dereplicated_Bins`
per-genome table over genomes in `high_quality_representatives/`, mirroring how
`Reads_mapped_HQ_MAGs` is a row-subset sum of the `09_coverm_bins/` table.

Two more files land alongside each mapping's existing abundance table:
`{sample}.{Label}.mapping_assessment.tsv` (the one-row source of the columns
above) and `{sample}.{Label}.mapping_assessment_per_genome.tsv` (the same three
metrics broken down per genome/contig — the source of the `HQ_MAGs` subset
sum, and useful on its own for seeing which genomes actually received the
bases from a split long read). `00_read_stats/mapping_assessment.tsv`
concatenates every sample's `.mapping_assessment.tsv` into one long-format
table (`sample, set, ...`) across all reference sets that ran.

**Caveat:** `--min-read-aligned-percent 0.75` on every ONT read-mapping step
(`conf/modules.config`) is evaluated per **primary** alignment record
(aligned bases / full read length). A chimeric or split long read whose
primary segment alone covers less than 75% of the read is discarded entirely
by CoverM — before `Count`, and before metric C ever sees it — which is
exactly the kind of read metric C exists to give credit to. This threshold is
left unchanged for result comparability; lowering or removing it (and
rerunning) would let both `Count` and metric C credit these reads. See the
comment beside the `minimap2-ont` `ext.args` entries in `conf/modules.config`.

`06_aviary/all_aviary_bins/` contains the sample-prefixed Aviary bins used by
CheckM, dereplication, read mapping, and GTDB-Tk. Filenames follow
`<sample>.<binner>.<bin_number>.fasta`, with `bin_contig_list.tsv` mapping each
renamed bin to its contigs.

The `--reference_genomes` feature applies to both metagenome tracks: references are
dereplicated with the HQ MAGs (`08_dereplicated_hq_ref_bins/`), reads are mapped to
that set (`09_coverm_hq_ref_bins/`), and — if `--reference_genomes_in_catalogue` is
true (the default) — reference proteins are added to an expanded gene catalogue
(`12_gene_catalogue_expanded/` + `13_dram_expanded/`; nanopore: `17_`/`18_`). RPKM for the expanded catalogue
(`23_rpkm_expanded/`) is Illumina-only, and reuses the SingleM marker blast from
`23_rpkm/` (only the gene-catalogue blast is recomputed). References are scored with
CheckM2 (a report is generated, or supply one with `--reference_genomes_checkm2`, in
which case every reference must appear in it).

`--comparison_reads` and `--comparison_assemblies` (both metagenome modes) are a
separate, independent way to expand the MAG/gene database for cross-cohort comparison
-- see `29_comparison_reads/` and `30_comparison_assemblies/` below (`33_`/`34_` in
nanopore_metagenome). Unlike
`--reference_genomes`, neither is dereplicated with the MAGs or classified with
GTDB-Tk: comparison reads are only ever mapped as a query against this run's own bin
representatives and gene catalogue, and comparison assemblies only ever contribute
genes to the expanded catalogue. `--reference_genomes_in_catalogue false` lets you
exclude `--reference_genomes` from the expanded catalogue while still using it for
dereplication/strain comparison -- e.g. when the references were themselves derived
from the `--comparison_assemblies` data, to avoid counting the same genes twice.

Isolate layout, shared by both isolate modes (each mode only produces its own
steps, so each has gaps):

```
00_read_stats/          # seqkit stats per stage + read_stat_report.tsv
01_dorado_basecall/     # nanopore_isolate, only when POD5 input is basecalled
02_porechop/            # nanopore_isolate
03_fastplong/           # nanopore_isolate
04_fastp/               # illumina_isolate reads; hybrid short reads in nanopore_isolate
05_shovill/             # illumina_isolate assembly
05_autocycler/          # nanopore_isolate assembly
06_dorado_polish/       # nanopore_isolate (unless --skip_dorado_polish)
07_polypolish/          # nanopore_isolate, hybrid samples only (unless --skip_polypolish)
08_dnaapler/            # nanopore_isolate chromosome orientation
09_checkm2/
10_checkm1/             # (if --run_checkm1)
11_gtdbtk/
12_pyrodigal/           # per-genome proteins, pyrodigal single mode (if --run_genomespot or --run_dram_bins)
13_genomespot/          # (if --run_genomespot)
14_dram_bins/           # (if --run_dram_bins)
15_barrnap/             # (if --run_barrnap)
16_bakta/
17_mlst/
18_amrfinder/
19_isescan/
20_genomad/
21_checkv/
22_checkv_clustering/
23_coverm_scaffolds/          # illumina_isolate reads vs own assembly
23_coverm_scaffolds_nanopore/ # nanopore_isolate long reads vs own assembly
23_coverm_scaffolds_illumina/ # nanopore_isolate hybrid short reads vs own assembly
24_comparison_groups/   # materialized sample/reference groups
25_fastani/
26_parsnp/
27_gubbins/
28_panaroo/
29_tree/
30_chewbacca/
pipeline_info/
```

For hybrid nanopore isolates, the read-stat report's `GBbp_SR`, `Raw_count_SR` and
`*_SR_percent` columns divide by the raw short-read totals
(`00_read_stats/<sample>.raw_short.seqkit_stats.tsv`); the long-read columns divide by
the raw long-read totals.


## Strain comparison (`26_strain_reference/`, `27_instrain/`, `28_tracs/`)

Opt-in via `--run_instrain` (illumina_metagenome only) and/or `--run_tracs` (both
metagenome modes). These answer a question dereplication cannot: 95% ANI clustering
establishes that two samples share a **species**; these tools establish whether they share
a **strain**.

Every sample's reads are mapped to **one shared cross-sample reference set**, and the
resulting per-sample allele profiles are compared pairwise. A shared reference is the whole
point — per-sample references would give each sample its own coordinate system and nothing
would be comparable. This is why both tools require `--skip_dereplication false`.
`--within_sample_dereplication` is a separate, additive path (it clusters each sample's bins
on their own) and is neither a substitute nor an obstacle: it can be on or off.

`26_strain_reference/` holds the shared reference. `strain_reference_genomes.tsv` is the
audit table — one row per candidate genome with its completeness, contamination, which
CheckM report scored it, and whether it was kept. The set starts from
`--strain_genome_source` (default `hq_representatives`, the HQ-first-then-dereplicated set)
and is then filtered to `--strain_min_completeness` / `--strain_max_contamination`
(default 90/5, MIMAG high-quality). That is deliberately stricter than the pipeline's HQ
filter (`completeness − 3×contamination ≥ 50`), which admits e.g. a 95%-complete /
15%-contaminated bin — fine for abundance, too loose here (see the caveats below). If this table
shows almost everything dropped, that is a real signal about MAG quality, not a bug; the two
threshold params are the dial. `strain_reference.fasta` / `.stb` are the combined reference
for inStrain, with every contig header prefixed by its bin name (bins from separate
per-sample assemblies can otherwise share `NODE_..._length_..._cov_...` names).

External `--reference_genomes` are filtered against their own CheckM2 report (`source` = `reference_checkm2`), so a contaminated reference is dropped just like a contaminated MAG.
A genome absent from every report is kept and marked `unscored`.
The `origin` column says whether each genome is a `mag` or a `reference`.
References only enter the strain set through two `--strain_genome_source` values:
- `hq_ref_representatives`: HQ MAGs and references are dereplicated together at 95% ANI, so a species is anchored on a reference when the reference wins its cluster on CheckM2 quality.
- `references`: only the references, first dereplicated among themselves at 95% ANI (`reference_clusters/`), so that two references of one species do not split its reads.
  With no MAGs as decoys, reads from related organisms that have no reference can mis-map onto the references and inflate diversity, so `hq_ref_representatives` is the safer default.

`strain_samples.tsv` lists every sample that entered the comparison and its `cohort`: `main` for `--input` samples and `comparison` for `--comparison_reads` samples.
Comparison reads are only included with `--strain_include_comparison_reads true`.
Their QC'd, host-removed reads are then mapped to the same strain reference set and compared pairwise with the main samples, so the inStrain and TRACS tables answer whether an external sample carries the same strain as one of yours.

`27_instrain/` (inStrain, short reads only). `profiles/<sample>.IS/` are the per-sample
microdiversity profiles; `strain_compare.IS/output/` holds the raw pairwise tables. The key
statistic is **popANI**, which counts a position as a difference only when the two samples
share *no* allele there — so a site where one sample is fixed and the other is polymorphic
for the same base is not a difference. That is what makes it a strain-sharing statistic
rather than a consensus-similarity one. It is only meaningful over a decent
`percent_genome_compared`, hence the conventional call: popANI ≥ 0.99999 over ≥ 50% of the
genome (set by `-ani`/`-cov` in `conf/modules.config`).

`excluded_profiles.tsv` lists samples left out of the comparison. `--database_mode`
requires genome-level information in every profile and aborts the whole run if any
one lacks it, so a sample with almost nothing mapping to the reference set (database
mode applies a 1x genome-coverage floor) would otherwise take every other sample's
comparison down with it. Such profiles are dropped and recorded here rather than
silently — if a sample you care about appears in this file, check its mapping rate
against the HQ set in the read-stat report before reading anything into its absence
from the results.

Each profile also carries per-gene results, from `inStrain profile -g`. In
`<sample>.IS/output/<sample>.IS_gene_info.tsv` you get, per gene: `coverage`,
`breadth`, `breadth_minCov`, `nucl_diversity`, and the counts behind pN/pS
(`N_sites`/`S_sites`, SNV/SNS counts); `SNVs.tsv` gains the gene each variant falls
in and whether it is non-synonymous. Per-gene **breadth against the shared
reference** is the read-based way to ask whether a gene is present in one sample and
not another — unlike comparing assembled MAGs, where a gene missing from a bin is
usually an assembly or binning failure rather than a real deletion, and where the
lower-coverage sample systematically appears to lose genes. Two caveats: breadth
tracks sequencing depth, so compare a gene's breadth *relative to* its genome's
breadth in that sample rather than in absolute terms; and the reference defines the
gene universe, so this detects loss relative to the reference but cannot discover
genes absent from it (use the gene catalogue for that). Genes come from
`26_strain_reference/strain_reference.fna`, called on the combined prefixed
reference so gene IDs sit on the same scaffold names as the BAM.

`summary/` reshapes that into the tables to actually read:
- `strain_sharing_counts.tsv` — per sample pair, how many genomes were comparable and how
  many shared a strain. Start here.
- `strain_sharing_summary.tsv` — one row per (genome, sample pair) with popANI, conANI,
  percent_genome_compared, cluster ids and the same/different call.
- `strain_sharing_matrix/<genome>.popani.tsv` — sample × sample popANI, for plotting.

The same/different call is taken from inStrain's own `strain_clusters` output rather than
re-derived, so tuning `-ani`/`-cov` changes the call in exactly one place.

`combined_msa_summary.tsv` reports how many samples ended up in each reference's
alignment (TRACS writes one sequence per sample per reference, gzipped as
`<ref>_combined.fasta.gz`). Only references carrying **two or more** samples can produce a pairwise
distance, so if `transmission_distances.csv` comes back with only a header this table
tells you whether the cause is poor reference sharing between samples (TRACS picks
references per sample via sourmash) rather than something downstream. An empty
distance table also yields an empty `strain_clusters.csv`: no comparable pairs is a
real outcome, not an error, so the run continues and the warning is written to the
task log.

The `MSA file` column names the reference genome each comparison was made against —
so a sample pair gets one row per shared species, not one row overall. TRACS derives
that label as `basename.split(".")[0]`, which would truncate our dotted bin names
(`SG11823.metabat_sspec.26`) to just `SG11823`; the pipeline therefore hands TRACS
dot-free reference names and restores the originals afterwards, using the mapping in
`tracs_reference_names.tsv`.

`strain_clusters.csv` clusters **samples**, pooling every reference: single-linkage
puts two samples together if they are within the threshold on *any* shared genome. It
answers "do these samples share at least one strain", not "which strain" — read
`transmission_distances.csv` for the per-genome picture.

Note that `tracs distance` takes an optional `-D`/`--snp_threshold`, and it is a
**hard** cutoff applied inside pairsnp — pairs further apart than it are never
emitted. That silently removes exactly the distant-strain pairs needed to tell "these
samples share no strains" from "nothing was comparable", so the pipeline does not set
one (TRACS's own default is no cutoff). Add one via `ext.args` only to bound runtime
on large sample sets, and keep it an order of magnitude above the smallest distance
of interest.

`28_tracs/` (TRACS, short **or** long reads). `transmission_distances.csv` gives pairwise
SNP distances per reference genome (with a `filtered SNP distance` column and a
`sites considered` count), and `strain_clusters.csv` groups samples into transmission
clusters by single linkage. TRACS uses an empirical Bayes model over variable coverage
rather than fixed thresholds, and its distances are explicit **lower bounds**. Its reference
database (`strain_db.zip`) is built from the pipeline's own MAGs via `tracs build-db`, which
embeds both the sourmash index and the genomes themselves — so no GTDB download and no
network access at run time.

**inStrain is Illumina-only by design.** Its SNV model assumes short, low-error reads, and
there is no validated long-read parameterisation — swapping in a long-read aligner makes it
run without making the statistics sound. `--run_instrain` errors in `nanopore_metagenome`;
use `--run_tracs`, which supports `map-ont` natively.

### Reading these results honestly

- **Depth is the binding constraint, not the reference.** A genome needs adequate coverage
  in *both* samples of a pair to be compared at all. A missing row means "not enough data",
  which is easy to misread as "different strains".
- **Only species you binned are visible.** A species present in two samples but assembled in
  neither never appears. This is the cost of using your own MAGs instead of a full GTDB
  reference set — and it applies identically to both tools, so their calls stay comparable.
- **The two failure modes push in opposite directions.** Incompleteness shrinks the
  comparable fraction of a genome, so you see proportionally fewer differences and drift
  toward "same strain" — conservative, and visible in `percent_genome_compared` /
  `sites considered`. Contamination is the dangerous one: foreign contigs collect reads from
  unrelated populations, and when those populations differ between samples they generate
  spurious SNPs and drift toward "different strain". That asymmetry is why the reference set
  is gated on contamination directly, and why `TRACS_DISTANCE` keeps `--filter` on.
- **Mild asymmetric reference bias is inherent.** If a MAG was assembled from sample A, A's
  reads map to their own assembly near-perfectly while B's map to a foreign reference.
  inStrain's `--database_mode` exists to acknowledge exactly this. It is standard for any
  map-to-dereplicated-MAGs design, not a defect of this setup.

## Comparison reads and comparison assemblies (`29_comparison_reads/`, `30_comparison_assemblies/`)

Opt-in via `--comparison_reads <samplesheet>` (sample, fastq_1, fastq_2 for
illumina_metagenome; sample, long_reads for nanopore_metagenome) and/or
`--comparison_assemblies <samplesheet>` (sample, assembly), in either metagenome mode
(`29_`/`30_` for Illumina, `33_`/`34_` for nanopore).
Both let you compare a second dataset (a different cohort, public data, an earlier
study) against what this run recovered, without asking the pipeline to assemble or
bin that dataset. The two are independent: samples need not correspond to each other,
and either can be used alone. Sample IDs across `--input`, `--comparison_reads`, and
`--comparison_assemblies` must all be distinct — they share output directories keyed
by sample id.

`29_comparison_reads/` mirrors the main sample path for QC (`fastp/`) and host removal
(`host_removed/`), gated by the same `--skip_qc`/`--skip_host_removal` as regular
samples, and raw-read community profiling (`sylph/`, `singlem/`), gated by the same
`--skip_sylph`/`--skip_singlem`. `bin_mapping/` is CoverM mapping against this run's
final dereplicated bin representatives (the same set `09_coverm_bins/` maps the main
samples to) plus the same bases-mapped assessment (unless `--skip_mapping_assessment`).
`gene_catalogue_mapping/` is the same DIAMOND-blastx-then-SingleM-normalize approach as
`23_rpkm/` (same unit: gene coverage relative to single-copy marker coverage x100), run separately against whichever gene catalogue tier is in play (the
expanded one if `--reference_genomes`/`--comparison_assemblies` built one, otherwise
the samples-only one) — its own SingleM marker blast is recomputed, since it's a
different set of reads. Like `23_rpkm/`, it uses each sample's clean R1 reads only.

Comparison reads are left out of strain comparison unless `--strain_include_comparison_reads true` is set (see the strain comparison section above).

In nanopore_metagenome, comparison reads go through the same long-read QC as the main
samples (`porechop/`, `fastplong/`), host removal and profiling, and `bin_mapping/` uses
minimap2-ont at 90% identity. There is no `gene_catalogue_mapping/`: the R1
DIAMOND-blastx RPKM model has no long-read equivalent, which is also why RPKM is
Illumina-only.

`30_comparison_assemblies/` holds pyrodigal output (`.faa`/`.fna`/`.gff`) per external
assembly — nothing else runs on these assemblies (no binning, no dereplication). Their
proteins feed the expanded gene catalogue (`12_gene_catalogue_expanded/`) alongside
scaffold proteins and, if enabled, `--reference_genomes` proteins — see the per-source
toggle note above (`--reference_genomes_in_catalogue`). If `--comparison_assemblies`
is set while `--reference_genomes` is unset, the expanded catalogue still gets built
(samples + comparison-assembly genes only).

## Provenance

- `08_dereplicated_bins/cluster_definition.tsv` — which bins collapsed into each
  representative.
- `12_gene_catalogue/gene_catalogue_membership.tsv` — which predicted gene
  (namespaced `<sample>___<gene>`) maps to each catalogue cluster.
- `23_rpkm/gene_catalogue_rpkm_per_gene_normalised.tsv` — gene coverage relative to
  single-copy marker coverage x100: gene RPKM divided by the sample's mean SingleM
  marker-gene RPKM, times 100. A gene present once in every genome reads about 100
  (gene copies per genome x 100). Gene and marker RPKM use the same total `N` per
  sample, the number of filtered R1 reads given to both DIAMOND searches
  (`23_rpkm/read_counts/`), so `N` cancels in this table.
- `23_rpkm/rpkm_sample_totals.tsv` — per sample: `N_reads`, `C_gene_hit_reads` (reads
  hitting the gene catalogue), `T_marker_hit_reads` (reads hitting any SingleM marker)
  and `markers_detected` (markers in the mean).
- `23_rpkm/gene_catalogue_mapped_reads_per_gene.tsv` — selected R1 DIAMOND read
  counts per catalogue gene and sample.
- `23_rpkm/singlem_sample_rpkm.tsv` and `23_rpkm/singlem_rpkm_means.tsv` —
  marker-level and per-sample SingleM normalization values.
- `24_comparison_groups/<group>/entries.tsv` — isolate comparison membership,
  including references and the chosen Parsnp reference.
- `30_chewbacca/<group>_chewbbaca/genome_hash_map.tsv` — mapping from original
  genome ids to chewBBACA-safe FASTA names.
- `12_gene_catalogue_expanded/gene_catalogue_membership.tsv` — as above, but for the
  expanded catalogue; genes namespaced by their `--comparison_assemblies` sample id
  are how you tell which catalogue clusters came from the comparison data.

Paths/numbers are set in `conf/modules.config` and easily changed.
