/*
 * ILLUMINA_METAGENOME — full end-to-end workflow.
 *
 *  fastp QC ─┬─> sylph + singlem (read profiling, on raw reads)
 *            └─> host removal ─> metaSPAdes ─┬─> CoverM mapping (per-sample scaffolds)
 *                                            ├─> pyrodigal ─> gene catalogue ─> DRAM
 *                                            ├─> geNomad ─> CheckV ─> ANI cluster
 *                                            └─> Aviary binning ─> CheckM2
 *                                                  ─> CoverM dereplication
 *                                                       ─> CoverM mapping (per sample)
 *                                                       ─> GTDB-Tk + CheckM1 + GenomeSPOT
 *  reads ─> nonpareil
 *
 * Cross-sample steps (catalogue, dereplication, GTDB-Tk, geNomad pooling) gather
 * per-sample outputs with .collect().
 */

include { INPUT_CHECK }        from '../subworkflows/local/input_check'
include { INPUT_CHECK as COMPARISON_INPUT_CHECK } from '../subworkflows/local/input_check'
include { READ_PROFILING }     from '../subworkflows/local/read_profiling'
include { HOST_REMOVAL }       from '../subworkflows/local/host_removal'
include { REFERENCE_GENOMES }  from '../subworkflows/local/reference_genomes'
include { GENE_CATALOGUE }     from '../subworkflows/local/gene_catalogue'
include { GENOME_TAXONOMY_QC } from '../subworkflows/local/genome_taxonomy_qc'
include { MARKER_GENE_TREE }   from '../subworkflows/local/marker_gene_tree'
include { STRAIN_COMPARISON }  from '../subworkflows/local/strain_comparison'
include { MOBILE_ELEMENTS }    from '../subworkflows/local/mobile_elements'
include { RPKM }               from '../subworkflows/local/rpkm'
include { COMPARISON_ASSEMBLIES } from '../subworkflows/local/comparison_assemblies'
include { COMPARISON_READS }      from '../subworkflows/local/comparison_reads'

include { FASTP }                       from '../modules/nf-core/fastp/main'
include { SPADES }                      from '../modules/nf-core/spades/main'
include { CHECKM2_PREDICT }             from '../modules/nf-core/checkm2/predict/main'
include { PREP_ASSEMBLY; COLLECT_SINGLETONS } from '../modules/local/util'
include { AVIARY_RECOVER; AVIARY_COLLECT_BINS } from '../modules/local/aviary'
include { COVERM_CLUSTER; COVERM_CLUSTER as COVERM_CLUSTER_STRAIN_REF; COVERM_CLUSTER_HQ; COVERM_CLUSTER_HQ_REF; COVERM_GENOME; COVERM_GENOME as COVERM_GENOME_HQ; COVERM_GENOME as COVERM_GENOME_HQ_DEREP; COVERM_GENOME as COVERM_GENOME_HQ_REF; COVERM_CONTIG } from '../modules/local/coverm'
include { COVERM_CLUSTER_WS; COVERM_CLUSTER_HQ_WS; COVERM_GENOME_PAIRED as COVERM_GENOME_WS_DEREP; COVERM_GENOME_PAIRED as COVERM_GENOME_WS_HQ } from '../modules/local/coverm'
include { MAPPING_ASSESS as MAPPING_ASSESS_SCAFFOLDS; MAPPING_ASSESS as MAPPING_ASSESS_BINS; MAPPING_ASSESS as MAPPING_ASSESS_HQ_DIRECT; MAPPING_ASSESS as MAPPING_ASSESS_HQ_DEREP; MAPPING_ASSESS as MAPPING_ASSESS_HQ_REF; MAPPING_ASSESS as MAPPING_ASSESS_WS_DEREP; MAPPING_ASSESS as MAPPING_ASSESS_WS_HQ } from '../modules/local/mapping_assessment'
include { CHECKM1_LINEAGEWF }           from '../modules/local/checkm1'
include { PYRODIGAL as PYRODIGAL_SCAFFOLDS } from '../modules/local/pyrodigal'
include { NONPAREIL }                   from '../modules/local/nonpareil'
include { SEQKIT_STATS }                from '../modules/local/read_stats'
include { READ_STAT_REPORT }            from '../modules/local/read_stat_report'
include { CLEANIFIER_INDEX; CLEANIFIER as CLEANIFIER_SINGLETONS } from '../modules/local/host_removal'
include { FASTQ_GZIP_TEST }             from '../modules/local/validate'
include { DUMP_SOFTWARE_VERSIONS }      from '../modules/local/dump_software_versions'

// resolve a possibly-null db param to a path or an empty list (for optional inputs)
def optpath(p) {
    return p ? file(p, checkIfExists: true) : []
}

// Each sample maps ITS reads to its own within-sample dereplication unit's reps.
def joinReps(ch_clean, repsCh) {
    return params.within_sample_dereplication == 'group'
        ? ch_clean.map { meta, reads -> [ meta.group, meta, reads ] }
              .combine(repsCh.map { m, r -> [ m.id, r ] }, by: 0)
              .map { _grp, meta, reads, r -> [ meta, reads, r ] }
        : ch_clean.join(repsCh)   // [meta, reads, reps]
}
// true if a gzipped FASTQ holds at least one byte of data (reads only its first byte)
def gz_has_reads(p) {
    return p.withInputStream { s -> new java.util.zip.GZIPInputStream(s).read() != -1 }
}

workflow ILLUMINA_METAGENOME {

    if (!params.input) { error "Mode 'illumina_metagenome' requires --input <samplesheet.csv>" }
    if (!params.skip_rpkm && params.skip_qc) {
        error "RPKM is enabled but --skip_qc true would bypass fastp. Run fastp or rerun with --skip_rpkm true."
    }
    if (!params.skip_rpkm && (params.skip_assembly || params.skip_gene_catalogue)) {
        error "RPKM requires assembly and the gene catalogue. Rerun with --skip_assembly false --skip_gene_catalogue false, or set --skip_rpkm true."
    }
    if (params.reference_genomes) {
        if (params.skip_binning || params.skip_dereplication) {
            error "--reference_genomes dereplicates the references with the HQ MAGs, which needs binning + dereplication. Rerun with --skip_binning false --skip_dereplication false, or unset --reference_genomes."
        }
        if (params.skip_checkm) {
            error "--reference_genomes selects cluster representatives by CheckM2 quality, so CheckM2 is required. Rerun with --skip_checkm false, or unset --reference_genomes."
        }
    }
    if (params.reference_genomes_taxonomy && (!params.reference_genomes || params.skip_taxonomy)) {
        error "--reference_genomes_taxonomy needs --reference_genomes and taxonomy enabled (not --skip_taxonomy)."
    }
    if (params.marker_tree_include_references && (!params.reference_genomes || !params.run_marker_tree || params.skip_taxonomy)) {
        error "--marker_tree_include_references needs --reference_genomes, --run_marker_tree true, and taxonomy enabled (not --skip_taxonomy)."
    }
    if (params.marker_tree_genome_source == 'hq_representatives' && (params.skip_binning || params.skip_dereplication)) {
        error "--marker_tree_genome_source hq_representatives uses the high-quality representative set, which needs binning + dereplication. Rerun with --skip_binning false --skip_dereplication false, or choose another source."
    }
    if (params.within_sample_dereplication != 'none') {
        if (params.skip_binning) {
            error "--within_sample_dereplication needs binning. Rerun with --skip_binning false, or set --within_sample_dereplication none."
        }
        if (params.skip_checkm && !params.run_checkm1) {
            log.warn "within_sample_dereplication: no CheckM report (skip_checkm true, run_checkm1 false) -> within-sample HQ MAG selection will be empty."
        }
    }
    if (params.run_instrain || params.run_tracs) {
        if (params.skip_binning || params.skip_dereplication) {
            error "Strain comparison (--run_instrain / --run_tracs) maps every sample to ONE shared cross-sample reference set, which needs binning + cross-sample dereplication. Rerun with --skip_binning false --skip_dereplication false, or unset --run_instrain / --run_tracs. (--within_sample_dereplication is a separate, additive path and is not a substitute: it clusters each sample's bins on their own, so it produces no shared reference.)"
        }
        if (params.strain_genome_source.startsWith('hq') && params.skip_checkm && !params.run_checkm1) {
            error "--strain_genome_source ${params.strain_genome_source} selects high-quality genomes, which needs a CheckM report. Rerun with --skip_checkm false or --run_checkm1 true, or use --strain_genome_source representatives."
        }
        if (params.strain_genome_source == 'hq_ref_representatives' && !params.reference_genomes) {
            error "--strain_genome_source hq_ref_representatives dereplicates the HQ MAGs together with external references. Set --reference_genomes, or choose another --strain_genome_source."
        }
        if (params.strain_genome_source == 'references' && !params.reference_genomes) {
            error "--strain_genome_source references maps reads to the external reference genomes only. Set --reference_genomes, or choose another --strain_genome_source."
        }
    }
    if (params.strain_include_comparison_reads) {
        if (!params.comparison_reads) {
            error "--strain_include_comparison_reads adds the --comparison_reads samples to strain comparison. Set --comparison_reads, or unset --strain_include_comparison_reads."
        }
        if (!(params.run_instrain || params.run_tracs)) {
            error "--strain_include_comparison_reads needs strain comparison enabled (--run_tracs / --run_instrain)."
        }
    }
    if (params.comparison_assemblies && params.skip_gene_catalogue) {
        error "--comparison_assemblies feeds the expanded gene catalogue, which needs the gene catalogue enabled. Rerun with --skip_gene_catalogue false, or unset --comparison_assemblies."
    }
    if (params.comparison_reads && (params.skip_binning || params.skip_dereplication)) {
        error "--comparison_reads maps external reads to the final dereplicated bin representatives, which needs binning + dereplication. Rerun with --skip_binning false --skip_dereplication false, or unset --comparison_reads."
    }

    if (params.metaspades_singletons && params.skip_qc) {
        error "--metaspades_singletons takes the unpaired reads fastp writes, so it needs fastp. Rerun with --skip_qc false, or unset --metaspades_singletons."
    }
    def use_singletons = params.metaspades_singletons && !params.skip_assembly

    INPUT_CHECK(params.input, params.mode)
    FASTQ_GZIP_TEST(INPUT_CHECK.out.reads_short)
    ch_reads = FASTQ_GZIP_TEST.out.reads
    ch_read_stats = ch_reads.map { meta, reads -> [ meta, 'raw', reads ] }
    ch_versions = channel.empty()
        .mix(INPUT_CHECK.out.versions)
        .mix(FASTQ_GZIP_TEST.out.versions)

    // --- QC ---
    if (!params.skip_qc) {
        // save_trimmed_fail also writes --unpaired1/--unpaired2 (reads whose mate failed)
        FASTP(ch_reads.map { meta, reads -> [ meta, reads, [] ] }, false, use_singletons, false)
        ch_qc = FASTP.out.reads
        ch_read_stats = ch_read_stats.mix(FASTP.out.reads.map { meta, reads -> [ meta, 'fastp', reads ] })
        // FASTP emits versions via topic: versions (collected globally below)
    } else {
        ch_qc = ch_reads
    }

    // --- Singletons for metaSPAdes -s (opt-in): fastp's unpaired survivors, R1 + R2 ---
    ch_singletons = channel.empty()
    if (use_singletons) {
        COLLECT_SINGLETONS(FASTP.out.reads_fail)
        ch_singletons = COLLECT_SINGLETONS.out.reads
            .filter { _meta, s -> gz_has_reads(s) }
            .map { meta, s -> [ meta + [single_end: true], s ] }
    }

    // --- Read profiling (on raw reads, as per the bash workflow) ---
    // Check a database only when its step runs: the /srv/db defaults do not exist elsewhere (e.g. Bunya).
    ch_sylph_db = params.skip_sylph
        ? channel.value([])
        : channel.fromPath(params.sylph_db, checkIfExists: true).collect()
    ch_sylph_tax_meta = !params.skip_sylph && params.sylph_tax_metadata
        ? channel.fromPath(params.sylph_tax_metadata, checkIfExists: true).collect()
        : channel.value([])
    singlem_pkg = params.skip_singlem ? [] : file(params.singlem_metapackage, checkIfExists: true)
    READ_PROFILING(
        ch_reads,
        ch_sylph_db,
        ch_sylph_tax_meta,
        singlem_pkg,
        !params.skip_sylph,
        !params.skip_sylph && params.sylph_tax_metadata != null,
        !params.skip_singlem
    )
    ch_versions = ch_versions.mix(READ_PROFILING.out.versions)

    // --- Host removal ---
    if (!params.skip_host_removal) {
        if (params.cleanifier_db) {
            def cleanifier_filter = file(params.cleanifier_db, checkIfExists: true)
            def cleanifier_info   = file(cleanifier_filter.toString().replaceAll(/\.filter$/, '.info'), checkIfExists: true)
            ch_cleanifier_index = channel.value([cleanifier_filter, cleanifier_info])
        } else {
            if (!params.host_ref) {
                error "Host removal is enabled but neither --cleanifier_db nor --host_ref is set. Provide a Cleanifier .filter index, provide a FASTA with --host_ref to build one, or rerun with --skip_host_removal true."
            }
            CLEANIFIER_INDEX(file(params.host_ref, checkIfExists: true), params.cleanifier_nobjects ?: '')
            ch_cleanifier_index = CLEANIFIER_INDEX.out.index
            ch_versions = ch_versions.mix(CLEANIFIER_INDEX.out.versions)
        }
        HOST_REMOVAL(ch_qc, ch_cleanifier_index)
        ch_clean = HOST_REMOVAL.out.reads
        ch_read_stats = ch_read_stats.mix(HOST_REMOVAL.out.reads.map { meta, reads -> [ meta, 'cleanifier', reads ] })
        ch_versions = ch_versions.mix(HOST_REMOVAL.out.versions)
        if (use_singletons) {
            CLEANIFIER_SINGLETONS(ch_singletons, ch_cleanifier_index)
            ch_singletons = CLEANIFIER_SINGLETONS.out.reads.filter { _meta, s -> gz_has_reads(s) }
            ch_versions = ch_versions.mix(CLEANIFIER_SINGLETONS.out.versions)
        }
    } else {
        ch_clean = ch_qc
    }

    SEQKIT_STATS(ch_read_stats)
    ch_versions = ch_versions.mix(SEQKIT_STATS.out.versions)

    // Raw per-sample read/base totals -- the denominator for MAPPING_ASSESS's
    // bases-mapped percentages (the pipeline always supplies totals, since
    // CoverM's --discard-unmapped cache never carries them itself).
    ch_raw_stats = SEQKIT_STATS.out.stats
        .filter { _meta, stage, _t -> stage == 'raw' }
        .map { meta, _stage, t -> [ meta, t ] }

    // Read-stat report inputs (filled in as the relevant steps run)
    ch_scaffold_counts = channel.value([])
    ch_repmag_abund    = channel.value([])
    ch_hq_reps         = channel.value([])
    ch_hq_repmag_abund = channel.value([])
    ch_hq_derep_abund  = channel.value([])
    ch_hq_ref_abund    = channel.value([])
    ch_ws_derep_abund  = channel.value([])
    ch_ws_hq_abund     = channel.value([])
    ch_assess          = channel.empty()
    ch_assess_genomes  = channel.empty()

    // --- External reference genomes (normalise + CheckM2 + protein prediction) ---
    if (params.reference_genomes) {
        // A single-alternative brace glob (*.{fasta}) matches nothing, so only brace multiple extensions.
        def ref_exts = params.reference_genome_extension.tokenize(',')*.trim()
        def ref_glob = ref_exts.size() == 1 ? "*.${ref_exts[0]}" : "*.{${ref_exts.join(',')}}"
        ch_reference_files = channel
            .fromPath("${params.reference_genomes}/${ref_glob}", checkIfExists: true)
            .collect()
        REFERENCE_GENOMES(
            ch_reference_files,
            optpath(params.reference_genomes_checkm2),
            file(params.checkm2_db, checkIfExists: true),
            params.reference_genomes_checkm2 == null
        )
        ch_versions = ch_versions.mix(REFERENCE_GENOMES.out.versions)
    }

    // --- Assembly (metaSPAdes) ---
    ch_assembly = channel.empty()
    if (!params.skip_assembly) {
        // [R1, R2] or, with --metaspades_singletons, [R1, R2, singletons] (patched module: -s).
        // Joined on id: the singletons carry single_end:true. Samples with none stay paired-only.
        ch_spades_in = ch_clean
            .map { meta, reads -> [ meta.id, meta, reads ] }
            .join(ch_singletons.map { meta, s -> [ meta.id, s ] }, remainder: true)
            .filter { _id, meta, _reads, _singles -> meta != null }
            .map { _id, meta, reads, singles -> [ meta, singles ? reads + [ singles ] : reads, [], [] ] }
        SPADES(ch_spades_in, [], [])
        PREP_ASSEMBLY(SPADES.out.scaffolds)
        ch_assembly = PREP_ASSEMBLY.out.assembly    // [ meta, scaffolds.fasta ], scaffolds >= 500 bp
        ch_versions = ch_versions.mix(PREP_ASSEMBLY.out.versions)
        // SPADES emits versions via topic: versions (collected globally below)
    }

    // --- Map QC'd reads to each sample's assembled scaffolds ---
    if (!params.skip_assembly && !params.skip_read_mapping) {
        COVERM_CONTIG(
            ch_assembly
                .join(ch_clean)
                .map { meta, scaffolds, reads -> [ meta, reads, scaffolds ] }
        )
        ch_scaffold_counts = COVERM_CONTIG.out.counts.map { _meta, t -> t }.collect().ifEmpty([])
        ch_versions = ch_versions.mix(COVERM_CONTIG.out.versions)

        if (!params.skip_mapping_assessment) {
            MAPPING_ASSESS_SCAFFOLDS(
                COVERM_CONTIG.out.bams.join(COVERM_CONTIG.out.contig_map).join(ch_raw_stats),
                'Scaffolds'
            )
            ch_assess         = ch_assess.mix(MAPPING_ASSESS_SCAFFOLDS.out.sample_stats.map { _m, t -> t })
            ch_assess_genomes = ch_assess_genomes.mix(MAPPING_ASSESS_SCAFFOLDS.out.genome_stats.map { _m, t -> t })
            ch_versions = ch_versions.mix(MAPPING_ASSESS_SCAFFOLDS.out.versions)
        }
    }

    // --- Binning (Aviary) ---
    ch_aviary_in = ch_assembly.join(ch_clean)       // [ meta, assembly, reads ]
    if (!params.skip_binning) {
        AVIARY_RECOVER(
            ch_aviary_in,
            file(params.gtdbtk_db,  checkIfExists: true),
            file(params.checkm2_db, checkIfExists: true),
            file(params.eggnog_db,  checkIfExists: true)
        )
        // all renamed bins across samples; this is the canonical bin set for
        // CheckM, dereplication, read mapping, and downstream taxonomy/QC.
        AVIARY_COLLECT_BINS(AVIARY_RECOVER.out.bins.map { _meta, bins -> bins }.flatten().collect())
        ch_all_bins = AVIARY_COLLECT_BINS.out.bins
        ch_versions = ch_versions
            .mix(AVIARY_RECOVER.out.versions)
            .mix(AVIARY_COLLECT_BINS.out.versions)

        // CheckM on ALL bins (pre-dereplication). CheckM2 drives clustering; both
        // CheckM1 and CheckM2 feed the high-quality-representative selection.
        ch_checkm2_tsv = channel.value([])
        ch_checkm1_tsv = channel.value([])
        if (!params.skip_checkm) {
            CHECKM2_PREDICT(
                ch_all_bins.map { bins -> [ [id: 'all_bins'], bins ] },
                [ [:], file(params.checkm2_db) ]
            )
            ch_checkm2_tsv = CHECKM2_PREDICT.out.checkm2_tsv.map { _m, t -> t }
            // CHECKM2_PREDICT emits versions via topic: versions (collected globally below)
        }
        if (params.run_checkm1) {
            CHECKM1_LINEAGEWF(
                ch_all_bins,
                file(params.checkm1_db, checkIfExists: true)
            )
            ch_checkm1_tsv = CHECKM1_LINEAGEWF.out.summary
            ch_versions = ch_versions.mix(CHECKM1_LINEAGEWF.out.versions)
        }

        // --- Within-sample / within-group dereplication (independent of the cross-sample
        // path above; reuses the pooled CheckM reports — only each unit's bins are clustered) ---
        if (params.within_sample_dereplication != 'none') {
            def ck2 = ch_checkm2_tsv.first()   // broadcast the single-emission CheckM reports
            def ck1 = ch_checkm1_tsv.first()

            // grouping unit -> [meta, bins]; 'sample' keeps FULL meta (needed for the read join)
            ch_ws_bins = params.within_sample_dereplication == 'group'
                ? AVIARY_RECOVER.out.bins.map { meta, bins -> [ meta.group, bins ] }
                      .groupTuple().map { g, bl -> [ [id: g], bl.flatten() ] }
                : AVIARY_RECOVER.out.bins

            COVERM_CLUSTER_WS(ch_ws_bins, ck2, ck1)
            COVERM_CLUSTER_HQ_WS(ch_ws_bins, ck2, ck1)
            ch_versions = ch_versions.mix(COVERM_CLUSTER_WS.out.versions, COVERM_CLUSTER_HQ_WS.out.versions)

            if (!params.skip_read_mapping) {
                COVERM_GENOME_WS_DEREP(joinReps(ch_clean, COVERM_CLUSTER_WS.out.representatives))
                COVERM_GENOME_WS_HQ(joinReps(ch_clean, COVERM_CLUSTER_HQ_WS.out.representatives))
                ch_ws_derep_abund = COVERM_GENOME_WS_DEREP.out.abundance.map { _m, t -> t }.collect().ifEmpty([])
                ch_ws_hq_abund    = COVERM_GENOME_WS_HQ.out.abundance.map { _m, t -> t }.collect().ifEmpty([])
                ch_versions = ch_versions.mix(COVERM_GENOME_WS_DEREP.out.versions, COVERM_GENOME_WS_HQ.out.versions)

                if (!params.skip_mapping_assessment) {
                    MAPPING_ASSESS_WS_DEREP(
                        COVERM_GENOME_WS_DEREP.out.bams.join(COVERM_GENOME_WS_DEREP.out.contig_map).join(ch_raw_stats),
                        'PerSample_Derep_MAGs'
                    )
                    MAPPING_ASSESS_WS_HQ(
                        COVERM_GENOME_WS_HQ.out.bams.join(COVERM_GENOME_WS_HQ.out.contig_map).join(ch_raw_stats),
                        'PerSample_HQ_MAGs'
                    )
                    ch_assess = ch_assess
                        .mix(MAPPING_ASSESS_WS_DEREP.out.sample_stats.map { _m, t -> t })
                        .mix(MAPPING_ASSESS_WS_HQ.out.sample_stats.map { _m, t -> t })
                    ch_assess_genomes = ch_assess_genomes
                        .mix(MAPPING_ASSESS_WS_DEREP.out.genome_stats.map { _m, t -> t })
                        .mix(MAPPING_ASSESS_WS_HQ.out.genome_stats.map { _m, t -> t })
                    ch_versions = ch_versions.mix(MAPPING_ASSESS_WS_DEREP.out.versions, MAPPING_ASSESS_WS_HQ.out.versions)
                }
            }
        }

        // --- Dereplication ---
        if (!params.skip_dereplication) {
            COVERM_CLUSTER(ch_all_bins, ch_checkm2_tsv, ch_checkm1_tsv)
            ch_reps      = COVERM_CLUSTER.out.representatives.collect()
            ch_per_rep   = COVERM_CLUSTER.out.representatives.flatten()
                                .map { f -> [ [id: f.baseName], f ] }
            ch_hq_reps   = COVERM_CLUSTER.out.hq_representatives.collect().ifEmpty([])
            ch_versions = ch_versions.mix(COVERM_CLUSTER.out.versions)

            // HQ-first: extract HQ MAGs from the FULL bin set, THEN dereplicate them
            COVERM_CLUSTER_HQ(ch_all_bins, ch_checkm2_tsv, ch_checkm1_tsv)
            ch_hq_derep_reps = COVERM_CLUSTER_HQ.out.representatives.collect().ifEmpty([])
            ch_versions = ch_versions.mix(COVERM_CLUSTER_HQ.out.versions)

            // HQ-first + external reference genomes: dereplicate the HQ MAGs together with
            // the references (references always included; representatives chosen by CheckM2).
            if (params.reference_genomes) {
                COVERM_CLUSTER_HQ_REF(ch_all_bins, REFERENCE_GENOMES.out.genomes,
                                      ch_checkm2_tsv, ch_checkm1_tsv, REFERENCE_GENOMES.out.checkm2)
                ch_hq_ref_derep_reps = COVERM_CLUSTER_HQ_REF.out.representatives.collect().ifEmpty([])
                ch_versions = ch_versions.mix(COVERM_CLUSTER_HQ_REF.out.versions)
            }
        } else {
            ch_reps    = ch_all_bins
            ch_per_rep = AVIARY_COLLECT_BINS.out.bins.flatten().map { b -> [ [id: b.baseName], b ] }
        }

        // --- Map QC'd reads to representatives ---
        if (!params.skip_read_mapping) {
            COVERM_GENOME(ch_clean, ch_reps)
            ch_repmag_abund = COVERM_GENOME.out.abundance.map { _meta, t -> t }.collect().ifEmpty([])
            ch_versions = ch_versions.mix(COVERM_GENOME.out.versions)

            if (!params.skip_mapping_assessment) {
                MAPPING_ASSESS_BINS(
                    COVERM_GENOME.out.bams.join(COVERM_GENOME.out.contig_map).join(ch_raw_stats),
                    'Dereplicated_Bins'
                )
                ch_assess         = ch_assess.mix(MAPPING_ASSESS_BINS.out.sample_stats.map { _m, t -> t })
                ch_assess_genomes = ch_assess_genomes.mix(MAPPING_ASSESS_BINS.out.genome_stats.map { _m, t -> t })
                ch_versions = ch_versions.mix(MAPPING_ASSESS_BINS.out.versions)
            }

            // --- Map the same reads directly to the HQ-only subset (not extracted from
            // the full-set mapping above) — avoids undercounting HQ MAGs when dereplication
            // leaves redundant lower-quality near-duplicate bins that split reads away from them ---
            if (!params.skip_dereplication) {
                COVERM_GENOME_HQ(ch_clean, ch_hq_reps)
                ch_hq_repmag_abund = COVERM_GENOME_HQ.out.abundance.map { _meta, t -> t }.collect().ifEmpty([])
                ch_versions = ch_versions.mix(COVERM_GENOME_HQ.out.versions)

                // Map the same reads to the HQ-first-then-dereplicated set
                COVERM_GENOME_HQ_DEREP(ch_clean, ch_hq_derep_reps)
                ch_hq_derep_abund = COVERM_GENOME_HQ_DEREP.out.abundance.map { _meta, t -> t }.collect().ifEmpty([])
                ch_versions = ch_versions.mix(COVERM_GENOME_HQ_DEREP.out.versions)

                if (!params.skip_mapping_assessment) {
                    MAPPING_ASSESS_HQ_DIRECT(
                        COVERM_GENOME_HQ.out.bams.join(COVERM_GENOME_HQ.out.contig_map).join(ch_raw_stats),
                        'HQ_MAGs_direct'
                    )
                    MAPPING_ASSESS_HQ_DEREP(
                        COVERM_GENOME_HQ_DEREP.out.bams.join(COVERM_GENOME_HQ_DEREP.out.contig_map).join(ch_raw_stats),
                        'HQ_Derep_MAGs'
                    )
                    ch_assess = ch_assess
                        .mix(MAPPING_ASSESS_HQ_DIRECT.out.sample_stats.map { _m, t -> t })
                        .mix(MAPPING_ASSESS_HQ_DEREP.out.sample_stats.map { _m, t -> t })
                    ch_assess_genomes = ch_assess_genomes
                        .mix(MAPPING_ASSESS_HQ_DIRECT.out.genome_stats.map { _m, t -> t })
                        .mix(MAPPING_ASSESS_HQ_DEREP.out.genome_stats.map { _m, t -> t })
                    ch_versions = ch_versions.mix(MAPPING_ASSESS_HQ_DIRECT.out.versions, MAPPING_ASSESS_HQ_DEREP.out.versions)
                }

                // Map the same reads to the (HQ MAGs + reference genomes) dereplicated set
                if (params.reference_genomes) {
                    COVERM_GENOME_HQ_REF(ch_clean, ch_hq_ref_derep_reps)
                    ch_hq_ref_abund = COVERM_GENOME_HQ_REF.out.abundance.map { _meta, t -> t }.collect().ifEmpty([])
                    ch_versions = ch_versions.mix(COVERM_GENOME_HQ_REF.out.versions)

                    if (!params.skip_mapping_assessment) {
                        MAPPING_ASSESS_HQ_REF(
                            COVERM_GENOME_HQ_REF.out.bams.join(COVERM_GENOME_HQ_REF.out.contig_map).join(ch_raw_stats),
                            'HQ_Ref_MAGs'
                        )
                        ch_assess         = ch_assess.mix(MAPPING_ASSESS_HQ_REF.out.sample_stats.map { _m, t -> t })
                        ch_assess_genomes = ch_assess_genomes.mix(MAPPING_ASSESS_HQ_REF.out.genome_stats.map { _m, t -> t })
                        ch_versions = ch_versions.mix(MAPPING_ASSESS_HQ_REF.out.versions)
                    }
                }
            }
        }

        // --- Taxonomy + per-genome QC on all bins ---
        // Classify the external reference genomes in the same GTDB-Tk run when the user
        // wants their taxonomy and/or wants them placed in the marker tree.
        def classify_refs = params.reference_genomes && (params.reference_genomes_taxonomy || params.marker_tree_include_references)
        GENOME_TAXONOMY_QC(
            ch_all_bins,
            AVIARY_COLLECT_BINS.out.bins.flatten().map { b -> [ [id: b.baseName], b ] },
            params.skip_taxonomy ? [] : file(params.gtdbtk_db, checkIfExists: true),
            optpath(params.genomespot_models),
            params.run_dram_bins ? optpath(params.dram_db) : [],
            !params.skip_taxonomy,
            params.run_genomespot,
            params.run_barrnap,
            params.run_dram_bins,
            classify_refs ? REFERENCE_GENOMES.out.gtdbtk_genomes : channel.value([]),
            classify_refs
        )
        ch_versions = ch_versions.mix(GENOME_TAXONOMY_QC.out.versions)

        // --- Marker-gene tree of MAGs + selected GTDB references ---
        if (params.run_marker_tree && !params.skip_taxonomy) {
            def mt_genomes = params.marker_tree_genome_source == 'all_bins'          ? ch_all_bins
                           : params.marker_tree_genome_source == 'hq_representatives' ? ch_hq_derep_reps
                           :                                                            ch_reps
            // hq_representatives is the HQ-first-then-dereplicated set (HQ MAGs extracted from
            // the full bin set, then clustered among themselves) — already HQ-filtered upstream
            // (comp - 3*cont >= 50), so pass no CheckM2 report to avoid re-applying the threshold.
            def mt_checkm2 = params.marker_tree_genome_source == 'hq_representatives' ? channel.value([]) : ch_checkm2_tsv
            MARKER_GENE_TREE(
                GENOME_TAXONOMY_QC.out.gtdbtk_outdir,
                mt_genomes,
                mt_checkm2,
                params.marker_tree_include_references ? REFERENCE_GENOMES.out.gtdbtk_genomes : channel.value([])
            )
            ch_versions = ch_versions.mix(MARKER_GENE_TREE.out.versions)
        }
    }

    // --- Gene catalogue (from scaffold proteins, + optional external gene sources) ---
    // build_expanded_catalogue also gates RPKM's expanded-catalogue arg and
    // COMPARISON_READS's gene-mapping target below, so it's computed regardless
    // of skip_gene_catalogue.
    def build_expanded_catalogue = (params.reference_genomes && params.reference_genomes_in_catalogue) ||
                                    (params.comparison_assemblies as boolean)
    if (!params.skip_gene_catalogue) {
        PYRODIGAL_SCAFFOLDS(ch_assembly)

        // Each extra gene source (references, comparison assemblies) is independently
        // toggled: --reference_genomes_in_catalogue lets references feed dereplication/
        // strain comparison without also feeding the catalogue (e.g. when they were
        // themselves derived from the comparison assembly, to avoid double-counting).
        ch_catalogue_extra_faa = channel.empty()
        ch_catalogue_extra_fna = channel.empty()
        if (params.reference_genomes && params.reference_genomes_in_catalogue) {
            ch_catalogue_extra_faa = ch_catalogue_extra_faa.mix(REFERENCE_GENOMES.out.faa)
            ch_catalogue_extra_fna = ch_catalogue_extra_fna.mix(REFERENCE_GENOMES.out.fna)
        }
        if (params.comparison_assemblies) {
            COMPARISON_ASSEMBLIES(params.comparison_assemblies)
            ch_catalogue_extra_faa = ch_catalogue_extra_faa.mix(COMPARISON_ASSEMBLIES.out.faa)
            ch_catalogue_extra_fna = ch_catalogue_extra_fna.mix(COMPARISON_ASSEMBLIES.out.fna)
            ch_versions = ch_versions.mix(COMPARISON_ASSEMBLIES.out.versions)
        }

        GENE_CATALOGUE(
            PYRODIGAL_SCAFFOLDS.out.faa,
            PYRODIGAL_SCAFFOLDS.out.fna,
            params.catalogue_identities,
            params.skip_annotation ? [] : optpath(params.dram_db),
            !params.skip_annotation,
            ch_catalogue_extra_faa,
            ch_catalogue_extra_fna,
            build_expanded_catalogue
        )
        ch_versions = ch_versions
            .mix(PYRODIGAL_SCAFFOLDS.out.versions)
            .mix(GENE_CATALOGUE.out.versions)
    }

    // --- Comparison reads (external reads mapped against this run's bins + gene
    // catalogue, never assembled/binned themselves) ---
    if (params.comparison_reads) {
        if (params.skip_gene_catalogue) {
            log.info "comparison_reads: gene-catalogue mapping skipped (--skip_gene_catalogue true); bin mapping and community profiling still run."
        }
        COMPARISON_INPUT_CHECK(params.comparison_reads, params.mode)
        ch_comparison_gene_catalogue = params.skip_gene_catalogue ? [] :
            (build_expanded_catalogue ? GENE_CATALOGUE.out.expanded_catalogue : GENE_CATALOGUE.out.catalogue)
        COMPARISON_READS(
            COMPARISON_INPUT_CHECK.out.reads_short,
            false,
            !params.skip_qc,
            false,
            !params.skip_host_removal,
            params.skip_host_removal ? channel.value([]) : ch_cleanifier_index,
            !params.skip_sylph,
            !params.skip_sylph && params.sylph_tax_metadata != null,
            ch_sylph_db,
            ch_sylph_tax_meta,
            !params.skip_singlem,
            // also feeds the gene-catalogue RPKM markers unless prebuilt ones are given
            (!params.skip_singlem || (!params.skip_gene_catalogue && !(params.rpkm_singlem_marker_dbs && params.rpkm_singlem_marker_lengths)))
                ? file(params.singlem_metapackage, checkIfExists: true) : [],
            !params.skip_dereplication && !params.skip_read_mapping,
            ch_reps,
            !params.skip_mapping_assessment,
            !params.skip_gene_catalogue,
            ch_comparison_gene_catalogue,
            optpath(params.rpkm_singlem_marker_dbs),
            optpath(params.rpkm_singlem_marker_lengths),
            params.rpkm_min_read_length
        )
        ch_versions = ch_versions
            .mix(COMPARISON_INPUT_CHECK.out.versions)
            .mix(COMPARISON_READS.out.versions)
    }

    // --- Strain comparison (are samples carrying the same strain?) ---
    // Maps every sample to ONE shared reference set, so this sits after cross-sample
    // dereplication and COMPARISON_READS (whose cleaned reads can join it).
    if (params.run_instrain || params.run_tracs) {
        if (params.strain_genome_source == 'references') {
            COVERM_CLUSTER_STRAIN_REF(REFERENCE_GENOMES.out.genomes, REFERENCE_GENOMES.out.checkm2, [])
            ch_strain_ref_reps = COVERM_CLUSTER_STRAIN_REF.out.representatives.collect()
            ch_versions = ch_versions.mix(COVERM_CLUSTER_STRAIN_REF.out.versions)
        }
        def strain_genomes = params.strain_genome_source == 'representatives'           ? ch_reps
                           : params.strain_genome_source == 'hq_representatives_direct' ? ch_hq_reps
                           : params.strain_genome_source == 'hq_ref_representatives'    ? ch_hq_ref_derep_reps
                           : params.strain_genome_source == 'references'                ? ch_strain_ref_reps
                           :                                                              ch_hq_derep_reps
        def strain_reads = ch_clean
        if (params.strain_include_comparison_reads) {
            strain_reads = strain_reads.mix(
                COMPARISON_READS.out.clean_reads.map { meta, r -> [ meta + [cohort: 'comparison'], r ] }
            )
        }
        STRAIN_COMPARISON(
            strain_reads,
            strain_genomes,
            ch_checkm2_tsv,
            ch_checkm1_tsv,
            params.reference_genomes ? REFERENCE_GENOMES.out.checkm2 : channel.value([]),
            params.reference_genomes ? REFERENCE_GENOMES.out.genomes : channel.value([]),
            params.run_instrain,
            params.run_tracs,
            false
        )
        ch_versions = ch_versions.mix(STRAIN_COMPARISON.out.versions)
    }

    // --- RPKM (selected stream only: host-filtered fastp reads, or fastp reads if host removal is skipped) ---
    if (!params.skip_rpkm) {
        ch_rpkm_r1 = ch_clean.map { meta, reads -> [ meta, meta.single_end ? reads : reads[0] ] }
        RPKM(
            ch_rpkm_r1,
            GENE_CATALOGUE.out.catalogue,
            file(params.singlem_metapackage, checkIfExists: true),
            optpath(params.rpkm_singlem_marker_dbs),
            optpath(params.rpkm_singlem_marker_lengths),
            params.rpkm_min_read_length,
            build_expanded_catalogue ? GENE_CATALOGUE.out.expanded_catalogue : []
        )
        ch_versions = ch_versions.mix(RPKM.out.versions)
    }

    // --- Mobile elements (virus/plasmid) ---
    if (!params.skip_mobile_elements) {
        MOBILE_ELEMENTS(
            ch_assembly,
            file(params.genomad_db, checkIfExists: true),
            file(params.checkv_db,  checkIfExists: true)
        )
        ch_versions = ch_versions.mix(MOBILE_ELEMENTS.out.versions)
    }

    // --- Sequencing coverage assessment ---
    if (params.run_nonpareil) {
        NONPAREIL(ch_clean)
        ch_versions = ch_versions.mix(NONPAREIL.out.versions)
    }

    // --- Read-stat report (per-sample read tracking across all steps) ---
    READ_STAT_REPORT(
        'metagenome',
        SEQKIT_STATS.out.stats.map { _meta, _stage, t -> t }.collect(),
        ch_scaffold_counts,
        [],
        ch_repmag_abund,
        ch_hq_reps,
        ch_hq_repmag_abund,
        ch_hq_derep_abund,
        ch_hq_ref_abund,
        ch_ws_derep_abund,
        ch_ws_hq_abund,
        ch_assess.collect().ifEmpty([]),
        ch_assess_genomes.collect().ifEmpty([])
    )
    ch_versions = ch_versions.mix(READ_STAT_REPORT.out.versions)

    // --- Software versions manifest ---
    // nf-core modules emit tuples via topic: versions; convert to file and merge with local versions
    ch_nfcore_versions = channel.topic('versions')
        .collectFile(name: 'nfcore_versions.yml', newLine: true) { process, tool, version ->
            "\"${process}\":\n    ${tool}: ${version}"
        }
    DUMP_SOFTWARE_VERSIONS(ch_versions.mix(ch_nfcore_versions).collect())
}
