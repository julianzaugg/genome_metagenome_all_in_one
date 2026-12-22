/*
 * NANOPORE_METAGENOME — long-read metagenome workflow.
 *
 * Short reads on hybrid rows (fastq_1/fastq_2) are used for one thing only:
 * Polypolish of that sample's long-read assembly before Aviary. Everything
 * else (profiling, host removal, binning, mapping) uses the long reads.
 */

include { INPUT_CHECK }        from '../subworkflows/local/input_check'
include { INPUT_CHECK as COMPARISON_INPUT_CHECK } from '../subworkflows/local/input_check'
include { COMPARISON_ASSEMBLIES } from '../subworkflows/local/comparison_assemblies'
include { COMPARISON_READS }      from '../subworkflows/local/comparison_reads'
include { LONG_READ_QC }       from '../subworkflows/local/long_read_qc'
include { READ_PROFILING }     from '../subworkflows/local/read_profiling'
include { HOST_REMOVAL }       from '../subworkflows/local/host_removal'
include { REFERENCE_GENOMES }  from '../subworkflows/local/reference_genomes'
include { GENE_CATALOGUE }     from '../subworkflows/local/gene_catalogue'
include { GENOME_TAXONOMY_QC } from '../subworkflows/local/genome_taxonomy_qc'
include { MARKER_GENE_TREE }   from '../subworkflows/local/marker_gene_tree'
include { STRAIN_COMPARISON }  from '../subworkflows/local/strain_comparison'
include { MOBILE_ELEMENTS }    from '../subworkflows/local/mobile_elements'

include { FASTP }                       from '../modules/nf-core/fastp/main'
include { FASTQ_GZIP_TEST }             from '../modules/local/validate'
include { MYLOASM; POLYPOLISH }         from '../modules/local/assembly_isolate'
include { DORADO_POLISH }               from '../modules/local/long_reads'
include { CHECKM2_PREDICT }             from '../modules/nf-core/checkm2/predict/main'
include { AVIARY_RECOVER; AVIARY_COLLECT_BINS } from '../modules/local/aviary'
include { COVERM_CLUSTER; COVERM_CLUSTER as COVERM_CLUSTER_STRAIN_REF; COVERM_CLUSTER_HQ; COVERM_CLUSTER_HQ_REF; COVERM_GENOME as COVERM_GENOME_ONT; COVERM_GENOME as COVERM_GENOME_HQ_ONT; COVERM_GENOME as COVERM_GENOME_HQ_DEREP_ONT; COVERM_GENOME as COVERM_GENOME_HQ_REF_ONT; COVERM_CONTIG as COVERM_CONTIG_ONT } from '../modules/local/coverm'
include { COVERM_CLUSTER_WS; COVERM_CLUSTER_HQ_WS; COVERM_GENOME_PAIRED as COVERM_GENOME_WS_DEREP_ONT; COVERM_GENOME_PAIRED as COVERM_GENOME_WS_HQ_ONT } from '../modules/local/coverm'
include { MAPPING_ASSESS as MAPPING_ASSESS_SCAFFOLDS_ONT; MAPPING_ASSESS as MAPPING_ASSESS_BINS_ONT; MAPPING_ASSESS as MAPPING_ASSESS_HQ_DIRECT_ONT; MAPPING_ASSESS as MAPPING_ASSESS_HQ_DEREP_ONT; MAPPING_ASSESS as MAPPING_ASSESS_HQ_REF_ONT; MAPPING_ASSESS as MAPPING_ASSESS_WS_DEREP_ONT; MAPPING_ASSESS as MAPPING_ASSESS_WS_HQ_ONT } from '../modules/local/mapping_assessment'
include { CHECKM1_LINEAGEWF }           from '../modules/local/checkm1'
include { PYRODIGAL as PYRODIGAL_SCAFFOLDS } from '../modules/local/pyrodigal'
include { NONPAREIL }                   from '../modules/local/nonpareil'
include { READ_STAT_REPORT }            from '../modules/local/read_stat_report'
include { SEQKIT_STATS }                from '../modules/local/read_stats'
include { CLEANIFIER_INDEX }            from '../modules/local/host_removal'
include { DUMP_SOFTWARE_VERSIONS }      from '../modules/local/dump_software_versions'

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

workflow NANOPORE_METAGENOME {

    if (!params.input) { error "Mode 'nanopore_metagenome' requires --input <samplesheet.csv>" }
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
    if (params.run_instrain) {
        error "--run_instrain is not supported for nanopore_metagenome: inStrain's SNV model assumes short, low-error reads and there is no validated long-read parameterisation (swapping in a long-read aligner does not change the statistics). Use --run_tracs true, which supports long reads natively."
    }
    if (params.run_tracs) {
        if (params.skip_binning || params.skip_dereplication) {
            error "Strain comparison (--run_tracs) maps every sample to ONE shared cross-sample reference set, which needs binning + cross-sample dereplication. Rerun with --skip_binning false --skip_dereplication false, or unset --run_tracs. (--within_sample_dereplication is a separate, additive path and is not a substitute: it clusters each sample's bins on their own, so it produces no shared reference.)"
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
        if (!(params.run_tracs)) {
            error "--strain_include_comparison_reads needs strain comparison enabled (--run_tracs)."
        }
    }

    if (params.comparison_assemblies && params.skip_gene_catalogue) {
        error "--comparison_assemblies feeds the expanded gene catalogue, which needs the gene catalogue enabled. Rerun with --skip_gene_catalogue false, or unset --comparison_assemblies."
    }
    if (params.comparison_reads) {
        if (params.skip_binning || params.skip_dereplication) {
            error "--comparison_reads maps external reads to the final dereplicated bin representatives, which needs binning + dereplication. Rerun with --skip_binning false --skip_dereplication false, or unset --comparison_reads."
        }
        def no_long = file(params.comparison_reads, checkIfExists: true).splitCsv(header: true, strip: true)
            .findAll { row -> !row.long_reads?.trim() }
            .collect { row -> row.sample }
        if (no_long) {
            error "--comparison_reads in nanopore_metagenome needs a long_reads FASTQ on every row (POD5 and short-read-only comparison samples are not supported). Missing for: ${no_long.join(', ')}"
        }
    }

    INPUT_CHECK(params.input, params.mode)

    ch_direct_long = INPUT_CHECK.out.reads_long
        .filter { meta, _reads -> !params.force_dorado_basecalling || !meta.has_pod5 }
    ch_pod5_basecall = INPUT_CHECK.out.pod5
        .filter { meta, _pod5 -> params.force_dorado_basecalling || !meta.has_long_reads }

    LONG_READ_QC(
        ch_direct_long,
        ch_pod5_basecall,
        params.dorado_model,
        params.dorado_barcode_kit ?: '',
        params.dorado_device,
        true,
        !params.skip_porechop,
        !params.skip_qc
    )
    ch_reads = LONG_READ_QC.out.reads
    ch_versions = channel.empty()
        .mix(INPUT_CHECK.out.versions)
        .mix(LONG_READ_QC.out.versions)

    // Short reads of hybrid rows: QC'd only to polish that sample's assembly.
    ch_short = channel.empty()
    if (!params.skip_assembly && !params.skip_polypolish) {
        if (!params.skip_qc) {
            FASTP(INPUT_CHECK.out.reads_short.map { meta, reads -> [ meta, reads, [] ] }, false, false, false)
            ch_short = FASTP.out.reads
            // FASTP emits versions via topic: versions (collected globally below)
        } else {
            FASTQ_GZIP_TEST(INPUT_CHECK.out.reads_short)
            ch_short = FASTQ_GZIP_TEST.out.reads
            ch_versions = ch_versions.mix(FASTQ_GZIP_TEST.out.versions)
        }
    }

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
        HOST_REMOVAL(ch_reads, ch_cleanifier_index)
        ch_clean = HOST_REMOVAL.out.reads
        ch_versions = ch_versions.mix(HOST_REMOVAL.out.versions)
        // Host removal runs after LONG_READ_QC, so its read counts need their own SeqKit
        // pass for the read-stat report (Cleanifier_count/percent), like the QC stages.
        SEQKIT_STATS(HOST_REMOVAL.out.reads.map { meta, reads -> [ meta, 'cleanifier', reads ] })
        ch_host_removal_stats = SEQKIT_STATS.out.stats
        ch_versions = ch_versions.mix(SEQKIT_STATS.out.versions)
    } else {
        ch_clean = ch_reads
        ch_host_removal_stats = channel.empty()
    }

    // Raw per-sample read/base totals -- the denominator for MAPPING_ASSESS's
    // bases-mapped percentages (the pipeline always supplies totals, since
    // CoverM's --discard-unmapped cache never carries them itself).
    ch_raw_stats = LONG_READ_QC.out.stats
        .filter { _meta, stage, _t -> stage == 'raw_long' }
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

    ch_assembly = channel.empty()
    if (!params.skip_assembly) {
        MYLOASM(ch_clean)
        ch_assembly = MYLOASM.out.assembly
        ch_versions = ch_versions.mix(MYLOASM.out.versions)

        if (!params.skip_dorado_polish) {
            DORADO_POLISH(
                ch_assembly.join(ch_clean).map { meta, assembly, reads -> [ meta, assembly, reads ] },
                params.dorado_device
            )
            ch_assembly = DORADO_POLISH.out.assembly
            ch_versions = ch_versions.mix(DORADO_POLISH.out.versions)
        }

        // Short-read polish for hybrid samples; long-read-only samples pass through.
        // INPUT_CHECK's reads_short meta lacks single_end:true, so join on id.
        if (!params.skip_polypolish) {
            ch_polypolish_in = ch_assembly
                .map { meta, assembly -> [ meta.id, meta, assembly ] }
                .join(ch_short.map { meta, reads -> [ meta.id, reads ] })
                .map { _id, meta, assembly, reads -> [ meta, assembly, reads ] }
                .filter { meta, _assembly, _reads -> meta.has_short_reads }
            POLYPOLISH(ch_polypolish_in)
            ch_assembly = ch_assembly.filter { meta, _assembly -> !meta.has_short_reads }
                .mix(POLYPOLISH.out.assembly)
            ch_versions = ch_versions.mix(POLYPOLISH.out.versions)
        }
    }

    if (!params.skip_assembly && !params.skip_read_mapping) {
        COVERM_CONTIG_ONT(
            ch_assembly
                .join(ch_clean)
                .map { meta, scaffolds, reads -> [ meta, reads, scaffolds ] }
        )
        ch_scaffold_counts = COVERM_CONTIG_ONT.out.counts.map { _meta, t -> t }.collect().ifEmpty([])
        ch_versions = ch_versions.mix(COVERM_CONTIG_ONT.out.versions)

        if (!params.skip_mapping_assessment) {
            MAPPING_ASSESS_SCAFFOLDS_ONT(
                COVERM_CONTIG_ONT.out.bams.join(COVERM_CONTIG_ONT.out.contig_map).join(ch_raw_stats),
                'Scaffolds'
            )
            ch_assess         = ch_assess.mix(MAPPING_ASSESS_SCAFFOLDS_ONT.out.sample_stats.map { _m, t -> t })
            ch_assess_genomes = ch_assess_genomes.mix(MAPPING_ASSESS_SCAFFOLDS_ONT.out.genome_stats.map { _m, t -> t })
            ch_versions = ch_versions.mix(MAPPING_ASSESS_SCAFFOLDS_ONT.out.versions)
        }
    }

    if (!params.skip_binning) {
        AVIARY_RECOVER(
            ch_assembly.join(ch_clean),
            file(params.gtdbtk_db,  checkIfExists: true),
            file(params.checkm2_db, checkIfExists: true),
            file(params.eggnog_db,  checkIfExists: true)
        )
        AVIARY_COLLECT_BINS(AVIARY_RECOVER.out.bins.map { _meta, bins -> bins }.flatten().collect())
        ch_all_bins = AVIARY_COLLECT_BINS.out.bins
        ch_versions = ch_versions
            .mix(AVIARY_RECOVER.out.versions)
            .mix(AVIARY_COLLECT_BINS.out.versions)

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
        // path below; reuses the pooled CheckM reports — only each unit's bins are clustered) ---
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
                COVERM_GENOME_WS_DEREP_ONT(joinReps(ch_clean, COVERM_CLUSTER_WS.out.representatives))
                COVERM_GENOME_WS_HQ_ONT(joinReps(ch_clean, COVERM_CLUSTER_HQ_WS.out.representatives))
                ch_ws_derep_abund = COVERM_GENOME_WS_DEREP_ONT.out.abundance.map { _m, t -> t }.collect().ifEmpty([])
                ch_ws_hq_abund    = COVERM_GENOME_WS_HQ_ONT.out.abundance.map { _m, t -> t }.collect().ifEmpty([])
                ch_versions = ch_versions.mix(COVERM_GENOME_WS_DEREP_ONT.out.versions, COVERM_GENOME_WS_HQ_ONT.out.versions)

                if (!params.skip_mapping_assessment) {
                    MAPPING_ASSESS_WS_DEREP_ONT(
                        COVERM_GENOME_WS_DEREP_ONT.out.bams.join(COVERM_GENOME_WS_DEREP_ONT.out.contig_map).join(ch_raw_stats),
                        'PerSample_Derep_MAGs'
                    )
                    MAPPING_ASSESS_WS_HQ_ONT(
                        COVERM_GENOME_WS_HQ_ONT.out.bams.join(COVERM_GENOME_WS_HQ_ONT.out.contig_map).join(ch_raw_stats),
                        'PerSample_HQ_MAGs'
                    )
                    ch_assess = ch_assess
                        .mix(MAPPING_ASSESS_WS_DEREP_ONT.out.sample_stats.map { _m, t -> t })
                        .mix(MAPPING_ASSESS_WS_HQ_ONT.out.sample_stats.map { _m, t -> t })
                    ch_assess_genomes = ch_assess_genomes
                        .mix(MAPPING_ASSESS_WS_DEREP_ONT.out.genome_stats.map { _m, t -> t })
                        .mix(MAPPING_ASSESS_WS_HQ_ONT.out.genome_stats.map { _m, t -> t })
                    ch_versions = ch_versions.mix(MAPPING_ASSESS_WS_DEREP_ONT.out.versions, MAPPING_ASSESS_WS_HQ_ONT.out.versions)
                }
            }
        }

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

            // HQ-first + external reference genomes (references always included;
            // representatives chosen by CheckM2). See illumina_metagenome.nf.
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

        if (!params.skip_read_mapping) {
            COVERM_GENOME_ONT(ch_clean, ch_reps)
            ch_repmag_abund = COVERM_GENOME_ONT.out.abundance.map { _meta, t -> t }.collect().ifEmpty([])
            ch_versions = ch_versions.mix(COVERM_GENOME_ONT.out.versions)

            if (!params.skip_mapping_assessment) {
                MAPPING_ASSESS_BINS_ONT(
                    COVERM_GENOME_ONT.out.bams.join(COVERM_GENOME_ONT.out.contig_map).join(ch_raw_stats),
                    'Dereplicated_Bins'
                )
                ch_assess         = ch_assess.mix(MAPPING_ASSESS_BINS_ONT.out.sample_stats.map { _m, t -> t })
                ch_assess_genomes = ch_assess_genomes.mix(MAPPING_ASSESS_BINS_ONT.out.genome_stats.map { _m, t -> t })
                ch_versions = ch_versions.mix(MAPPING_ASSESS_BINS_ONT.out.versions)
            }

            // --- Map the same reads directly to the HQ-only subset (see illumina_metagenome.nf
            // for why this is kept separate from the full-set subset extraction) ---
            if (!params.skip_dereplication) {
                COVERM_GENOME_HQ_ONT(ch_clean, ch_hq_reps)
                ch_hq_repmag_abund = COVERM_GENOME_HQ_ONT.out.abundance.map { _meta, t -> t }.collect().ifEmpty([])
                ch_versions = ch_versions.mix(COVERM_GENOME_HQ_ONT.out.versions)

                // Map the same reads to the HQ-first-then-dereplicated set
                COVERM_GENOME_HQ_DEREP_ONT(ch_clean, ch_hq_derep_reps)
                ch_hq_derep_abund = COVERM_GENOME_HQ_DEREP_ONT.out.abundance.map { _meta, t -> t }.collect().ifEmpty([])
                ch_versions = ch_versions.mix(COVERM_GENOME_HQ_DEREP_ONT.out.versions)

                if (!params.skip_mapping_assessment) {
                    MAPPING_ASSESS_HQ_DIRECT_ONT(
                        COVERM_GENOME_HQ_ONT.out.bams.join(COVERM_GENOME_HQ_ONT.out.contig_map).join(ch_raw_stats),
                        'HQ_MAGs_direct'
                    )
                    MAPPING_ASSESS_HQ_DEREP_ONT(
                        COVERM_GENOME_HQ_DEREP_ONT.out.bams.join(COVERM_GENOME_HQ_DEREP_ONT.out.contig_map).join(ch_raw_stats),
                        'HQ_Derep_MAGs'
                    )
                    ch_assess = ch_assess
                        .mix(MAPPING_ASSESS_HQ_DIRECT_ONT.out.sample_stats.map { _m, t -> t })
                        .mix(MAPPING_ASSESS_HQ_DEREP_ONT.out.sample_stats.map { _m, t -> t })
                    ch_assess_genomes = ch_assess_genomes
                        .mix(MAPPING_ASSESS_HQ_DIRECT_ONT.out.genome_stats.map { _m, t -> t })
                        .mix(MAPPING_ASSESS_HQ_DEREP_ONT.out.genome_stats.map { _m, t -> t })
                    ch_versions = ch_versions.mix(MAPPING_ASSESS_HQ_DIRECT_ONT.out.versions, MAPPING_ASSESS_HQ_DEREP_ONT.out.versions)
                }

                // Map the same reads to the (HQ MAGs + reference genomes) dereplicated set
                if (params.reference_genomes) {
                    COVERM_GENOME_HQ_REF_ONT(ch_clean, ch_hq_ref_derep_reps)
                    ch_hq_ref_abund = COVERM_GENOME_HQ_REF_ONT.out.abundance.map { _meta, t -> t }.collect().ifEmpty([])
                    ch_versions = ch_versions.mix(COVERM_GENOME_HQ_REF_ONT.out.versions)

                    if (!params.skip_mapping_assessment) {
                        MAPPING_ASSESS_HQ_REF_ONT(
                            COVERM_GENOME_HQ_REF_ONT.out.bams.join(COVERM_GENOME_HQ_REF_ONT.out.contig_map).join(ch_raw_stats),
                            'HQ_Ref_MAGs'
                        )
                        ch_assess         = ch_assess.mix(MAPPING_ASSESS_HQ_REF_ONT.out.sample_stats.map { _m, t -> t })
                        ch_assess_genomes = ch_assess_genomes.mix(MAPPING_ASSESS_HQ_REF_ONT.out.genome_stats.map { _m, t -> t })
                        ch_versions = ch_versions.mix(MAPPING_ASSESS_HQ_REF_ONT.out.versions)
                    }
                }
            }
        }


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

    // --- Gene catalogue (scaffold proteins, + optional external gene sources; see
    // illumina_metagenome.nf for why each extra source is toggled independently) ---
    def build_expanded_catalogue = (params.reference_genomes && params.reference_genomes_in_catalogue) ||
                                    (params.comparison_assemblies as boolean)
    if (!params.skip_gene_catalogue) {
        PYRODIGAL_SCAFFOLDS(ch_assembly)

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

    // --- Comparison reads (external long reads mapped against this run's bins; never
    // assembled/binned, and not mapped to the gene catalogue -- no long-read RPKM) ---
    if (params.comparison_reads) {
        COMPARISON_INPUT_CHECK(params.comparison_reads, params.mode)
        COMPARISON_READS(
            COMPARISON_INPUT_CHECK.out.reads_long,
            true,
            !params.skip_qc,
            !params.skip_porechop,
            !params.skip_host_removal,
            params.skip_host_removal ? channel.value([]) : ch_cleanifier_index,
            !params.skip_sylph,
            !params.skip_sylph && params.sylph_tax_metadata != null,
            ch_sylph_db,
            ch_sylph_tax_meta,
            !params.skip_singlem,
            singlem_pkg,
            !params.skip_read_mapping,
            ch_reps,
            !params.skip_mapping_assessment,
            false,
            [],
            [],
            [],
            params.rpkm_min_read_length
        )
        ch_versions = ch_versions
            .mix(COMPARISON_INPUT_CHECK.out.versions)
            .mix(COMPARISON_READS.out.versions)
    }

    // --- Strain comparison (are samples carrying the same strain?) ---
    // Maps every sample to ONE shared reference set, so this sits after cross-sample
    // dereplication and COMPARISON_READS (whose cleaned reads can join it).
    // inStrain is short-read only (guarded above), so only TRACS runs here.
    if (params.run_tracs) {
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
            false,
            params.run_tracs,
            true
        )
        ch_versions = ch_versions.mix(STRAIN_COMPARISON.out.versions)
    }

    if (!params.skip_mobile_elements) {
        MOBILE_ELEMENTS(
            ch_assembly,
            file(params.genomad_db, checkIfExists: true),
            file(params.checkv_db,  checkIfExists: true)
        )
        ch_versions = ch_versions.mix(MOBILE_ELEMENTS.out.versions)
    }

    if (params.run_nonpareil) {
        NONPAREIL(ch_clean)
        ch_versions = ch_versions.mix(NONPAREIL.out.versions)
    }

    // --- Read-stat report (per-sample read tracking across all steps) ---
    READ_STAT_REPORT(
        'metagenome',
        LONG_READ_QC.out.stats.mix(ch_host_removal_stats).map { _meta, _stage, t -> t }.collect(),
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
    ch_nfcore_versions = channel.topic('versions')
        .collectFile(name: 'nfcore_versions.yml', newLine: true) { process, tool, version ->
            "\"${process}\":\n    ${tool}: ${version}"
        }
    DUMP_SOFTWARE_VERSIONS(ch_versions.mix(ch_nfcore_versions).collect())
}
