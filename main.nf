#!/usr/bin/env nextflow
/*
 * gmaio — genome & metagenome all-in-one
 * Entry point. Routes on --mode to one of four track workflows (or DB download).
 */

nextflow.enable.dsl = 2

include { validateParameters; paramsHelp; paramsSummaryLog } from 'plugin/nf-schema'

include { ILLUMINA_METAGENOME } from './workflows/illumina_metagenome'
include { NANOPORE_METAGENOME } from './workflows/nanopore_metagenome'
include { ILLUMINA_ISOLATE    } from './workflows/illumina_isolate'
include { NANOPORE_ISOLATE    } from './workflows/nanopore_isolate'
include { DOWNLOAD_DBS         } from './workflows/download_dbs'

// Parameter types. Defaults live in nextflow.config (and profiles); declaring the types here
// makes Nextflow convert command-line values (e.g. `--skip_sylph false` to a real false) and
// reject unknown or mistyped parameters. Keep in step with nextflow.config and nextflow_schema.json.
params {
    // Core options
    mode:                             String?
    input:                            String?
    comparison_reads:                 String?
    comparison_assemblies:            String?
    outdir:                           String?
    publish_dir_mode:                 String?
    email:                            String?
    monochrome_logs:                  Boolean
    // Containers
    container_base:                   String?
    aviary_container:                 String?
    tracs_container:                  String?
    dorado_container:                 String?
    // Reference databases
    gtdbtk_db:                        String?
    checkm2_db:                       String?
    checkm1_db:                       String?
    singlem_metapackage:              String?
    rpkm_singlem_marker_dbs:          String?
    rpkm_singlem_marker_lengths:      String?
    sylph_db:                         String?
    sylph_tax_metadata:               String?
    bakta_db:                         String?
    dram_db:                          String?
    genomad_db:                       String?
    checkv_db:                        String?
    eggnog_db:                        String?
    amrfinder_db:                     String?
    host_ref:                         String?
    cleanifier_db:                    String?
    cleanifier_nobjects:              Integer?
    genomespot_models:                String?
    bakta_reference_proteins:         String?
    reference_genomes:                String?
    reference_genome_extension:       String?
    reference_genomes_checkm2:        String?
    reference_genomes_taxonomy:       Boolean
    reference_genomes_in_catalogue:   Boolean
    download_db:                      String?
    db_outdir:                        String?
    // Step toggles
    skip_qc:                          Boolean
    skip_sylph:                       Boolean
    skip_singlem:                     Boolean
    skip_host_removal:                Boolean
    skip_assembly:                    Boolean
    skip_binning:                     Boolean
    skip_dereplication:               Boolean
    skip_read_mapping:                Boolean
    skip_mapping_assessment:          Boolean
    skip_gene_catalogue:              Boolean
    skip_rpkm:                        Boolean
    skip_annotation:                  Boolean
    skip_taxonomy:                    Boolean
    skip_checkm:                      Boolean
    skip_mobile_elements:             Boolean
    skip_porechop:                    Boolean
    skip_dorado_polish:               Boolean
    skip_polypolish:                  Boolean
    skip_comparative:                 Boolean
    run_nonpareil:                    Boolean
    run_genomespot:                   Boolean
    run_barrnap:                      Boolean
    run_dram_bins:                    Boolean
    run_checkm1:                      Boolean
    hq_quality_source:                String?
    within_sample_dereplication:      String?
    run_fastani:                      Boolean
    run_parsnp:                       Boolean
    run_panaroo:                      Boolean
    run_chewbbaca:                    Boolean
    run_tree:                         Boolean
    run_marker_tree:                  Boolean
    run_instrain:                     Boolean
    run_tracs:                        Boolean
    strain_genome_source:             String?
    strain_include_comparison_reads:  Boolean
    strain_min_completeness:          Float
    strain_max_contamination:         Float
    // Tool-choice slots
    catalogue_clusterer:              String?
    catalogue_identities:             String?
    rpkm_min_read_length:             Integer
    metaspades_singletons:            Boolean
    core_alignment:                   String?
    tree_builder:                     String?
    sylph_profile_args:               String?
    aviary_extra_binners:             String?
    marker_tree_builder:              String?
    marker_tree_genome_source:        String?
    marker_tree_min_completeness:     Float
    marker_tree_max_contamination:    Float
    marker_tree_use_closest:          Boolean
    marker_tree_use_related:          Boolean
    marker_tree_closest_n:            Integer
    marker_tree_related_per_order:    Integer
    marker_tree_exclude_pattern:      String?
    marker_tree_reference_accessions: String?
    marker_tree_include_references:   Boolean
    // Nanopore options
    dorado_model:                     String?
    dorado_barcode_kit:               String?
    dorado_device:                    String?
    dorado_models_dir:                String?
    force_dorado_basecalling:         Boolean
    long_read_type:                   String?
    aviary_long_read_type:            String?
    // Isolate comparative options
    comparison_manifest:              String?
    samples_include:                  String?
    chewbbaca_training_file:          String?
    chewbbaca_cgmlst_thresholds:      String?
    // Resource ceilings
    max_cpus:                         Integer
    max_memory:                       String?
    max_time:                         String?
    slurm_account:                    String?
    slurm_qos:                        String?
    slurm_gpu_qos:                    String?
    task_scratch:                     String?
    bunya_gpu_options:                String?
    // Generic
    validate_params:                  Boolean
    help:                             String?
    // Run control (not in the schema)
    helpFull:                         Boolean
    showHidden:                       Boolean
}

def validModes() {
    return ['illumina_metagenome', 'nanopore_metagenome', 'illumina_isolate', 'nanopore_isolate', 'download_dbs']
}

workflow {

    // Capture workflow metadata and params now: under the v1 parser both are null inside the handler.
    def wf = workflow
    def ps = params
    workflow.onComplete {
        if (ps.help || ps.helpFull) {
            return
        }
        log.info ( wf.success
            ? "\n[gmaio] Pipeline completed successfully (mode=${ps.mode}). Results in: ${ps.outdir}\n"
            : "\n[gmaio] Pipeline completed with errors (mode=${ps.mode}).\n" )
        def pf = file("${ps.outdir}/pipeline_info/run_params.json")
        pf.parent.mkdirs()
        pf.text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(ps))
    }

    // --- Help ---
    if (params.help || params.helpFull) {
        // --help <param> prints that parameter's details; a bare --help the overview.
        log.info paramsHelp(
            parameter: params.help in [null, 'true', 'false'] ? null : params.help,
            command: "nextflow run . -profile bunya --mode illumina_metagenome --input samplesheet.csv",
            fullHelp: params.helpFull,
            showHidden: params.showHidden
        )
        exit 0
    }

    // --- Mode validation ---
    if (!params.mode) {
        error "You must supply --mode <${validModes().join(' | ')}>"
    }
    if (!validModes().contains(params.mode)) {
        error "Unknown --mode '${params.mode}'. Valid: ${validModes().join(', ')}"
    }

    // --- Param validation (nf-schema) ---
    if (params.validate_params) {
        validateParameters()
    }

    // HQ classification source must have a CheckM report available to read from.
    if (params.hq_quality_source == 'checkm1' && !params.run_checkm1) {
        error "hq_quality_source='checkm1' requires run_checkm1=true (CheckM1 is not being run)."
    }
    if (params.hq_quality_source == 'checkm2' && params.skip_checkm) {
        error "hq_quality_source='checkm2' requires skip_checkm=false (CheckM2 is not being run)."
    }
    if (params.hq_quality_source == 'both' && (params.skip_checkm || !params.run_checkm1)) {
        error "hq_quality_source='both' (pass in CheckM1 AND CheckM2) requires skip_checkm=false and run_checkm1=true. Use 'either', 'checkm1' or 'checkm2' when only one CheckM runs."
    }
    log.info paramsSummaryLog()

    // --- Route ---
    if (params.mode == 'download_dbs') {
        DOWNLOAD_DBS()
    } else if (params.mode == 'illumina_metagenome') {
        ILLUMINA_METAGENOME()
    } else if (params.mode == 'nanopore_metagenome') {
        NANOPORE_METAGENOME()
    } else if (params.mode == 'illumina_isolate') {
        ILLUMINA_ISOLATE()
    } else if (params.mode == 'nanopore_isolate') {
        NANOPORE_ISOLATE()
    }
}
