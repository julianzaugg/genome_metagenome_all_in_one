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

def validModes() {
    return ['illumina_metagenome', 'nanopore_metagenome', 'illumina_isolate', 'nanopore_isolate', 'download_dbs']
}

workflow {

    // Capture workflow metadata and params now: under the v1 parser both are null inside the handler.
    def wf = workflow
    def ps = params
    workflow.onComplete {
        log.info ( wf.success
            ? "\n[gmaio] Pipeline completed successfully (mode=${ps.mode}). Results in: ${ps.outdir}\n"
            : "\n[gmaio] Pipeline completed with errors (mode=${ps.mode}).\n" )
        def pf = file("${ps.outdir}/pipeline_info/run_params.json")
        pf.parent.mkdirs()
        pf.text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(ps))
    }

    // --- Help ---
    if (params.help) {
        log.info paramsHelp("nextflow run . -profile bunya --mode illumina_metagenome --input samplesheet.csv")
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
    log.info paramsSummaryLog(workflow)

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
