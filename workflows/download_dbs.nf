/*
 * DOWNLOAD_DBS — fetch/stage reference databases into params.db_outdir.
 *
 * Select with --download_db <name,name,...|all>. Users can instead point the
 * --*_db params at existing locations and never run this. See docs/databases.md.
 */

include { DL_GTDBTK; DL_CHECKM2; DL_GENOMAD; DL_CHECKV;
          DL_BAKTA;  DL_DRAM;    DL_SINGLEM } from '../modules/local/download_dbs'

def want(requested, name) {
    return requested.contains('all') || requested.contains(name)
}

workflow DOWNLOAD_DBS {

    def requested = (params.download_db ?: 'all').toString().toLowerCase()
                        .split(',').collect { name -> name.trim() } as Set

    log.info "[gmaio] download_dbs: ${requested.join(', ')} -> ${params.outdir}/${params.db_outdir}"

    if (want(requested, 'gtdbtk'))  DL_GTDBTK()
    if (want(requested, 'checkm2')) DL_CHECKM2()
    if (want(requested, 'genomad')) DL_GENOMAD()
    if (want(requested, 'checkv'))  DL_CHECKV()
    if (want(requested, 'bakta'))   DL_BAKTA()
    if (want(requested, 'dram'))    DL_DRAM()
    if (want(requested, 'singlem')) DL_SINGLEM()
}
