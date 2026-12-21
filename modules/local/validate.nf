/*
 * Lightweight input validation helpers.
 */

process FASTQ_GZIP_TEST {
    tag   { meta.id }
    label 'process_single'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path(reads), emit: reads
    path 'versions.yml',          emit: versions

    script:
    def files = reads instanceof Collection ? reads : [reads]
    def quoted_files = files.collect { f -> "\"${f}\"" }.join(' ')
    def file_names = files.collect { f -> f.name }.join(' ')
    """
    set -euo pipefail

    if ! gzip -t ${quoted_files}; then
        echo "[FASTQ_GZIP_TEST] Sample ${meta.id} has a corrupt or truncated gzip FASTQ: ${file_names}" >&2
        echo "[FASTQ_GZIP_TEST] Re-copy/re-download the file(s), then resume the pipeline." >&2
        exit 1
    fi

    if ! seqkit stats --tabular ${quoted_files} >/dev/null; then
        echo "[FASTQ_GZIP_TEST] Sample ${meta.id} has malformed FASTQ records: ${file_names}" >&2
        echo "[FASTQ_GZIP_TEST] This can later appear as SingleM/DIAMOND 'Unexpected line format' errors." >&2
        echo "[FASTQ_GZIP_TEST] Re-copy/re-download the file(s), then resume the pipeline." >&2
        exit 1
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gzip: \$(gzip --version 2>&1 | head -n 1)
        seqkit: \$(seqkit version 2>&1 | sed 's/^seqkit //')
    END_VERSIONS
    """

    stub:
    """
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gzip: stub
        seqkit: stub
    END_VERSIONS
    """
}
