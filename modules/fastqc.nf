/*
 * modules/fastqc.nf — Reusable FastQC module (DSL2)
 *
 * Usage in a workflow:
 *   include { FASTQC } from '../modules/fastqc'
 */

process FASTQC {
    tag "$sample_id"
    label 'process_low'
    container 'biocontainers/fastqc:v0.11.9_cv8'

    input:
    tuple val(sample_id), path(reads)

    output:
    path "*.html", emit: html
    path "*.zip",  emit: zip

    script:
    """
    fastqc --threads ${task.cpus} --outdir . ${reads}
    """
}
