/*
 * modules/multiqc.nf — Reusable MultiQC module (DSL2)
 *
 * Usage:
 *   include { MULTIQC } from '../modules/multiqc'
 */

process MULTIQC {
    label 'process_low'
    container 'ewels/multiqc:v1.25.1'

    input:
    path report_files

    output:
    path "multiqc_report.html", emit: html
    path "multiqc_data",        emit: data

    script:
    """
    multiqc . --outdir .
    """
}
