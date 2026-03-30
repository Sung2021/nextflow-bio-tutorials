#!/usr/bin/env nextflow

/*
 * 02_fastqc_multiqc — FASTQ Quality Control Pipeline
 *
 * Concepts covered:
 *   - Channel.fromFilePairs()
 *   - publishDir with mode 'copy'
 *   - Multi-tool chaining (FastQC → MultiQC)
 *   - Named emit outputs
 *   - params validation and --help pattern
 */

nextflow.enable.dsl = 2

// ── Parameters ──────────────────────────────────────────────────────────────
params.reads  = "testdata/*_{1,2}.fastq.gz"
params.outdir = "results/02_fastqc_multiqc"

// ── Help message ────────────────────────────────────────────────────────────
def helpMessage() {
    log.info """
    =====================================================
     02_fastqc_multiqc — FASTQ Quality Control Pipeline
    =====================================================

    Usage:
      nextflow run 02_fastqc_multiqc/main.nf [options]

    Options:
      --reads    GLOB   Paired-end FASTQ glob (default: ${params.reads})
      --outdir   PATH   Output directory (default: ${params.outdir})
      --help            Show this help message

    Example:
      nextflow run 02_fastqc_multiqc/main.nf --reads 'data/*_{1,2}.fq.gz'
    """.stripIndent()
}

if (params.help) {
    helpMessage()
    exit 0
}

// ── Processes ───────────────────────────────────────────────────────────────

process FASTQC {
    tag "$sample_id"
    label 'process_low'
    publishDir "${params.outdir}/fastqc", mode: 'copy'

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

process MULTIQC {
    label 'process_low'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path fastqc_files

    output:
    path "multiqc_report.html", emit: html
    path "multiqc_data",        emit: data

    script:
    """
    multiqc . --outdir .
    """
}

// ── Workflow ────────────────────────────────────────────────────────────────

workflow {
    // Create channel of paired-end reads: [sample_id, [R1, R2]]
    read_pairs_ch = Channel.fromFilePairs(params.reads, checkIfExists: true)

    // Step 1: Run FastQC on each sample
    FASTQC(read_pairs_ch)

    // Step 2: Aggregate all FastQC reports into one MultiQC report
    MULTIQC(FASTQC.out.zip.collect())
}
