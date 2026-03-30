#!/usr/bin/env nextflow

/*
 * 02_fastqc_multiqc — FASTQ Quality Control Pipeline
 *
 * Concepts covered:
 *   - Channel.fromFilePairs()
 *   - publishDir with mode 'copy'
 *   - Multi-tool chaining (FastQC → MultiQC)
 *   - Conditional execution with params
 */

nextflow.enable.dsl = 2

// ── Parameters ──────────────────────────────────────────────────────────────
params.reads  = "testdata/*_{1,2}.fastq.gz"
params.outdir = "results/02_fastqc_multiqc"

// ── Processes ───────────────────────────────────────────────────────────────

process FASTQC {
    tag "$sample_id"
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
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path fastqc_files

    output:
    path "multiqc_report.html"
    path "multiqc_data"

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
