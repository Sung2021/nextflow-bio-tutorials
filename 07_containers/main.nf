#!/usr/bin/env nextflow

/*
 * 07_containers — Docker & Singularity Integration
 *
 * Concepts covered:
 *   - Per-process container directive
 *   - Profile-based container switching (Docker vs Singularity)
 *   - Building a custom Dockerfile for bioinformatics
 *   - Mounting volumes and managing paths
 *   - params validation and --help pattern
 */

nextflow.enable.dsl = 2

// ── Parameters ──────────────────────────────────────────────────────────────
params.reads  = "testdata/*_{1,2}.fastq.gz"
params.outdir = "results/07_containers"

// ── Help message ────────────────────────────────────────────────────────────
def helpMessage() {
    log.info """
    =====================================================
     07_containers — Docker & Singularity Integration
    =====================================================

    Usage:
      nextflow run 07_containers/main.nf -profile docker [options]

    Options:
      --reads    GLOB   Paired-end FASTQ glob (default: ${params.reads})
      --outdir   PATH   Output directory (default: ${params.outdir})
      --help            Show this help message

    Profiles:
      -profile docker        Run with Docker containers
      -profile singularity   Run with Singularity containers

    Example:
      nextflow run 07_containers/main.nf -profile docker --reads 'data/*_{1,2}.fq.gz'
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
    container 'biocontainers/fastqc:v0.11.9_cv8'

    input:
    tuple val(sample_id), path(reads)

    output:
    path "*.html"
    path "*.zip"

    script:
    """
    fastqc --threads ${task.cpus} ${reads}
    """
}

process TRIM {
    tag "$sample_id"
    label 'process_medium'
    container 'biocontainers/fastp:0.23.4--hadf994f_0'

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id), path("${sample_id}_trimmed_{1,2}.fastq.gz"), emit: reads
    path "${sample_id}.fastp.json", emit: report

    script:
    """
    fastp \\
        -i ${reads[0]} -I ${reads[1]} \\
        -o ${sample_id}_trimmed_1.fastq.gz \\
        -O ${sample_id}_trimmed_2.fastq.gz \\
        --json ${sample_id}.fastp.json \\
        --thread ${task.cpus}
    """
}

process CUSTOM_ANALYSIS {
    tag "analysis"
    label 'process_low'
    container 'nf-bio-custom:1.0.0'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path trimmed_reads

    output:
    path "analysis_summary.txt"

    script:
    """
    echo "=== Analysis Summary ===" > analysis_summary.txt
    echo "Input files: \$(ls *.fastq.gz | wc -l)" >> analysis_summary.txt
    echo "Total reads:" >> analysis_summary.txt
    for f in *.fastq.gz; do
        count=\$(zcat "\$f" | wc -l)
        echo "  \$f: \$(( count / 4 )) reads" >> analysis_summary.txt
    done
    echo "Date: \$(date)" >> analysis_summary.txt
    """
}

// ── Workflow ────────────────────────────────────────────────────────────────

workflow {
    reads_ch = Channel.fromFilePairs(params.reads, checkIfExists: true)

    // Each process uses its own container
    FASTQC(reads_ch)
    TRIM(reads_ch)

    // Gather trimmed reads for final analysis
    all_trimmed = TRIM.out.reads.map { id, reads -> reads }.collect()
    CUSTOM_ANALYSIS(all_trimmed)
}
