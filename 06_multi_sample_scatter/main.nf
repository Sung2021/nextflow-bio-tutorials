#!/usr/bin/env nextflow

/*
 * 06_multi_sample_scatter — Scatter-Gather Pattern
 *
 * Concepts covered:
 *   - splitFastq / splitText for chunked processing
 *   - Scatter: parallel processing of data chunks
 *   - Gather: collect + merge results
 *   - Channel operators: transpose, groupTuple, combine
 *   - params validation and --help pattern
 */

nextflow.enable.dsl = 2

// ── Parameters ──────────────────────────────────────────────────────────────
params.samples    = "testdata/scatter/samples.csv"  // CSV: sample_id,fastq_r1,fastq_r2
params.genome     = "testdata/scatter/genome.fa"
params.chunk_size = 50000   // reads per chunk
params.outdir     = "results/06_scatter_gather"

// ── Help message ────────────────────────────────────────────────────────────
def helpMessage() {
    log.info """
    =====================================================
     06_multi_sample_scatter — Scatter-Gather Pattern
    =====================================================

    Usage:
      nextflow run 06_multi_sample_scatter/main.nf [options]

    Options:
      --samples      PATH   Sample sheet CSV (columns: sample_id, fastq_r1, fastq_r2)
      --genome       PATH   Reference genome FASTA (default: ${params.genome})
      --chunk_size   INT    Reads per chunk for splitting (default: ${params.chunk_size})
      --outdir       PATH   Output directory (default: ${params.outdir})
      --help                Show this help message

    Example:
      nextflow run 06_multi_sample_scatter/main.nf \\
          --samples samplesheet.csv --genome ref/genome.fa --chunk_size 100000
    """.stripIndent()
}

if (params.help) {
    helpMessage()
    exit 0
}

// ── Validate parameters ─────────────────────────────────────────────────────
if (params.chunk_size <= 0) {
    error "ERROR: --chunk_size must be a positive integer. Got: ${params.chunk_size}"
}

// ── Processes ───────────────────────────────────────────────────────────────

process SPLIT_READS {
    tag "$sample_id"
    label 'process_low'

    input:
    tuple val(sample_id), path(fastq)

    output:
    tuple val(sample_id), path("chunk_*.fastq.gz")

    script:
    """
    zcat ${fastq} | split -l \$(( ${params.chunk_size} * 4 )) --filter='gzip > \$FILE.gz' - chunk_
    # Rename to .fastq.gz
    for f in chunk_*.gz; do
        mv "\$f" "\${f%.gz}.fastq.gz"
    done
    """
}

process ALIGN_CHUNK {
    tag "${sample_id}:${chunk.baseName}"
    label 'process_medium'

    input:
    tuple val(sample_id), path(chunk)
    path genome

    output:
    tuple val(sample_id), path("${sample_id}_${chunk.baseName}.bam")

    script:
    """
    bwa mem -t ${task.cpus} ${genome} ${chunk} | \\
        samtools sort -o ${sample_id}_${chunk.baseName}.bam
    """
}

process MERGE_BAMS {
    tag "$sample_id"
    label 'process_medium'
    publishDir "${params.outdir}/bam", mode: 'copy'

    input:
    tuple val(sample_id), path(bam_files)

    output:
    tuple val(sample_id), path("${sample_id}.merged.bam"), path("${sample_id}.merged.bam.bai")

    script:
    """
    samtools merge ${sample_id}.merged.bam ${bam_files}
    samtools index ${sample_id}.merged.bam
    """
}

process COVERAGE_REPORT {
    tag "$sample_id"
    label 'process_low'
    publishDir "${params.outdir}/coverage", mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    path "${sample_id}.coverage.txt"

    script:
    """
    samtools coverage ${bam} > ${sample_id}.coverage.txt
    """
}

process AGGREGATE_REPORT {
    label 'process_low'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path coverage_files

    output:
    path "cohort_coverage.tsv"

    script:
    """
    head -1 \$(ls *.coverage.txt | head -1) > cohort_coverage.tsv
    for f in *.coverage.txt; do
        tail -n +2 "\$f" >> cohort_coverage.tsv
    done
    """
}

// ── Workflow ────────────────────────────────────────────────────────────────

workflow {
    // Parse sample sheet
    samples_ch = Channel.fromPath(params.samples, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            if (!row.sample_id || !row.fastq_r1) {
                error "Sample sheet must have 'sample_id' and 'fastq_r1' columns"
            }
            tuple(row.sample_id, file(row.fastq_r1, checkIfExists: true))
        }

    genome_ch = Channel.fromPath(params.genome, checkIfExists: true)

    // Scatter: split each sample's reads into chunks
    SPLIT_READS(samples_ch)

    // Transpose: emit one tuple per chunk [sample_id, chunk_file]
    chunks_ch = SPLIT_READS.out.transpose()

    // Parallel align each chunk
    ALIGN_CHUNK(chunks_ch, genome_ch.collect())

    // Gather: group chunk BAMs by sample_id, then merge
    grouped_ch = ALIGN_CHUNK.out.groupTuple()
    MERGE_BAMS(grouped_ch)

    // Per-sample coverage
    COVERAGE_REPORT(MERGE_BAMS.out)

    // Final aggregate
    AGGREGATE_REPORT(COVERAGE_REPORT.out.collect())
}
