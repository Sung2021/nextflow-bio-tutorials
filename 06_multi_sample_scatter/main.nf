#!/usr/bin/env nextflow

/*
 * 06_multi_sample_scatter — Scatter-Gather Pattern
 *
 * Concepts covered:
 *   - splitFastq / splitText for chunked processing
 *   - Scatter: parallel processing of data chunks
 *   - Gather: collect + merge results
 *   - Channel operators: flatten, groupTuple, combine
 */

nextflow.enable.dsl = 2

// ── Parameters ──────────────────────────────────────────────────────────────
params.samples  = "testdata/scatter/samples.csv"  // CSV: sample_id,fastq_r1,fastq_r2
params.genome   = "testdata/scatter/genome.fa"
params.chunk_size = 50000   // reads per chunk
params.outdir   = "results/06_scatter_gather"

// ── Processes ───────────────────────────────────────────────────────────────

process SPLIT_READS {
    /*
     * Scatter: split a FASTQ into smaller chunks for parallel processing.
     */
    tag "$sample_id"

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
    /*
     * Process each chunk independently (embarrassingly parallel).
     */
    tag "${sample_id}:${chunk.baseName}"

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
    /*
     * Gather: merge all chunk BAMs back into one per-sample BAM.
     */
    tag "$sample_id"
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
    /*
     * Generate per-sample coverage summary.
     */
    tag "$sample_id"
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
    /*
     * Final gather: combine all per-sample coverage into one table.
     */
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
        .map { row -> tuple(row.sample_id, file(row.fastq_r1)) }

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
