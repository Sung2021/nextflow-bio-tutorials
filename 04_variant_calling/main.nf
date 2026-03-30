#!/usr/bin/env nextflow

/*
 * 04_variant_calling — BWA-MEM + GATK HaplotypeCaller
 *
 * Concepts covered:
 *   - Multi-stage genomics pipeline (align → sort → markdup → call → filter)
 *   - GATK best-practices pattern
 *   - Process chaining with tuple channels
 *   - Resource directives (memory, cpus)
 */

nextflow.enable.dsl = 2

// ── Parameters ──────────────────────────────────────────────────────────────
params.reads     = "testdata/variant/*_{1,2}.fastq.gz"
params.genome    = "testdata/variant/genome.fa"
params.known_vcf = null   // optional: known variants for BQSR
params.outdir    = "results/04_variant_calling"

// ── Processes ───────────────────────────────────────────────────────────────

process BWA_INDEX {
    tag "genome"
    storeDir "${params.outdir}/bwa_index"

    input:
    path genome

    output:
    path "${genome}*"

    script:
    """
    bwa index ${genome}
    samtools faidx ${genome}
    gatk CreateSequenceDictionary -R ${genome}
    """
}

process BWA_MEM {
    tag "$sample_id"

    input:
    tuple val(sample_id), path(reads)
    path index_files

    output:
    tuple val(sample_id), path("${sample_id}.sorted.bam"), path("${sample_id}.sorted.bam.bai")

    script:
    def genome = index_files.find { it.name.endsWith('.fa') || it.name.endsWith('.fasta') }
    """
    bwa mem -t ${task.cpus} \\
        -R "@RG\\tID:${sample_id}\\tSM:${sample_id}\\tPL:ILLUMINA" \\
        ${genome} ${reads} | \\
    samtools sort -@ ${task.cpus} -o ${sample_id}.sorted.bam

    samtools index ${sample_id}.sorted.bam
    """
}

process MARK_DUPLICATES {
    tag "$sample_id"

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id), path("${sample_id}.dedup.bam"), path("${sample_id}.dedup.bam.bai"), emit: bam
    path "${sample_id}.metrics.txt", emit: metrics

    script:
    """
    gatk MarkDuplicates \\
        -I ${bam} \\
        -O ${sample_id}.dedup.bam \\
        -M ${sample_id}.metrics.txt \\
        --CREATE_INDEX true
    """
}

process HAPLOTYPE_CALLER {
    tag "$sample_id"
    publishDir "${params.outdir}/vcf", mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)
    path index_files

    output:
    tuple val(sample_id), path("${sample_id}.g.vcf.gz"), path("${sample_id}.g.vcf.gz.tbi")

    script:
    def genome = index_files.find { it.name.endsWith('.fa') || it.name.endsWith('.fasta') }
    """
    gatk HaplotypeCaller \\
        -R ${genome} \\
        -I ${bam} \\
        -O ${sample_id}.g.vcf.gz \\
        -ERC GVCF
    """
}

process GENOTYPE_GVCFS {
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path gvcf_files
    path index_files

    output:
    path "cohort.vcf.gz"
    path "cohort.vcf.gz.tbi"

    script:
    def genome = index_files.find { it.name.endsWith('.fa') || it.name.endsWith('.fasta') }
    def gvcf_args = gvcf_files.findAll { it.name.endsWith('.g.vcf.gz') }
                               .collect { "-V ${it}" }.join(' ')
    """
    gatk CombineGVCFs -R ${genome} ${gvcf_args} -O combined.g.vcf.gz
    gatk GenotypeGVCFs -R ${genome} -V combined.g.vcf.gz -O cohort.vcf.gz
    """
}

process FILTER_VARIANTS {
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path vcf
    path tbi
    path index_files

    output:
    path "cohort.filtered.vcf.gz"

    script:
    def genome = index_files.find { it.name.endsWith('.fa') || it.name.endsWith('.fasta') }
    """
    gatk VariantFiltration \\
        -R ${genome} \\
        -V ${vcf} \\
        --filter-expression "QD < 2.0"  --filter-name "LowQD" \\
        --filter-expression "FS > 60.0" --filter-name "HighFS" \\
        --filter-expression "MQ < 40.0" --filter-name "LowMQ" \\
        -O cohort.filtered.vcf.gz
    """
}

// ── Workflow ────────────────────────────────────────────────────────────────

workflow {
    reads_ch  = Channel.fromFilePairs(params.reads, checkIfExists: true)
    genome_ch = Channel.fromPath(params.genome, checkIfExists: true)

    // Index genome
    idx_ch = BWA_INDEX(genome_ch)

    // Align → MarkDuplicates → HaplotypeCaller (per sample)
    BWA_MEM(reads_ch, idx_ch.collect())
    MARK_DUPLICATES(BWA_MEM.out)
    HAPLOTYPE_CALLER(MARK_DUPLICATES.out.bam, idx_ch.collect())

    // Joint genotyping → Filter
    all_gvcfs = HAPLOTYPE_CALLER.out
                    .flatMap { id, vcf, tbi -> [vcf, tbi] }
                    .collect()
    GENOTYPE_GVCFS(all_gvcfs, idx_ch.collect())
    FILTER_VARIANTS(
        GENOTYPE_GVCFS.out[0],
        GENOTYPE_GVCFS.out[1],
        idx_ch.collect()
    )
}
