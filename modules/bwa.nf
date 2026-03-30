/*
 * modules/bwa.nf — Reusable BWA alignment module (DSL2)
 *
 * Usage:
 *   include { BWA_MEM } from '../modules/bwa'
 */

process BWA_MEM {
    tag "$sample_id"
    label 'process_medium'
    container 'biocontainers/bwa:v0.7.17_cv1'

    input:
    tuple val(sample_id), path(reads)
    path index_files

    output:
    tuple val(sample_id), path("${sample_id}.sorted.bam"), path("${sample_id}.sorted.bam.bai")

    script:
    def genome = index_files.find { it.name.endsWith('.fa') || it.name.endsWith('.fasta') }
    if (genome == null) error "Cannot find .fa or .fasta in index files: ${index_files}"
    """
    bwa mem -t ${task.cpus} \\
        -R "@RG\\tID:${sample_id}\\tSM:${sample_id}\\tPL:ILLUMINA" \\
        ${genome} ${reads} | \\
    samtools sort -@ ${task.cpus} -o ${sample_id}.sorted.bam
    samtools index ${sample_id}.sorted.bam
    """
}
