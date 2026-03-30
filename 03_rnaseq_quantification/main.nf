#!/usr/bin/env nextflow

/*
 * 03_rnaseq_quantification — RNA-seq: STAR alignment + featureCounts + DESeq2
 *
 * Concepts covered:
 *   - Multi-step bioinformatics pipeline
 *   - File channel + value channel mixing
 *   - R script integration via process
 *   - Genome index caching with storeDir
 *   - params validation and --help pattern
 */

nextflow.enable.dsl = 2

// ── Parameters ──────────────────────────────────────────────────────────────
params.reads       = "testdata/rnaseq/*_{1,2}.fastq.gz"
params.genome      = "testdata/rnaseq/genome.fa"
params.gtf         = "testdata/rnaseq/genes.gtf"
params.star_index  = null   // pre-built index (skip indexing if provided)
params.outdir      = "results/03_rnaseq"

// ── Help message ────────────────────────────────────────────────────────────
def helpMessage() {
    log.info """
    =====================================================
     03_rnaseq_quantification — RNA-seq Pipeline
    =====================================================

    Usage:
      nextflow run 03_rnaseq_quantification/main.nf [options]

    Options:
      --reads       GLOB   Paired-end FASTQ glob (default: ${params.reads})
      --genome      PATH   Reference genome FASTA (default: ${params.genome})
      --gtf         PATH   Gene annotation GTF (default: ${params.gtf})
      --star_index  PATH   Pre-built STAR index dir (default: build from genome)
      --outdir      PATH   Output directory (default: ${params.outdir})
      --help               Show this help message

    Example:
      nextflow run 03_rnaseq_quantification/main.nf \\
          --reads 'data/*_{1,2}.fq.gz' \\
          --genome ref/genome.fa \\
          --gtf ref/genes.gtf
    """.stripIndent()
}

if (params.help) {
    helpMessage()
    exit 0
}

// ── Processes ───────────────────────────────────────────────────────────────

process STAR_INDEX {
    tag "genome"
    label 'process_high'
    storeDir "${params.outdir}/star_index"

    input:
    path genome
    path gtf

    output:
    path "star_idx"

    script:
    """
    mkdir star_idx
    STAR --runMode genomeGenerate \\
         --genomeDir star_idx \\
         --genomeFastaFiles ${genome} \\
         --sjdbGTFfile ${gtf} \\
         --runThreadN ${task.cpus} \\
         --genomeSAindexNbases 11
    """
}

process STAR_ALIGN {
    tag "$sample_id"
    label 'process_high'
    publishDir "${params.outdir}/bam", mode: 'copy'

    input:
    tuple val(sample_id), path(reads)
    path index

    output:
    tuple val(sample_id), path("${sample_id}.Aligned.sortedByCoord.out.bam"), emit: bam
    path "${sample_id}.Log.final.out",                                        emit: log

    script:
    """
    STAR --genomeDir ${index} \\
         --readFilesIn ${reads} \\
         --readFilesCommand zcat \\
         --outSAMtype BAM SortedByCoordinate \\
         --outFileNamePrefix ${sample_id}. \\
         --runThreadN ${task.cpus}
    """
}

process FEATURECOUNTS {
    tag "count_matrix"
    label 'process_medium'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path bam_files
    path gtf

    output:
    path "counts.txt",         emit: counts
    path "counts.txt.summary", emit: summary

    script:
    """
    featureCounts \\
        -a ${gtf} \\
        -o counts.txt \\
        -T ${task.cpus} \\
        -p --countReadPairs \\
        ${bam_files}
    """
}

process DESEQ2 {
    label 'process_low'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path counts

    output:
    path "deseq2_results.csv"
    path "pca_plot.png"

    script:
    """
    #!/usr/bin/env Rscript
    library(DESeq2)

    # Load featureCounts output (skip first comment line, col 1 = gene, cols 7+ = counts)
    raw <- read.delim("${counts}", comment.char = "#")
    count_mat <- as.matrix(raw[, 7:ncol(raw)])
    rownames(count_mat) <- raw\$Geneid

    # Minimal coldata: infer condition from sample name (e.g., treated_1, control_1)
    sample_names <- colnames(count_mat)
    condition    <- sub("_[0-9]+\$", "", sample_names)
    coldata      <- data.frame(condition = factor(condition), row.names = sample_names)

    dds <- DESeqDataSetFromMatrix(count_mat, coldata, ~ condition)
    dds <- DESeq(dds)
    res <- results(dds)

    write.csv(as.data.frame(res[order(res\$padj), ]), "deseq2_results.csv")

    # PCA plot
    vsd <- vst(dds, blind = FALSE)
    png("pca_plot.png", width = 800, height = 600)
    plotPCA(vsd, intgroup = "condition")
    dev.off()
    """
}

// ── Workflow ────────────────────────────────────────────────────────────────

workflow {
    // Input channels
    reads_ch  = Channel.fromFilePairs(params.reads, checkIfExists: true)
    genome_ch = Channel.fromPath(params.genome, checkIfExists: true)
    gtf_ch    = Channel.fromPath(params.gtf,    checkIfExists: true)

    // Build or reuse STAR index
    if (params.star_index) {
        index_ch = Channel.fromPath(params.star_index, checkIfExists: true)
    } else {
        index_ch = STAR_INDEX(genome_ch, gtf_ch)
    }

    // Align each sample
    STAR_ALIGN(reads_ch, index_ch.collect())

    // Count reads across all BAMs
    all_bams = STAR_ALIGN.out.bam.map { id, bam -> bam }.collect()
    FEATURECOUNTS(all_bams, gtf_ch.collect())

    // Differential expression
    DESEQ2(FEATURECOUNTS.out.counts)
}
