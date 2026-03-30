# 03 — RNA-seq Quantification

## Pipeline

```
FASTQ pairs
    │
    ├─ STAR_INDEX (once)
    │
    ├─ STAR_ALIGN (per sample, parallel)
    │      │
    │      ▼
    ├─ FEATURECOUNTS (all BAMs → count matrix)
    │      │
    │      ▼
    └─ DESEQ2 (differential expression + PCA)
```

## Concepts

| Concept | Where |
|---|---|
| `storeDir` | Cache genome index — skip rebuild on re-run |
| Conditional logic | `if (params.star_index)` reuse existing index |
| R script in process | `DESEQ2` runs inline Rscript |
| Mixed channel types | File pairs + single reference files |
| `map` + `collect` | Extract BAM paths from tuple, gather for counting |

## Run

```bash
nextflow run 03_rnaseq_quantification/main.nf \
    --reads "data/*_{1,2}.fastq.gz" \
    --genome ref/genome.fa \
    --gtf ref/genes.gtf \
    -profile docker
```

## Expected Output

```
results/03_rnaseq/
├── star_index/             # Cached STAR index
├── bam/                    # Sorted BAM per sample
├── counts.txt              # Gene × sample count matrix
├── deseq2_results.csv      # padj-sorted DE results
└── pca_plot.png            # Sample-level PCA
```

## Connection to Portfolio

This pipeline produces the **count matrix** consumed by
[lung-tme-deconv-profiler](https://github.com/Sung2021/lung-tme-deconv-profiler)
(`data/raw/counts.csv`), demonstrating the upstream workflow that feeds into
TME deconvolution analysis.
