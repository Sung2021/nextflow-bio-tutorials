# 02 — FastQC + MultiQC

## Concepts

| Concept | Where |
|---|---|
| `Channel.fromFilePairs()` | Glob-based paired-end read loading |
| `tuple` input | `val(sample_id), path(reads)` |
| Named outputs (`emit:`) | `FASTQC.out.html`, `FASTQC.out.zip` |
| `collect()` → fan-in | Gather all QC zips before MultiQC |
| `publishDir` | Export results from `work/` |

## Run

```bash
# Place paired FASTQ files in testdata/ or supply a custom glob
nextflow run 02_fastqc_multiqc/main.nf \
    --reads "data/*_{1,2}.fastq.gz" \
    -profile docker
```

## Expected Output

```
results/02_fastqc_multiqc/
├── fastqc/
│   ├── sampleA_1_fastqc.html
│   ├── sampleA_1_fastqc.zip
│   └── ...
├── multiqc_report.html       # Aggregated HTML report
└── multiqc_data/
```

## Key Takeaways

1. `fromFilePairs()` automatically groups `_1` / `_2` reads by sample name.
2. Named `emit:` blocks let you pick specific outputs for downstream processes.
3. `collect()` waits for all parallel FastQC tasks to finish before triggering MultiQC.
