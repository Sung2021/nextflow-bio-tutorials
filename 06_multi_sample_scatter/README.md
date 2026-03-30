# 06 — Scatter-Gather Pattern

## Pipeline

```
samples.csv
    │
    ├─ SPLIT_READS (per sample → N chunks)          ← SCATTER
    │      │
    ├─ ALIGN_CHUNK (per chunk, embarrassingly parallel)
    │      │
    ├─ MERGE_BAMS (per sample, groupTuple gather)    ← GATHER
    │      │
    ├─ COVERAGE_REPORT (per sample)
    │      │
    └─ AGGREGATE_REPORT (all samples → one table)    ← FINAL GATHER
```

## Concepts

| Concept | Where |
|---|---|
| Scatter | `SPLIT_READS` → `.transpose()` emits one tuple per chunk |
| Gather | `groupTuple()` regroups chunk outputs by sample_id |
| `splitCsv` | Parse sample sheet directly in channel |
| `transpose()` | Expand `[id, [chunk1, chunk2]]` → `[id, chunk1], [id, chunk2]` |
| Two-level gather | Per-sample merge → cohort-level aggregate |

## Run

```bash
nextflow run 06_multi_sample_scatter/main.nf \
    --samples samples.csv \
    --genome ref/genome.fa \
    --chunk_size 100000 \
    -profile docker
```

### Sample sheet format (`samples.csv`)

```csv
sample_id,fastq_r1,fastq_r2
sampleA,data/sampleA_1.fastq.gz,data/sampleA_2.fastq.gz
sampleB,data/sampleB_1.fastq.gz,data/sampleB_2.fastq.gz
```

## Expected Output

```
results/06_scatter_gather/
├── bam/
│   ├── sampleA.merged.bam
│   └── sampleB.merged.bam
├── coverage/
│   ├── sampleA.coverage.txt
│   └── sampleB.coverage.txt
└── cohort_coverage.tsv        # Combined coverage table
```

## Key Takeaways

1. **Scatter** = split input into independent units → Nextflow auto-parallelizes.
2. **Gather** = `groupTuple()` or `collect()` to reassemble results.
3. `.transpose()` is the key operator that converts multi-file outputs into parallel execution units.
4. This pattern scales from laptop to HPC cluster with no code changes — only change the `-profile`.
