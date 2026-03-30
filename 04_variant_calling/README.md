# 04 — Variant Calling (BWA + GATK)

## Pipeline

```
FASTQ pairs
    │
    ├─ BWA_INDEX (once)
    │
    ├─ BWA_MEM (per sample)
    │      │
    ├─ MARK_DUPLICATES (per sample)
    │      │
    ├─ HAPLOTYPE_CALLER (per sample → GVCF)
    │      │
    ├─ GENOTYPE_GVCFS (joint genotyping)
    │      │
    └─ FILTER_VARIANTS (hard filters)
           │
           ▼
       cohort.filtered.vcf.gz
```

## Concepts

| Concept | Where |
|---|---|
| GATK best-practices | MarkDuplicates → HC → CombineGVCFs → Genotype |
| `storeDir` | Cache BWA/GATK genome index across runs |
| Read group (`@RG`) | Injected at alignment via `-R` flag |
| `flatMap` + `collect` | Flatten per-sample GVCF tuples for joint genotyping |
| Hard filtering | `QD < 2.0`, `FS > 60.0`, `MQ < 40.0` |

## Run

```bash
nextflow run 04_variant_calling/main.nf \
    --reads "data/*_{1,2}.fastq.gz" \
    --genome ref/genome.fa \
    -profile docker
```

## Expected Output

```
results/04_variant_calling/
├── bwa_index/                  # Cached genome index
├── vcf/
│   ├── sampleA.g.vcf.gz       # Per-sample GVCF
│   └── ...
├── cohort.vcf.gz               # Joint-genotyped VCF
└── cohort.filtered.vcf.gz      # Hard-filtered final VCF
```

## Key Takeaways

1. Per-sample processes (BWA → MarkDup → HC) run in parallel automatically.
2. Joint genotyping requires all GVCFs — use `flatMap` + `collect` to gather them.
3. `storeDir` prevents re-indexing the genome on every pipeline re-run.
