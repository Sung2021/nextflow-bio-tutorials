# 07 — Container Integration

## Concepts

| Concept | Where |
|---|---|
| Per-process `container` | Each process declares its own image |
| BioContainers registry | Pre-built images for FastQC, fastp |
| Custom Dockerfile | `docker/Dockerfile` with R + Python |
| Profile switching | `-profile docker` vs `-profile singularity` |

## Run

```bash
# Using Docker
nextflow run 07_containers/main.nf -profile docker

# Using Singularity (HPC)
nextflow run 07_containers/main.nf -profile singularity

# Build custom image first
docker build -t nf-bio-custom 07_containers/docker/
```

## Container Strategy

```
Process          Image                                   Source
─────────────    ─────────────────────────────────────    ──────────
FASTQC           biocontainers/fastqc:v0.11.9_cv8        BioContainers
TRIM             biocontainers/fastp:0.23.4--hadf994f_0  BioContainers
CUSTOM_ANALYSIS  nf-bio-custom:latest                    Custom Dockerfile
```

## Custom Dockerfile

Located at `docker/Dockerfile`. Includes:
- Ubuntu 22.04 base
- Python 3 + MultiQC
- R + ggplot2, data.table
- Minimal image size (no dev packages)

## Expected Output

```
results/07_containers/
└── analysis_summary.txt   # Read counts from trimmed FASTQs
```

## Key Takeaways

1. **Reproducibility**: Containers pin exact tool versions — no "works on my machine" issues.
2. **Per-process isolation**: FastQC and fastp use different images, each with only the tools they need.
3. **Profile switching**: Same workflow runs on Docker (local) or Singularity (HPC) with zero code changes.
4. [BioContainers](https://biocontainers.pro/) provides 9,000+ pre-built bioinformatics tool images.
