# 05 — Proteomics mzML Processing

## Pipeline

```
mzML directory
    │
    ├─ LOAD_SPECTRA
    ├─ PREPROCESS
    ├─ QC_PLOTS
    ├─ FEATURE_EXTRACTION
    │
    ├──── mode: group ──────────────────┐
    │   LIMPA_DEA                       │
    │   → dea_results.csv, volcano.png  │
    │                                   │
    └──── mode: dose_response ──────────┘
        DROMICS_BMD
        → bmd_results.csv, bmd_plot.png
```

## Concepts

| Concept | Where |
|---|---|
| R processes | All steps use inline `Rscript` |
| Branching | `if (params.mode == "group")` |
| Directory as input | `Channel.fromPath(..., type: 'dir')` for mzML folder |
| Portfolio link | Same analysis as [proteomics repo](https://github.com/Sung2021/proteomics), wrapped in Nextflow |

## Run

```bash
# Group comparison (Branch A)
nextflow run 05_proteomics_mzml/main.nf --mode group -profile docker

# Dose-response (Branch B)
nextflow run 05_proteomics_mzml/main.nf --mode dose_response -profile docker
```

## Expected Output

```
results/05_proteomics/
├── qc/
│   ├── tic.png
│   └── ms_levels.png
├── features.csv
├── dea_results.csv       # Branch A
├── volcano.png           # Branch A
├── bmd_results.csv       # Branch B
└── bmd_plot.png          # Branch B
```

## Connection to Portfolio

This tutorial wraps the R scripts from
[proteomics](https://github.com/Sung2021/proteomics) (`R/01–06`)
as Nextflow processes, demonstrating how to scale an existing R pipeline
into a reproducible workflow manager.
