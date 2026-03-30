# modules/

Reusable DSL2 process modules shared across tutorials.

## Usage

```groovy
include { FASTQC }  from '../modules/fastqc'
include { MULTIQC } from '../modules/multiqc'
include { BWA_MEM } from '../modules/bwa'
```

## Available Modules

| Module | Tool | Container |
|---|---|---|
| `fastqc.nf` | FastQC v0.11.9 | `biocontainers/fastqc:v0.11.9_cv8` |
| `multiqc.nf` | MultiQC | `ewels/multiqc:latest` |
| `bwa.nf` | BWA-MEM v0.7.17 | `biocontainers/bwa:v0.7.17_cv1` |

## Design Pattern

Each module:
1. Defines exactly one `process`
2. Declares its own `container`
3. Uses `label` for resource management (e.g., `process_low`, `process_medium`)
4. Uses named `emit:` for clear output identification
