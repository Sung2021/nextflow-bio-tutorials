# testdata

Lightweight test data for running tutorials locally.

Each tutorial expects its data under a specific subdirectory.
Use the commands below to generate minimal test inputs, or download real
subsampled datasets from the links provided.

## Generating Test Data

```bash
# 01 — no external data needed (uses string channels)

# 02/03/04/06 — tiny FASTQ pairs (synthetic)
mkdir -p testdata/rnaseq testdata/variant testdata/scatter
for sample in sampleA sampleB; do
    # Generate 1000 random paired-end reads (50 bp)
    python3 -c "
import random, gzip
random.seed(42)
bases = 'ACGT'
for end in ['1','2']:
    with gzip.open(f'testdata/rnaseq/${sample}_{end}.fastq.gz','wt') as f:
        for i in range(1000):
            seq = ''.join(random.choices(bases, k=50))
            f.write(f'@{sample}_read{i}/{end}\n{seq}\n+\n{\"I\"*50}\n')
"
done

# 05 — proteomics test data (requires Spectra R package to generate mzML)
# Or use example data bundled with packages:
#   > Spectra::Spectra(system.file("sciex", package = "msdata"))
```

## Directory Layout

```
testdata/
├── rnaseq/
│   ├── sampleA_1.fastq.gz
│   ├── sampleA_2.fastq.gz
│   └── genome.fa, genes.gtf
├── variant/
│   ├── sampleA_1.fastq.gz
│   └── genome.fa
├── scatter/
│   └── samples.csv
└── proteomics/
    ├── mzml/
    ├── peptides.csv
    └── sample_metadata.csv
```
