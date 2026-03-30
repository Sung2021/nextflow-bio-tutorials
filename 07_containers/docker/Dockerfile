FROM ubuntu:22.04

LABEL maintainer="Sung"
LABEL description="Custom bioinformatics container for nextflow-bio-tutorials"
LABEL version="1.0.0"
LABEL org.opencontainers.image.source="https://github.com/Sung2021/nextflow-bio-tutorials"

ENV DEBIAN_FRONTEND=noninteractive

# ── System dependencies ──────────────────────────────────────────────────────
# Install only runtime packages; skip dev headers to minimize image size
RUN apt-get update && apt-get install -y --no-install-recommends \
        python3 \
        python3-pip \
        r-base \
        libcurl4-openssl-dev \
        libssl-dev \
        libxml2-dev \
        gzip \
        curl \
    && rm -rf /var/lib/apt/lists/*

# ── Python tools ─────────────────────────────────────────────────────────────
# Pin MultiQC to match modules/multiqc.nf container version
RUN pip3 install --no-cache-dir \
        multiqc==1.25.1

# ── R packages ───────────────────────────────────────────────────────────────
# Use pak for faster, reproducible installs; pin specific CRAN versions
RUN R -e " \
    install.packages('pak', repos = 'https://r-lib.github.io/p/pak/stable/'); \
    pak::pkg_install(c( \
        'ggplot2@3.5.1', \
        'data.table@1.15.4' \
    ), ask = FALSE) \
"

# ── Non-root user (security best practice) ──────────────────────────────────
RUN useradd --create-home --shell /bin/bash nfuser
USER nfuser

WORKDIR /data

CMD ["/bin/bash"]
