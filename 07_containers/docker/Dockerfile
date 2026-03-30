FROM ubuntu:22.04

LABEL maintainer="Sung"
LABEL description="Custom bioinformatics container for nextflow-bio-tutorials"

ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update && apt-get install -y --no-install-recommends \
    python3 \
    python3-pip \
    r-base \
    gzip \
    && rm -rf /var/lib/apt/lists/*

RUN pip3 install --no-cache-dir \
    multiqc==1.14

RUN R -e "install.packages(c('ggplot2', 'data.table'), repos='https://cloud.r-project.org')"

WORKDIR /data
