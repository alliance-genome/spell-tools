# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Saccharomyces Genome Database (SGD). See LICENSE.
#
# SPELL-tools container: everything needed to run the SPELL data-processing tools in
# this repository, for both microarray and RNA-seq data:
#   - microarray pipeline (bin/pipeline): Java JDK, Ruby, and Sleipnir's KNNImputer,
#     Distancer and Dat2Dab
#   - RNA-seq (bin/rnaseq_pipeline, bin/rnaseq_counts2pcl.py): Python 3 with numpy/pandas
#   - optional (--build-arg WITH_SALMON=1): Salmon and NCBI sra-tools, for quantifying
#     raw RNA-seq reads
#
# The SPELL-tools code is NOT copied into the image. It is used from your checkout,
# which docker/spell-docker mounts at /spell-tools (see docker/README.md).
#
# Build (from the docker/ folder):
#   docker build -t spell-tools .
#   docker build --build-arg WITH_SALMON=1 -t spell-tools:salmon .
#   docker build --build-arg UBUNTU_VERSION=20.04 -t spell-tools:20.04 .

ARG UBUNTU_VERSION=22.04
FROM ubuntu:${UBUNTU_VERSION}

# Sleipnir master as of 2022-07-11 (its latest commit); pinned so rebuilds are reproducible
ARG SLEIPNIR_REPO=https://github.com/FunctionLab/sleipnir.git
ARG SLEIPNIR_COMMIT=8c4bcf805eb9bd2961febff669ec89e96569494f

ENV DEBIAN_FRONTEND=noninteractive \
    TZ=Etc/UTC \
    LANG=C.UTF-8 \
    LC_ALL=C.UTF-8

# System packages:
#   - Sleipnir build dependencies (the list from Sleipnir's .github/workflows/cmake.yml)
#   - Java JDK (javac is needed: bin/pipeline compiles its .java tools on first use)
#   - Ruby (mapGeneNames.rb, collectFinalData.rb, runKnnImpute.rb, analyzeGSMs.rb)
#   - Python 3 (RNA-seq scripts, parseEntrezGeneInfo.py)
#   - wget/curl (fetch_GSE, build_systematic_map, parseEntrezGeneInfo downloads)
#   - mysql client (addExprs, deleteExprs)
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential cmake git ca-certificates pkg-config \
        libsvm-dev libomp-dev libthrift-dev libgsl-dev \
        libboost-dev libboost-graph-dev libboost-regex-dev libreadline-dev \
        openjdk-17-jdk-headless \
        ruby \
        python3 python3-venv python3-pip \
        wget curl gzip bzip2 unzip less procps \
        default-mysql-client \
    && rm -rf /var/lib/apt/lists/*

# Build only the three Sleipnir tools SPELL-tools uses and install them on PATH
# (bin/pipeline finds KNNImputer with `which`), then remove the source tree.
RUN git clone "${SLEIPNIR_REPO}" /tmp/sleipnir \
    && cd /tmp/sleipnir \
    && git checkout "${SLEIPNIR_COMMIT}" \
    && cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DPACKAGE_TESTS=OFF \
    && cmake --build build --target KNNImputer Distancer Dat2Dab -- -j"$(nproc)" \
    && for t in KNNImputer Distancer Dat2Dab; do \
           f="$(find build -type f -name "$t" -perm -u+x | head -1)"; \
           [ -n "$f" ] || { echo "Sleipnir build did not produce $t" >&2; exit 1; }; \
           install -m 0755 "$f" /usr/local/bin/"$t"; \
       done \
    && cd / && rm -rf /tmp/sleipnir \
    && KNNImputer --help > /dev/null

# Python packages for the RNA-seq scripts (pinned; these versions also install on
# Ubuntu 20.04's Python 3.8).
RUN python3 -m venv /opt/venv \
    && /opt/venv/bin/pip install --no-cache-dir --upgrade pip \
    && /opt/venv/bin/pip install --no-cache-dir "numpy==1.24.4" "pandas==2.0.3"

# Optional: Salmon and NCBI sra-tools (fasterq-dump), installed from bioconda with
# micromamba into their own environments. Only their programs are linked onto PATH, so
# python3 etc. still come from the system and /opt/venv.
ARG WITH_SALMON=0
ARG SALMON_VERSION=1.10.3
ARG SRATOOLS_VERSION=3.2.1
RUN if [ "$WITH_SALMON" = 1 ]; then \
        case "$(uname -m)" in \
            aarch64|arm64) mm=linux-aarch64 ;; \
            x86_64)        mm=linux-64 ;; \
            *) echo "unsupported architecture $(uname -m)" >&2; exit 1 ;; \
        esac \
        && curl -fsSL "https://micro.mamba.pm/api/micromamba/${mm}/latest" | tar -xj -C /usr/local bin/micromamba \
        && micromamba create -y -p /opt/salmon -c conda-forge -c bioconda "salmon=${SALMON_VERSION}" \
        && micromamba create -y -p /opt/sratools -c conda-forge -c bioconda "sra-tools=${SRATOOLS_VERSION}" \
        && micromamba clean -a -y \
        && ln -s /opt/salmon/bin/salmon /usr/local/bin/salmon \
        && for t in fasterq-dump fastq-dump prefetch vdb-config; do \
               ln -s /opt/sratools/bin/$t /usr/local/bin/$t; \
           done \
        && salmon --version && fasterq-dump --version > /dev/null ; \
    fi

# Configure sra-tools when a container starts (not at build time), so each user gets
# their own random installation ID instead of one baked into the shared image.
RUN printf '%s\n' '#!/bin/sh' \
        'if command -v vdb-config >/dev/null 2>&1 && [ ! -s "$HOME/.ncbi/user-settings.mkfg" ]; then' \
        '  mkdir -p "$HOME/.ncbi"' \
        '  printf "/LIBS/GUID = \"%s\"\n/config/default = \"false\"\n/repository/user/cache-disabled = \"true\"\n" "$(cat /proc/sys/kernel/random/uuid)" > "$HOME/.ncbi/user-settings.mkfg"' \
        'fi' \
        'exec "$@"' > /usr/local/bin/spell-entrypoint \
    && chmod 0755 /usr/local/bin/spell-entrypoint

# /spell-tools = your SPELL-tools checkout, /work = your data folder (both mounted at
# run time by docker/spell-docker). bin/ of the checkout comes first on PATH, so
# `pipeline`, `rnaseq_pipeline`, `fetch_GSE`, ... can be run by name.
ENV SPELL_TOOLS=/spell-tools \
    PATH=/spell-tools/bin:/opt/venv/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin

WORKDIR /work
ENTRYPOINT ["/usr/local/bin/spell-entrypoint"]
CMD ["bash"]
