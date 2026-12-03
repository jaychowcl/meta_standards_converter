# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
ARG DOCKER_CLI_VERSION=29.8.1
ARG PRODUCTION_PYTHON=python:3.12-slim-trixie@sha256:4a68d3169325c47e1bafbb86425220f03fbdff6f079a419e8d39407183288217
FROM docker:${DOCKER_CLI_VERSION}-cli AS docker_cli

FROM python:3.12-slim-trixie AS base
WORKDIR /app
COPY pyproject.toml README.md LICENSE ./
COPY src ./src
RUN pip install --no-cache-dir .
CMD ["msc-convert", "--help"]

FROM base AS full
ARG NEXTFLOW_VERSION=26.04.6
ARG NEXTFLOW_SHA256=182a63c74074e2dc7956ffa3c8cd59de952ed2c44394e21faf5e1736b945444c
COPY --from=docker_cli /usr/local/bin/docker /usr/local/bin/docker

RUN apt-get update \
    && apt-get install --yes --no-install-recommends \
        bash \
        ca-certificates \
        curl \
        git \
        gffread \
        openjdk-21-jre-headless \
    && curl --fail --location --show-error \
        --output /tmp/nextflow \
        "https://github.com/nextflow-io/nextflow/releases/download/v${NEXTFLOW_VERSION}/nextflow-${NEXTFLOW_VERSION}-dist" \
    && echo "${NEXTFLOW_SHA256}  /tmp/nextflow" | sha256sum --check --strict \
    && install --mode=0755 /tmp/nextflow /usr/local/bin/nextflow \
    && rm --force /tmp/nextflow \
    && rm --recursive --force /var/lib/apt/lists/*

RUN pip install --no-cache-dir '.[h5ad]'
RUN java -version \
    && nextflow -version \
    && docker --version

FROM ${PRODUCTION_PYTHON} AS production_build
ARG VCS_REF
WORKDIR /build
COPY packaging/production ./packaging/production
RUN python -m pip install --no-cache-dir --only-binary=:all: --require-hashes -r packaging/production/build.lock
COPY pyproject.toml README.md LICENSE ./
COPY src ./src
RUN python packaging/production/stage.py . /opt/msc --revision "${VCS_REF}" && mkdir -m 0700 /empty-data

FROM ${PRODUCTION_PYTHON} AS production
ARG VCS_REF
ARG MSC_VERSION=9.0.0
LABEL org.opencontainers.image.title="MSC metadata converter" \
      org.opencontainers.image.version="${MSC_VERSION}" \
      org.opencontainers.image.revision="${VCS_REF}"
COPY --from=production_build /opt/msc /opt/msc
COPY --from=production_build --chown=10001:10001 /empty-data /data
ENV PATH="/opt/msc/app/bin:${PATH}" PYTHONPATH="/opt/msc/app:/opt/msc/lib" \
    PYTHONDONTWRITEBYTECODE=1 HOME=/data MSC_DATA_DIR=/data
WORKDIR /data
VOLUME ["/data"]
USER 10001:10001
EXPOSE 8080
CMD ["msc-serve"]

# Keep the lightweight metadata image as the default build target.
FROM base AS metadata
