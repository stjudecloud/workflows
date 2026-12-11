# The BioContainers sra-tools 3.4.1 builds segfault on any read (e.g. `vdb-dump --info`),
# so build on NCBI's official image instead. It is Alpine (musl) based, so samtools is
# compiled from source rather than copied from a glibc-based BioContainers image.
#
# The base image is pinned by digest, the samtools source by checksum, and Alpine
# packages by version (Alpine 3.23) so that rebuilds of a tag are reproducible.
# Alpine removes superseded package versions from its repositories, so a pin may
# need updating (along with the image `revision`) when a package is patched.
ARG BASE_IMAGE=ncbi/sra-tools:3.4.1@sha256:4f048ba6754246e1ed7799a2c8ed469a38427f392e403ca08b93c4255104c9ce

FROM ${BASE_IMAGE} AS build

ARG SAMTOOLS_VERSION=1.25
ARG SAMTOOLS_SHA256=8bbd2b3cb447953149a74ab0b00e3ec4e88a789a27b8373a31fa6b5b2dee02b1

RUN apk add --no-cache \
        build-base=0.5-r3 \
        bzip2-dev=1.0.8-r6 \
        curl=8.23.0-r0 \
        curl-dev=8.23.0-r0 \
        libdeflate-dev=1.25-r0 \
        xz-dev=5.8.5-r0 \
        zlib-dev=1.4-r0 \
    && curl -fsSL -o samtools.tar.bz2 \
        "https://github.com/samtools/samtools/releases/download/${SAMTOOLS_VERSION}/samtools-${SAMTOOLS_VERSION}.tar.bz2" \
    && echo "${SAMTOOLS_SHA256}  samtools.tar.bz2" | sha256sum -c - \
    && tar -xjf samtools.tar.bz2 \
    && cd "samtools-${SAMTOOLS_VERSION}" \
    && ./configure --prefix=/opt/samtools --without-curses --with-libdeflate \
    && make -j"$(nproc)" \
    && make install

FROM ${BASE_IMAGE}

RUN apk add --no-cache \
        bash=5.3.3-r1 \
        libbz2=1.0.8-r6 \
        libcurl=8.23.0-r0 \
        libdeflate=1.25-r0 \
        pigz=2.8-r1 \
        xz-libs=5.8.5-r0 \
        zlib=1.4-r0

COPY --from=build /opt/samtools/bin/samtools /usr/local/bin/samtools
