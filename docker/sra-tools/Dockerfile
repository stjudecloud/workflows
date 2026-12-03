# The BioContainers sra-tools 3.4.1 builds segfault on any read (e.g. `vdb-dump --info`),
# so build on NCBI's official image instead. It is Alpine (musl) based, so samtools is
# compiled from source rather than copied from a glibc-based BioContainers image.
FROM ncbi/sra-tools:3.4.1 AS build

ARG SAMTOOLS_VERSION=1.25

RUN apk add --no-cache build-base bzip2-dev curl curl-dev xz-dev zlib-dev \
    && curl -fsSL "https://github.com/samtools/samtools/releases/download/${SAMTOOLS_VERSION}/samtools-${SAMTOOLS_VERSION}.tar.bz2" \
        | tar -xj \
    && cd "samtools-${SAMTOOLS_VERSION}" \
    && ./configure --prefix=/opt/samtools --without-curses \
    && make -j"$(nproc)" \
    && make install

FROM ncbi/sra-tools:3.4.1

RUN apk add --no-cache bash libbz2 libcurl pigz xz-libs zlib

COPY --from=build /opt/samtools/bin/samtools /usr/local/bin/samtools
