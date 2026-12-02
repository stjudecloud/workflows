FROM quay.io/biocontainers/samtools:1.25--h9dcdb79_0 AS samtools
FROM quay.io/biocontainers/pigz:2.8 AS pigz
FROM quay.io/biocontainers/sra-tools:3.4.1--h4304569_1

COPY --from=samtools /usr/local/bin/ /usr/local/bin/
COPY --from=samtools /usr/local/lib/ /usr/local/lib/
COPY --from=samtools /usr/local/libexec/ /usr/local/libexec/
COPY --from=pigz /usr/local/bin/pigz /usr/local/bin/unpigz /usr/local/bin/
