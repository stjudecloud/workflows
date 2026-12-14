FROM mambaorg/micromamba:2.0.5

# DRAGMAP (dragen-os) is distributed for Linux through bioconda only;
# samtools is installed alongside to convert the SAM stream.
# The dragmap build is pinned: bioconda build h91baf5a_3 (Boost 1.78) segfaults
# on every input, while h5ca1c30_7 (Boost 1.85) aligns correctly.
RUN micromamba install -y -n base \
        --override-channels --strict-channel-priority \
        -c conda-forge -c bioconda \
        dragmap=1.3.0=h5ca1c30_7 \
        samtools=1.21 \
    && micromamba clean --all --yes

ENV PATH=/opt/conda/bin:$PATH

ENTRYPOINT [ "dragen-os" ]
