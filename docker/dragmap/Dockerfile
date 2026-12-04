FROM mambaorg/micromamba:2.0.5

# DRAGMAP (dragen-os) is distributed for Linux through bioconda only;
# samtools is installed alongside to convert/sort the SAM stream.
RUN micromamba install -y -n base -c conda-forge -c bioconda \
        dragmap=1.3.0 \
        samtools=1.19.2 \
    && micromamba clean --all --yes

ENV PATH=/opt/conda/bin:$PATH

ENTRYPOINT [ "dragen-os" ]
