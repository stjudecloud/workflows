FROM mambaorg/micromamba:2.0.5

# hap.py (and som.py) need Python 2.7, so RTG Tools gets its own environment
# to keep its Java runtime out of the hap.py solve. `rtg` is linked into the
# base environment so that `hap.py --engine vcfeval` finds it on the PATH.
RUN micromamba install -y -n base -c conda-forge -c bioconda \
        hap.py=0.3.14 \
    && micromamba create -y -n rtg -c conda-forge -c bioconda \
        rtg-tools=3.12.1 \
    && ln -s /opt/conda/envs/rtg/bin/rtg /opt/conda/bin/rtg \
    && micromamba clean --all --yes

ENV PATH=/opt/conda/bin:$PATH

ENTRYPOINT [ "hap.py" ]
