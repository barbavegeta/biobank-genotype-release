# bgenix 1.1.7, the BGEN reference implementation: builds the .bgi index and reads BGEN back for release
# validation. No biocontainer exists, so the conda-forge build is pinned exactly, on a base pinned by digest.
FROM mambaorg/micromamba:2.10.0-ubuntu24.04@sha256:c3897a06f87c1c13f038188b3665a8c4162da62eac5109ae6a939d1e290dcefa
# procps-ng provides `ps`, which Nextflow uses to record runtime and peak memory per task
RUN micromamba install -y -n base -c conda-forge --override-channels \
        bgenix=1.1.7=h6839a9a_6 procps-ng=4.0.6=h18c060e_0 \
 && micromamba clean -a -y
ENV PATH=/opt/conda/bin:$PATH
