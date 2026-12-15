# File-format benchmark: the release's pVCF, BGEN and PGEN tools and VCF Zarr's bio2zarr in one image, so every
# timed command shares one runtime and one measurement (GNU time: wall clock and peak resident memory; the
# busybox `time` in the biocontainers reports memory 4x too high). The tool builds are the ones the release uses
# (bcftools 1.25 h118bc1c_1, plink2 2.0.0a7.post13 hea6131b_0, bgenix 1.1.7 h6839a9a_6), plus bio2zarr 0.2.1;
# conda-linux-64.lock pins every package by URL and MD5 (bin/lock-formatbench.sh writes it).
FROM mambaorg/micromamba:2.10.0-ubuntu24.04@sha256:c3897a06f87c1c13f038188b3665a8c4162da62eac5109ae6a939d1e290dcefa
COPY conda-linux-64.lock /tmp/conda-linux-64.lock
RUN micromamba install -y -n base -f /tmp/conda-linux-64.lock \
 && micromamba clean -a -y
ENV PATH=/opt/conda/bin:$PATH
# bcftools (through GSL) and PLINK 2 load OpenBLAS, whose idle pool threads spin at start-up: about 4x the CPU
# time of a single-threaded bcftools call. None of the benchmarked commands does linear algebra.
ENV OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
