# Runtime image for the biobank-release Python package (simulator, QC logic, validation).
FROM python:3.12.16-slim-bookworm
ENV MPLCONFIGDIR=/tmp/matplotlib
# procps provides `ps`, which Nextflow uses to record runtime and peak memory per task
RUN apt-get update \
 && apt-get install -y --no-install-recommends procps=2:4.0.2-3 \
 && rm -rf /var/lib/apt/lists/*
COPY containers/python/requirements.txt /tmp/requirements.txt
RUN pip install --no-cache-dir -r /tmp/requirements.txt
COPY dist/biobank_release-*.whl /tmp/
RUN pip install --no-cache-dir --no-deps /tmp/biobank_release-*.whl && rm /tmp/biobank_release-*.whl
