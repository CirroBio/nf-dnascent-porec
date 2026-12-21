# Python packages for bin/split_reads_at_motif.py. Nextflow puts bin/ on the PATH, so the
# script itself is not in the image.
FROM python:3.12-slim-bookworm

LABEL org.opencontainers.image.source="https://github.com/CirroBio/nf-dnascent-porec" \
      org.opencontainers.image.description="Python packages for splitting Pore-C reads at a restriction motif"

# procps gives Nextflow the ps it needs to measure tasks
RUN apt-get update && apt-get install -y --no-install-recommends procps && rm -rf /var/lib/apt/lists/*

COPY requirements.txt /tmp/requirements.txt
RUN pip install --no-cache-dir -r /tmp/requirements.txt && rm /tmp/requirements.txt
