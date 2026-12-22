# Pore-C DNAscent (nf-dnascent-porec) main

Source: CirroBio/nf-dnascent-porec at `main`

## Inputs

- **pod5_dir** — Folder with one subfolder of .pod5 files per sample. Each subfolder's name is used as the sample name.
- **reference** — Genome to align to (FASTA, not gzipped).
- **regions_bed** — Reads aligned outside these regions are dropped, for example to remove decoy contigs.

## Requirements on your input data

- **pod5_dir** — Must contain one subfolder per sample, each holding .pod5 files; .pod5 files directly in the chosen folder are not read.
- **reference** — Uncompressed FASTA whose contig names match the BED file.

Basecalling and detection each need a GPU, so the project's "Maximum vCPUs for GPU-enabled instances" must be at least 8.
