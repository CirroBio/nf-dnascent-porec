# nf-dnascent-porec

Pore-C with BrdU and EdU detection, as a Nextflow pipeline. For each sample it basecalls the
POD5 files with Dorado, splits the reads at the restriction motif, aligns the fragments, and
finds BrdU and EdU on every fragment with the Rust implementation of
[DNAscent](https://github.com/salk-airc/DNAscent).

## Steps

| Step | Image | What it does |
|---|---|---|
| `DNASCENT_INDEX` | dnascent | `DNAscent index` on the sample's POD5 folder; runs beside basecalling |
| `BASECALL` | dorado | `dorado basecaller hac --emit-moves` on a GPU |
| `REMOVE_ADAPTOR_SPLIT_READS` | samtools | drops reads Dorado already split during basecalling (`pi` tag) |
| `SPLIT_AT_MOTIF` | split-reads | [`bin/split_reads_at_motif.py`](bin/split_reads_at_motif.py): splits reads at `CATG` (NlaIII) |
| `ALIGN` | dorado | `dorado aligner` with `-Y -x map-ont` |
| `FILTER_SORT` | samtools | sets the read group's `SM` to the sample ID, keeps primary reads with MAPQ ≥ 30 in the BED regions, sorts |
| `DNASCENT_DETECT` | dnascent | `DNAscent detect -l 100 -q 30 --GPU 0`, writing a modbam |

Images:

- dnascent: `ghcr.io/salk-airc/dnascent:4.2.1-rust.11`
- dorado: `ontresearch/dorado:sha9809639e07a927bcc0f584dadd5e59674cf59f3f`
- samtools: `quay.io/biocontainers/samtools:1.25--h9dcdb79_0`
- split-reads: `ghcr.io/cirrobio/nf-dnascent-porec-split`, built from [`containers/split-reads`](containers/split-reads)

`BASECALL` and `DNASCENT_DETECT` need an NVIDIA GPU. Dorado downloads the basecalling model when
the task starts, so that task needs internet access.

## Input

A folder with one subfolder of POD5 files per sample. The subfolder's name is the sample ID:

```
pod5/
├── AP160/
│   └── *.pod5
└── AP161/
    └── *.pod5
```

## Running

On one GPU machine with Docker:

```bash
nextflow run CirroBio/nf-dnascent-porec -profile docker \
    --pod5_dir /data/pod5 \
    --samples AP160,AP161 \
    --reference hs38d5_decoy_RPE1.consensus.fa \
    --regions_bed hg38_chr.bed \
    --outdir results
```

The `docker` profile runs one sample at a time through each GPU step, since Dorado and DNAscent
each take the whole GPU. With Apptainer, use `-profile apptainer`. On AWS Batch, the GPU steps
request one GPU each (`accelerator = 1`), so samples run in parallel on separate GPU instances.

| Parameter | Default | Meaning |
|---|---|---|
| `--pod5_dir` | required | folder of per-sample POD5 folders |
| `--samples` | every subfolder | comma-separated sample IDs to run |
| `--reference` | required | FASTA to align to |
| `--regions_bed` | required | BED of regions to keep; use it to drop decoy contigs |
| `--outdir` | `results` | where outputs are copied |
| `--dorado_model` | `hac` | Dorado basecalling model |
| `--split_motif` | `CATG` | restriction motif to split reads at |
| `--split_point` | `after` | cut `before` or `after` each motif |
| `--min_fragment_length` | `20` | fragments shorter than this are dropped |
| `--min_mapq` | `30` | minimum mapping quality, for both alignment filtering and DNAscent |
| `--min_read_length` | `100` | DNAscent `detect -l` |

## Outputs

- `index/<sample>_index.dnascent`
- `basecalling/<sample>.bam`
- `dorado_split/`
  - `<sample>.no_adaptorSplit.bam`: basecalls without the reads Dorado split
  - `<sample>.split.bam` and `<sample>.split_coords.parquet`: fragments and their coordinates
  - `<sample>.split.align.bam`: aligned, filtered and sorted fragments
  - `<sample>.split.align.mod.bam`: DNAscent's BrdU and EdU calls

## How reads are split

`split_reads_at_motif.py` cuts each read before or after every occurrence of the motif, and
drops fragments shorter than `--min_fragment_length`. Fragment `i` of read `R` is named `R_i`,
counting dropped fragments too, so the numbers can skip.

DNAscent has to find each fragment's raw signal in the POD5 files. Each fragment therefore carries
the tags Dorado writes on reads it splits itself:

- `pi`: the parent read's ID, which DNAscent looks up in the index
- `sp`: where the fragment's signal starts in the parent's signal
- `ts`: 0
- `ns`: the fragment's signal length

DNAscent reads samples `sp+ts` to `sp+ns` of the parent's signal. The splitter takes those
positions from the move table (`mv`), which it also slices for each fragment. Tags that describe
the whole read (`qs`, `du`, `MM`, `ML`, `MN`, `pt`) are dropped, and the rest are copied.

The sidecar Parquet file has one row per fragment kept: `read_id`, `parent_read_id`,
`fragment_index`, `fragment_count`, `base_start`, `base_end`, and `signal_start` and `signal_end`
in the parent's signal.

This splitter is an open reimplementation written for this pipeline. Its output has not yet been
compared with the lab script it replaces (`bam_splitting_v3.py`).

## Testing

The splitter's tests run in its image:

```bash
docker build -t split-reads containers/split-reads
docker run --rm -v "$PWD":/repo:ro -w /tmp split-reads sh -c 'pip install pytest && python -m pytest /repo/tests'
```

A stub run checks how the steps connect, without running the tools:

```bash
nextflow run main.nf -profile test -stub
```

CI runs both on every push and pull request.

## Related

[salk-airc/cirro-apps](https://github.com/salk-airc/cirro-apps/tree/main/pipelines/dnascent-porec)
has a pipeline with the same steps for the Salk's Manticore cluster and Cirro. It runs one sample per
job and splits reads with its own `scripts/split_reads.py`, or with the lab's script if given one.
Its splitter passes reads without the motif through unchanged and drops the move table from pieces.

## Citation

If you use this pipeline, cite DNAscent:

Jones MJK, Rai SK, Pfuderer PL, Bonfim-Melo A, Pagan JK, Clarke PR, Totanes FIG, Merrick CJ,
McClelland SE, Boemo MA. A high-resolution, nanopore-based artificial intelligence assay for DNA
replication stress in human cancer cells. *Nature Communications* 2025.
https://doi.org/10.1038/s41467-025-63168-w
