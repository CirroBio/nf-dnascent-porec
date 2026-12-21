#!/usr/bin/env python3
"""Split Dorado basecalled reads at a restriction motif, for Pore-C.

Each fragment becomes its own unaligned record that DNAscent can still trace back to the
POD5 files. The record carries the tags Dorado writes on reads it splits itself: pi holds
the parent read ID, and sp, ts and ns give the fragment's slice of the parent's signal.
DNAscent reads samples sp+ts to sp+ns of the parent's signal.
"""
import argparse
import array
import re
import sys

import pyarrow as pa
import pyarrow.parquet as pq
import pysam

# Tags each fragment gets new values for
FRAGMENT_TAGS = {"mv", "ns", "ts", "sp", "pi"}
# Tags that describe the whole read and would be wrong on a fragment:
# mean qscore, duration, modified bases, poly(A) tail
WHOLE_READ_TAGS = {"qs", "du", "MM", "ML", "MN", "pt"}

SIDECAR_SCHEMA = pa.schema([
    ("read_id", pa.string()),
    ("parent_read_id", pa.string()),
    ("fragment_index", pa.int32()),
    ("fragment_count", pa.int32()),
    ("base_start", pa.int64()),
    ("base_end", pa.int64()),
    ("signal_start", pa.int64()),
    ("signal_end", pa.int64()),
])
SIDECAR_BATCH_ROWS = 100_000


def cut_positions(sequence, motif, split_point):
    """Positions in sequence where the read is cut: before or after each motif occurrence."""
    offset = len(motif) if split_point == "after" else 0
    # The lookahead finds overlapping occurrences too
    starts = (m.start() for m in re.finditer(f"(?={re.escape(motif)})", sequence))
    return sorted({start + offset for start in starts} - {0, len(sequence)})


def split_read(record, motif, split_point, min_length):
    """Yield (sidecar row, fragment fields) for each fragment of record at least min_length long."""
    name = record.query_name
    if record.has_tag("pi"):
        raise ValueError(f"{name} was already split by Dorado (pi tag); drop such reads before splitting")
    if not record.is_unmapped:
        raise ValueError(f"{name} is aligned; split the unaligned basecalls, whose sequence is in signal order")
    if not record.has_tag("mv"):
        raise ValueError(f"{name} has no move table (mv tag); basecall with --emit-moves")

    sequence = record.query_sequence
    mv = record.get_tag("mv")
    stride, moves = mv[0], mv[1:]
    # move_index[i] is the move-table step where base i starts
    move_index = [i for i, moved in enumerate(moves) if moved]
    if len(move_index) != len(sequence):
        raise ValueError(f"{name}: move table has {len(move_index)} bases but the sequence has {len(sequence)}")
    trim = record.get_tag("ts") if record.has_tag("ts") else 0
    signal_length = record.get_tag("ns")

    bounds = [0, *cut_positions(sequence, motif, split_point), len(sequence)]
    fragment_count = len(bounds) - 1
    for index, (start, end) in enumerate(zip(bounds, bounds[1:])):
        if end - start < min_length:
            continue
        is_last = end == len(sequence)
        move_start = move_index[start]
        move_end = len(moves) if is_last else move_index[end]
        signal_start = trim + stride * move_start
        signal_end = signal_length if is_last else trim + stride * move_end
        row = {
            "read_id": f"{name}_{index}",
            "parent_read_id": name,
            "fragment_index": index,
            "fragment_count": fragment_count,
            "base_start": start,
            "base_end": end,
            "signal_start": signal_start,
            "signal_end": signal_end,
        }
        yield row, array.array("b", [stride, *moves[move_start:move_end]])


def fragment_record(record, header, row, moves, kept_tags):
    fragment = pysam.AlignedSegment(header)
    fragment.query_name = row["read_id"]
    fragment.flag = record.flag
    qualities = record.query_qualities
    # Setting the sequence clears the qualities, so it goes first
    fragment.query_sequence = record.query_sequence[row["base_start"]:row["base_end"]]
    if qualities is not None:
        fragment.query_qualities = qualities[row["base_start"]:row["base_end"]]
    fragment.set_tags(kept_tags + [
        ("pi", row["parent_read_id"], "Z"),
        ("sp", row["signal_start"], "i"),
        ("ts", 0, "i"),
        ("ns", row["signal_end"] - row["signal_start"], "i"),
        ("mv", moves),
    ])
    return fragment


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-i", "--input", required=True, help="unaligned BAM from dorado basecaller --emit-moves")
    parser.add_argument("-o", "--output", required=True, help="BAM of fragments")
    parser.add_argument("-m", "--motif", required=True, type=str.upper, help="restriction motif, e.g. CATG for NlaIII")
    parser.add_argument("-s", "--split-point", required=True, choices=["before", "after"],
                        help="cut before or after each occurrence of the motif")
    parser.add_argument("--min-fragment-length", type=int, default=20, help="drop fragments shorter than this (bases)")
    parser.add_argument("--sidecar-parquet", required=True, help="table of each fragment's base and signal coordinates")
    parser.add_argument("-t", "--threads", type=int, default=1, help="BAM compression threads")
    args = parser.parse_args()
    if not re.fullmatch("[ACGT]+", args.motif):
        parser.error(f"--motif must be A, C, G and T only, not {args.motif!r}")

    reads = fragments = 0
    rows = []
    with (
        pysam.AlignmentFile(args.input, "rb", check_sq=False, threads=args.threads) as bam_in,
        pysam.AlignmentFile(args.output, "wb", template=bam_in, threads=args.threads) as bam_out,
        pq.ParquetWriter(args.sidecar_parquet, SIDECAR_SCHEMA) as sidecar,
    ):
        for record in bam_in:
            reads += 1
            kept_tags = [
                tag for tag in record.get_tags(with_value_type=True)
                if tag[0] not in FRAGMENT_TAGS | WHOLE_READ_TAGS
            ]
            for row, moves in split_read(record, args.motif, args.split_point, args.min_fragment_length):
                bam_out.write(fragment_record(record, bam_out.header, row, moves, kept_tags))
                rows.append(row)
                fragments += 1
            if len(rows) >= SIDECAR_BATCH_ROWS:
                sidecar.write_table(pa.Table.from_pylist(rows, schema=SIDECAR_SCHEMA))
                rows = []
        sidecar.write_table(pa.Table.from_pylist(rows, schema=SIDECAR_SCHEMA))

    print(f"{reads} reads split into {fragments} fragments of at least {args.min_fragment_length} bases", file=sys.stderr)


if __name__ == "__main__":
    main()
