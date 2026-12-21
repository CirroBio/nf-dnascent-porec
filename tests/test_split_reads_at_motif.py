import array
import importlib.util
import subprocess
import sys
from pathlib import Path

import pyarrow.parquet as pq
import pysam
import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "bin" / "split_reads_at_motif.py"
spec = importlib.util.spec_from_file_location("split_reads_at_motif", SCRIPT)
splitter = importlib.util.module_from_spec(spec)
spec.loader.exec_module(splitter)

HEADER = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "unknown"}, "RG": [{"ID": "run1_hac", "SM": "x"}]})
STRIDE = 6
TRIM = 10


def make_read(sequence, name="read1", gaps=None, tags=()):
    """An unaligned Dorado-style record. gaps[i] is the number of extra (0) moves after base i."""
    gaps = gaps or [i % 3 for i in range(len(sequence))]
    moves = []
    for gap in gaps:
        moves += [1] + [0] * gap
    record = pysam.AlignedSegment(HEADER)
    record.query_name = name
    record.flag = 4
    record.query_sequence = sequence
    record.query_qualities = array.array("B", [i % 40 for i in range(len(sequence))])
    record.set_tags([
        ("RG", "run1_hac", "Z"),
        ("ch", 123, "i"),
        ("qs", 18.5, "f"),
        ("ts", TRIM, "i"),
        # 7 trailing samples past the last move, as Dorado leaves
        ("ns", TRIM + STRIDE * len(moves) + 7, "i"),
        ("mv", array.array("b", [STRIDE, *moves])),
        *tags,
    ])
    return record


def dnascent_slice(fragment_tags):
    """The parent signal range DNAscent's trim_dorado reads for a split read."""
    return fragment_tags["sp"] + fragment_tags["ts"], fragment_tags["sp"] + fragment_tags["ns"]


@pytest.mark.parametrize("sequence, split_point, expected", [
    ("AACATGTT", "after", [6]),
    ("AACATGTT", "before", [2]),
    ("CATGAACATG", "after", [4]),   # a cut at the very end of the read is no cut
    ("CATGAACATG", "before", [6]),  # nor is one at the very start
    ("AAAA", "after", []),
])
def test_cut_positions(sequence, split_point, expected):
    assert splitter.cut_positions(sequence, "CATG", split_point) == expected


def test_overlapping_motifs_each_cut():
    assert splitter.cut_positions("GATATATC", "ATA", "before") == [1, 3]


def test_fragments_tile_the_parent_signal():
    sequence = "A" * 30 + "CATG" + "C" * 25 + "CATG" + "G" * 40
    record = make_read(sequence)
    fragments = list(splitter.split_read(record, "CATG", "after", 20))

    assert [(r["base_start"], r["base_end"]) for r, _ in fragments] == [(0, 34), (34, 63), (63, 103)]
    signal = [(r["signal_start"], r["signal_end"]) for r, _ in fragments]
    assert signal[0][0] == TRIM
    assert signal[-1][1] == record.get_tag("ns")
    for (_, end), (next_start, _) in zip(signal, signal[1:]):
        assert end == next_start


def test_fragment_signal_matches_its_moves():
    sequence = "T" * 21 + "CATG" + "A" * 22
    record = make_read(sequence)
    moves = list(record.get_tag("mv"))[1:]
    first_base_of_second_fragment = sum(1 + g for g in [i % 3 for i in range(25)])

    (first, first_moves), (second, second_moves) = splitter.split_read(record, "CATG", "after", 20)
    assert first["signal_end"] == TRIM + STRIDE * first_base_of_second_fragment
    assert list(first_moves) == [STRIDE, *moves[:first_base_of_second_fragment]]
    assert list(second_moves) == [STRIDE, *moves[first_base_of_second_fragment:]]
    assert sum(first_moves[1:]) == 25 and sum(second_moves[1:]) == 22


def test_short_fragments_dropped_but_keep_their_index():
    sequence = "A" * 30 + "CATG" + "C" * 5 + "CATG" + "G" * 30
    rows = [row for row, _ in splitter.split_read(make_read(sequence), "CATG", "after", 20)]
    assert [r["fragment_index"] for r in rows] == [0, 2]
    assert {r["fragment_count"] for r in rows} == {3}


def test_rejects_reads_dorado_already_split():
    record = make_read("A" * 30, tags=[("pi", "parent", "Z"), ("sp", 5, "i")])
    with pytest.raises(ValueError, match="already split"):
        list(splitter.split_read(record, "CATG", "after", 20))


def test_rejects_move_table_that_disagrees_with_sequence():
    record = make_read("A" * 30)
    record.set_tag("mv", array.array("b", [STRIDE, 1, 0, 1]))
    with pytest.raises(ValueError, match="move table has 2 bases"):
        list(splitter.split_read(record, "CATG", "after", 20))


def test_rejects_reads_without_moves():
    record = make_read("A" * 30)
    record.set_tag("mv", None)
    with pytest.raises(ValueError, match="no move table"):
        list(splitter.split_read(record, "CATG", "after", 20))


def test_command_line(tmp_path):
    reads = [
        make_read("A" * 30 + "CATG" + "C" * 30, name="read1"),
        make_read("G" * 50, name="read2"),
        make_read("G" * 10, name="read3"),
    ]
    unaligned = tmp_path / "in.bam"
    with pysam.AlignmentFile(unaligned, "wb", header=HEADER) as bam:
        for read in reads:
            bam.write(read)

    split_bam, sidecar = tmp_path / "split.bam", tmp_path / "coords.parquet"
    subprocess.run([
        sys.executable, SCRIPT, "-i", unaligned, "-o", split_bam, "-s", "after", "-m", "catg",
        "--min-fragment-length", "20", "--sidecar-parquet", sidecar,
    ], check=True)

    with pysam.AlignmentFile(split_bam, "rb", check_sq=False) as bam:
        assert bam.header.to_dict()["RG"] == HEADER.to_dict()["RG"]
        fragments = list(bam)
    assert [f.query_name for f in fragments] == ["read1_0", "read1_1", "read2_0"]

    read1 = reads[0]
    for fragment, (start, end) in zip(fragments, [(0, 34), (34, 64)]):
        tags = dict(fragment.get_tags())
        assert fragment.is_unmapped
        assert fragment.query_sequence == read1.query_sequence[start:end]
        assert list(fragment.query_qualities) == list(read1.query_qualities[start:end])
        assert tags["pi"] == "read1"
        assert tags["RG"] == "run1_hac" and tags["ch"] == 123
        assert "qs" not in tags
        assert sum(tags["mv"][1:]) == end - start

    table = pq.read_table(sidecar).to_pylist()
    assert [r["read_id"] for r in table] == ["read1_0", "read1_1", "read2_0"]
    for fragment, row in zip(fragments, table):
        assert dnascent_slice(dict(fragment.get_tags())) == (row["signal_start"], row["signal_end"])
    assert table[1]["signal_end"] == read1.get_tag("ns")
