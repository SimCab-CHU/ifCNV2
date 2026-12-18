from __future__ import annotations

import logging

import pytest
from bamfactory import make_read, toy_reads, write_bam, write_fasta

from ifcnv.bamcount import count_alignments, find_alignment_files, make_windows
from ifcnv.config import CountConfig
from ifcnv.errors import InputError
from ifcnv.targets import make_targets, read_bed

# Expected counts of the toy panel (see conftest.toy_reads):
# T1: pairA (one fragment, two mates) and single; T2 and T3: span and tie;
# T4: far; T5: chr2. dup, secondary, supplementary, qcfail, lowq and unmapped
# are left out by default; off overlaps no target.
EXPECTED = {"GENE1_T1": 2, "GENE2_T2": 2, "GENE2_T3": 2, "GENE3_T4": 1, "GENE4_T5": 1}


def _counts(run, sample="S1"):
    return dict(zip(run.targets["name"], run.counts[sample].tolist(), strict=True))


def test_default_counts(toy_bed, toy_bam):
    run, statistics = count_alignments([toy_bam], read_bed(toy_bed))
    assert _counts(run) == EXPECTED
    row = statistics.loc["S1"]
    assert row["reads"] == 14
    assert row["unmapped"] == 1
    assert row["secondary"] == 1
    assert row["supplementary"] == 1
    assert row["qc_fail"] == 1
    assert row["duplicate"] == 1
    assert row["low_mapq"] == 1
    assert row["used_reads"] == 7
    assert row["fragments"] == 6
    assert row["duplicate_fraction"] == pytest.approx(1 / 10)


def test_best_assignment(toy_bed, toy_bam):
    run, _ = count_alignments([toy_bam], read_bed(toy_bed), CountConfig(assign="best"))
    # span overlaps T3 most; tie overlaps T2 and T3 equally and goes to the leftmost.
    assert _counts(run) == {**EXPECTED, "GENE2_T2": 1, "GENE2_T3": 1}


def test_duplicates_and_mapping_quality_options(toy_bed, toy_bam):
    targets = read_bed(toy_bed)
    run, _ = count_alignments([toy_bam], targets, CountConfig(include_duplicates=True))
    assert _counts(run)["GENE1_T1"] == 3
    run, _ = count_alignments([toy_bam], targets, CountConfig(min_mapq=0))
    assert _counts(run)["GENE1_T1"] == 3


def test_windows_group_close_targets(toy_bed):
    windows = make_windows(read_bed(toy_bed), gap=1000)
    assert [(w[0], w[1], w[2], w[3]) for w in windows] == [
        ("chr1", 100, 450, [0, 1, 2]),
        ("chr1", 5000, 5100, [3]),
        ("chr2", 100, 200, [4]),
    ]
    # Even with no gap allowed, overlapping targets (T2, T3) share a window.
    assert len(make_windows(read_bed(toy_bed), gap=0)) == 4


def test_parallel_counts_match_serial(tmp_path, toy_bed):
    files = [
        write_bam(tmp_path / "A.bam", toy_reads(), sample="A"),
        write_bam(tmp_path / "B.bam", toy_reads()[:3], sample="B"),
    ]
    targets = read_bed(toy_bed)
    serial, _ = count_alignments(files, targets)
    parallel, _ = count_alignments(files, targets, processes=2)
    assert parallel.counts.equals(serial.counts)
    assert serial.samples == ["A", "B"]
    assert _counts(serial, "B") == {**dict.fromkeys(EXPECTED, 0), "GENE1_T1": 2}


def test_cram_needs_and_uses_reference(tmp_path, toy_bed):
    fasta = write_fasta(tmp_path / "ref.fa")
    cram = write_bam(tmp_path / "S1.cram", toy_reads(), reference=fasta)
    targets = read_bed(toy_bed)
    with pytest.raises(InputError, match="reference genome"):
        count_alignments([cram], targets)
    run, _ = count_alignments([cram], targets, reference=fasta)
    assert _counts(run) == EXPECTED


def test_sample_names_from_read_groups(tmp_path, toy_bed):
    path = write_bam(tmp_path / "file_name.bam", toy_reads(), sample="TUMOUR_42")
    targets = read_bed(toy_bed)
    run, _ = count_alignments([path], targets, CountConfig(sample_names="rg"))
    assert run.samples == ["TUMOUR_42"]
    unnamed = write_bam(tmp_path / "unnamed.bam", toy_reads(), sample=None)
    with pytest.raises(InputError, match="SM"):
        count_alignments([unnamed], targets, CountConfig(sample_names="rg"))


def test_files_are_checked_before_counting(tmp_path, toy_bed):
    targets = read_bed(toy_bed)
    unindexed = write_bam(tmp_path / "noindex.bam", toy_reads(), index=False)
    with pytest.raises(InputError, match="samtools index"):
        count_alignments([unindexed], targets)
    other = write_bam(
        tmp_path / "nochr.bam", [make_read("r", 0, 10)], contigs=(("1", 10_000), ("2", 10_000))
    )
    with pytest.raises(InputError, match="'chr' prefix"):
        count_alignments([other], targets)


def test_duplicate_sample_names_are_rejected(tmp_path, toy_bed):
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    files = [write_bam(tmp_path / d / "S1.bam", toy_reads()) for d in ("a", "b")]
    with pytest.raises(InputError, match="sample name S1"):
        count_alignments(files, read_bed(toy_bed))


def test_find_alignment_files(tmp_path):
    write_bam(tmp_path / "b.bam", toy_reads())
    write_bam(tmp_path / "a.bam", toy_reads())
    (tmp_path / "notes.txt").write_text("x")
    found = find_alignment_files([tmp_path, tmp_path / "a.bam"])
    assert [path.name for path in found] == ["a.bam", "b.bam"]
    with pytest.raises(InputError, match="not a .bam"):
        find_alignment_files([tmp_path / "notes.txt"])
    with pytest.raises(InputError, match="no such file"):
        find_alignment_files([tmp_path / "missing.bam"])


def test_marked_amplicon_duplicates_trigger_a_warning(tmp_path, caplog):
    reads = [make_read(f"r{i}", 0, 100, flag=0x400 if i else 0) for i in range(10)]
    path = write_bam(tmp_path / "amplicons.bam", reads)
    targets = make_targets(["chr1"], [100], [150])
    with caplog.at_level(logging.WARNING):
        run, _ = count_alignments([path], targets)
    assert run.counts.iloc[0, 0] == 1
    assert "--include-duplicates" in caplog.text
