from __future__ import annotations

import gzip

import numpy as np
import pytest

from ifcnv.config import TargetConfig
from ifcnv.errors import InputError
from ifcnv.targets import (
    annotate_gc,
    chrom_sort_key,
    is_mitochondrial,
    is_sex_chromosome,
    is_x_chromosome,
    make_targets,
    read_bed,
    region_of,
)


def test_chromosomes_sort_naturally():
    names = ["chrUn_gl000220", "chrM", "chrY", "chr10", "chrX", "chr2", "chr1", "chr1_random"]
    assert sorted(names, key=chrom_sort_key) == [
        "chr1",
        "chr2",
        "chr10",
        "chrX",
        "chrY",
        "chrM",
        "chr1_random",
        "chrUn_gl000220",
    ]
    assert sorted(["MT", "X", "2", "11"], key=chrom_sort_key) == ["2", "11", "X", "MT"]


def test_chromosome_kinds():
    assert is_sex_chromosome("chrX")
    assert is_sex_chromosome("Y")
    assert not is_sex_chromosome("chr1")
    assert is_x_chromosome("chrX")
    assert is_x_chromosome("x")
    assert not is_x_chromosome("chrY")
    assert not is_x_chromosome("chrX_random")
    assert is_mitochondrial("chrM")
    assert is_mitochondrial("MT")
    assert not is_mitochondrial("chr1")


def test_read_bed_skips_headers_and_sorts(tmp_path):
    path = tmp_path / "panel.bed"
    path.write_text(
        "browser position chr1:1-1000\n"
        "track name=panel\n"
        "# comment\n"
        "chr10\t50\t150\tGENEB_E1\n"
        "chr2\t500\t600\tGENEA_E2\t0\t+\n"
        "chr2\t100\t200\tGENEA_E1\n"
        "\n"
    )
    targets = read_bed(path)
    assert targets["name"].tolist() == ["GENEA_E1", "GENEA_E2", "GENEB_E1"]
    assert targets["chrom"].tolist() == ["chr2", "chr2", "chr10"]
    assert targets["region"].tolist() == ["GENEA", "GENEA", "GENEB"]
    assert targets["length"].tolist() == [100, 100, 100]
    assert targets.index.tolist() == [0, 1, 2]


def test_read_bed_skips_a_column_header(tmp_path):
    path = tmp_path / "panel.bed"
    path.write_text("chrom\tstart\tend\tname\nchr1\t0\t10\tA\n")
    assert read_bed(path)["name"].tolist() == ["A"]


def test_read_bed_without_names(tmp_path):
    path = tmp_path / "panel.bed"
    path.write_text("chr1\t99\t200\nchr1\t300\t400\t.\n")
    targets = read_bed(path)
    assert targets["name"].tolist() == ["chr1:100-200", "chr1:301-400"]
    # No name, no gene.
    assert targets["region"].tolist() == ["", ""]


def test_read_gzipped_bed(tmp_path):
    path = tmp_path / "panel.bed.gz"
    with gzip.open(path, "wt") as handle:
        handle.write("chr1\t0\t10\tA_1\n")
    assert read_bed(path)["region"].tolist() == ["A"]


def test_regions_are_exact_fields():
    """MYC is not MYCN, and exon E2 is not E21 (prefix matching in ifCNV 0.2)."""
    targets = make_targets(
        ["chr8", "chr2", "chr13", "chr13"],
        [100, 100, 100, 300],
        [200, 200, 200, 400],
        ["MYC_E1", "MYCN_E1", "13q13-BRCA2-E2_a", "13q13-BRCA2-E21_a"],
    )
    assert sorted(targets["region"]) == ["13q13-BRCA2-E2", "13q13-BRCA2-E21", "MYC", "MYCN"]
    config = TargetConfig(region_sep="-", region_field=1)
    assert region_of("13q13-BRCA2-E21_a", config) == "BRCA2"
    assert region_of("NOSEPARATOR", config) == "NOSEPARATOR"


def test_duplicated_names_are_allowed():
    targets = make_targets(["chr1", "chr1"], [0, 100], [50, 150], ["BRCA1", "BRCA1"])
    assert targets["region"].tolist() == ["BRCA1", "BRCA1"]


@pytest.mark.parametrize(
    ("start", "end"),
    [(-1, 10), (10, 10), (20, 10)],
)
def test_invalid_intervals_are_rejected(start, end):
    with pytest.raises(InputError, match="invalid interval"):
        make_targets(["chr1"], [start], [end])


def test_duplicated_intervals_are_rejected():
    with pytest.raises(InputError, match="listed twice"):
        make_targets(["chr1", "chr1"], [0, 0], [10, 10], ["A", "B"])


def test_bed_errors_name_the_line(tmp_path):
    path = tmp_path / "bad.bed"
    path.write_text("chr1\t0\t10\nchr1 20 30\n")
    with pytest.raises(InputError, match="line 2"):
        read_bed(path)
    path.write_text("chr1\t0\t10\nchr1\tx\t30\n")
    with pytest.raises(InputError, match="line 2: start and end"):
        read_bed(path)
    with pytest.raises(InputError, match="cannot read"):
        read_bed(tmp_path / "missing.bed")


def test_annotate_gc(tmp_path):
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">chr1\nGGGGCCCCAAAATTTTNNNN\n")
    targets = make_targets(["chr1", "chr1", "chr1"], [0, 8, 16], [8, 16, 20])
    annotated = annotate_gc(targets, fasta)
    assert annotated["gc"].iloc[0] == 1.0
    assert annotated["gc"].iloc[1] == 0.0
    assert np.isnan(annotated["gc"].iloc[2])
    assert "gc" not in targets.columns


def test_annotate_gc_checks_contigs_and_lengths(tmp_path):
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">1\nACGT\n")
    with pytest.raises(InputError, match="'chr' prefix"):
        annotate_gc(make_targets(["chr1"], [0], [4]), fasta)
    with pytest.raises(InputError, match="genome build"):
        annotate_gc(make_targets(["1"], [0], [10]), fasta)
