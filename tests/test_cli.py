from __future__ import annotations

import json
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
from bamfactory import write_fasta

from ifcnv import __version__
from ifcnv.cli import main
from ifcnv.counts import RunCounts, write_counts
from ifcnv.segment import BLOCK_COLUMNS, SEGMENT_COLUMNS
from ifcnv.targets import read_bed


def test_version(capsys):
    with pytest.raises(SystemExit) as exc:
        main(["--version"])
    assert exc.value.code == 0
    assert __version__ in capsys.readouterr().out


def test_module_entry_point():
    result = subprocess.run(
        [sys.executable, "-m", "ifcnv", "--version"],
        capture_output=True,
        text=True,
        check=True,
    )
    assert __version__ in result.stdout


def test_command_is_required(capsys):
    with pytest.raises(SystemExit) as exc:
        main([])
    assert exc.value.code == 2
    assert "COMMAND" in capsys.readouterr().err


def test_count_command(tmp_path, toy_bed, toy_bam):
    output = tmp_path / "out"
    status = main(["count", "-i", str(toy_bam.parent), "-b", str(toy_bed), "-o", str(output), "-q"])
    assert status == 0
    counts = pd.read_csv(output / "counts.tsv", sep="\t")
    assert counts.columns.tolist() == ["chrom", "start", "end", "name", "S1"]
    assert counts["S1"].tolist() == [2, 2, 2, 1, 1]
    statistics = pd.read_csv(output / "count_stats.tsv", sep="\t", index_col="sample")
    assert statistics.loc["S1", "fragments"] == 6
    record = json.loads((output / "provenance_count.json").read_text())
    assert record["parameters"]["count"]["min_mapq"] == 20
    assert record["argv"][0] == "count"


def test_input_errors_are_reported_without_traceback(tmp_path, toy_bam, capsys):
    status = main(
        ["count", "-i", str(toy_bam), "-b", str(tmp_path / "missing.bed"), "-o", str(tmp_path)]
    )
    assert status == 1
    error = capsys.readouterr().err
    assert "cannot read" in error
    assert "Traceback" not in error


def test_call_command(tmp_path, toy_bed):
    rng = np.random.default_rng(0)
    targets = read_bed(toy_bed)
    counts = pd.DataFrame(
        rng.poisson(200, (len(targets), 6)), columns=[f"S{i}" for i in range(5)] + ["NTC"]
    )
    matrix = tmp_path / "counts.tsv"
    write_counts(RunCounts(targets, counts), matrix)
    fasta = write_fasta(tmp_path / "ref.fa")
    output = tmp_path / "out"
    arguments = ["call", "-c", str(matrix), "-o", str(output), "--fasta", str(fasta), "-q"]
    status = main([*arguments, "--exclude-samples", "^NTC"])
    assert status == 0

    samples = pd.read_csv(output / "qc_samples.tsv", sep="\t", index_col="sample")
    assert samples.loc["NTC", "status"] == "excluded_by_name"
    assert np.isnan(samples.loc["NTC", "size_factor"])
    assert samples.loc["S0", "size_factor"] > 0
    qc_targets = pd.read_csv(output / "qc_targets.tsv", sep="\t")
    assert qc_targets["gc"].between(0, 1).all()
    depth = pd.read_csv(output / "log2_depth.tsv", sep="\t")
    assert depth.columns.tolist() == ["chrom", "start", "end", "name", "S0", "S1", "S2", "S3", "S4"]
    pon = pd.read_csv(output / "pon.tsv", sep="\t", index_col="sample")
    assert pon.index.tolist() == ["S0", "S1", "S2", "S3", "S4"]
    assert pon["in_pon"].sum() >= 3
    assert pon["anomaly_score"].between(0, 1).all()
    ratio = pd.read_csv(output / "log2_ratio.tsv", sep="\t")
    assert ratio.columns.tolist() == depth.columns.tolist()
    assert ratio[["S0", "S1", "S2", "S3", "S4"]].notna().all().all()
    record = json.loads((output / "provenance_call.json").read_text())
    assert record["parameters"]["qc"]["exclude_samples"] == "^NTC"
    assert record["parameters"]["pon"] == {
        "seed": 0,
        "threshold": 0.5,
        "n_trees": 500,
        "clip_quantile": 0.75,
        "max_iterations": 3,
        "max_segment_length": 50,
    }
    assert record["parameters"]["noise"]["trim"] == 5.0
    assert record["results"]["pon_members"] == pon["in_pon"].sum()
    assert record["results"]["noise_prior_df"] == 0  # 5 targets: too few to moderate
    assert "scikit-learn" in record["dependencies"]
    assert pon["noise_factor"].gt(0).all()
    noise = pd.read_csv(output / "noise_targets.tsv", sep="\t")
    assert noise.columns.tolist()[:5] == ["chrom", "start", "end", "name", "group"]
    assert len(noise) == 5
    assert noise["sd"].gt(0).all()
    z = pd.read_csv(output / "z_score.tsv", sep="\t")
    assert z.columns.tolist() == depth.columns.tolist()
    assert np.isfinite(z[["S0", "S1", "S2", "S3", "S4"]].to_numpy()).all()
    segments = pd.read_csv(output / "segments.tsv", sep="\t")
    assert segments.columns.tolist() == list(SEGMENT_COLUMNS)
    assert segments.groupby("sample")["targets"].sum().to_dict() == dict.fromkeys(pon.index, 5)
    assert set(segments["chrom"]) == {"chr1", "chr2"}
    pairs = pd.read_csv(output / "correlation.tsv", sep="\t")
    assert pairs["first"].tolist() == ["GENE1_T1", "GENE2_T2", "GENE2_T3"]
    assert pairs["rho"].between(0, 1).all()
    assert pon["breakpoints"].ge(0).all()
    assert "residual_autocorrelation" in pon.columns
    assert record["parameters"]["segment"]["alpha"] == 0.05
    assert record["results"]["breakpoint_penalty"] >= 0
    assert record["results"]["neighbour_correlation"][0]["distance"] == "all"
    offsets = pd.read_csv(output / "offsets.tsv", sep="\t")
    assert offsets.columns.tolist() == list(BLOCK_COLUMNS)
    assert offsets["first_target"].tolist() == ["GENE1_T1", "GENE4_T5"]
    assert offsets["targets"].sum() == 5
    assert record["results"]["offset_factor_outside_pon"] >= 1
    assert 0 <= record["results"]["pon_members_with_breakpoints"] <= pon["in_pon"].sum()
