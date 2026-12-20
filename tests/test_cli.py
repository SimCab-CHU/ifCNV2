from __future__ import annotations

import json
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
from bamfactory import write_fasta

from ifcnv import __version__
from ifcnv.call import ARM_TEST_COLUMNS, CALL_COLUMNS, GENE_COLUMNS, SAMPLE_COLUMNS, TEST_COLUMNS
from ifcnv.cli import main
from ifcnv.counts import RunCounts, write_counts
from ifcnv.lod import LOD_COLUMNS, SUMMARY_COLUMNS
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


def toy_matrix(tmp_path, toy_bed):
    rng = np.random.default_rng(0)
    targets = read_bed(toy_bed)
    counts = pd.DataFrame(
        rng.poisson(200, (len(targets), 6)), columns=[f"S{i}" for i in range(5)] + ["NTC"]
    )
    matrix = tmp_path / "counts.tsv"
    write_counts(RunCounts(targets, counts), matrix)
    return matrix


def test_call_command(tmp_path, toy_bed):
    matrix = toy_matrix(tmp_path, toy_bed)
    fasta = write_fasta(tmp_path / "ref.fa")
    output = tmp_path / "out"
    arguments = ["call", "-c", str(matrix), "-o", str(output), "--fasta", str(fasta), "-q"]
    status = main([*arguments, "--profile", "germline", "--exclude-samples", "^NTC"])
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
    assert segments.columns.tolist() == [*SEGMENT_COLUMNS, *TEST_COLUMNS]
    assert segments.groupby("sample")["targets"].sum().to_dict() == dict.fromkeys(pon.index, 5)
    assert set(segments["chrom"]) == {"chr1", "chr2"}
    pairs = pd.read_csv(output / "correlation.tsv", sep="\t")
    assert pairs["first"].tolist() == ["GENE1_T1", "GENE2_T2", "GENE2_T3"]
    assert pairs["rho"].between(0, 1).all()
    assert pon["breakpoints"].ge(0).all()
    assert "residual_autocorrelation" in pon.columns
    assert record["parameters"]["segment"]["alpha"] == pytest.approx(0.05 / 3)
    assert record["results"]["breakpoint_penalty"] >= 0
    assert record["results"]["neighbour_correlation"][0]["distance"] == "all"
    offsets = pd.read_csv(output / "offsets.tsv", sep="\t")
    assert offsets.columns.tolist() == list(BLOCK_COLUMNS)
    # One block per gene.
    assert offsets["first_target"].tolist() == ["GENE1_T1", "GENE2_T2", "GENE3_T4", "GENE4_T5"]
    assert offsets["gene"].tolist() == ["GENE1", "GENE2", "GENE3", "GENE4"]
    assert offsets["targets"].sum() == 5
    assert record["results"]["offset_factor_outside_pon"] >= 1
    assert 0 <= record["results"]["pon_members_with_breakpoints"] <= pon["in_pon"].sum()
    calls = pd.read_csv(output / "calls.tsv", sep="\t")
    assert calls.columns.tolist() == list(CALL_COLUMNS)
    assert record["results"]["calls"] == len(calls)
    called = pd.read_csv(output / "samples.tsv", sep="\t", index_col="sample")
    assert called.columns.tolist() == [*SAMPLE_COLUMNS, *SUMMARY_COLUMNS]
    assert called.index.tolist() == pon.index.tolist()
    assert called["purity"].isna().all()
    lod = pd.read_csv(output / "lod.tsv", sep="\t")
    assert lod.columns.tolist() == list(LOD_COLUMNS)
    assert set(lod["sample"]) == set(pon.index)
    assert lod[["power_del", "power_dup"]].stack().between(0, 1).all()
    assert record["parameters"]["call"]["lod_level"] == 0.95
    assert record["results"]["lod_exons"] == lod["first_target"].nunique()
    assert called["lod_units"].tolist() == lod.groupby("sample").size()[pon.index].tolist()
    genes = pd.read_csv(output / "genes.tsv", sep="\t")
    assert genes.columns.tolist() == list(GENE_COLUMNS)
    vcfs = sorted(path.name for path in (output / "vcf").iterdir())
    assert vcfs == [f"S{i}.vcf" for i in range(5)]
    text = (output / "vcf" / "S0.vcf").read_text()
    assert text.startswith("##fileformat=VCFv4.4\n")
    assert f"##reference=file://{fasta.resolve()}" in text
    assert "##contig=<ID=chr1,length=" in text
    assert record["parameters"]["call"]["profile"] == "germline"
    assert record["parameters"]["call"]["alpha"] == 0.05
    assert record["parameters"]["call"]["genome"] is None
    assert record["results"]["alpha_parts"] == 3
    assert record["results"]["arms_covered"] == []
    assert not (output / "arms.tsv").exists()  # no genome build

    page = (output / "report.html").read_text(encoding="utf-8")
    data = embedded_data(page)
    assert data["meta"]["run"] == "out"
    assert data["meta"]["profile"] == "germline"
    assert data["samples"]["name"] == pon.index.tolist()
    assert data["samples"]["in_pon"] == pon["in_pon"].tolist()
    assert data["targets"]["name"] == ratio["name"].tolist()
    assert len(data["ratio"]) == 5
    assert all(len(column) == 5 for column in data["ratio"])
    assert len(data["calls"]["sample"]) == len(calls)
    assert len(data["segments"]["sample"]) == len(segments)
    assert len(data["lod"]["sample"]) == len(lod)
    assert data["qc"]["samples"]["name"] == samples.index.tolist()
    assert data["record"]["argv"] == record["argv"]


def embedded_data(page: str) -> dict:
    start = page.index('<script type="application/json" id="ifcnv-data">')
    start = page.index(">", start) + 1
    return json.loads(page[start : page.index("</script>", start)])


def test_call_somatic_profile(tmp_path, toy_bed):
    matrix = toy_matrix(tmp_path, toy_bed)
    purity = tmp_path / "purity.tsv"
    purity.write_text("sample\tpurity\nS0\t0.5\n")
    output = tmp_path / "out"
    arguments = ["call", "-c", str(matrix), "-o", str(output), "-q", "--profile", "somatic"]
    options = ["--purity", str(purity), "--no-vcf", "--exclude-samples", "^NTC", "--alpha", "0.01"]
    status = main([*arguments, *options, "--no-report"])
    assert status == 0
    assert not (output / "report.html").exists()
    assert not (output / "lod.tsv").exists()  # germline profile only
    called = pd.read_csv(output / "samples.tsv", sep="\t", index_col="sample")
    assert called.columns.tolist() == list(SAMPLE_COLUMNS)
    assert called.loc["S0", "purity"] == 0.5
    assert np.isnan(called.loc["S1", "purity"])
    assert not (output / "vcf").exists()
    record = json.loads((output / "provenance_call.json").read_text())
    assert record["parameters"]["call"]["profile"] == "somatic"
    assert record["parameters"]["segment"]["simulations"] == 1500
    assert record["inputs"]["purity"]["sha256"]


def test_call_with_a_genome_build(tmp_path, toy_bed):
    matrix = toy_matrix(tmp_path, toy_bed)
    output = tmp_path / "out"
    options = ["--profile", "somatic", "--exclude-samples", "^NTC", "--no-vcf", "--no-report"]
    status = main(
        ["call", "-c", str(matrix), "-o", str(output), "-q", *options, "--genome", "GRCh38"]
    )
    assert status == 0
    record = json.loads((output / "provenance_call.json").read_text())
    assert record["parameters"]["call"]["genome"] == "hg38"
    # The five targets span no arm: alpha keeps three parts.
    assert record["results"]["arms_covered"] == []
    assert record["results"]["alpha_parts"] == 3
    assert record["parameters"]["segment"]["alpha"] == pytest.approx(0.05 / 3)
    arms = pd.read_csv(output / "arms.tsv", sep="\t")
    assert arms.columns.tolist() == list(ARM_TEST_COLUMNS)
    assert arms.empty
    calls = pd.read_csv(output / "calls.tsv", sep="\t")
    assert calls.columns.tolist() == list(CALL_COLUMNS)


def test_call_without_limits_of_detection(tmp_path, toy_bed):
    matrix = toy_matrix(tmp_path, toy_bed)
    output = tmp_path / "out"
    options = ["--profile", "germline", "--exclude-samples", "^NTC", "--no-lod", "--no-report"]
    assert main(["call", "-c", str(matrix), "-o", str(output), "-q", *options]) == 0
    assert not (output / "lod.tsv").exists()
    called = pd.read_csv(output / "samples.tsv", sep="\t", index_col="sample")
    assert called.columns.tolist() == list(SAMPLE_COLUMNS)
    record = json.loads((output / "provenance_call.json").read_text())
    assert "lod_exons" not in record["results"]


def test_call_options_are_checked(tmp_path, toy_bed, capsys):
    matrix = toy_matrix(tmp_path, toy_bed)
    arguments = ["call", "-c", str(matrix), "-o", str(tmp_path / "out"), "-q"]
    with pytest.raises(SystemExit):
        main(arguments)  # --profile is required
    assert "--profile" in capsys.readouterr().err
    with pytest.raises(SystemExit):
        main([*arguments, "--profile", "somatic", "--thresholds=-1,0,1"])
    assert "expected 4 numbers" in capsys.readouterr().err
    purity = tmp_path / "purity.tsv"
    purity.write_text("sample\tpurity\nS0\t0.5\n")
    status = main([*arguments, "--profile", "germline", "--purity", str(purity)])
    assert status == 1
    assert "somatic profile only" in capsys.readouterr().err
    status = main([*arguments, "--profile", "germline", "--alpha", "0.01", "--simulations", "900"])
    assert status == 1
    assert "use at least 1500" in capsys.readouterr().err
    # With a genome build, the arms may take a fourth part of alpha.
    options = ["--profile", "germline", "--alpha", "0.01", "--simulations", "1500"]
    status = main([*arguments, *options, "--genome", "hg19"])
    assert status == 1
    assert "use at least 2000" in capsys.readouterr().err
    with pytest.raises(SystemExit):
        main([*arguments, "--profile", "germline", "--genome", "hg42"])
    assert "unknown genome 'hg42'" in capsys.readouterr().err
