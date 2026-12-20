"""Build the targets of the simulated 30-gene tumour panel (hg38), with their GC content.

One target per coding exon of a reference transcript, padded by 20 bp on each side, as
capture panels pad coding exons. The reference transcript is the RefSeq transcript that
clinical reports usually name (MANE Select where it exists); the ARF first exon of CDKN2A
(exon 1b, NM_058195) is added so that a deletion of the whole gene covers both of its
products. Exons are numbered along the transcript, from its 5' end.

Inputs, both public: the UCSC RefSeq table of hg38 (refFlat.txt.gz) and the hg38 genome,
both as copied by Illumina iGenomes. Only the bases of the targets are read from the
genome, by HTTP range requests (curl); the output keeps their GC fraction, not the bases.

Usage:
    python make_tumour_panel.py refFlat.txt.gz tumour_panel_hg38.tsv
"""

from __future__ import annotations

import gzip
import subprocess
import sys

import pandas as pd

GENOME = (
    "https://ngi-igenomes.s3.amazonaws.com/igenomes/Homo_sapiens/UCSC/hg38/"
    "Sequence/WholeGenomeFasta/genome.fa"
)
PAD = 20
TRANSCRIPTS = {
    "NRAS": "NM_002524",
    "ALK": "NM_004304",
    "IDH1": "NM_005896",
    "CTNNB1": "NM_001904",
    "PIK3CA": "NM_006218",
    "FGFR3": "NM_000142",
    "KIT": "NM_000222",
    "PDGFRA": "NM_006206",
    "BRAF": "NM_004333",
    "EGFR": "NM_005228",
    "MET": "NM_000245",
    "FGFR1": "NM_023110",
    "MYC": "NM_002467",
    "CDKN2A": "NM_000077",
    "CDKN2B": "NM_004936",
    "MTAP": "NM_002451",
    "FGFR2": "NM_000141",
    "PTEN": "NM_000314",
    "CCND1": "NM_053056",
    "CDK4": "NM_000075",
    "KRAS": "NM_004985",
    "MDM2": "NM_002392",
    "BRCA2": "NM_000059",
    "RB1": "NM_000321",
    "BRCA1": "NM_007294",
    "ERBB2": "NM_004448",
    "TP53": "NM_000546",
    "SMAD4": "NM_005359",
    "LDLR": "NM_000527",
    "STK11": "NM_000455",
}
EXTRA = {"CDKN2A": ("NM_058195", "E1b")}  # ARF exon 1b
COLUMNS = [
    "gene",
    "tx",
    "chrom",
    "strand",
    "tx_start",
    "tx_end",
    "cds_start",
    "cds_end",
    "n_exons",
    "starts",
    "ends",
]


def coding_exons(row) -> list[tuple[int, int, int]]:
    """(number, start, end) of the coding part of each exon, numbered from the 5' end."""
    starts = [int(x) for x in row.starts.rstrip(",").split(",")]
    ends = [int(x) for x in row.ends.rstrip(",").split(",")]
    order = range(len(starts)) if row.strand == "+" else range(len(starts) - 1, -1, -1)
    numbered = {i: n for n, i in enumerate(order, start=1)}
    result = []
    for i, (s, e) in enumerate(zip(starts, ends, strict=True)):
        s2, e2 = max(s, row.cds_start), min(e, row.cds_end)
        if e2 > s2:
            result.append((numbered[i], s2, e2))
    return result


def fai() -> pd.DataFrame:
    text = subprocess.run(
        ["curl", "-sf", GENOME + ".fai"], check=True, capture_output=True, text=True
    ).stdout
    rows = [line.split("\t") for line in text.splitlines()]
    table = pd.DataFrame(rows, columns=["chrom", "length", "offset", "bases", "width"])
    return table.set_index("chrom").astype(int)


def fetch(index: pd.DataFrame, chrom: str, start: int, end: int) -> str:
    """Bases [start, end) of a chromosome, read with one HTTP range request."""
    length, offset, bases, width = index.loc[chrom, ["length", "offset", "bases", "width"]]
    assert 0 <= start < end <= length

    def byte(position: int) -> int:
        return int(offset + (position // bases) * width + position % bases)

    raw = subprocess.run(
        ["curl", "-sf", "--range", f"{byte(start)}-{byte(end - 1)}", GENOME],
        check=True,
        capture_output=True,
        text=True,
    ).stdout
    sequence = raw.replace("\n", "")
    assert len(sequence) == end - start, (chrom, start, end, len(sequence))
    return sequence.upper()


def main(
    ref_flat: str,
    output: str,
    transcripts: dict[str, str] = TRANSCRIPTS,
    extra: dict[str, tuple[str, str]] = EXTRA,
    title: str = "the simulated tumour panel",
    script: str = "make_tumour_panel.py",
) -> None:
    with gzip.open(ref_flat, "rt") as handle:
        table = pd.read_csv(handle, sep="\t", header=None, names=COLUMNS)
    table = table[table["chrom"].str.fullmatch(r"chr[0-9XY]+")]
    rows = []
    for gene, accession in transcripts.items():
        wanted = [(accession, None)] + ([extra[gene]] if gene in extra else [])
        for tx, label in wanted:
            found = table[(table["gene"] == gene) & (table["tx"] == tx)]
            if len(found) != 1:
                sys.exit(f"{gene}: {tx} found {len(found)} times")
            row = next(found.itertuples())
            exons = coding_exons(row)
            if label is not None:  # only the first exon of the extra transcript
                exons = [(1, s, e) for n, s, e in exons if n == 1]
            for number, s, e in exons:
                rows.append(
                    {
                        "chrom": row.chrom,
                        "start": s - PAD,
                        "end": e + PAD,
                        "gene": gene,
                        "exon": label or f"E{number}",
                        "transcript": tx,
                        "strand": row.strand,
                    }
                )
    targets = pd.DataFrame(rows)
    targets["name"] = targets["gene"] + "_" + targets["exon"]
    index = fai()
    gc = []
    for gene, group in targets.groupby("gene", sort=False):
        chrom = group["chrom"].iloc[0]
        lo, hi = int(group["start"].min()), int(group["end"].max())
        span = fetch(index, chrom, lo, hi)
        for s, e in zip(group["start"], group["end"], strict=True):
            bases = span[s - lo : e - lo]
            strong = bases.count("G") + bases.count("C")
            weak = bases.count("A") + bases.count("T")
            gc.append((gene, s, strong / (strong + weak)))
        print(f"{gene}: {len(group)} targets", file=sys.stderr)
    gc_table = pd.DataFrame(gc, columns=["gene", "start", "gc"])
    targets = targets.merge(gc_table, on=["gene", "start"], validate="one_to_one")
    key = targets["chrom"].str[3:].map(lambda c: int(c) if c.isdigit() else 100)
    targets = targets.assign(key=key).sort_values(["key", "start"]).drop(columns="key")
    columns = ["chrom", "start", "end", "name", "gene", "exon", "transcript", "strand", "gc"]
    with open(output, "w") as handle:
        handle.write(
            f"# Targets of {title} (hg38): coding exons of the reference RefSeq transcripts, "
            f"+/- 20 bp. Made by {script} from the UCSC refFlat table and the hg38 genome "
            "(Illumina iGenomes).\n"
        )
        targets[columns].to_csv(handle, sep="\t", index=False, float_format="%.4f")


if __name__ == "__main__":
    main(*sys.argv[1:])
