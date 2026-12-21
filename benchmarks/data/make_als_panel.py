"""Build the targets of the simulated ALS panel (hg38), with their GC content.

Same method and inputs as ``make_tumour_panel.py``: one target per coding exon of a
reference RefSeq transcript (MANE Select where it exists), padded by 20 bp on each side.

The 31 genes: the 27 genes that at least 6 of the 14 clinical ALS panels compared by
Dilliott et al. (2023) include, and four that fewer of these panels include despite strong
evidence: NEK1 and ANXA11 (which Dilliott et al. name as such), KIF5A, and C9orf72, whose
repeat expansion is tested by other means but whose coding exons are captured. As on these
panels, UBQLN2 is the only gene of the X chromosome.

Usage:
    python make_als_panel.py refFlat.txt.gz als_panel_hg38.tsv
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import make_tumour_panel  # noqa: E402

TRANSCRIPTS = {
    # in 14 panels of 14
    "ANG": "NM_001145",
    "SOD1": "NM_000454",
    "TARDBP": "NM_007375",
    "VAPB": "NM_004738",
    # 13
    "FUS": "NM_004960",
    "OPTN": "NM_001008212",
    "SETX": "NM_015046",
    "UBQLN2": "NM_013444",
    "VCP": "NM_007126",
    # 12
    "ALS2": "NM_020919",
    "CHMP2B": "NM_014043",
    # 11
    "FIG4": "NM_014845",
    "PFN1": "NM_005022",
    "SQSTM1": "NM_003900",
    # 10
    "DCTN1": "NM_004082",
    # 9
    "CHCHD10": "NM_213720",
    "HNRNPA1": "NM_031157",
    "SIGMAR1": "NM_005866",
    "SPG11": "NM_025137",
    "TBK1": "NM_013254",
    # 8
    "ERBB4": "NM_005235",
    "MATR3": "NM_199189",
    "TUBA4A": "NM_006000",
    # 7
    "HNRNPA2B1": "NM_031243",
    "NEFH": "NM_021076",
    # 6
    "GRN": "NM_002087",
    "TAF15": "NM_139215",
    # fewer panels, strong evidence
    "KIF5A": "NM_004984",
    "NEK1": "NM_001199397",
    "ANXA11": "NM_145869",
    "C9orf72": "NM_018325",
}

if __name__ == "__main__":
    make_tumour_panel.main(
        *sys.argv[1:3],
        transcripts=TRANSCRIPTS,
        extra={},
        title="the simulated ALS panel",
        script="make_als_panel.py",
    )
