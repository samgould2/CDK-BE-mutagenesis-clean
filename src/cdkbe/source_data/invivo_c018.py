"""Figure 4n and supplementary 13h: the C018 paired-flank xenograft endpoint.

    4n     tumour volume fold change, Day 7 / Day 1, all three variants
    S13h   % Ki67+ cells, the same mice

Both are drawn by `cdkbe.c018_panel`, which holds the layout and the tests and
explains why they are not the ones `cdkbe.invivo_panel` applies to 2m and 2n.

This module is the source-data face of that one: `source()` returns the per
tumour measurements and the comparison table, which together are everything a
reader needs to redraw either panel.

**This experiment superseded four panels.** The CDK6 arm alone used to be
figure 4n (volume) and 4o (Ki67), drawn from
`data/processed/invivo/C018_CDK6_per_tumor_annotated.csv` by
`cdkbe.source_data.invivo`; the CDK2 and CDK4 arms were published as artwork at
supplementary 13h and 13i, and a CDK6 Ki67 micrograph at 13j. The ABE endpoint
table arriving is what let all three arms be drawn from numbers at once. The
superseded drawers are kept in `invivo.py` under their own names -- see
`docs/DISCREPANCIES.md` items 38 and 39.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from .. import c018_panel

#: panel -> the file stem `scripts/render_figures.py` writes
_STEM = {"4n": "C018_boxplot_volume_foldchange_combined",
         "S13h": "C018_boxplot_Ki67_combined"}


def tumors() -> pd.DataFrame:
    """Every tumour in the experiment, one row each."""
    return c018_panel.tumors()


#: the columns that identify a tumour, on both panels' sheets
_IDENTITY = ["MouseID", "Editor", "Mouse", "Genotype", "Arm_label", "Type",
             "Type_label", "Treatment"]

#: the measurements each panel's sheet carries: the value it plots, and the
#: numbers that value was computed from -- the two volumes behind the fold
#: change, the two cell counts behind the percentage
_MEASUREMENTS = {"4n": ["d1_volume", "d7_volume", "d7_foldchange"],
                 "S13h": ["Viable cells", "Ki67+ cells", "Ki67- cells", "Ki67 %"]}


def source(panel: str) -> dict:
    """-> the frames a reader needs to redraw this panel, keyed by sheet name."""
    measure = c018_panel.PANEL_MEASURE[panel]
    return {"per_tumor": tumors()[_IDENTITY + _MEASUREMENTS[panel]],
            "comparisons": c018_panel.comparisons(measure)}


def _draw(panel: str, outdir=None):
    measure = c018_panel.PANEL_MEASURE[panel]
    outfile = (Path(outdir) / f"{_STEM[panel]}.pdf") if outdir else None
    fig, stats = c018_panel.combined_panel(measure, outfile=outfile)
    return fig, stats


def panel_4n(outdir=None):
    """C018 xenograft tumour volume fold change, Day 7 / Day 1, three variants."""
    return _draw("4n", outdir)


def panel_S13h(outdir=None):
    """C018 xenograft Ki67 positivity, three variants."""
    return _draw("S13h", outdir)


MAIN_PANELS = {"4n": lambda: source("4n")}
MAIN_FIGURES = {"4n": panel_4n}
PANELS = {"S13h": lambda: source("S13h")}
FIGURES = {"S13h": panel_S13h}

#: `scripts/render_figures.py` reads this to name the file a panel produces
PARTS = {k: [v] for k, v in _STEM.items()}
