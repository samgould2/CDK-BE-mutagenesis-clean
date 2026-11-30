"""Source-data panels must match the tables verified against the published figures.

The reference workbooks in the original repository were checked panel by panel
against numbers printed in the figures themselves -- every p-value on 2m, 2n,
4o and 4p, all 22 DEG counts on 3f, all 8 bar labels on 3g, all 18 counts on
4b. This test asserts the port into `cdkbe.source_data` did not change them.

The workbooks are committed under tests/reference/source_data so this runs
anywhere the repository is checked out.
"""
from pathlib import Path

import pandas as pd
import pytest

from cdkbe.source_data import PANELS

REFERENCE = Path(__file__).resolve().parent / "reference" / "source_data"

#: panel -> sheet name in the reference workbook.
SHEETS = {
    "2a": "2a", "2h": "2h", "2m": "2m", "2n": "2n",
    "3a": "3a", "3b": "3b", "3f": "3f", "3h": "3h",
    "4a": "4a", "4b": "4b",
}

#: The CDK6-only xenograft tables, which the manuscript published as 4n and 4o
#: until the C018 ABE arm arrived and all three variants became one panel
#: (`cdkbe.source_data.invivo_c018`). They are no longer manuscript panels, so
#: they are not in `PANELS` -- but the numbers behind them did not change, and
#: a shipped reference workbook checks them, so they are still pinned here.
#:
#: The sheet names are two relabellings old: that workbook predates the
#: November move of figure 4's tail, so the volume and Ki67 tables are sheets
#: "4o" and "4p". See `docs/DISCREPANCIES.md` items 28, 38 and 39.
SUPERSEDED_SHEETS = {"cdk6_tumor_volume": "4o", "cdk6_ki67": "4p"}

pytestmark = pytest.mark.skipif(not REFERENCE.is_dir(),
                                reason="original tree not present")


def _assert_matches(label, ref, got):
    assert len(got) == len(ref), f"{label}: {len(got)} rows, reference has {len(ref)}"
    shared = [c for c in got.columns if c in ref.columns]
    assert shared, f"{label}: no column names in common with the reference"
    for c in shared:
        a, b = ref[c], got[c].reset_index(drop=True)
        if pd.api.types.is_bool_dtype(a) or pd.api.types.is_bool_dtype(b):
            assert a.astype(bool).tolist() == b.astype(bool).tolist(), \
                f"{label}: column {c} differs"
        elif pd.api.types.is_numeric_dtype(a) and pd.api.types.is_numeric_dtype(b):
            assert ((a - b).abs().fillna(0) < 1e-6).all(), f"{label}: column {c} differs"
        else:
            assert a.astype(str).tolist() == b.astype(str).tolist(), \
                f"{label}: column {c} differs"


@pytest.mark.parametrize("panel", sorted(SHEETS))
def test_panel_matches_reference(panel):
    ref = pd.read_excel(REFERENCE / f"Figure_{panel[0]}.xlsx",
                        sheet_name=SHEETS[panel])
    _assert_matches(panel, ref, PANELS[panel]())


@pytest.mark.parametrize("table", sorted(SUPERSEDED_SHEETS))
def test_superseded_cdk6_table_matches_reference(table):
    """The retired CDK6-only panels still reproduce their published numbers."""
    from cdkbe.source_data import invivo

    ref = pd.read_excel(REFERENCE / "Figure_4.xlsx",
                        sheet_name=SUPERSEDED_SHEETS[table])
    _assert_matches(table, ref, getattr(invivo, table)())
