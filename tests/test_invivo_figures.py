"""The in vivo panels must reproduce the p-values printed on the published figures.

These panels are the ones where the figure itself carries the numbers, so they
can be checked against the manuscript directly rather than against another
table. Every value below was read off the published panel.

2m and 2n are current manuscript panels. The CDK6 pair is not: those mice are
now drawn beside the CDK2 and CDK4 arms by `cdkbe.source_data.invivo_c018`
(figure 4n and supplementary 13h, pinned in `tests/test_c018_panels.py`). The
superseded drawers are kept, and kept passing, because they are the published
form of the figure this repository shipped before that -- see
`docs/DISCREPANCIES.md` items 38 and 39.
"""
import matplotlib
matplotlib.use("Agg")

import pandas as pd
import pytest

from cdkbe import plotting
from cdkbe.source_data import invivo_figures as ivf

#: p-values as printed on each published panel, to two significant figures
PUBLISHED = {
    "2m": [0.18, 0.045, 0.45, 0.68, 0.36, 0.016, 0.004, 0.30],
    "2n": [0.92, 0.048, 0.016, 0.75, 0.012, 0.84, 0.008, 0.73],
}

#: the superseded CDK6-only pair, against the values ITS panels printed. These
#: differ from the three-variant panel's for the same mice only in the inner
#: brackets, which that version annotated one-sided: 0.34 here is 0.68 there.
SUPERSEDED = {
    "cdk6_tumor_volume_panel": [0.44, 0.34, 0.025, 0.29],
    "cdk6_ki67_panel": [0.12, 0.69, 0.018, 0.17],
}


@pytest.fixture(scope="module", autouse=True)
def style():
    plotting.use_style()


def _check(label, results, want):
    stats = pd.concat([s for _, s in results])
    got = [float(f"{p:.2g}") for p in stats["p_shown"]]
    assert len(got) == len(want), f"{label}: {len(got)} comparisons, expected {len(want)}"
    for g, w in zip(got, want):
        assert abs(g - w) <= max(0.005, 0.05 * w), f"{label}: got {g}, figure says {w}"


@pytest.mark.parametrize("panel", sorted(PUBLISHED))
def test_pvalues_match_published_figure(panel):
    _check(panel, ivf.FIGURES[panel](), PUBLISHED[panel])


@pytest.mark.parametrize("drawer", sorted(SUPERSEDED))
def test_superseded_cdk6_panel_still_reproduces_what_it_printed(drawer):
    _check(drawer, getattr(ivf, drawer)(), SUPERSEDED[drawer])


@pytest.mark.parametrize("panel", sorted(PUBLISHED))
def test_panel_draws(panel):
    for fig, _ in ivf.FIGURES[panel]():
        assert fig.get_axes(), f"{panel}: figure has no axes"


@pytest.mark.parametrize("drawer", sorted(SUPERSEDED))
def test_superseded_cdk6_panel_draws(drawer):
    for fig, _ in getattr(ivf, drawer)():
        assert fig.get_axes(), f"{drawer}: figure has no axes"


def test_the_cdk6_pair_is_no_longer_a_manuscript_panel():
    """Retiring them means nothing may reach a reader under a panel letter."""
    from cdkbe.source_data import DRAWN, PANELS

    assert "4p" not in PANELS, "figure 4 ends at 4o"
    assert PANELS["4n"].__module__ != ivf.invivo.__name__
    assert DRAWN["4n"].__module__.endswith("invivo_c018")
