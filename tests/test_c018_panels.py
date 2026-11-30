"""Figure 4n and supplementary 13h: the C018 paired-flank xenograft panels.

The two delivered panels ship beside the endpoint tables they were drawn from,
under `data/raw/collaborator_panels/C018_xenograft/`, and they carry their
statistics as live text. So the redraw can be checked the way the T47D panels
are: character for character against the artwork, which pins the twelve
p-values on each panel, both n labels per box, the axis and every title at
once -- and pins them to the published file rather than to a list in a test
that somebody has to keep in step with it.

What that comparison does NOT cover is the choice of test, since a panel that
annotated the wrong comparison consistently would still match itself. The
`comparisons()` table is checked separately against hand-computed values.
"""
import io
import re
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402
import scipy.stats  # noqa: E402

from cdkbe import c018_panel, paths, svg_values as sv  # noqa: E402
from cdkbe.source_data import invivo_c018  # noqa: E402

PUBLISHED = paths.RAW / "collaborator_panels" / "C018_xenograft"

#: panel -> (the delivered file, the drawer)
PANELS = {
    "4n": ("C018_boxplot_volume_foldchange_combined.svg", invivo_c018.panel_4n),
    "S13h": ("C018_boxplot_Ki67_combined.svg", invivo_c018.panel_S13h),
}


def published(panel: str) -> str:
    return (PUBLISHED / PANELS[panel][0]).read_text(errors="ignore")


def redrawn(panel: str) -> str:
    """This repository's panel, as SVG.

    Start from matplotlib's own defaults rather than whatever style an earlier
    test left behind, and set the two rcParams the delivered notebook set that
    change the file: live text, and the dpi it drew at.
    """
    rc = {k: v for k, v in matplotlib.rcParamsDefault.items()
          if k not in {"backend", "interactive"}}
    rc["svg.fonttype"] = "none"
    with matplotlib.rc_context(rc):
        fig, _ = PANELS[panel][1]()
        buf = io.StringIO()
        fig.savefig(buf, format="svg", bbox_inches="tight")
        plt.close(fig)
    return buf.getvalue()


def texts(svg: str) -> list:
    """Every string the file spells out, in document order."""
    root = ET.fromstring(svg)
    out = []
    for t in root.iter(sv.SVG + "text"):
        if len(t):
            out.append(re.sub(r"[ \t\r\n]+", "", "".join(t.itertext())))
        else:
            out.append(t.text or "")
    return out


# ---------------------------------------------------- against the artwork --

@pytest.mark.parametrize("panel", sorted(PANELS))
def test_every_character_matches_the_published_panel(panel):
    assert texts(redrawn(panel)) == texts(published(panel))


@pytest.mark.parametrize("panel", sorted(PANELS))
def test_every_p_value_the_panel_prints_is_one_this_repository_computes(panel):
    """The character comparison above would pass on a panel printing no p at all."""
    printed = [t for t in texts(published(panel)) if t.startswith("p ")
               or ": p " in t]
    measure = c018_panel.PANEL_MEASURE[panel]
    stats = c018_panel.comparisons(measure)
    assert len(printed) == len(stats) == 12, \
        f"{panel}: {len(printed)} printed p-values, {len(stats)} comparisons"

    # the inner brackets print two decimals, the outer three; both print
    # "p < 0.001" below that, which is an inequality rather than a value
    for _, row in stats.iterrows():
        decimals = 2 if row["bracket"] == "inner" else 3
        want = c018_panel.pval_text(row["p_shown"], decimals)
        assert any(want in t for t in printed), \
            f"{panel}: the panel does not print {want} for {row['Comparison']}"


@pytest.mark.parametrize("panel", sorted(PANELS))
def test_every_group_size_the_panel_prints_is_five(panel):
    assert [t for t in texts(published(panel)) if t.startswith("(n = ")] == \
        ["(n = 5)"] * 12


# -------------------------------------------------------- the tests chosen --

def test_the_inner_bracket_is_the_two_sided_paired_test():
    """Hand-computed, so a change of convention cannot pass by self-agreement."""
    d = c018_panel.tumors()
    d = d[(d["Arm"] == "CDK4_I51V") & (d["Treatment"] == "Palbociclib")]
    wide = d.pivot(index="MouseID", columns="Type", values="d7_foldchange")
    want = scipy.stats.ttest_rel(wide["NT"], wide["VAR"]).pvalue

    stats = c018_panel.comparisons("volume_foldchange").set_index("Comparison")
    row = stats.loc["Palbociclib: ABE NT vs CDK4 I51V"]
    assert row["p_shown"] == pytest.approx(want)
    assert row["p_paired_one_sided"] == pytest.approx(want / 2)


def test_the_outer_bracket_is_the_one_sided_welch_test():
    d = c018_panel.tumors()
    d = d[(d["Arm"] == "CDK6_R46W") & (d["Type"] == "NT")]
    ctrl = d[d["Treatment"] == "Control"]["d7_foldchange"]
    treat = d[d["Treatment"] == "Palbociclib"]["d7_foldchange"]
    want = scipy.stats.ttest_ind(treat, ctrl, equal_var=False,
                                 alternative="less").pvalue

    stats = c018_panel.comparisons("volume_foldchange").set_index("Comparison")
    row = stats.loc["CBE NT: Control vs Palbociclib"]
    assert row["p_shown"] == pytest.approx(want)
    assert row["p_welch_two_sided"] == pytest.approx(want * 2)


def test_both_conventions_are_reported_for_every_bracket():
    """The choice of test has to be visible in the workbook, not only here."""
    for measure in c018_panel.MEASURES:
        stats = c018_panel.comparisons(measure)
        inner = stats[stats["bracket"] == "inner"]
        outer = stats[stats["bracket"] == "outer"]
        assert inner[["p_paired_two_sided", "p_paired_one_sided"]].notna().all().all()
        assert outer["p_welch_two_sided"].notna().all()


# ------------------------------------------------------------- the design --

@pytest.mark.parametrize("editor", sorted(c018_panel.ENDPOINT_FILES))
def test_the_endpoint_table_is_internally_consistent(editor):
    """The asserts in `endpoint` are the point; this is them, run."""
    e = c018_panel.endpoint(editor)
    assert (e["Viable cells"] == e["Ki67+ cells"] + e["Ki67- cells"]).all()
    assert np.allclose(e["d7_foldchange"], e["d7_volume"] / e["d1_volume"])
    assert e["Treatment"].isin(c018_panel.TREATMENTS).all()


def test_every_mouse_carries_one_NT_flank_and_one_variant_flank():
    d = c018_panel.tumors()
    per_mouse = d.groupby("MouseID")["Type"].agg(lambda s: tuple(sorted(s)))
    odd = per_mouse[per_mouse != ("NT", "VAR")]
    assert odd.empty, f"not one control and one variant flank: {dict(odd)}"
    assert len(d) == 60, f"{len(d)} tumours, expected 30 mice x 2 flanks"


def test_the_ki67_percentage_is_recomputed_from_the_counts():
    """The delivered column is rounded to one decimal; the panel is not."""
    e = c018_panel.endpoint("ABE")
    exact = 100 * e["Ki67+ cells"] / e["Viable cells"]
    assert np.allclose(e["Ki67 %"], exact)
    assert not np.allclose(e["Ki67 %"], e["Ki67 %"].round(1)), \
        "Ki67 % is the file's rounded column, not the exact one"


def test_the_two_files_are_one_run_of_mice_split_in_two():
    """21-40 went into the ABE file, 41-50 into the CBE one.

    Worth pinning because the module does not rely on it: `MouseID` carries the
    editor, so a redelivery that restarted the numbering would still pair the
    right flanks. This says what the numbering is today, so that a redelivery
    which changed it is noticed here rather than inferred from a moved p-value.
    """
    abe = set(c018_panel.endpoint("ABE")["Mouse"])
    cbe = set(c018_panel.endpoint("CBE")["Mouse"])
    assert abe == set(range(21, 41)) and cbe == set(range(41, 51))
    assert not abe & cbe
    assert c018_panel.tumors()["MouseID"].nunique() == 30


# ------------------------------------------------------------ the registry --

def test_the_panels_are_registered_where_the_manuscript_puts_them():
    from cdkbe.source_data import DRAWN, PANELS as MAIN, SUPP_DRAWN, SUPP_PANELS

    assert DRAWN["4n"].__module__.endswith("invivo_c018")
    assert SUPP_DRAWN["S13h"].__module__.endswith("invivo_c018")
    assert set(MAIN["4n"]()) == {"per_tumor", "comparisons"}
    assert set(SUPP_PANELS["S13h"]()) == {"per_tumor", "comparisons"}


@pytest.mark.parametrize("panel", sorted(PANELS))
def test_the_source_table_carries_the_values_the_panel_plots(panel):
    frames = (invivo_c018.source(panel))
    column = c018_panel.MEASURES[c018_panel.PANEL_MEASURE[panel]]["column"]
    assert column in frames["per_tumor"].columns
    assert len(frames["per_tumor"]) == 60
    assert len(frames["comparisons"]) == 12
