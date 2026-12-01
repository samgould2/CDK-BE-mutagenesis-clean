"""Figure 4i: the T47D competition fold-change heatmap.

The panel ships as artwork under `data/raw/collaborator_panels/T47D_MCF7/`, and
the measurements behind it now ship too, so the redraw can be compared with the
published file directly. That comparison pins all twelve cells, both error
bars' worth of digits, all four significance marks, the axis labels and the
colour-bar ticks at once.

Reading the published file takes one extra step the other panels do not need.
It was rendered with `pdf.fonttype 3`, so it holds no live text: every
character is a `<use>` pointing at a glyph path whose id ends in the hex code
point. `labels()` below decodes that, and reads a live-text SVG the same way,
so the two are comparable string for string. It was decoding this panel that
turned up the `CDK2 S162G` typo in the first place -- see
`docs/DISCREPANCIES.md` item 40.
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

from cdkbe import paths, svg_values as sv  # noqa: E402
from cdkbe.source_data import competition_assays as ca  # noqa: E402

PUBLISHED = (paths.RAW / "collaborator_panels" / "T47D_MCF7"
             / "C010_T47D_comp_foldchange_heatmap_horizontal.svg")

XLINK = "{http://www.w3.org/1999/xlink}"


def labels(svg: str) -> list:
    """One string per matplotlib Text, whether it is live text or glyph paths.

    Both forms group a Text's lines under one `<g id="text_N">`, so grouping on
    that is what makes a two-line column label compare equal to the single
    string the glyph form decodes to. Whitespace is dropped because the live
    form keeps the indentation between a label's two lines and the glyph form
    has no space glyph to keep.
    """
    root = ET.fromstring(svg)
    out = []
    for g in root.iter(sv.SVG + "g"):
        if not (g.get("id") or "").startswith("text"):
            continue
        uses = list(g.iter(sv.SVG + "use"))
        if uses:
            s = ""
            for u in uses:
                href = (u.get(XLINK + "href") or u.get("href") or "").lstrip("#")
                m = re.search(r"-([0-9a-fA-F]+)$", href)
                s += chr(int(m.group(1), 16)) if m else "?"
        else:
            s = "".join("".join(t.itertext()) for t in g.iter(sv.SVG + "text"))
        s = re.sub(r"[ \t\r\n]+", "", s)
        if s:
            out.append(s)
    return out


@pytest.fixture(scope="module")
def redrawn() -> str:
    """This repository's 4i, as SVG.

    Start from matplotlib's own defaults rather than whatever style an earlier
    test left behind; the drawer sets the rcParams the delivered notebook set.
    """
    rc = {k: v for k, v in matplotlib.rcParamsDefault.items()
          if k not in {"backend", "interactive"}}
    rc["svg.fonttype"] = "none"
    with matplotlib.rc_context(rc):
        fig, _ = ca.t47d_heatmap()
        buf = io.StringIO()
        fig.savefig(buf, format="svg", bbox_inches="tight")
        plt.close(fig)
    return buf.getvalue()


@pytest.fixture(scope="module")
def published() -> str:
    return PUBLISHED.read_text(errors="ignore")


# ---------------------------------------------------- against the artwork --

def test_every_character_matches_the_published_panel(redrawn, published):
    assert labels(redrawn) == labels(published)


def test_the_published_panel_names_the_variant_correctly(published):
    """Item 40: it read `CDK2 S162G`, which is not a variant that exists.

    Pinned separately from the comparison above because that one would also
    pass if the redraw and the artwork were wrong in the same way -- the redraw
    takes its labels from the delivered CSV, so a typo reintroduced there would
    propagate to both sides.
    """
    assert "CDK2S261G" in labels(published)
    assert "CDK2S162G" not in labels(published)
    assert "CDK2 S261G" in set(ca.t47d_replicates()["variant"])


# -------------------------------------------------------- the statistics ---

def test_the_fold_change_is_tf_over_t0(published):
    d = ca.t47d_replicates()
    assert np.allclose(d["fold_change"], d["bfp_Tf"] / d["bfp_T0"])
    assert len(d) == 36, f"{len(d)} rows, expected 6 constructs x 2 arms x 3 reps"
    assert set(d["replicate"]) == {1, 2, 3}


def test_the_baseline_is_shared_by_both_arms():
    """T0 was read once per construct, before the arms were split."""
    d = ca.t47d_replicates()
    per_variant = d.groupby("variant")["bfp_T0"].nunique()
    assert (per_variant == 1).all(), \
        f"a construct has more than one T0: {dict(per_variant[per_variant > 1])}"


def test_the_star_is_welch_against_the_matched_nt_bonferroni_corrected():
    """Hand-computed for one cell, so the convention cannot pass by agreeing
    with itself. CDK6 R44C_R46W is the cell that earns the fourth star."""
    d = ca.t47d_replicates()

    def fc(variant):
        return d[(d["variant"] == variant)
                 & (d["treatment"] == "Palbociclib")]["fold_change"].to_numpy()

    want = scipy.stats.ttest_ind(fc("CDK6 R44C_R46W"), fc("CBE NT"),
                                 equal_var=False).pvalue
    row = ca.t47d_source().set_index(["treatment", "variant"]).loc[
        ("Palbociclib", "CDK6 R44C_R46W")]
    assert row["p_vs_matched_NT"] == pytest.approx(want)
    assert row["n_tests"] == 8, "four variants in each of two arms"
    assert row["p_bonferroni"] == pytest.approx(want * 8)
    assert row["significance"] == "****"


def test_each_variant_is_tested_against_its_own_editors_control():
    """The ABE variants against ABE NT, the CBE variants against CBE NT."""
    s = ca.t47d_source().set_index(["treatment", "variant"])
    for variant, nt in ca.T47D_MATCHED_NT.items():
        assert s.loc[("DMSO", variant), "vs"] == nt
    for control in ca.T47D_CONTROLS:
        row = s.loc[("DMSO", control)]
        assert row["vs"] == "" and row["significance"] == ""
        assert np.isnan(row["p_vs_matched_NT"]), "a control is not tested on itself"


def test_only_the_palbociclib_variants_are_significant():
    """What the panel shows: no star anywhere in the vehicle arm."""
    s = ca.t47d_source()
    dmso = s[s["treatment"] == "DMSO"]
    assert (dmso["significance"] == "").all(), \
        f"unexpected star in the vehicle arm: {dmso[dmso['significance'] != ''].to_dict('records')}"
    palbo = s[(s["treatment"] == "Palbociclib")
              & (s["variant"].isin(ca.T47D_MATCHED_NT))]
    assert (palbo["significance"] != "").all()


def test_a_non_significant_cell_is_blank_not_ns():
    """`_stars` prints "ns" for the rest of this family; 4i prints nothing.

    The published panel has no "ns" anywhere, so the drawer must not add one.
    """
    assert ca._stars(0.5) == "ns"
    assert "ns" not in labels(PUBLISHED.read_text(errors="ignore"))
    assert (ca.t47d_source()["significance"] != "ns").all()


# ------------------------------------------------------------ the registry --

def test_4i_is_registered_as_a_drawn_main_panel():
    from cdkbe.source_data import DRAWN, PANELS

    assert "4i" in PANELS and "4i" in DRAWN
    assert DRAWN["4i"].__module__.endswith("competition_assays")
    assert len(PANELS["4i"]()) == 12, "six constructs in each of two arms"
