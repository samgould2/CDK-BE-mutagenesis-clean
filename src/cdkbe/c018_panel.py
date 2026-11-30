"""The C018 paired-flank endpoint panel: figure 4n and supplementary 13h.

One xenograft experiment, two editors, three variants. Every mouse carries two
tumours -- a non-targeting control on one flank and a base-edited CDK variant on
the other -- and each mouse is on either vehicle or palbociclib for seven days.
Two measures are read at the endpoint:

    4n     tumour volume fold change, Day 7 / Day 1
    S13h   % Ki67+ cells

Both panels draw all three variants side by side on one shared y axis, which is
what makes them one figure rather than three: the brackets sit at the same
heights in every sub-panel, so the variants can be compared by eye.

This is the plotting code of the delivered notebook
(`data/raw/collaborator_panels/C018_xenograft/C018_boxplots.ipynb`) moved into
the package, reading through `cdkbe.io`. It is deliberately NOT a call into
`cdkbe.invivo_panel`, which draws 2m, 2n and the superseded CDK6-only version of
this experiment. The two differ in layout, in style and -- the part that
matters -- in which tests they annotate; `docs/DISCREPANCIES.md` item 39 sets
out the difference and what it does to the numbers.

Two families of comparison are annotated, and they need different tests:

* **inner brackets** -- NT vs variant *within* a treatment arm. The two tumours
  are the same mouse's flanks, so this is paired, and it is **two-sided**: the
  design has no pre-specified direction for a resistance variant's untreated
  growth, and the published panels print the two-sided value for both arms.
* **outer brackets** -- Control vs palbociclib *within* a tumour type. Different
  mice, so unpaired Welch, and one-sided (H1: palbociclib < control), which is
  the pre-specified direction used throughout this project.

`comparisons()` returns both the two-sided and the one-sided paired value for
every inner bracket whatever the panel prints, so the choice is visible in the
source-data workbook rather than buried in this file.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import scipy.stats
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb

from . import io, paths

RAW = paths.RAW / "invivo_xenograft"

#: editor -> the endpoint table it was delivered as. The CBE table shipped in an
#: earlier pass under its delivery date, `20261022_C018.csv`; the file delivered
#: with the ABE table as `C018_CBE.csv` is byte-identical to it, so the vendored
#: copy was renamed rather than duplicated (`data/MANIFEST.csv` keeps the
#: original path either way).
ENDPOINT_FILES = {"ABE": "C018_ABE.csv", "CBE": "C018_CBE.csv"}

TREATMENTS = ["Control", "Palbociclib"]

#: variant -> (its non-targeting control, panel colour, label as the figure
#: prints it). CDK6 R46W prints as `CDK6 R44C_R46W` because that line carries a
#: second edit the sample name does not record -- the same relabelling
#: `rnaseq_t47d_palbo.DISPLAY_NAMES` applies to the RNA-seq panels.
VARIANTS = {
    "CDK2_S261G": ("ABE_NT", "#5B84B1", "CDK2\nS261G"),
    "CDK4_I51V": ("ABE_NT", "#9A82B0", "CDK4\nI51V"),
    "CDK6_R46W": ("CBE_NT", "#7FB49B", "CDK6\nR44C_R46W"),
}
NT_LABEL = {"ABE_NT": "ABE\nNT", "CBE_NT": "CBE\nNT"}
CONTROL_SHADES = {"NT": "#E6E6E4", "VAR": "#BDBDBA"}

#: x position of each box, and the gap that separates the two treatment arms
POSITIONS = {("Control", "NT"): 0.0, ("Control", "VAR"): 1.0,
             ("Palbociclib", "NT"): 2.5, ("Palbociclib", "VAR"): 3.5}

MEASURES = {
    "volume_foldchange": dict(
        column="d7_foldchange", ylabel="Tumor volume fold change\n(Day 7 / Day 1)",
        ref=1.0, ymin=None, decimals=2),
    "Ki67": dict(
        column="Ki67 %", ylabel="% Ki67+ cells", ref=None, ymin=0.0, decimals=2),
}

#: manuscript panel -> the measure it plots
PANEL_MEASURE = {"4n": "volume_foldchange", "S13h": "Ki67"}


def _tint(hex_colour: str, towards_white: float = 0.65) -> tuple:
    return tuple(c + (1 - c) * towards_white for c in to_rgb(hex_colour))


def stars(p: float) -> str:
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"


def pval_text(p: float, decimals: int) -> str:
    return "p < 0.001" if p < 0.001 else f"p = {p:.{decimals}f}"


# --------------------------------------------------------------- the tables


def endpoint(editor: str) -> pd.DataFrame:
    """One editor's endpoint table, one row per tumour.

    The delivered CSVs write cell counts with thousands separators and Ki67 as a
    rounded percentage string. Ki67 % is recomputed here from the counts, which
    is exact; the file's own column is rounded to one decimal and would move the
    p-values in the third.
    """
    e = io.read(RAW / ENDPOINT_FILES[editor], thousands=",")
    e["Ki67 %"] = 100 * e["Ki67+ cells"] / (e["Ki67+ cells"] + e["Ki67- cells"])
    assert (e["Viable cells"] == e["Ki67+ cells"] + e["Ki67- cells"]).all(), \
        f"{editor}: Ki67+ plus Ki67- does not equal the viable count"
    assert np.allclose(e["d7_foldchange"], e["d7_volume"] / e["d1_volume"]), \
        f"{editor}: the fold-change column is not d7 / d1"

    e["Editor"] = editor
    e["Type"] = np.where(e["Genotype"] == "NT", "NT", "VAR")
    # each NT tumour belongs to the variant arm of its own mouse, so the arm is
    # read off the variant flank rather than guessed from the mouse number
    arm = e[e["Type"] == "VAR"].set_index("Mouse no.")["Genotype"]
    assert arm.index.is_unique, f"{editor}: a mouse has two variant tumours"
    e["Arm"] = e["Mouse no."].map(arm)
    assert e["Arm"].notna().all(), f"{editor}: a mouse has no variant tumour"
    return e.rename(columns={"Mouse no.": "Mouse"})


def tumors() -> pd.DataFrame:
    """Both editors' endpoint tables, one row per tumour.

    The two CSVs are one experiment's mouse numbering split in two -- 21-40 in
    the ABE file, 41-50 in the CBE one -- so the numbers do not in fact
    collide. `MouseID` carries the editor anyway, for two reasons: a row then
    says which arm it came from without a lookup, and the pivot that pairs the
    flanks is indexed on it, so a later delivery that restarts its numbering
    cannot silently pair two different mice. `tests/test_c018_panels.py` pins
    the numbering this delivery actually has.
    """
    e = pd.concat([endpoint(k) for k in ENDPOINT_FILES], ignore_index=True)
    e.insert(0, "MouseID", e["Editor"] + "-" + e["Mouse"].astype(str))
    e["Arm_label"] = e["Arm"].map(lambda v: VARIANTS[v][2].replace("\n", " "))
    e["Type_label"] = np.where(
        e["Type"] == "NT",
        e["Arm"].map(lambda v: NT_LABEL[VARIANTS[v][0]].replace("\n", " ")),
        e["Arm_label"])
    cols = ["MouseID", "Editor", "Mouse", "Genotype", "Arm", "Arm_label", "Type",
            "Type_label", "Treatment", "d1_volume", "d7_volume", "d7_foldchange",
            "Viable cells", "Ki67+ cells", "Ki67- cells", "Ki67 %",
            "Necrosis % (of tumor area)"]
    return e[[c for c in cols if c in e.columns]]


def _measure_frame(measure: str) -> pd.DataFrame:
    """One row per tumour: mouse, arm, treatment, NT-or-variant, and the value."""
    e = tumors()
    out = e[["MouseID", "Arm", "Treatment", "Type", "Type_label"]].copy()
    out["value"] = e[MEASURES[measure]["column"]]
    return out


def _pairs(d: pd.DataFrame, treatment: str) -> pd.DataFrame:
    """NT and variant side by side, one row per mouse, mice with both flanks."""
    wide = (d[d["Treatment"] == treatment]
            .pivot(index="MouseID", columns="Type", values="value"))
    return wide.reindex(columns=["NT", "VAR"]).dropna()


def comparisons(measure: str) -> pd.DataFrame:
    """Every bracket on the panel, with the p-value it prints and its siblings.

    Four rows per variant: the paired NT-vs-variant test inside each treatment
    arm, then the Control-vs-palbociclib test for each tumour type. `p_shown` is
    what the published panel prints; `p_paired_one_sided` and
    `p_welch_two_sided` are the same comparison under the other convention, so
    the effect of that choice can be read off the table.
    """
    d_all = _measure_frame(measure)
    rows = []
    for variant, (nt, _colour, label) in VARIANTS.items():
        d = d_all[d_all["Arm"] == variant]
        name = {"NT": NT_LABEL[nt].replace("\n", " "),
                "VAR": label.replace("\n", " ")}
        for treatment in TREATMENTS:
            piv = _pairs(d, treatment)
            two = scipy.stats.ttest_rel(piv["NT"], piv["VAR"]).pvalue
            # one-sided in the pre-specified direction: the resistant variant
            # outgrows its NT control
            one = scipy.stats.ttest_rel(piv["VAR"], piv["NT"],
                                        alternative="greater").pvalue
            rows.append(dict(
                Variant=label.replace("\n", " "), family="genotype",
                Comparison=f"{treatment}: {name['NT']} vs {name['VAR']}",
                test="paired t (two-sided)", bracket="inner", n_pairs=len(piv),
                mean_NT=piv["NT"].mean(), mean_variant=piv["VAR"].mean(),
                p_shown=two, p_paired_two_sided=two, p_paired_one_sided=one,
                p_welch_two_sided=np.nan, stars=stars(two)))
        for kind in ("NT", "VAR"):
            ctrl = d[(d["Type"] == kind) & (d["Treatment"] == "Control")]["value"]
            treat = d[(d["Type"] == kind) & (d["Treatment"] == "Palbociclib")]["value"]
            one = scipy.stats.ttest_ind(treat, ctrl, equal_var=False,
                                        alternative="less").pvalue
            two = scipy.stats.ttest_ind(treat, ctrl, equal_var=False).pvalue
            rows.append(dict(
                Variant=label.replace("\n", " "), family="treatment",
                Comparison=f"{name[kind]}: Control vs Palbociclib",
                test="Welch t (one-sided)", bracket="outer",
                n_pairs=np.nan, mean_NT=ctrl.mean(), mean_variant=treat.mean(),
                p_shown=one, p_paired_two_sided=np.nan,
                p_paired_one_sided=np.nan, p_welch_two_sided=two,
                stars=stars(one)))
    return pd.DataFrame(rows)


# -------------------------------------------------------------- the drawing

#: figure geometry, in inches. The published panels are small -- each variant is
#: under two inches wide -- so the font sizes below are absolute point sizes
#: rather than a scale factor, matching the delivered notebook.
PANEL_W, PANEL_H = 1.95, 2.1
RC = {"font.size": 7, "axes.spines.top": False, "axes.spines.right": False,
      "axes.linewidth": 0.3, "ytick.major.width": 0.3, "ytick.major.size": 2,
      "ytick.labelsize": 5.5, "svg.fonttype": "none", "pdf.fonttype": 42}


def _subpanel(ax, measure, variant, ylim, show_ylabel=True):
    """One variant's four boxes, its two inner brackets and its two outer ones."""
    m = MEASURES[measure]
    d = _measure_frame(measure)
    d = d[d["Arm"] == variant]
    nt, colour, variant_label = VARIANTS[variant]
    face = {("Control", "NT"): CONTROL_SHADES["NT"],
            ("Control", "VAR"): CONTROL_SHADES["VAR"],
            ("Palbociclib", "NT"): _tint(colour),
            ("Palbociclib", "VAR"): colour}
    label = {"NT": NT_LABEL[nt], "VAR": variant_label}
    flat = {k: v.replace("\n", " ") for k, v in label.items()}

    # fixed jitter so the pair lines land on the points, and so a rerun of the
    # notebook and a rerun of this module put them in the same place
    rng = np.random.default_rng(1)
    lo, hi = ylim
    span = hi - lo

    for treatment in TREATMENTS:
        piv = _pairs(d, treatment)
        jitter = {t: pd.Series(rng.uniform(-0.07, 0.07, len(piv)), index=piv.index)
                  for t in ("NT", "VAR")}
        for mouse in piv.index:                       # join the two flanks
            ax.plot([POSITIONS[(treatment, t)] + jitter[t][mouse] for t in ("NT", "VAR")],
                    [piv.loc[mouse, t] for t in ("NT", "VAR")],
                    color="#BBBBBB", lw=0.25, zorder=1)
        for t in ("NT", "VAR"):
            x = POSITIONS[(treatment, t)]
            ax.boxplot(
                piv[t].values, positions=[x], widths=0.6, patch_artist=True,
                showfliers=False, whis=1.5,   # Tukey; points beyond are in the scatter
                boxprops=dict(facecolor=face[(treatment, t)], edgecolor="black",
                              linewidth=0.25),
                medianprops=dict(color="black", linewidth=0.45),
                whiskerprops=dict(color="black", linewidth=0.25),
                capprops=dict(color="black", linewidth=0.25), zorder=2)
            ax.scatter(x + jitter[t].values, piv[t].values, s=7,
                       color=face[(treatment, t)], edgecolor="black",
                       linewidth=0.25, zorder=3)

    stats_rows = comparisons(measure)
    stats_rows = stats_rows[stats_rows["Variant"] == variant_label.replace("\n", " ")]
    inner = stats_rows[stats_rows["bracket"] == "inner"].set_index("Comparison")
    outer = stats_rows[stats_rows["bracket"] == "outer"].set_index("Comparison")

    for treatment in TREATMENTS:
        p = float(inner.loc[f"{treatment}: {flat['NT']} vs {flat['VAR']}", "p_shown"])
        top = hi + 0.06 * span
        x0, x1 = POSITIONS[(treatment, "NT")], POSITIONS[(treatment, "VAR")]
        ax.plot([x0, x0, x1, x1],
                [top, top + 0.025 * span, top + 0.025 * span, top],
                color="black", lw=0.25)
        ax.text((x0 + x1) / 2, top + 0.035 * span,
                f"{pval_text(p, m['decimals'])} {stars(p)}\n(paired)",
                ha="center", va="bottom", fontsize=4.8, linespacing=1.0)

    level = hi + 0.36 * span
    for i, t in enumerate(("NT", "VAR")):
        p = float(outer.loc[f"{flat[t]}: Control vs Palbociclib", "p_shown"])
        y = level + i * 0.15 * span
        x0, x1 = POSITIONS[("Control", t)], POSITIONS[("Palbociclib", t)]
        ax.plot([x0, x0, x1, x1], [y - 0.025 * span, y, y, y - 0.025 * span],
                color="black", lw=0.25)
        ax.text((x0 + x1) / 2, y + 0.01 * span,
                f"{flat[t]}: {pval_text(p, 3)} {stars(p)}",
                ha="center", va="bottom", fontsize=4.8)

    if m["ref"] is not None:
        ax.axhline(m["ref"], color="black", lw=0.25, ls=(0, (6, 2, 1, 2)), zorder=0)
    ax.axvline(1.75, color="#DDDDDD", lw=0.25, zorder=0)

    # Tick styling is set on the axes rather than left to the rcParams, because
    # matplotlib resolves both the tick artists and the automatic tick LOCATIONS
    # at draw time -- which is after `combined_panel`'s style context has
    # exited. Left to the rcParams the shared y axis picked its ticks from
    # whatever label size happened to be live when the figure was saved, so the
    # published panel's 0.5 steps became whole numbers under the renderer and
    # the same code drew two different axes. See `plotting.use_style`.
    ax.tick_params(axis="y", labelsize=5.5, width=0.3, length=2)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    for spine in ("left", "bottom"):
        ax.spines[spine].set_linewidth(0.3)

    # the n on the axis is every tumour in the group, which is not always the
    # number the paired test used: a mouse that grew only one flank counts here
    # and is dropped by the pivot. In this experiment they are equal.
    n = {k: int(((d["Treatment"] == k[0]) & (d["Type"] == k[1])).sum())
         for k in POSITIONS}
    ax.set_xticks(list(POSITIONS.values()))
    ax.set_xticklabels([f"{label[k[1]]}\n(n = {n[k]})" for k in POSITIONS],
                       fontsize=4.8, linespacing=1.0)
    ax.tick_params(axis="x", length=0)
    for treatment, xc in (("Control", 0.5), ("Palbociclib", 3.0)):
        ax.text(xc, -0.26, treatment, transform=ax.get_xaxis_transform(),
                ha="center", va="top", fontsize=5.5,
                color="#7A7A76" if treatment == "Control" else colour)
    ax.set_xlim(-0.55, 4.05)
    ax.set_ylim(lo, level + 0.15 * span + 0.12 * span)
    if show_ylabel:
        ax.set_ylabel(m["ylabel"], fontsize=6)
    else:
        ax.set_ylabel("")
        ax.tick_params(axis="y", labelleft=False)
    ax.set_title(variant_label.replace("\n", " "), fontsize=6)


def combined_panel(measure: str, outfile=None, panel_w: float = PANEL_W,
                   fig_h: float = PANEL_H):
    """All three variants side by side on one shared y scale.

    The scale is taken from every variant at once, which is the point of the
    combined panel: a reader can carry a height from one sub-panel to the next.
    Returns `(figure, comparisons)`.
    """
    m = MEASURES[measure]
    d_all = _measure_frame(measure)
    lo = m["ymin"] if m["ymin"] is not None else min(0.9, d_all["value"].min() - 0.05)
    hi = d_all["value"].max()

    with plt.rc_context(RC):
        fig, axes = plt.subplots(1, len(VARIANTS),
                                 figsize=(panel_w * len(VARIANTS), fig_h),
                                 sharey=True)
        for i, (ax, variant) in enumerate(zip(np.atleast_1d(axes), VARIANTS)):
            _subpanel(ax, measure, variant, ylim=(lo, hi), show_ylabel=(i == 0))
        fig.tight_layout(w_pad=2.2)        # extra space between variant panels
        if outfile:
            Path(outfile).parent.mkdir(parents=True, exist_ok=True)
            fig.savefig(str(outfile), bbox_inches="tight", transparent=True)
    return fig, comparisons(measure)
