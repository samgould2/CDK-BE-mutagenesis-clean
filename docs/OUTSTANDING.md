# Outstanding

What this repository cannot yet rebuild, what it is waiting on from elsewhere,
and the questions that need an author's answer rather than code. Written
2026-11-30 after the C018 ABE arm landed (`DISCREPANCIES.md` item 38);
updated 2026-12-01 when 4i's measurements landed (item 41).

`COVERAGE.md` is the generated, per-panel version of the first section and is
always the authority on counts; this file says *why* each row is where it is,
and carries the things a panel table has no column for.

---

## 1. Needs an answer from an author

Nothing here is blocked on code. Each is a decision.

### 1.1 Confirm figure 4 now ends at 4o, and supplementary 13 at 13i

The relabelling in item 38 was applied from a verbal description, not from a
revised manuscript draft. What the code now asserts:

| figure | last panel | what moved |
|---|---|---|
| 4 | **4o** — CDK6 clinical resistance variants | was 4p; old 4o (CDK6 Ki67) is gone, absorbed into S13h |
| S13 | **S13i** — CDK6 R46W Ki67 micrographs | was S13j; S13f and S13g swapped; S13h is the new Ki67 panel |

Two consequences worth checking against the draft before submission:

* **Figure 4 lost a panel outright.** It ran a–p (16) and now runs a–o (15).
* **Supplementary 13 lost one too**, j–i (10 → 9), because the two C018 ABE
  paired-flank plots that were 13h and 13i are now part of the combined 13h.

If either count is wrong, the fix is `docs/source_data_mapping_main.csv` and
`docs/source_data_mapping_supp.csv` plus the registry keys; everything
generated follows from those.

### 1.2 One-sided or two-sided for the NT-vs-variant brackets

Covered in full in `DISCREPANCIES.md` item 39. The short version: the
delivered panels print a **two-sided** paired test in both treatment arms, and
this repository reproduces them exactly. The older CDK6-only panels, and
figures 2m/2n, print the project's pre-specified **one-sided** test in the
treated arm.

Of the twelve inner brackets on 4n and S13h, switching convention changes one
significance mark:

| panel | bracket | two-sided (printed now) | one-sided |
|---|---|---|---|
| S13h | CDK4 I51V, palbociclib | 0.069 ns | **0.035 \*** |

One other is a near miss — 4n's CDK4 I51V palbociclib bracket is 0.0201 \*
two-sided and 0.0100 \* one-sided, three parts in a thousand above the 0.01
cut, so it keeps one star either way.

Both values are already in `c018_panel.comparisons()` and in the source-data
workbooks, so adopting the one-sided convention is a one-line change to which
column the panel prints. **It should not be made silently**, because it would
put 4n and S13h on a different footing from 2m and 2n unless those move too.

### 1.3 Whether 2m/2n should follow whichever convention 4n/S13h settles on

Figures 2m and 2n are drawn by `cdkbe.invivo_panel` and annotate the
pre-specified one-sided test in the treated arm. They are untouched by this
work. If 1.2 resolves towards two-sided, the two in vivo figures in the
manuscript will be reporting different conventions.

### 1.4 The three pre-existing open questions in DISCREPANCIES

Unchanged by this work, repeated here so the list is in one place:

* **item 6** — three figure filenames in the mapping do not match the code;
  2b in particular is matched to a `_v2` render no surviving cell writes.
* **item 13** — the two **source only** panels (below).
* **item 33** — one Sanger label disagrees with its primer.

---

## 2. Panels this repository does not draw

**160 published panels: 122 redrawn here, 38 not.** The 38 break down as:

### 2.1 Eighteen panels with no underlying data (expected, not a gap)

Ten main (1a–1d, 2e, 2g, 2l, 2o, 3e, 4h) and eight supplementary (S5d, S6c,
S6d, S7b, S7d, S9c, S10c, S10d). The mapping's own `None` — schematics,
illustrations, western blots and Sanger traces. Nothing to reproduce.

### 2.2 Three panels included as the published image

4j, S13b and S13i. Their values are encoded as geometry a redraw cannot read
back — a dot plot's area, a logo plate, a micrograph. The reasoning is
`DISCREPANCIES.md` item 26, and it has now shrunk four times; these three are
what is left, and none of them looks likely to move without a fresh delivery.

**These three have not been spell-checked.** Artwork panels cannot be checked
by grep: they hold no live text, only glyph paths. 4i turned out to label CDK2
S261G as `CDK2 S162G` (item 40), and it was found only by decoding the glyph
references back to characters. The other three should be read the same way
before submission — `tests/test_t47d_competition.py` has the decoder.

### 2.3 Two panels that are source only

| panel | what ships | what does not |
|---|---|---|
| **S13g** | the pre-ranked gene list per variant, and the five Hallmark sets | the NES and FDR values, whose GSEA permutation seed was not delivered |
| **S14k** | its table | no plotting code ported |

S13g is the stronger case for leaving alone: a redraw would print numbers
close to the published ones rather than the published ones.

### 2.4 Fifteen supplementary rows the mapping cannot answer

**This is the real remaining gap, and it is in the mapping, not the code.**

Fourteen rows are blank — nobody filled in which file drew the panel:

> S5c, S6a, S6g, S6k, S6l, S6m, S7a, S9a, S10e, S10h, S11a, S11J, S15a, S16a

One more, **S6b**, has a row that says `Missing`: the author looked and could
not find the file.

Each needs someone who knows the experiment to name the source file. Until
then `COVERAGE.md` counts them as unfilled rather than guessing, which is
deliberate — the distinction between "no data" and "nobody filled this in" is
the one thing that list exists to keep.

---

## 3. Data not shipped

### 3.1 Raw sequencing reads

NCBI BioProject
[PRJNA1390412](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1390412).
`data/raw/` begins one step downstream of them, where `pipeline/` leaves off.
Deliberate.

### 3.2 38.7 GB of intermediates, listed in `data/external/NOT_INCLUDED.csv`

Fourteen entries, each with its size and how to regenerate or obtain it. The
two that dominate:

* **34 GB** of single-cell AnnData objects from the BEAT-seq delivery. The
  figure-5 statistics derived from them *do* ship, so figure 5 rebuilds
  without them; re-deriving those statistics does not.
* **1.8 GB** of per-sample intermediate editing calls, regenerable by
  `pipeline/`.

Nothing a main figure needs is in that list.

### 3.3 Two housekeeping items from this pass

* **`data/raw/invivo_xenograft/new_raw_fig4/` is still on disk.** It is the
  staging folder the five new files arrived in; all five are now vendored at
  their final paths and verified byte-identical, so it is a duplicate and
  should be deleted. It is untracked, so git will not carry it, but it is not
  in `MANIFEST.csv` either and `verify_data.py --adopt` would wrongly adopt
  it.

  ```bash
  rm -rf data/raw/invivo_xenograft/new_raw_fig4
  ```

* **`data/raw/invivo_xenograft/.DS_Store`** is untracked and ignored, and
  inflates a `find` count by one. Harmless.

---

## 4. Known soft spots in the repository itself

Not blocking, found while doing this work, none of them introduced by it.

### 4.1 `from cdkbe.source_data import *` raises

`__all__` is built as `figure_{k}` for every key in `PANELS`, but panels
supplied by another module's dict — `2c`, `2d`, `2f`, `4g`, `4k`, `4m` and
others — have no module-level `figure_*` name. A star import fails on the
first of them. Pre-existing; nothing in the repository star-imports, and the
documented entry point is `PANELS["2m"]()`. Fixing it means either deriving
`__all__` from what actually exists or binding the missing names.

### 4.2 Rendered PDFs show as modified on every rebuild

`figures/` is committed, and matplotlib stamps a creation date into each PDF,
so `run_notebooks.py --inplace` or `render_figures.py` makes ~130 files show
up in `git status` whose content has not changed. Worth knowing before reading
a diff of this work. Setting `SOURCE_DATE_EPOCH` would make the renders
reproducible byte for byte.

### 4.3 A duplicate key in the workbook descriptions

`scripts/build_source_data.py` had `"4n"` twice in `DESCRIPTIONS`; the second
silently won. Both entries happened to say the same thing, so nothing was
wrong in the output. Fixed in this pass — noted because a dict literal is a
place a second definition is invisible, and there may be others.

---

## 5. What this pass closed

For the record, so the list above is read against the right baseline.

* The C018 ABE endpoint table arrived, so CDK2 S261G and CDK4 I51V are drawn
  from numbers instead of shipped as artwork — two panels moved from
  **published image** to **drawn**.
* Figure 4n and supplementary 13h now redraw all three variants from
  `data/raw/invivo_xenograft/C018_ABE.csv` and `C018_CBE.csv`, reproducing
  both delivered panels character for character, all 24 printed p-values
  included (`tests/test_c018_panels.py`).
* Figure 4's tail and supplementary 13's second half were relabelled to match
  the manuscript (item 38), and the superseded CDK6-only panels were kept,
  out of the registries and still tested, as the previous published form.
* `20261022_C018.csv` took its delivered name, `C018_CBE.csv`, rather than
  shipping a second byte-identical copy.
* Figure 4i's `CDK2 S162G` label was corrected to `CDK2 S261G` (item 40) —
  the only deliberate write under `data/raw/` in the repository.
* The T47D competition measurements arrived, so 4i is now **drawn** from them
  rather than shipped as artwork (item 41), reproducing the published panel
  exactly. It is the one panel of its family held as the measurement rather
  than as a delivered fold change.
* `scripts/build_source_data.py` now takes a figure selector, so correcting
  one panel rewrites one workbook instead of all 23.
* 821 tests pass; `verify_data.py` reports 3,067 files with no drift.
