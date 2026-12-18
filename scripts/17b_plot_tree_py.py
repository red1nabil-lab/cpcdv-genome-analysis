#!/usr/bin/env python
"""Step 17b: two-panel circular phylogeny, drawn without ggtree.

Step 17 draws this figure with ggtree. Where ggtree cannot be loaded, this
script produces the same figure from the same newick using matplotlib, so the
figure can be regenerated from the committed tree alone.

Two panels of one tree rather than one tree carrying a ring as well: a ring plus
coloured tips would give one hue two meanings, blue being both strain H and
East Africa.

Changes made at review: the panels were small relative to the canvas and the
legend text was correspondingly small, so the trees are drawn larger and the
margins cut; and the sixth categorical colour, formerly "#008300", was too close
to the third, "#1baf7a", for the two greens to be separated. It is now a brown.

    python 17b_plot_tree_py.py [ml|nj]
"""
import os, sys, math, csv, json, collections
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from Bio import Phylo

import os as _os, sys as _sys  # noqa: E402
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))  # noqa: E402
from cpcdv_paths import DATA_DIR, FIG_DIR  # noqa: E402

MODE = (sys.argv[1] if len(sys.argv) > 1 else "ml").lower()
TREES = {"ml": ("12_ml_tree.newick", "ML"), "nj": ("17_nj_tree.newick", "NJ")}
if MODE not in TREES:
    sys.exit("usage: 17b_plot_tree_py.py [ml|nj]")
TREEFILE, TAG = TREES[MODE]

SURFACE = "#fcfcfb"
INK, INK2 = "#0b0b0b", "#52514e"
BRANCH = "#a8a7a2"
CAT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#8a4b2a", "#6250d6"]
OTHER, UNASSIGNED = "#b8b7b1", "#6b6a66"
REG = [("East Africa", "#2a78d6"), ("South Asia", "#eb6834"),
       ("West Asia", "#1baf7a"), ("North Africa", "#eda100"),
       ("Arabian Peninsula", "#e87ba4"), ("West Africa", "#8a4b2a"),
       ("Southern Africa", "#6250d6")]

# ------------------------------------------------------------------ load data
tree = Phylo.read(os.path.join(DATA_DIR, TREEFILE), "newick")
try:
    tree.root_at_midpoint()
except Exception as exc:                      # a star tree has no midpoint
    print("midpoint rooting skipped:", exc)
tree.ladderize(reverse=True)

meta = {r["accession"]: r for r in csv.DictReader(
    open(os.path.join(DATA_DIR, "03_curated_metadata.csv"), encoding="utf-8-sig"))}
sass = {r["accession"]: r["strain_final"] for r in csv.DictReader(
    open(os.path.join(DATA_DIR, "06_strain_assignment.csv"), encoding="utf-8-sig"))}

terminals = tree.get_terminals()
n = len(terminals)
print("tree: %d tips (%s)" % (n, TAG))

counts = collections.Counter(sass.get(t.name, "unassigned") for t in terminals)
top = [s for s, _ in counts.most_common() if s != "unassigned"][:len(CAT)]
scol = {s: CAT[i] for i, s in enumerate(top)}
rcol = dict(REG)

def strain_colour(acc):
    s = sass.get(acc, "unassigned")
    if s == "unassigned":
        return UNASSIGNED
    return scol.get(s, OTHER)

def region_colour(acc):
    return rcol.get((meta.get(acc, {}) or {}).get("subregion", ""), None)

# --------------------------------------------------------------------- layout
angle, radius = {}, {}
start, span = math.radians(90), 2 * math.pi * (n - 1) / n
for i, t in enumerate(terminals):
    angle[t] = start + span * (i / (n - 1) if n > 1 else 0)
depths = tree.depths(unit_branch_lengths=False)
for cl in tree.find_clades():
    radius[cl] = depths[cl]
for cl in tree.get_nonterminals(order="postorder"):
    angle[cl] = sum(angle[c] for c in cl.clades) / len(cl.clades)
rmax = max(radius.values()) or 1.0

def pol(a, r):
    return r * math.cos(a), r * math.sin(a)

def support(cl):
    """bootstrap on 0-1, whether the newick stores 0-1 or 0-100"""
    v = cl.confidence
    if v is None:
        return None
    v = float(v)
    return v / 100.0 if v > 1.5 else v

# ----------------------------------------------------------------------- draw
FIG_W_IN = 7.2
fig = plt.figure(figsize=(FIG_W_IN, 3.80), dpi=300)
fig.patch.set_facecolor(SURFACE)

PANELS = [("a   tips coloured by strain", strain_colour),
          ("b   tips coloured by geographic subregion", region_colour)]

for k, (title, colour_of) in enumerate(PANELS):
    ax = fig.add_axes([0.005 + 0.5 * k, 0.165, 0.49, 0.765])
    ax.set_facecolor(SURFACE); ax.set_aspect("equal"); ax.axis("off")
    for cl in tree.find_clades():
        if cl is tree.root:
            continue
        pa = tree.get_path(cl)
        parent = pa[-2] if len(pa) > 1 else tree.root
        x0, y0 = pol(angle[cl], radius[parent])
        x1, y1 = pol(angle[cl], radius[cl])
        ax.plot([x0, x1], [y0, y1], color=BRANCH, lw=0.28, zorder=2,
                solid_capstyle="round")
    for cl in tree.get_nonterminals():
        if not cl.clades:
            continue
        a0 = min(angle[c] for c in cl.clades)
        a1 = max(angle[c] for c in cl.clades)
        r = radius[cl]
        steps = max(2, int((a1 - a0) / 0.01))
        xs = [r * math.cos(a0 + (a1 - a0) * i / steps) for i in range(steps + 1)]
        ys = [r * math.sin(a0 + (a1 - a0) * i / steps) for i in range(steps + 1)]
        ax.plot(xs, ys, color=BRANCH, lw=0.28, zorder=2, solid_capstyle="round")
    # supported nodes, where the tree carries support values
    sx, sy = [], []
    for cl in tree.get_nonterminals():
        s = support(cl)
        if s is not None and s >= 0.95 and len(cl.get_terminals()) >= 5:
            x, y = pol(angle[cl], radius[cl]); sx.append(x); sy.append(y)
    if sx:
        ax.scatter(sx, sy, s=1.6, color=INK2, zorder=3, linewidths=0)
    tx, ty, tc = [], [], []
    for t in terminals:
        c = colour_of(t.name)
        if c is None:
            continue
        x, y = pol(angle[t], radius[t]); tx.append(x); ty.append(y); tc.append(c)
    ax.scatter(tx, ty, s=5.5, c=tc, zorder=4, linewidths=0)
    # Limits from the drawn extent, not from the radius: after midpoint rooting
    # the tree does not fill its disc, and +/- rmax leaves a blank band under it.
    xs_all = [pol(angle[c], radius[c])[0] for c in tree.find_clades()]
    ys_all = [pol(angle[c], radius[c])[1] for c in tree.find_clades()]
    padx = 0.04 * (max(xs_all) - min(xs_all))
    pady = 0.04 * (max(ys_all) - min(ys_all))
    ax.set_xlim(min(xs_all) - padx, max(xs_all) + padx)
    ax.set_ylim(min(ys_all) - pady, max(ys_all) + pady)
    ax.set_title(title, loc="left", color=INK, fontsize=8.6, pad=3)

    if k == 0:
        items = [("strain " + s, scol[s]) for s in top] + \
                [("other strain", OTHER), ("unassigned", UNASSIGNED)]
    else:
        present = {(meta.get(t.name, {}) or {}).get("subregion", "") for t in terminals}
        items = [(nm, c) for nm, c in REG if nm in present]
    lax = fig.add_axes([0.005 + 0.5 * k, 0.010, 0.49, 0.150])
    lax.axis("off"); lax.set_facecolor(SURFACE)
    lax.legend(handles=[Line2D([], [], marker="o", linestyle="", markersize=3.6,
                               markerfacecolor=c, markeredgecolor="none", label=nm)
                        for nm, c in items],
               loc="upper center", ncol=3, frameon=False, fontsize=7.2,
               handletextpad=0.4, columnspacing=1.1, labelspacing=0.45,
               borderpad=0.0)

os.makedirs(FIG_DIR, exist_ok=True)
for ext in ("pdf", "png"):
    p = os.path.join(FIG_DIR, "Fig_phylogeny_%s_py.%s" % (TAG, ext))
    fig.savefig(p, dpi=600, facecolor=SURFACE)
    print("wrote", p)
