#!/usr/bin/env python
# Make the two 50-rep benchmark figures.
#   python make_figures.py
# Reads bench/run_sim/results.csv (+ per-rep trees for the optional CASTER
# arbitrary-root panel) and writes bench/figs/*.png / *.pdf.

import csv, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "figs")
os.makedirs(FIG, exist_ok=True)

SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK2 = "#52514e"
GRID = "#e5e4df"
BLUE = "#2a78d6"     # CASTER-site
ORANGE = "#eb6834"   # wTRIPER

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "figure.facecolor": SURFACE,
    "axes.facecolor": SURFACE,
    "savefig.facecolor": SURFACE,
    "text.color": INK,
    "axes.labelcolor": INK,
    "xtick.color": INK2,
    "ytick.color": INK2,
    "axes.edgecolor": INK2,
    "axes.linewidth": 0.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.major.size": 3,
    "ytick.major.size": 3,
})


def load_rows():
    with open(os.path.join(HERE, "run_sim", "results.csv")) as f:
        rows = list(csv.DictReader(f))
    rows.sort(key=lambda r: int(r["rep"]))
    return rows


def soft_grid(ax, axis="y"):
    ax.grid(axis=axis, color=GRID, linewidth=0.7, zorder=0)
    ax.set_axisbelow(True)


def fig1(rows):
    tc = np.array([float(r["time_caster"]) for r in rows])
    tw = np.array([float(r["time_wtriper"]) for r in rows])
    ec = np.array([float(r["rrf_caster"]) for r in rows])
    ew = np.array([float(r["rrf_wtriper"]) for r in rows])

    fig, ax = plt.subplots(figsize=(6.9, 4.7))
    fig.subplots_adjust(left=0.115, right=0.975, top=0.855, bottom=0.135)

    # scatter: x = wall-clock time, y = species-tree error (relative RF)
    for x, y, c in ((tc, ec, BLUE), (tw, ew, ORANGE)):
        ax.scatter(x, y, s=28, color=c, edgecolor=SURFACE,
                   linewidth=0.5, alpha=0.86, zorder=3)

    soft_grid(ax, axis="both")
    ax.set_xlim(0, 18.2)
    ax.set_ylim(-0.008, 0.168)
    ax.set_yticks([0, 0.05, 0.10, 1.0 / 7.0])
    ax.set_yticklabels(["0", "0.05", "0.10", "0.143"])
    ax.set_xlabel("Wall-clock time (s)")
    ax.set_ylabel("Species-tree error (relative RF)")
    ax.set_title("Wall-clock time vs species-tree error  (50 replicates)",
                 loc="left", pad=12, fontsize=11)

    # centroids (mean of x and mean of y for each method)
    cents = [
        (tc.mean(), ec.mean(), BLUE, "CASTER-site", 0.038),
        (tw.mean(), ew.mean(), ORANGE, "wTRIPER", 0.064),
    ]
    for cx, cy, c, name, ty in cents:
        ax.scatter([cx], [cy], marker="D", s=115, color=c,
                   edgecolor=SURFACE, linewidth=1.2, zorder=6)
        ax.annotate(
            "%s centroid\n(%.2f s, %.4f)" % (name, cx, cy),
            xy=(cx, cy), xytext=(cx, ty), textcoords="data",
            ha="center", va="bottom", fontsize=8.4, color=INK,
            linespacing=1.25,
            arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8,
                            shrinkA=1.5, shrinkB=4))

    # annotate the single non-zero error replicate
    ax.annotate("rep 37 (both): RF = 2 → 0.143",
                xy=(6.52, 1.0 / 7.0), xytext=(6.35, 0.128),
                ha="center", va="top", fontsize=8.2, color=INK2,
                arrowprops=dict(arrowstyle="-", color=INK2, lw=0.7,
                                shrinkA=1, shrinkB=3))

    handles = [
        Line2D([0], [0], marker="o", linestyle="", markerfacecolor=BLUE,
               markeredgecolor=BLUE, markersize=7, label="CASTER-site"),
        Line2D([0], [0], marker="o", linestyle="", markerfacecolor=ORANGE,
               markeredgecolor=ORANGE, markersize=7, label="wTRIPER"),
    ]
    fig.legend(handles=handles, loc="upper center", ncol=2, frameon=False,
               bbox_to_anchor=(0.5, 0.995), fontsize=9.5, handletextpad=0.4,
               columnspacing=1.6)

    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG, "fig1_wallclock_vs_error." + ext),
                    dpi=300, bbox_inches="tight")
    plt.close(fig)


def fig2(rows):
    # wTRIPER root distance (all zero) + CASTER-site arbitrary Newick root distance
    rd_w = [float(r["root_dist_wtriper"]) for r in rows]

    # CASTER-site Newick root distance: import the metric from run_bench.py
    sys.path.insert(0, HERE)
    import run_bench as rb
    rd_c = []
    for r in rows:
        d = os.path.join(HERE, "run_sim", "rep%03d" % int(r["rep"]))
        tr = open(os.path.join(d, "true_species.nwk")).read().strip()
        ct = open(os.path.join(d, "caster.tre")).read().strip()
        v = rb.root_distance(tr, ct)
        if v is not None:
            rd_c.append(v)

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(8.4, 4.4), sharey=True,
        gridspec_kw=dict(wspace=0.12))

    # ---------------- A: wTRIPER ----------------
    # all 50 values are exactly 0 -> degenerate violin.  Draw the KDE-at-zero
    # shape (small display bandwidth) plus jittered scatter at y = 0.
    y = np.linspace(0, 1.5, 400)
    w = 0.34 * np.exp(-0.5 * (y / 0.26) ** 2)
    ax1.fill_betweenx(y, -w, w, facecolor=to_rgba(ORANGE, 0.22),
                      edgecolor=ORANGE, linewidth=1.1, zorder=1)
    rng = np.random.default_rng(11)
    xj = rng.uniform(-0.27, 0.27, len(rd_w))
    ax1.scatter(xj, rd_w, s=24, color=ORANGE, edgecolor=SURFACE,
                linewidth=0.5, alpha=0.95, zorder=3)
    ax1.axhline(0, color=GRID, linewidth=0.9, zorder=0)
    soft_grid(ax1)
    ax1.set_xlim(-0.62, 0.62)
    ax1.set_ylim(-0.22, 4.35)
    ax1.set_xticks([0])
    ax1.set_xticklabels(["wTRIPER"], fontsize=9.5)
    ax1.set_yticks([0, 1, 2, 3, 4])
    ax1.set_ylabel("Root-position distance (edges)")
    ax1.set_title("A   wTRIPER (estimated root)", loc="left", pad=10, fontsize=11)
    ax1.text(0.0, 4.05,
             "50 / 50 replicates: distance = 0",
             ha="center", va="top", fontsize=9.5, color=INK)
    ax1.text(0.0, 3.62,
             "degenerate violin (all values at 0)",
             ha="center", va="top", fontsize=8.0, color=INK2)

    # ---------------- B: CASTER-site arbitrary Newick root ----------------
    vp = ax2.violinplot([rd_c], positions=[0], widths=0.50,
                        showmeans=False, showextrema=False, bw_method=0.28)
    for body in vp["bodies"]:
        body.set_facecolor(to_rgba(BLUE, 0.20))
        body.set_edgecolor(BLUE)
        body.set_linewidth(1.1)
    xj2 = rng.uniform(-0.18, 0.18, len(rd_c))
    ax2.scatter(xj2, rd_c, s=22, color=BLUE, edgecolor=SURFACE,
                linewidth=0.45, alpha=0.9, zorder=3)
    ax2.axhline(0, color=GRID, linewidth=0.9, zorder=0)
    soft_grid(ax2)
    ax2.set_xlim(-0.62, 0.62)
    ax2.set_xticks([0])
    ax2.set_xticklabels(["CASTER-site"], fontsize=9.5)
    ax2.set_title("B   CASTER-site (unrooted; arbitrary Newick root)",
                  loc="left", pad=10, fontsize=10.2)

    fig.text(0.5, -0.035,
             "Panel B is a reference only: CASTER-site is unrooted, so its Newick root is arbitrary rather than an estimate.",
             ha="center", va="top", fontsize=8.0, color=INK2)

    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG, "fig2_root_distance." + ext),
                    dpi=300, bbox_inches="tight")
    plt.close(fig)


def summary(rows):
    tc = np.array([float(r["time_caster"]) for r in rows])
    tw = np.array([float(r["time_wtriper"]) for r in rows])
    ec = np.array([float(r["rrf_caster"]) for r in rows])
    ew = np.array([float(r["rrf_wtriper"]) for r in rows])
    print("n =", len(rows))
    print("CASTER-site time: mean %.3f median %.3f sd %.3f range [%.2f, %.2f]" % (
        tc.mean(), np.median(tc), tc.std(ddof=1), tc.min(), tc.max()))
    print("wTRIPER time:     mean %.3f median %.3f sd %.3f range [%.2f, %.2f]" % (
        tw.mean(), np.median(tw), tw.std(ddof=1), tw.min(), tw.max()))
    print("paired ratio wTRIPER/CASTER: median %.3f mean %.3f" % (
        np.median(tw / tc), np.mean(tw / tc)))
    print("relative RF: CASTER mean %.4f; wTRIPER mean %.4f; exact %d/%d both" % (
        ec.mean(), ew.mean(), int((ec == 0).sum()), len(rows)))
    print("root distance wTRIPER: all zero =", all(float(r["root_dist_wtriper"]) == 0 for r in rows))


if __name__ == "__main__":
    rows = load_rows()
    fig1(rows)
    fig2(rows)
    summary(rows)
    print("wrote", FIG)
