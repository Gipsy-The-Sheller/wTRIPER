#!/usr/bin/env python
"""Compare per-branch SU lengths of TRIPER and CASTER-site on the local 50 reps.

Local benchmark: 10 taxa, 1 Mb, 50 reps.  Exclude the single rep with RF=2
(rep037, rrf=0.143 = 2/14).

TRIPER SU: rooted-triplet Fourier-moment estimator on the local sister
tripartition groups (L, R, sibling).  For every site, aggregate the four
site-pattern classes across leaf triples in the local tripartition, solve the
JC69 Fourier moments M1, M2 from L2, L3, L4, and use
    Delta_SU = (log M1 - log M2) / (2 * gamma),  gamma = 4/3.
This is the SU (substitution units) species-tree branch length implied by the
rooted-triplet site-pattern distribution; it uses the TRIPER local tripartition
and no coalescent-unit scale parameter.  Branches are matched by unrooted
bipartition; when both children of the root are internal, their two rooted
edge estimates are summed to give the unrooted branch length (matching the
unrooted branch length reported by CASTER-site).

CASTER-site SU: ASTER's caster-site branch-length build
(caster-site_branchlength_experimental.exe), default --length SULength.

Outputs:
  bench/su_compare/results_su.csv
  bench/su_compare/repNNN_caster_site.tre
  bench/figs/fig3_triper_vs_castersite_su.{png,pdf}
"""
import csv
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed

import dendropy
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RUN = os.path.join(HERE, "run_sim")
OUT = os.path.join(HERE, "su_compare")
FIGS = os.path.join(HERE, "figs")
CASTER_SITE = r"E:\Codes\ASTER\exe\caster-site_branchlength_experimental.exe"
EXCLUDE = {37}

GAMMA = 4.0 / 3.0
M_MAT = np.array([[-2.0, 3.0, -2.0],
                  [ 2.0,-1.0, -2.0],
                  [-2.0,-1.0,  2.0]])


def read_fasta_list(rd):
    with open(os.path.join(rd, "loci.txt")) as f:
        files = [x.strip() for x in f if x.strip()]
    seqs = {}
    for fn in files:
        path = os.path.join(rd, fn)
        name = None
        buf = []
        with open(path) as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if name is not None:
                        seqs.setdefault(name, bytearray()).extend("".join(buf).encode())
                    name = line[1:].split()[0]
                    buf = []
                else:
                    buf.append(line)
            if name is not None:
                seqs.setdefault(name, bytearray()).extend("".join(buf).encode())
    lut = np.full(256, 255, dtype=np.uint8)
    for i, ch in enumerate(b"ACGT"):
        lut[ch] = i
    enc = {}
    for name, b in seqs.items():
        arr = np.frombuffer(bytes(b), dtype=np.uint8)
        enc[name] = lut[arr]
    n_sites = len(next(iter(enc.values())))
    return enc, n_sites


def split_key(labels, all_labels):
    cl = frozenset(labels)
    co = frozenset(all_labels) - cl
    a = tuple(sorted(cl))
    b = tuple(sorted(co))
    return a if (len(a), a) <= (len(b), b) else b


def leaves_of(node):
    return sorted(t.taxon.label for t in node.leaf_iter())


def group_codes(enc, labels, n_sites):
    # base-count vector per site for the group, shape (n_sites, 4)
    c = np.zeros((n_sites, 4), dtype=np.uint8)
    for lab in labels:
        s = enc[lab]
        for b in range(4):
            c[:, b] += (s == b)
    return c


def fourier_su_edge(enc, left, right, sib, n_sites):
    A = group_codes(enc, left, n_sites).astype(np.int64)
    B = group_codes(enc, right, n_sites).astype(np.int64)
    C = group_codes(enc, sib, n_sites).astype(np.int64)
    sA = A.sum(axis=1)
    sB = B.sum(axis=1)
    sC = C.sum(axis=1)
    L1 = np.zeros(n_sites, dtype=np.int64)
    N1 = np.zeros(n_sites, dtype=np.int64)
    N2 = np.zeros(n_sites, dtype=np.int64)
    N3 = np.zeros(n_sites, dtype=np.int64)
    for s in range(4):
        L1 += A[:, s] * B[:, s] * C[:, s]
        N1 += A[:, s] * B[:, s] * (sC - C[:, s])
        N2 += A[:, s] * C[:, s] * (sB - B[:, s])
        N3 += B[:, s] * C[:, s] * (sA - A[:, s])
    tot = sA * sB * sC
    L4 = tot - L1 - N1 - N2 - N3
    T = float(tot.sum())
    if T <= 0:
        return float("nan")
    l1 = float(L1.sum()) / (4.0 * T)
    l2 = float(N1.sum()) / (12.0 * T)
    l3 = float(N2.sum() + N3.sum()) / (24.0 * T)
    l4 = float(L4.sum()) / (24.0 * T)
    b = 64.0 * np.array([l2, l3, l4]) - 1.0
    try:
        M2, M1, M3 = np.linalg.solve(M_MAT, b)
    except np.linalg.LinAlgError:
        return float("nan")
    if not (M1 > 0 and M2 > 0):
        return float("nan")
    return float((np.log(M1) - np.log(M2)) / (2.0 * GAMMA))


def parse_tree_file(path):
    ns = dendropy.TaxonNamespace()
    return dendropy.Tree.get(path=path, schema="newick", taxon_namespace=ns,
                             suppress_internal_node_taxa=True,
                             preserve_underscores=True)


def internal_splits_from_tree(tree, length_fn=None):
    """Map canonical unrooted internal split -> summed branch length/estimate.
    Edges represented by clades of size 2..n-2; the two root-child edges (if
    both internal) share the same split and are summed."""
    all_labels = sorted(t.label for t in tree.taxon_namespace)
    n = len(all_labels)
    out = {}
    root = tree.seed_node
    for nd in tree.preorder_node_iter():
        if nd is root or nd.is_leaf():
            continue
        labels = leaves_of(nd)
        if 2 <= len(labels) <= n - 2:
            key = split_key(labels, all_labels)
            val = length_fn(nd)
            if val is None or not np.isfinite(val):
                continue
            out[key] = out.get(key, 0.0) + float(val)
    return out


def caster_site_su(rep):
    rd = os.path.join(RUN, "rep%03d" % rep)
    os.makedirs(OUT, exist_ok=True)
    out_tre = os.path.join(OUT, "rep%03d_caster_site.tre" % rep)
    if not (os.path.exists(out_tre) and os.path.getsize(out_tre) > 0):
        subprocess.run([CASTER_SITE, "-t", "2", "-C", "-c", "wtriper.tre",
                        "-i", "loci.txt", "-o", out_tre],
                       cwd=rd, stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL, check=True)
    return parse_tree_file(out_tre)


def process_rep(rep):
    rd = os.path.join(RUN, "rep%03d" % rep)
    enc, n_sites = read_fasta_list(rd)
    triper_tree = parse_tree_file(os.path.join(rd, "wtriper.tre"))
    true_tree = parse_tree_file(os.path.join(rd, "true_species.nwk"))

    root = triper_tree.seed_node
    # TRIPER Fourier SU estimate per rooted internal node (needs sibling).
    triper_edge = {}
    for nd in triper_tree.preorder_node_iter():
        if nd is root or nd.is_leaf():
            continue
        children = list(nd.child_nodes())
        if len(children) != 2:
            continue
        sib = [c for c in nd.parent_node.child_nodes() if c is not nd]
        if not sib:
            continue
        left = leaves_of(children[0])
        right = leaves_of(children[1])
        sibl = leaves_of(sib[0])
        triper_edge[id(nd)] = fourier_su_edge(enc, left, right, sibl, n_sites)

    triper_splits = internal_splits_from_tree(
        triper_tree, length_fn=lambda nd: triper_edge.get(id(nd)))
    true_splits = internal_splits_from_tree(
        true_tree, length_fn=lambda nd: nd.edge_length)
    caster_tree = caster_site_su(rep)
    caster_splits = internal_splits_from_tree(
        caster_tree, length_fn=lambda nd: nd.edge_length)

    rows = []
    for key in sorted(triper_splits.keys(), key=lambda k: (len(k), k)):
        if key not in caster_splits:
            continue
        rows.append({
            "rep": rep,
            "split": "|".join(key),
            "n_side": len(key),
            "su_triper": triper_splits[key],
            "su_caster_site": caster_splits[key],
            "su_true": true_splits.get(key, float("nan")),
        })
    return rows


def make_plot(rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    x = np.array([r["su_triper"] for r in rows], dtype=float)
    y = np.array([r["su_caster_site"] for r in rows], dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    corr = float(np.corrcoef(x, y)[0, 1])
    slope, intercept = np.polyfit(x, y, 1)
    rmse = float(np.sqrt(np.mean((x - y) ** 2)))
    print("n points:", len(x))
    print("Pearson r=%.5f  slope=%.4f  intercept=%.5f  RMSE=%.5f" % (corr, slope, intercept, rmse))
    # also against truth if available
    truth = np.array([r["su_true"] for r in rows], dtype=float)
    m = ok & np.isfinite(truth)
    if m.any():
        xt = truth[m]
        xtr = x[m]
        xca = y[m]
        print("vs true: TRIPER r=%.5f RMSE=%.5f | CASTER-site r=%.5f RMSE=%.5f" % (
            np.corrcoef(xtr, xt)[0, 1],
            np.sqrt(np.mean((xtr - xt) ** 2)),
            np.corrcoef(xca, xt)[0, 1],
            np.sqrt(np.mean((xca - xt) ** 2)),
        ))

    os.makedirs(FIGS, exist_ok=True)
    plt.rcParams.update({
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.8,
    })
    fig, ax = plt.subplots(figsize=(5.2, 5.0))
    lim = max(x.max(), y.max()) * 1.05
    ax.plot([0, lim], [0, lim], color="#8a8a8a", lw=1.0, ls="--", zorder=1, label="y = x")
    ax.scatter(x, y, s=22, color="#0072B2", alpha=0.65, edgecolors="white",
               linewidths=0.4, zorder=2, label="internal branches")
    ax.set_xlim(0, lim)
    ax.set_ylim(0, lim)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("TRIPER SU branch length")
    ax.set_ylabel("CASTER-site SU branch length")
    ax.set_title("Local 49 reps (rep037 excluded): per-branch SU")
    ax.grid(True, color="#ececec", lw=0.6, zorder=0)
    ax.text(0.04, 0.96,
            "n = %d branches\nPearson r = %.4f\nslope = %.3f\nRMSE = %.4f" %
            (len(x), corr, slope, rmse),
            transform=ax.transAxes, va="top", ha="left", fontsize=9,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="white",
                      edgecolor="#d0d0d0", lw=0.6))
    ax.legend(loc="lower right", frameon=False, fontsize=9)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIGS, "fig3_triper_vs_castersite_su." + ext), dpi=300)
    plt.close(fig)


def main():
    os.makedirs(OUT, exist_ok=True)
    reps = [r for r in range(1, 51) if r not in EXCLUDE]
    all_rows = []
    with ProcessPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(process_rep, r): r for r in reps}
        for fu in as_completed(futs):
            r = futs[fu]
            try:
                rows = fu.result()
                all_rows.extend(rows)
                print("rep %03d: %d splits" % (r, len(rows)), flush=True)
            except Exception as e:
                print("rep %03d failed: %r" % (r, e), flush=True)
    all_rows.sort(key=lambda x: (x["rep"], x["n_side"], x["split"]))
    csv_path = os.path.join(OUT, "results_su.csv")
    keys = ["rep", "split", "n_side", "su_triper", "su_caster_site", "su_true"]
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in all_rows:
            w.writerow(r)
    print("wrote", csv_path)
    make_plot(all_rows)


if __name__ == "__main__":
    main()
