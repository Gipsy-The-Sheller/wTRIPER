#!/usr/bin/env python
# Simulation + wTRIPER vs CASTER-site benchmark (draft).
#
#   python run_bench.py sim  --reps 50           # SimPhy + AliSim(HKY)
#   python run_bench.py run  --reps 50 -t 8 -r 8 # time + infer + metrics
#   python run_bench.py all  --reps 50 -t 8 -r 8
#
# Output: bench/results_<tag>.csv

import argparse, csv, math, os, re, shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor, as_completed

import dendropy

HERE = os.path.dirname(os.path.abspath(__file__))
SIMPHY = r"E:\SimPhy\bin\simphy.exe"
IQ     = r"E:\Codes\YRTools\plugins\YR-MPE\YR_MPE\bin\iqtree3\iqtree3"
CASTER = r"E:\Codes\aster2\bin\caster.exe"
WTRIPER = os.path.join(HERE, "bench_wtriper.exe")
MINGW_BIN = r"D:\Program Files\mingw64\bin"
MODEL = "HKY{2.0}+F{0.3,0.2,0.2,0.3}"


def newick_height(nwk):
    i, n, best, cur = 0, len(nwk), 0.0, 0.0
    stack = [0.0]
    while i < n:
        c = nwk[i]
        if c == '(':
            stack.append(cur); cur = 0.0
        elif c == ',':
            cur = stack[-1]
        elif c == ')':
            cur = stack.pop()
        elif c == ':':
            j = i + 1
            while j < n and nwk[j] not in ',();':
                j += 1
            seg = cur + float(nwk[i + 1:j])
            best = max(best, seg)
            i = j
            continue
        i += 1
    return best


def scale_newick(nwk, s):
    return re.sub(r':(\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)',
                  lambda m: ':%.10g' % (float(m.group(1)) * s), nwk)


def strip_locus_suffix(nwk):
    # l_trees.trees leaves are like 7_0 ; s_tree leaves are plain 7
    return re.sub(r'(\d+)_[0-9_]+(?=:)', r'\1', nwk)


def rep_dir(root, rep):
    return os.path.join(root, "rep%03d" % rep)


def simulate_rep(rep, args):
    rd = rep_dir(args.out, rep)
    aln_dir = os.path.join(rd, "aln")
    tdir = os.path.join(rd, "trees")
    loci = [os.path.join(aln_dir, "aln_%05d.fa" % i) for i in range(1, args.loci + 1)]
    if not args.force and all(os.path.exists(f) for f in loci):
        return rd
    if os.path.exists(rd):
        shutil.rmtree(rd)
    os.makedirs(aln_dir); os.makedirs(tdir)
    seed = args.seed_base + rep

    # 1. SimPhy: species tree + locus trees (birth-death, MSC)
    cmd = [SIMPHY, "-rs", "1", "-rl", "f:%d" % args.loci,
           "-sb", "U:1e-7,1e-7", "-sp", "U:200000,200000",
           "-sl", "f:%d" % args.taxa, "-su", "f:1",
           "-cs", str(seed), "-o", "sim", "-v", "1"]
    with open(os.path.join(rd, "simphy.log"), "w") as f:
        subprocess.run(cmd, cwd=rd, stdout=f, stderr=subprocess.STDOUT, check=True)
    sp_path = os.path.join(rd, "sim", "1", "s_tree.trees")
    lt_path = os.path.join(rd, "sim", "1", "l_trees.trees")
    sp = open(sp_path).read().strip().splitlines()[0]
    lts = [x.strip() for x in open(lt_path) if x.strip()]
    if len(lts) != args.loci:
        raise RuntimeError("rep %d: got %d locus trees" % (rep, len(lts)))

    # 2. scale generations -> substitution units with one constant per replicate
    h = newick_height(sp)
    s = args.height / h
    sp_scaled = scale_newick(sp, s)
    open(os.path.join(rd, "true_species.nwk"), "w").write(sp_scaled + "\n")
    for i, line in enumerate(lts, 1):
        open(os.path.join(tdir, "l_%05d.nwk" % i), "w").write(
            strip_locus_suffix(scale_newick(line, s)) + "\n")

    # 3. AliSim HKY along each locus tree
    list_lines = ["aln/aln_%05d.fa" % i for i in range(1, args.loci + 1)]
    open(os.path.join(rd, "loci.txt"), "w").write("\n".join(list_lines) + "\n")

    def sim_one(i):
        f = "%05d" % i
        cmd = [IQ, "--alisim", "aln/aln_" + f,
               "-t", "trees/l_%s.nwk" % f,
               "-m", MODEL, "--length", str(args.length),
               "--no-unaligned", "--seed", str(seed * 1000 + i),
               "-pre", "aln/p_" + f, "-quiet", "-af", "fasta"]
        subprocess.run(cmd, cwd=rd, stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL, check=True)

    with ThreadPoolExecutor(max_workers=args.sim_parallel) as ex:
        futs = [ex.submit(sim_one, i) for i in range(1, args.loci + 1)]
        for fu in futs:
            fu.result()
    missing = [f for f in loci if not os.path.exists(f)]
    if missing:
        raise RuntimeError("rep %d: missing %d alignments" % (rep, len(missing)))
    return rd


# ------------------------- tree metrics -------------------------

def parse_tree(nwk, ns, rooted):
    return dendropy.Tree.get(data=nwk, schema="newick", taxon_namespace=ns,
                             suppress_internal_node_taxa=True,
                             preserve_underscores=True)


def rel_rf(true_nwk, est_nwk, n):
    ns = dendropy.TaxonNamespace()
    t0 = parse_tree(true_nwk, ns, True)
    t1 = parse_tree(est_nwk, ns, True)
    t0.encode_bipartitions()
    t1.encode_bipartitions()
    rf = dendropy.calculate.treecompare.symmetric_difference(t0, t1)
    return rf, rf / (2.0 * (n - 3)) if n > 3 else 0.0


def _split_key(clade, all_taxa):
    comp = all_taxa - clade
    a = tuple(sorted(clade)); b = tuple(sorted(comp))
    return a if a <= b else b


class UnrootedLayout:
    """Suppressed unrooted graph of a rooted binary dendropy tree.
    Root position = edge between the two children of the root; every
    non-root node v gives edge (v, parent(v)), except root children edges
    collapse into the root edge."""
    def __init__(self, tree):
        self.tree = tree
        all_taxa = frozenset(t.label for t in tree.taxon_namespace)
        self.all_taxa = all_taxa
        root = tree.seed_node
        self.root = root
        nodes = list(tree.preorder_node_iter())
        self.id = {}
        for nd in nodes:
            if nd is root:
                continue
            self.id[nd] = len(self.id)
        self.nv = len(self.id)
        self.adj = [[] for _ in range(self.nv)]
        self.edge_split = {}
        self.edge_of_split = {}

        def leaves(nd):
            return frozenset(t.taxon.label for t in nd.leaf_iter())

        root_children = list(root.child_nodes())
        if len(root_children) != 2:
            raise ValueError("root is not bifurcating")
        c1, c2 = root_children
        self.clade = {}
        for nd in nodes:
            if nd is not root:
                self.clade[nd] = leaves(nd)
        self.root_split = _split_key(self.clade[c1], all_taxa)
        # root edge
        u, v = self.id[c1], self.id[c2]
        self.add_edge(u, v, self.root_split)
        self.root_edge = (min(u, v), max(u, v))
        for nd in nodes:
            if nd is root or nd is c1 or nd is c2:
                continue
            p = nd.parent_node
            if p is root:
                continue
            u, v = self.id[nd], self.id[p]
            self.add_edge(u, v, _split_key(self.clade[nd], all_taxa))
        self.n_edges = len(self.edge_split)

    def add_edge(self, u, v, key):
        self.adj[u].append(v); self.adj[v].append(u)
        self.edge_split[(min(u, v), max(u, v))] = key
        self.edge_of_split[key] = (min(u, v), max(u, v))

    def edge_distance(self, e1, e2):
        if e1 == e2:
            return 0
        # line-graph BFS
        edges = list(self.edge_of_split.values())
        idx = {e: i for i, e in enumerate(edges)}
        inc = {}
        for i, (u, v) in enumerate(edges):
            inc.setdefault(u, []).append(i)
            inc.setdefault(v, []).append(i)
        from collections import deque
        dist = [-1] * len(edges)
        s = idx[e1]; dist[s] = 0
        q = deque([s])
        while q:
            i = q.popleft()
            if edges[i] == e2:
                return dist[i]
            u, v = edges[i]
            for w in (u, v):
                for j in inc[w]:
                    if dist[j] < 0:
                        dist[j] = dist[i] + 1
                        q.append(j)
        return None


def root_distance(true_nwk, est_nwk):
    """Edge-step distance between estimated root edge and true root edge on
    the estimated unrooted tree.  Defined only when the true root split is an
    edge of the estimated tree (in particular when unrooted topologies match)."""
    ns = dendropy.TaxonNamespace()
    tt = parse_tree(true_nwk, ns, True)
    et = parse_tree(est_nwk, ns, True)
    lt = UnrootedLayout(tt)
    le = UnrootedLayout(et)
    key = lt.root_split
    if key not in le.edge_of_split:
        return None
    target = le.edge_of_split[key]
    return le.edge_distance(le.root_edge, target)


def full_metrics(rd, n):
    true_nwk = open(os.path.join(rd, "true_species.nwk")).read().strip()
    ct = open(os.path.join(rd, "caster.tre")).read().strip()
    wt = open(os.path.join(rd, "wtriper.tre")).read().strip()
    rf_c, rrf_c = rel_rf(true_nwk, ct, n)
    rf_w, rrf_w = rel_rf(true_nwk, wt, n)
    rd_w = root_distance(true_nwk, wt)
    return dict(rf_caster=rf_c, rrf_caster=rrf_c,
                rf_wtriper=rf_w, rrf_wtriper=rrf_w,
                root_dist_wtriper=("" if rd_w is None else rd_w))


def run_rep(rep, args):
    rd = rep_dir(args.out, rep)
    env = os.environ.copy()
    env["PATH"] = MINGW_BIN + os.pathsep + env.get("PATH", "")
    res = dict(rep=rep)

    t0 = time.perf_counter()
    subprocess.run([CASTER, "-i", "loci.txt", "-o", "caster.tre",
                    "--no-log", "--verbose", "0", "-t", str(args.threads)],
                   cwd=rd, env=env, stdout=subprocess.DEVNULL,
                   stderr=subprocess.DEVNULL, check=True)
    res["time_caster"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    with open(os.path.join(rd, "wtriper.tre"), "w") as fout:
        subprocess.run([WTRIPER, "loci.txt", "-t", str(args.threads),
                        "-r", str(args.starts),
                        "--seed", str(args.seed_base + rep)],
                       cwd=rd, stdout=fout, stderr=subprocess.DEVNULL, check=True)
    res["time_wtriper"] = time.perf_counter() - t0

    res.update(full_metrics(rd, args.taxa))
    return res


def summarize(rows):
    import statistics as st
    def col(k):
        vals = []
        for r in rows:
            v = r.get(k, "")
            if v != "" and v is not None:
                try: vals.append(float(v))
                except: pass
        return vals
    print("n reps:", len(rows))
    for k in ["time_caster", "time_wtriper", "rrf_caster", "rrf_wtriper",
              "root_dist_wtriper"]:
        vals = col(k)
        if vals:
            print("%-22s mean=%.4f median=%.4f max=%.4f  (n=%d)" % (
                k, st.mean(vals), st.median(vals), max(vals), len(vals)))
    rc = col("rrf_caster"); rw = col("rrf_wtriper")
    if rc and rw:
        print("exact topology caster=%.1f%% wtriper=%.1f%%" % (
            100.0 * sum(1 for x in rc if x == 0) / len(rc),
            100.0 * sum(1 for x in rw if x == 0) / len(rw)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["sim", "run", "all"])
    ap.add_argument("--reps", type=int, default=50)
    ap.add_argument("--taxa", type=int, default=10)
    ap.add_argument("--loci", type=int, default=100)
    ap.add_argument("--length", type=int, default=10000)
    ap.add_argument("--height", type=float, default=0.15)
    ap.add_argument("--seed-base", type=int, default=20261222)
    ap.add_argument("--out", default=os.path.join(HERE, "run_sim"))
    ap.add_argument("--sim-parallel", type=int, default=16)
    ap.add_argument("--threads", "-t", type=int, default=8)
    ap.add_argument("--starts", "-r", type=int, default=8)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--reps-list", default="")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    reps = list(range(1, args.reps + 1))
    if args.reps_list:
        reps = [int(x) for x in args.reps_list.split(",")]

    if args.cmd in ("sim", "all"):
        t0 = time.perf_counter()
        with ThreadPoolExecutor(max_workers=2) as ex:
            futs = [ex.submit(simulate_rep, r, args) for r in reps]
            for fu in as_completed(futs):
                fu.result()
        print("simulation done in %.1fs" % (time.perf_counter() - t0))

    if args.cmd in ("run", "all"):
        rows = []
        for r in reps:
            row = run_rep(r, args)
            rows.append(row)
            print("rep %03d: t_c=%.2f t_w=%.2f rrf_c=%.3f rrf_w=%.3f root=%s" % (
                r, row["time_caster"], row["time_wtriper"],
                row["rrf_caster"], row["rrf_wtriper"],
                row["root_dist_wtriper"]), flush=True)
        csv_path = os.path.join(args.out, "results.csv")
        keys = ["rep", "time_caster", "time_wtriper", "rf_caster", "rrf_caster",
                "rf_wtriper", "rrf_wtriper", "root_dist_wtriper"]
        with open(csv_path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            for row in rows:
                w.writerow({k: row.get(k, "") for k in keys})
        summarize(rows)
        print("wrote", csv_path)


if __name__ == "__main__":
    main()
