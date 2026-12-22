#!/usr/bin/env python3
import csv, os, sys, statistics as st

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import dendropy
import run_bench_linux as rb

ROOT = sys.argv[1] if len(sys.argv) > 1 else "/nfs/hot/agent/zjx/wtriper_bench/run_50taxa"
N = 50

def read_ms(p):
    try:
        return int(open(p).read().strip()) / 1000.0
    except Exception:
        return None

rows = []
for rep in range(1, 51):
    d = os.path.join(ROOT, "rep%03d" % rep)
    true_nwk = open(os.path.join(d, "true_species.nwk")).read().strip()
    row = {"rep": rep}
    row["time_caster"] = read_ms(os.path.join(d, "time_caster_ms.txt"))
    row["time_triper"] = read_ms(os.path.join(d, "time_triper_ms.txt"))
    row["time_wtriper"] = read_ms(os.path.join(d, "time_wtriper_ms.txt"))
    for method, fname in (("caster", "caster.tre"), ("triper", "triper.tre"), ("wtriper", "wtriper.tre")):
        p = os.path.join(d, fname)
        if os.path.exists(p) and os.path.getsize(p) > 0:
            est = open(p).read().strip()
            try:
                rf, rrf = rb.rel_rf(true_nwk, est, N)
                row["rf_" + method] = rf
                row["rrf_" + method] = rrf
            except Exception as e:
                row["rf_" + method] = ""
                row["rrf_" + method] = ""
                print("metric error rep", rep, method, e, file=sys.stderr)
            if method in ("triper", "wtriper"):
                try:
                    rd = rb.root_distance(true_nwk, est)
                    row["rootdist_" + method] = "" if rd is None else rd
                except Exception:
                    row["rootdist_" + method] = ""
    rows.append(row)

csv_path = os.path.join(ROOT, "results_50taxa.csv")
keys = ["rep", "time_caster", "time_triper", "time_wtriper",
        "rf_caster", "rrf_caster", "rf_triper", "rrf_triper",
        "rf_wtriper", "rrf_wtriper",
        "rootdist_triper", "rootdist_wtriper"]
with open(csv_path, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=keys)
    w.writeheader()
    for r in rows:
        w.writerow({k: r.get(k, "") for k in keys})

def vals(k):
    return [float(r[k]) for r in rows if r.get(k, "") not in ("", None)]

print("n reps:", len(rows))
for k in ("time_caster", "time_triper", "time_wtriper",
          "rrf_caster", "rrf_triper", "rrf_wtriper",
          "rootdist_triper", "rootdist_wtriper"):
    v = vals(k)
    if v:
        print("%-18s n=%d mean=%.4f median=%.4f sd=%.4f min=%.4f max=%.4f" % (
            k, len(v), st.mean(v), st.median(v), st.stdev(v) if len(v) > 1 else 0, min(v), max(v)))
for m in ("caster", "triper", "wtriper"):
    v = vals("rrf_" + m)
    if v:
        print("%s exact RF=0: %d/%d" % (m, sum(1 for x in v if x == 0), len(v)))
print("wrote", csv_path)
