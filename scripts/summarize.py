#!/usr/bin/env python3
"""Agrège une campagne : énergie PowerJoular (processus) + ligne gc_bench de chaque run.

Usage : python3 scripts/summarize.py results/<campagne>
Écrit  <campagne>/runs.csv (un run par ligne) et <campagne>/summary.csv
(moyenne et écart-type par algo / compresseur / n, énergie de base soustraite).
Énergie d'un run = somme des puissances "CPU Power" du fichier pj-<PID>.csv
(un échantillon par seconde, valeurs -1 ignorées).
"""
import csv, glob, os, statistics as st, sys


def energy_of(run_dir):
    files = [f for f in glob.glob(os.path.join(run_dir, "pj.csv-*.csv")) + glob.glob(os.path.join(run_dir, "pj-*.csv"))]
    if not files:
        return None, 0
    e, k = 0.0, 0
    with open(files[0]) as fh:
        for row in csv.DictReader(fh):
            p = float(row["CPU Power"])
            if p >= 0:
                e += p          # W x 1 s = J
                k += 1
    return e, k


def main(root):
    runs = []
    for d in sorted(glob.glob(os.path.join(root, "run_*"))):
        bench = os.path.join(d, "bench.csv")
        if not os.path.exists(bench):
            continue
        with open(bench) as fh:
            row = list(csv.DictReader(fh))[-1]
        row["run"] = os.path.basename(d)
        row["energy_j"], row["samples"] = energy_of(d)
        runs.append(row)
    if not runs:
        sys.exit("aucun run trouvé")
    keys = list(runs[0].keys())
    with open(os.path.join(root, "runs.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(runs)

    groups = {}
    for r in runs:
        k = (r["algo"], r["compressor"], r["strategy"], int(r["n"]), r["rel_eb"])
        groups.setdefault(k, {"meas": [], "base": []})
        groups[k]["base" if int(r["reps"]) == 0 else "meas"].append(r)

    out = []
    for k, g in sorted(groups.items()):
        base = [r["energy_j"] for r in g["base"] if r["energy_j"] is not None]
        e0 = st.mean(base) if base else 0.0
        epr, tpr = [], []
        for r in g["meas"]:
            if r["energy_j"] is None or r["status"] != "ok":
                continue
            reps = int(r["reps"])
            epr.append((r["energy_j"] - e0) / reps)
            tpr.append(float(r["per_rep_s"]))
        if not epr:
            continue
        last = g["meas"][-1]
        sd = lambda v: st.stdev(v) if len(v) > 1 else 0.0
        out.append({
            "algo": k[0], "compressor": k[1], "strategy": k[2], "n": k[3], "rel_eb": k[4],
            "runs": len(epr), "energy_per_rep_j_mean": st.mean(epr), "energy_per_rep_j_std": sd(epr),
            "time_per_rep_s_mean": st.mean(tpr), "time_per_rep_s_std": sd(tpr),
            "baseline_j": e0, "ratio": last["ratio"], "psnr_db": last["psnr_db"],
            "err_x_inf": last["err_x_inf"], "residual": last["residual"], "prod_rel_err": last["prod_rel_err"],
        })
    with open(os.path.join(root, "summary.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
    print(f"{len(runs)} runs, {len(out)} configurations -> {root}/summary.csv")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "results")
