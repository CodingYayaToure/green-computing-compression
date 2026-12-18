#!/usr/bin/env python3
"""Figures de la campagne complémentaire (bornes d'erreur, erreur du produit, Gauss régularisé).

Usage :
    python3 plot_complements.py donnees/summary.csv donnees/complements [dossier_sortie]

Entrées :
    donnees/summary.csv                        campagne principale (e = 1e-4, brut, zfp, SZ3)
    donnees/complements/bornes_summary.csv     e = 1e-2, 1e-3, 1e-6 (n = 128, 512)
    donnees/complements/gauss_shift_summary.csv Gauss sur A + n·I (brut, zfp, SZ3)
    donnees/complements/matmul_check_bench.csv erreur relative du produit (--check)
Sorties (PNG 200 dpi + PDF) :
    fig9_bornes_qualite    taux vs PSNR, erreur vs borne, erreur Cholesky vs PSNR
    fig10_bornes_cout      surcoût en temps vs borne (n = 128 et 512)
    fig11_gauss_regularise Gauss sur A + n·I : erreur et surcoût énergétique vs n
et complements_chiffres.csv.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

COMPS = [("zfp", "zfp", "#0072B2", "s"), ("sz3", "SZ3", "#D55E00", "^")]
NS = [64, 128, 256, 512]
EBS = [1e-6, 1e-4, 1e-3, 1e-2]

plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "legend.fontsize": 8,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.spines.top": False,
    "axes.spines.right": False, "savefig.bbox": "tight", "pdf.fonttype": 42,
})


def save(fig, out, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(out, f"{name}.{ext}"), dpi=200)
    plt.close(fig)


def eb_axis(ax):
    ax.set_xscale("log")
    ax.set_xticks(EBS)
    ax.set_xticklabels(["10⁻⁶", "10⁻⁴", "10⁻³", "10⁻²"])
    ax.minorticks_off()
    ax.set_xlabel("borne relative e")


def main(main_summary, comp_dir, out):
    os.makedirs(out, exist_ok=True)
    m = pd.read_csv(main_summary)
    b = pd.read_csv(os.path.join(comp_dir, "bornes_summary.csv"))
    g = pd.read_csv(os.path.join(comp_dir, "gauss_shift_summary.csv"))
    c = pd.read_csv(os.path.join(comp_dir, "matmul_check_bench.csv"))
    # toutes les bornes : 1e-4 vient de la campagne principale
    allb = pd.concat([m[(m.compressor != "none") & m.n.isin([128, 512])], b], ignore_index=True)
    allb["rel_eb"] = allb.rel_eb.astype(float)
    raw = m[m.compressor == "none"].set_index(["algo", "n"])

    # 9. Qualité selon la borne
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.4))
    ax = axes[0]
    for comp, lab, col, mk in COMPS:
        for algo, mat, ls in [("matmul", "bloc brut", "-"), ("cholesky", "SPD", "--")]:
            d = allb[(allb.algo == algo) & (allb.compressor == comp) & (allb.n == 512)].sort_values("rel_eb")
            ax.plot(d.psnr_db, d.ratio, ls=ls, marker=mk, ms=4, color=col, label=f"{lab}, {mat}")
            for _, r in d.iterrows():
                ax.annotate(f"{r.rel_eb:.0e}".replace("e-0", "e-"), (r.psnr_db, r.ratio), fontsize=6,
                            color=col, xytext=(3, 2), textcoords="offset points")
    ax.set_yscale("log")
    ax.set_xlabel("PSNR de Ã (dB)")
    ax.set_ylabel("taux de compression")
    ax.set_title("Taux et qualité, n = 512")
    ax.legend(frameon=False, fontsize=7)
    ax.grid(True, alpha=0.25)

    ax = axes[1]
    for comp, lab, col, mk in COMPS:
        d = c[(c.compressor == comp) & (c.n == 512)].sort_values("rel_eb")
        ax.plot(d.rel_eb, d.prod_rel_err, "-", marker=mk, ms=4, color=col, label=f"{lab}, produit (erreur rel.)")
        d = allb[(allb.algo == "cholesky") & (allb.compressor == comp) & (allb.n == 512)].sort_values("rel_eb")
        ax.plot(d.rel_eb, d.err_x_inf, "--", marker=mk, ms=4, color=col, label=f"{lab}, Cholesky ‖x − 1‖∞")
        d = allb[(allb.algo == "gauss") & (allb.compressor == comp) & (allb.n == 512)].sort_values("rel_eb")
        ax.plot(d.rel_eb, d.err_x_inf, ":", marker=mk, ms=4, color=col, alpha=0.6, label=f"{lab}, Gauss brut ‖x − 1‖∞")
    ax.set_yscale("log")
    eb_axis(ax)
    ax.set_ylabel("erreur")
    ax.set_title("Erreur selon la borne, n = 512")
    ax.legend(frameon=False, fontsize=6, loc="upper left")
    ax.grid(True, alpha=0.25)

    ax = axes[2]
    for comp, lab, col, mk in COMPS:
        for n, fill in [(128, "none"), (512, None)]:
            d = allb[(allb.algo == "cholesky") & (allb.compressor == comp) & (allb.n == n)].sort_values("psnr_db")
            ax.plot(d.psnr_db, d.err_x_inf, "-", marker=mk, ms=4, color=col,
                    mfc=fill if fill else col, label=f"{lab}, n = {n}")
    ax.set_yscale("log")
    ax.set_xlabel("PSNR de Ã (dB)")
    ax.set_ylabel("Cholesky ‖x − 1‖∞")
    ax.set_title("À PSNR égal, même erreur")
    ax.legend(frameon=False, fontsize=7)
    ax.grid(True, alpha=0.25)
    fig.suptitle("Effet de la borne d'erreur (e = 10⁻⁶ à 10⁻²) sur le taux, la qualité et la précision", y=1.03)
    fig.tight_layout()
    save(fig, out, "fig9_bornes_qualite")

    # 10. Coût selon la borne : surcoût en temps (référence brute de la campagne principale)
    allb["surcout_temps"] = [r.time_per_rep_s_mean / raw.loc[(r.algo, r.n), "time_per_rep_s_mean"]
                             for r in allb.itertuples()]
    fig, axes = plt.subplots(1, 3, figsize=(10, 3.2), sharey=True)
    for ax, algo, title in zip(axes, ["matmul", "gauss", "cholesky"],
                               ["Produit matriciel A·A", "Gauss (bloc brut)", "Cholesky (A = BᵀB + n·I)"]):
        for comp, lab, col, mk in COMPS:
            for n, ls, fill in [(128, "--", "none"), (512, "-", None)]:
                d = allb[(allb.algo == algo) & (allb.compressor == comp) & (allb.n == n)].sort_values("rel_eb")
                ax.plot(d.rel_eb, d.surcout_temps, ls=ls, marker=mk, ms=4, color=col,
                        mfc=fill if fill else col, label=f"{lab}, n = {n}")
        ax.axhline(1, color="0.5", lw=0.8)
        eb_axis(ax)
        ax.set_title(title)
        ax.grid(True, alpha=0.25)
    axes[0].set_ylabel("temps compressé / temps brut")
    axes[0].legend(frameon=False, fontsize=7, loc="upper right")
    fig.suptitle("Surcoût en temps par répétition selon la borne : plus la borne est serrée, plus la compression coûte", y=1.03)
    save(fig, out, "fig10_bornes_cout")

    # 11. Gauss régularisé (A + n·I), même campagne pour brut et compressé
    graw = g[g.compressor == "none"].set_index("n")
    fig, axes = plt.subplots(1, 2, figsize=(8.5, 3.3))
    ax = axes[0]
    for comp, lab, col, mk in COMPS:
        d = g[g.compressor == comp].sort_values("n")
        ax.plot(d.n, d.err_x_inf, "-", marker=mk, ms=4, color=col, label=f"{lab}, A + n·I")
        d = m[(m.algo == "gauss") & (m.compressor == comp)].sort_values("n")
        ax.plot(d.n, d.err_x_inf, ":", marker=mk, ms=4, color=col, alpha=0.5, label=f"{lab}, bloc brut")
    d = graw.sort_index()
    ax.plot(d.index, d.err_x_inf, "-", marker="o", ms=4, color="black", label="brut, A + n·I")
    ax.set_yscale("log")
    ax.set_title("Erreur de la solution (e = 10⁻⁴)")
    ax.set_ylabel("‖x − 1‖∞")
    ax.legend(frameon=False, fontsize=7, ncol=2, loc="center right")
    ax = axes[1]
    rows = []
    for comp, lab, col, mk in COMPS:
        d = g[g.compressor == comp].sort_values("n")
        r0 = graw.loc[d.n]
        ratio = d.energy_per_rep_j_mean.values / r0.energy_per_rep_j_mean.values
        err = ratio * np.hypot(d.energy_per_rep_j_std.values / d.energy_per_rep_j_mean.values,
                               r0.energy_per_rep_j_std.values / r0.energy_per_rep_j_mean.values)
        ax.errorbar(d.n, ratio, yerr=err, marker=mk, ms=4, capsize=3, color=col, label=lab)
        for n, rr, ee, t in zip(d.n, ratio, err, d.time_per_rep_s_mean.values / r0.time_per_rep_s_mean.values):
            rows.append(dict(serie="gauss_shift", compressor=comp, n=n, rel_eb=1e-4,
                             surcout_energie=rr, surcout_energie_err=ee, surcout_temps=t))
    ax.axhline(1, color="0.5", lw=0.8)
    ax.set_yscale("log")
    ax.set_title("Surcoût énergétique compressé / brut")
    ax.set_ylabel("énergie compressé / brut")
    ax.legend(frameon=False)
    for ax in axes:
        ax.set_xscale("log", base=2)
        ax.set_xticks(NS)
        ax.set_xticklabels([str(n) for n in NS])
        ax.minorticks_off()
        ax.set_xlabel("taille n (matrice n × n)")
        ax.grid(True, alpha=0.25)
    axes[1].set_yticks([1, 2, 3, 5])
    axes[1].set_yticklabels(["1", "2", "3", "5"])
    fig.suptitle("Gauss sur A + n·I (diagonale dominante) : la compression devient utilisable", y=1.03)
    fig.tight_layout()
    save(fig, out, "fig11_gauss_regularise")

    keep = allb[["algo", "compressor", "n", "rel_eb", "ratio", "psnr_db", "err_x_inf",
                 "time_per_rep_s_mean", "energy_per_rep_j_mean", "surcout_temps"]].copy()
    keep["serie"] = "bornes"
    pe = c[["compressor", "n", "rel_eb", "prod_rel_err"]].assign(algo="matmul", serie="matmul_check")
    out_df = pd.concat([keep, pe, pd.DataFrame(rows).assign(algo="gauss")], ignore_index=True)
    out_df.to_csv(os.path.join(out, "complements_chiffres.csv"), index=False, float_format="%.6g")
    print(f"figures écrites dans {out}")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2],
         sys.argv[3] if len(sys.argv) > 3 else os.path.dirname(os.path.abspath(__file__)))
