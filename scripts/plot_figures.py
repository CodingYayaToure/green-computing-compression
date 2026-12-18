#!/usr/bin/env python3
"""Figures du rapport Green Computing (campagne CESM-ATM CLDHGH).

Usage :
    python3 plot_figures.py donnees/summary.csv donnees/runs.csv [dossier_sortie]

Entrées : summary.csv et runs.csv produits par scripts/summarize.py.
Sorties (PNG 200 dpi + PDF vectoriel) dans dossier_sortie (défaut : dossier du script) :
    fig1_energie_vs_n      énergie par répétition vs n (log-log, ± écart-type)
    fig2_temps_vs_n        temps par répétition vs n (log-log, ± écart-type)
    fig3_erreur_vs_n       ‖x − 1‖∞ (Gauss, Cholesky) et PSNR de A (matmul) vs n
    fig4_surcout_vs_n      énergie compressé / brut vs n
    fig5_ratio_vs_psnr     taux de compression vs PSNR, zfp et SZ3
    fig6_repartition_temps part compression / décompression / calcul dans la boucle
    fig7_puissance_moyenne puissance moyenne du processus (contrôle de cohérence)
    fig8_distribution_runs distribution des 10 runs (boîtes à moustaches, écart à la médiane)
et chiffres_cles.csv (tableau récapitulatif).
Dépendances : pandas, numpy, matplotlib.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
import pandas as pd

ALGOS = [("matmul", "Produit matriciel A·A"), ("gauss", "Gauss (pivot partiel)"),
         ("cholesky", "Cholesky (A = BᵀB + n·I)")]
COMPS = [("none", "brut", "#000000", "o"), ("zfp", "zfp", "#0072B2", "s"),
         ("sz3", "SZ3", "#D55E00", "^")]
COLORS = {c: col for c, _, col, _ in COMPS}
LABELS = {c: lab for c, lab, _, _ in COMPS}
NS = [64, 128, 256, 512]

plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "legend.fontsize": 8,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.spines.top": False,
    "axes.spines.right": False, "savefig.bbox": "tight", "pdf.fonttype": 42,
})


def save(fig, out, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(out, f"{name}.{ext}"), dpi=200)
    plt.close(fig)


def log2_xaxis(ax):
    ax.set_xscale("log", base=2)
    ax.set_xticks(NS)
    ax.set_xticklabels([str(n) for n in NS])
    ax.minorticks_off() if ax.get_yscale() == "linear" else None
    ax.set_xlabel("taille n (matrice n × n)")


def guide(ax, x0, y0, p, label):
    """Droite de pente p en log-log passant par (x0, y0)."""
    xs = np.array([NS[0], NS[-1]], dtype=float)
    ax.plot(xs, y0 * (xs / x0) ** p, ls=":", color="0.55", lw=1, zorder=0)
    ax.text(xs[-1], y0 * (xs[-1] / x0) ** p, f" {label}", color="0.45", fontsize=7, va="center")


def per_algo_panels(s, col_mean, col_std, ylabel, out, name, title):
    fig, axes = plt.subplots(1, 3, figsize=(10, 3.3), sharey=False)
    for ax, (algo, alabel) in zip(axes, ALGOS):
        for comp, lab, color, mk in COMPS:
            d = s[(s.algo == algo) & (s.compressor == comp)].sort_values("n")
            ax.errorbar(d.n, d[col_mean], yerr=d[col_std], marker=mk, ms=4, lw=1.3,
                        capsize=3, color=color, label=lab)
        ax.set_yscale("log")
        log2_xaxis(ax)
        ref = s[(s.algo == algo) & (s.compressor == "none") & (s.n == 512)][col_mean].iloc[0]
        guide(ax, 512, ref * 1.6, 3, "∝ n³")
        ax.set_title(alabel)
        ax.grid(True, which="major", alpha=0.25)
    axes[0].set_ylabel(ylabel)
    axes[0].legend(frameon=False, loc="upper left")
    fig.suptitle(title, y=1.02, fontsize=10)
    save(fig, out, name)


def main(summary_path, runs_path, out):
    os.makedirs(out, exist_ok=True)
    s = pd.read_csv(summary_path)
    r = pd.read_csv(runs_path)
    meas = r[r.reps > 0].copy()

    # 1-2. Énergie et temps par répétition
    per_algo_panels(s, "energy_per_rep_j_mean", "energy_per_rep_j_std",
                    "énergie par répétition (J)", out, "fig1_energie_vs_n",
                    "Énergie CPU (PowerJoular, processus) par répétition, moyenne ± écart-type sur 10 runs")
    per_algo_panels(s, "time_per_rep_s_mean", "time_per_rep_s_std",
                    "temps par répétition (s)", out, "fig2_temps_vs_n",
                    "Temps par répétition (compression + décompression + calcul), moyenne ± écart-type")

    # 3. Erreur
    fig, axes = plt.subplots(1, 3, figsize=(10, 3.3))
    for ax, algo, alabel in [(axes[0], "gauss", "Gauss"), (axes[1], "cholesky", "Cholesky")]:
        for comp, lab, color, mk in COMPS:
            d = s[(s.algo == algo) & (s.compressor == comp)].sort_values("n")
            ax.plot(d.n, d.err_x_inf, marker=mk, ms=4, lw=1.3, color=color, label=lab)
        ax.set_yscale("log")
        log2_xaxis(ax)
        ax.axhline(1, color="0.5", lw=0.8, ls="--")
        ax.text(NS[-1], 0.55, "‖x − 1‖∞ = 1 : aucun chiffre exact", fontsize=7, color="0.4",
                ha="right", va="top")
        ax.set_title(f"{alabel} : erreur sur la solution")
        ax.set_ylabel("‖x − 1‖∞")
        ax.grid(True, alpha=0.25)
    axes[0].legend(frameon=False, loc="center right", bbox_to_anchor=(1.0, 0.45))
    fig.subplots_adjust(wspace=0.4)
    ax = axes[2]
    for comp, lab, color, mk in COMPS[1:]:
        d = s[(s.algo == "matmul") & (s.compressor == comp)].sort_values("n")
        ax.plot(d.n, d.psnr_db, marker=mk, ms=4, lw=1.3, color=color, label=lab)
    log2_xaxis(ax)
    ax.set_ylim(80, 112)
    ax.set_title("Produit matriciel : PSNR de A décompressée")
    ax.set_ylabel("PSNR (dB)")
    ax.text(0.02, 0.04, "prod_rel_err absent (NaN) dans les CSV :\nPSNR de l'entrée utilisé à la place",
            transform=ax.transAxes, fontsize=7, color="0.4")
    ax.grid(True, alpha=0.25)
    fig.suptitle("Précision à borne relative 1e-4 (brut : ‖x − 1‖∞ de 5e-15 à 5e-7, PSNR infini)", y=1.02)
    save(fig, out, "fig3_erreur_vs_n")

    # 4. Surcoût relatif (propagation des écarts-types relatifs)
    rows = []
    for algo, _ in ALGOS:
        base = s[(s.algo == algo) & (s.compressor == "none")].set_index("n")
        for comp in ("zfp", "sz3"):
            d = s[(s.algo == algo) & (s.compressor == comp)].set_index("n")
            q = d.energy_per_rep_j_mean / base.energy_per_rep_j_mean
            rel = np.sqrt((d.energy_per_rep_j_std / d.energy_per_rep_j_mean) ** 2
                          + (base.energy_per_rep_j_std / base.energy_per_rep_j_mean) ** 2)
            qt = d.time_per_rep_s_mean / base.time_per_rep_s_mean
            for n in NS:
                rows.append(dict(algo=algo, compressor=comp, n=n, surcout_energie=q[n],
                                 surcout_energie_err=q[n] * rel[n], surcout_temps=qt[n]))
    ov = pd.DataFrame(rows)
    fig, axes = plt.subplots(1, 3, figsize=(10, 3.3), sharey=True)
    for ax, (algo, alabel) in zip(axes, ALGOS):
        for comp, lab, color, mk in COMPS[1:]:
            d = ov[(ov.algo == algo) & (ov.compressor == comp)]
            ax.errorbar(d.n, d.surcout_energie, yerr=d.surcout_energie_err, marker=mk, ms=4,
                        lw=1.3, capsize=3, color=color, label=lab)
        ax.axhline(1, color="0.3", lw=0.8, ls="--")
        ax.set_yscale("log")
        ax.set_yticks([1, 2, 5, 10])
        ax.set_yticklabels(["1", "2", "5", "10"])
        log2_xaxis(ax)
        ax.set_title(alabel)
        ax.grid(True, alpha=0.25)
    axes[0].set_ylabel("énergie compressé / énergie brut")
    axes[0].legend(frameon=False)
    fig.suptitle("Surcoût énergétique de la compression (1 = aucun surcoût ; barres : écart-type propagé)", y=1.02)
    save(fig, out, "fig4_surcout_vs_n")

    # 5. Ratio vs PSNR
    fig, axes = plt.subplots(1, 2, figsize=(8, 3.3), sharey=True)
    sizes = {64: 18, 128: 36, 256: 64, 512: 100}
    for ax, algo, title in [(axes[0], "gauss", "Bloc brut CLDHGH (Gauss et matmul)"),
                            (axes[1], "cholesky", "Matrice SPD BᵀB + n·I (Cholesky)")]:
        for comp, lab, color, mk in COMPS[1:]:
            d = s[(s.algo == algo) & (s.compressor == comp)].sort_values("n")
            ax.plot(d.psnr_db, d.ratio, color=color, lw=0.8, alpha=0.5)
            ax.scatter(d.psnr_db, d.ratio, s=[sizes[n] for n in d.n], color=color, marker=mk,
                       label=lab, zorder=3)
        ax.set_xlabel("PSNR (dB)")
        ax.set_title(title)
        ax.set_xlim(82, 112)
        ax.set_yscale("log")
        ax.set_yticks([2, 3, 5, 10, 20])
        ax.set_yticklabels(["2", "3", "5", "10", "20"])
        ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax.grid(True, alpha=0.25)
    axes[0].set_ylabel("taux de compression (float32)")
    leg1 = axes[0].legend(frameon=False, loc="upper center")
    axes[0].add_artist(leg1)
    hs = [axes[0].scatter([], [], s=sizes[n], color="0.5", label=f"n = {n}") for n in NS]
    axes[1].legend(handles=hs, frameon=False, loc="center", title="taille du marqueur", fontsize=7,
                   title_fontsize=7)
    fig.suptitle("Compromis taux / qualité à borne relative 1e-4", y=1.02)
    save(fig, out, "fig5_ratio_vs_psnr")

    # 6. Répartition du temps de boucle
    g = meas.groupby(["algo", "compressor", "n"])[["comp_s", "decomp_s", "calc_s"]].mean()
    g = g.div(g.sum(axis=1), axis=0)
    fig, axes = plt.subplots(1, 3, figsize=(10, 3.3), sharey=True)
    parts = [("comp_s", "compression", "#56B4E9"), ("decomp_s", "décompression", "#E69F00"),
             ("calc_s", "calcul", "#999999")]
    width = 0.38
    for ax, (algo, alabel) in zip(axes, ALGOS):
        x = np.arange(len(NS))
        for j, comp in enumerate(("zfp", "sz3")):
            bottom = np.zeros(len(NS))
            for col, lab, color in parts:
                v = np.array([g.loc[(algo, comp, n), col] for n in NS])
                ax.bar(x + (j - 0.5) * width, v, width * 0.95, bottom=bottom, color=color,
                       edgecolor="white", lw=0.5, label=lab if j == 0 else None)
                bottom += v
            for xi in x:
                ax.text(xi + (j - 0.5) * width, 1.01, LABELS[comp], ha="center", fontsize=6.5)
        ax.set_xticks(x)
        ax.set_xticklabels([str(n) for n in NS])
        ax.set_xlabel("taille n")
        ax.set_title(alabel)
    axes[0].set_ylabel("part du temps de boucle")
    axes[0].set_ylim(0, 1.08)
    fig.legend(*axes[0].get_legend_handles_labels(), frameon=False, loc="lower center", ncol=3,
               bbox_to_anchor=(0.5, -0.14))
    fig.suptitle("Où passe le temps d'une répétition compressée (barre gauche : zfp, droite : SZ3)", y=1.02)
    save(fig, out, "fig6_repartition_temps")

    # 7. Puissance moyenne (contrôle)
    meas["puissance_w"] = meas.energy_j / meas.loop_s
    p = meas.groupby(["algo", "compressor", "n"]).puissance_w.agg(["mean", "std"]).reset_index()
    fig, axes = plt.subplots(1, 3, figsize=(10, 3.0), sharey=True)
    for ax, (algo, alabel) in zip(axes, ALGOS):
        for k, (comp, lab, color, mk) in enumerate(COMPS):
            d = p[(p.algo == algo) & (p.compressor == comp)]
            ax.errorbar(np.array(NS) * (0.93 + 0.07 * k), d["mean"], yerr=d["std"], marker=mk, ms=4,
                        lw=0, elinewidth=1, capsize=2, color=color, label=lab)
        log2_xaxis(ax)
        ax.set_title(alabel)
        ax.grid(True, alpha=0.25)
    axes[0].set_ylabel("énergie du run / durée de boucle (W)")
    axes[0].set_ylim(0, 11)
    axes[0].legend(frameon=False, loc="lower left", ncol=3)
    fig.suptitle("Puissance moyenne du processus (3,5 à 7,6 W) : pas d'écart systématique brut / compressé, l'énergie suit le temps", y=1.03)
    save(fig, out, "fig7_puissance_moyenne")

    # 8. Distribution des runs : écart de chaque run à la médiane de sa configuration
    meas["e_rep"] = meas.energy_j / meas.reps
    meas["ecart"] = 100 * (meas.e_rep / meas.groupby(["algo", "compressor", "n"]).e_rep.transform("median") - 1)
    fig, axes = plt.subplots(1, 3, figsize=(10, 3.4), sharey=True)
    rng = np.random.default_rng(0)
    for ax, (algo, alabel) in zip(axes, ALGOS):
        for i, n in enumerate(NS):
            for k, (comp, lab, color, mk) in enumerate(COMPS):
                v = meas[(meas.algo == algo) & (meas.compressor == comp) & (meas.n == n)].ecart.values
                x = i + (k - 1) * 0.27
                ax.boxplot(v, positions=[x], widths=0.22, showfliers=False, patch_artist=True,
                           boxprops=dict(facecolor=color, alpha=0.18, edgecolor=color),
                           medianprops=dict(color=color, lw=1.5), whiskerprops=dict(color=color),
                           capprops=dict(color=color))
                ax.scatter(x + rng.uniform(-0.06, 0.06, len(v)), v, s=7, color=color, marker=mk,
                           zorder=3, label=lab if i == 0 else None)
        ax.axhline(0, color="0.6", lw=0.8, zorder=0)
        ax.set_xticks(range(len(NS)))
        ax.set_xticklabels([str(n) for n in NS])
        ax.set_xlabel("taille n (matrice n × n)")
        ax.set_title(alabel)
        ax.grid(True, axis="y", alpha=0.25)
    axes[0].set_ylabel("écart à la médiane de la configuration (%)")
    axes[0].legend(frameon=False, loc="upper right")
    fig.suptitle("Distribution de l'énergie par répétition sur les 10 runs de chaque configuration", y=1.02)
    save(fig, out, "fig8_distribution_runs")
    disp = meas.groupby(["algo", "compressor", "n"]).e_rep.agg(
        lambda v: 100 * (np.percentile(v, 75) - np.percentile(v, 25)) / np.median(v)).rename("iqr_pct")
    print(disp.groupby(level="n").agg(["min", "median", "max"]).round(1))

    # Tableau récapitulatif
    key = s[["algo", "compressor", "n", "energy_per_rep_j_mean", "energy_per_rep_j_std",
             "time_per_rep_s_mean", "ratio", "psnr_db", "err_x_inf"]].merge(
        ov[["algo", "compressor", "n", "surcout_energie", "surcout_energie_err", "surcout_temps"]],
        on=["algo", "compressor", "n"], how="left").merge(
        p.rename(columns={"mean": "puissance_w_mean", "std": "puissance_w_std"}),
        on=["algo", "compressor", "n"], how="left")
    key.to_csv(os.path.join(out, "chiffres_cles.csv"), index=False, float_format="%.6g")
    print(f"figures écrites dans {out}")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2],
         sys.argv[3] if len(sys.argv) > 3 else os.path.dirname(os.path.abspath(__file__)))
