#!/usr/bin/env python3
"""Figura del análisis 16S. Uso: python 05_figura.py CARPETA_RESULTADOS SALIDA.png"""
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

COLOR = {"Control": "#5A6B7B", "Tocoferol": "#C8551B"}
FORMA = {"Control": "o", "Tocoferol": "^"}


def dibujar(carpeta):
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "legend.fontsize": 8, "axes.spines.top": False,
                         "axes.spines.right": False, "legend.frameon": False, "savefig.dpi": 400})
    g = pd.read_csv(f"{carpeta}/04_generos_porcentaje.csv", index_col=0)
    alfa = pd.read_csv(f"{carpeta}/04_diversidad_alfa.csv")
    pc = pd.read_csv(f"{carpeta}/04_pcoa_bray.csv")
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.2, 3.5), gridspec_kw={"width_ratios": [2.3, 1, 1.5]})
    top = [x for x in g.index if "sin género" not in x][:5]
    d = g.loc[top]
    d.loc["Otros"] = 100 - d.sum()
    tonos = ["#1F4E79", "#E0A030", "#7FB3A6", "#A65E8C", "#8C6D46", "#D0D0D0"]
    tramas = ["", "", "//", "", "..", ""]
    x = np.r_[np.arange(5), np.arange(5) + 5.6]
    base = np.zeros(10)
    for (n, v), t, h in zip(d.iterrows(), tonos, tramas):
        a.bar(x, v, 0.82, bottom=base, color=t, hatch=h, edgecolor="white", linewidth=0.4,
              label=n if n == "Otros" else f"$\\it{{{n}}}$")
        base += v.values
    a.set_xticks(x, [m.replace("C_TOC", "C").replace("TOC", "T") for m in d.columns])
    a.set_ylabel("Abundancia relativa (%)"); a.set_ylim(0, 100)
    a.text(2, 102, "Control", ha="center", fontsize=9); a.text(7.6, 102, "Tocoferol", ha="center", fontsize=9)
    a.legend(ncols=2, loc="upper center", bbox_to_anchor=(0.5, -0.1), handlelength=1.2, columnspacing=1)
    for i, k in enumerate(COLOR):
        v = np.sort(alfa.loc[alfa.dieta == k, "Shannon"])
        b.scatter(i + np.array([-.16, .08, -.08, .16, 0]), v, c=COLOR[k], marker=FORMA[k], s=22, zorder=3)
        b.plot([i - .3, i + .3], [np.median(v)] * 2, c="black", lw=1.8, zorder=2)
        q = pc[pc.dieta == k]
        c.scatter(q.PCo1, q.PCo2, c=COLOR[k], marker=FORMA[k], s=30, label=k, zorder=3)
    b.set_xticks([0, 1], ["Control", "Tocoferol"]); b.set_xlim(-.6, 1.6); b.set_ylim(0, 2.1)
    b.set_ylabel("Diversidad de Shannon")
    c.axhline(0, c="#DDDDDD", lw=.7, zorder=0); c.axvline(0, c="#DDDDDD", lw=.7, zorder=0)
    c.set_xlabel(f"PCo1 ({pc.var1[0]:.0f} %)"); c.set_ylabel(f"PCo2 ({pc.var2[0]:.0f} %)")
    c.margins(0.12)
    c.legend(ncols=2, loc="upper center", bbox_to_anchor=(0.5, -0.2), handletextpad=0.1, columnspacing=.8)
    for ax, l in zip((a, b, c), "abc"):
        ax.text(-0.02 if ax is a else -0.2, 1.08, l, transform=ax.transAxes, weight="bold", fontsize=10, ha="right")
    fig.tight_layout(w_pad=1.2)
    return fig


if __name__ == "__main__":
    dibujar(sys.argv[1]).savefig(sys.argv[2], bbox_inches="tight")
