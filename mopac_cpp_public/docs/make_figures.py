# -*- coding: utf-8 -*-
"""Regenerate the two data figures of the SPE manuscript (Fig. 2 and Fig. 3).

Run from this directory:

    python make_figures.py

Outputs, next to this script:
    fig2_ulp_sensitivity_300dpi.png / _600dpi.png / .svg
    fig3_atomization_comparison_300dpi.png / _600dpi.png / .svg

Data:
  Fig. 2  data/ulp_rebuilt/{summary_both.csv, manifest.txt}
          88 single-ULP perturbations of the C12H26 EF starting geometry,
          each run through the C++ port and through the frozen MOPAC2016
          reference build (ifx 2025.3.0 / MKL 2025.3).
  Fig. 3  the per-molecule deviations listed below, i.e. the values of
          Table 7 of the manuscript (CCSD(T)/CBS - exp. De and
          PM7 - exp. dH_atom, kcal/mol).
"""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data", "ulp_rebuilt")

# Baselines of the unperturbed C12H26 EF run, current build / reference build.
BASE_CPP_H, BASE_CPP_N = -66.96812, 170
BASE_FTN_H, BASE_FTN_N = -67.40147, 174


def fig2():
    man = {}
    with open(os.path.join(DATA, "manifest.txt"), encoding="utf-8") as f:
        for line in f:
            p = line.split()
            if len(p) >= 4:
                man[p[0]] = (int(p[1]), int(p[2]), int(p[3]))

    rows = []
    with open(os.path.join(DATA, "summary_both.csv"), encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            atom, coord, sign = man.get(r["job"], (0, 0, 0))
            rows.append(dict(job=r["job"], atom=atom, coord=coord, sign=sign,
                             cpp=float(r["cpp"]), cppc=int(r["cppc"]),
                             ftn=float(r["ftn"]), ftnc=int(r["ftnc"])))
    if len(rows) != 88:
        raise SystemExit("expected 88 perturbation runs, found %d" % len(rows))

    xs = [r["atom"] + 0.18 * r["sign"] for r in rows]
    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(7.2, 5.6), sharex=True,
        gridspec_kw=dict(height_ratios=[1.55, 1.0], hspace=0.08))

    ax1.axhline(BASE_CPP_H, color="#2E7D32", ls="--", lw=1.1, zorder=1)
    ax1.axhline(BASE_FTN_H, color="#C62828", ls="--", lw=1.1, zorder=1)
    ax1.scatter(xs, [r["cpp"] for r in rows], s=26, c="#1565C0", marker="o",
                edgecolors="none", alpha=0.85, zorder=3, label="C++ port")
    ax1.scatter(xs, [r["ftn"] for r in rows], s=26, facecolors="none",
                edgecolors="#C62828", marker="s", linewidths=0.9, alpha=0.85,
                zorder=2, label="reference (ifx/MKL build)")

    xr = max(xs)
    ax1.annotate("port baseline %d steps, %s" % (BASE_CPP_N, ("%.5f" % BASE_CPP_H).replace("-", "\u2212")),
                 xy=(xr, BASE_CPP_H),
                 xytext=(-2, 6), textcoords="offset points", ha="right",
                 fontsize=7.5, color="#2E7D32", va="bottom",
                 bbox=dict(fc="white", ec="none", alpha=0.75, pad=1.5))
    ax1.annotate("reference baseline %d steps, %s" % (BASE_FTN_N, ("%.5f" % BASE_FTN_H).replace("-", "\u2212")),
                 xy=(min(xs), BASE_FTN_H),
                 xytext=(4, -10), textcoords="offset points", ha="left",
                 fontsize=7.5, color="#C62828", va="top",
                 bbox=dict(fc="white", ec="none", alpha=0.75, pad=1.5))
    ax1.set_ylabel("FINAL HEAT (kcal/mol)", fontsize=9)
    ax1.set_title("C12H26 EF optimization: effect of a single \u00b11-ULP perturbation "
                  "of the initial state (88 runs)", fontsize=9.5, pad=6)
    ax1.set_ylim(-67.52, -66.50)
    ax1.grid(alpha=0.22, lw=0.5)
    ax1.tick_params(labelsize=8)

    ax2.axhline(BASE_CPP_N, color="#2E7D32", ls="--", lw=1.1)
    ax2.axhline(BASE_FTN_N, color="#C62828", ls="--", lw=1.1)
    ax2.scatter(xs, [r["cppc"] for r in rows], s=24, c="#1565C0", marker="o",
                edgecolors="none", alpha=0.85, zorder=3)
    ax2.scatter(xs, [r["ftnc"] for r in rows], s=24, facecolors="none",
                edgecolors="#C62828", marker="s", linewidths=0.9, alpha=0.85, zorder=2)
    ax2.set_ylabel("EF steps (CYCLE)", fontsize=9)
    ax2.set_xlabel("perturbed coordinate: heavy-atom index (offset = \u00b11 ULP direction)",
                   fontsize=9)
    ax2.grid(alpha=0.22, lw=0.5)
    ax2.tick_params(labelsize=8)
    ax2.set_ylim(140, 245)

    handles = [
        Line2D([], [], marker="o", ls="", mfc="#1565C0", mec="none", ms=5,
               label="C++ port"),
        Line2D([], [], marker="s", ls="", mfc="none", mec="#C62828", ms=5,
               label="reference (ifx/MKL)"),
        Line2D([], [], ls="--", color="#2E7D32", lw=1.1, label="port baseline"),
        Line2D([], [], ls="--", color="#C62828", lw=1.1, label="reference baseline"),
    ]
    fig.legend(handles=handles, fontsize=8, loc="upper center",
               bbox_to_anchor=(0.5, 0.972), ncol=4, frameon=False,
               handletextpad=0.4, columnspacing=1.6)
    fig.subplots_adjust(left=0.105, right=0.985, top=0.885, bottom=0.105)

    for dpi, suffix in ((300, "_300dpi"), (600, "_600dpi")):
        out = os.path.join(HERE, "fig2_ulp_sensitivity%s.png" % suffix)
        fig.savefig(out, dpi=dpi)
        print("saved:", out)
    out = os.path.join(HERE, "fig2_ulp_sensitivity.svg")
    fig.savefig(out)
    print("saved:", out)
    plt.close(fig)


def fig3():
    mol = ["CH4", "H2O", "NH3", "HF", "HCl", "CO", "N2", "CO2", "CH2O", "CH3OH"]
    cc = [-5.04, -1.39, -2.92, -0.28, -0.35, -1.78, -2.49, -3.33, -3.90, -7.30]
    pm7 = [-3.50, 0.00, -6.72, -3.38, -1.57, -8.11, -32.99, -9.53, -0.44, 0.21]

    x = np.arange(len(mol))
    w = 0.38
    fig, ax = plt.subplots(figsize=(8.4, 4.0))
    b1 = ax.bar(x - w / 2, cc, w, color="#3F6FA8", label="CCSD(T)/CBS \u2212 exp. $D_e$")
    b2 = ax.bar(x + w / 2, pm7, w, color="#B93A32", label="PM7 \u2212 exp. $\\Delta H_{atom}$")

    for rect, v in list(zip(b1, cc)) + list(zip(b2, pm7)):
        va = "bottom" if v >= 0 else "top"
        off = 0.6 if v >= 0 else -0.6
        ax.text(rect.get_x() + rect.get_width() / 2, v + off,
                ("%+.1f" % v).replace("+0.0", "0.0"), ha="center", va=va, fontsize=7.5)

    ax.axhline(0, color="k", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(mol, fontsize=8.5)
    ax.set_ylabel("deviation from experiment (kcal/mol)", fontsize=9)
    ax.set_ylim(-38, 5)
    ax.grid(axis="y", alpha=0.25, lw=0.5)
    ax.tick_params(labelsize=8)
    ax.legend(fontsize=8, loc="lower right", framealpha=0.95)
    fig.subplots_adjust(left=0.085, right=0.985, top=0.96, bottom=0.10)

    for dpi, suffix in ((300, "_300dpi"), (600, "_600dpi")):
        out = os.path.join(HERE, "fig3_atomization_comparison%s.png" % suffix)
        fig.savefig(out, dpi=dpi)
        print("saved:", out)
    out = os.path.join(HERE, "fig3_atomization_comparison.svg")
    fig.savefig(out)
    print("saved:", out)
    plt.close(fig)


if __name__ == "__main__":
    fig2()
    fig3()
