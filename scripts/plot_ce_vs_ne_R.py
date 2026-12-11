"""Experiment 1 figure: coordinator cost vs symmetric collision sensitivity R (σ = 0), NE vs CE.

Usage: python scripts/plot_ce_vs_ne_R.py
Reads results/ce_sweep_R.csv (scripts/ce_sweep_R.jl); writes results/fig_ce_vs_ne_R.{png,pdf}.
NE = mean coordinator cost over the pure NE (each equilibrium equally likely).
"""
import csv
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
BLUE, ORANGE = "#257de0", "#f47230"          # categorical slots 1, 2 (CE, NE)
INK, INK2, GRID, SHADE = "#191919", "#666666", "#e5e5e5", "#f0f0f0"

plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "legend.frameon": False,
})

rows = list(csv.DictReader(open(os.path.join(RES, "ce_sweep_R.csv"))))
rows = [r for r in rows if float(r["R"]) > 0]          # log axis: R = 0 omitted
R = [float(r["R"]) for r in rows]
ne = [float(r["ne_mean"]) for r in rows]
ne_unsafe = [int(r["n_unsafe_pne"]) > 0 for r in rows]
ce = [float(r["safe_ce"]) if r["status"] == "optimal" else math.nan for r in rows]

fig, ax = plt.subplots(figsize=(6.5, 4.0))
ax.axvspan(min(R) * 0.9, 179.9, color=SHADE, lw=0, zorder=0)
ax.text(math.sqrt(min(R) * 179.9), 3450, "CE infeasible\nall NE unsafe", ha="center", va="top",
        fontsize=7.5, color=INK2)

ax.plot(R, ne, color=ORANGE, lw=2, zorder=2, label="NE (mean over pure NE)")
ax.scatter([r for r, u in zip(R, ne_unsafe) if not u], [c for c, u in zip(ne, ne_unsafe) if not u],
           s=28, color=ORANGE, zorder=3)
ax.scatter([r for r, u in zip(R, ne_unsafe) if u], [c for c, u in zip(ne, ne_unsafe) if u],
           s=28, facecolor="white", edgecolor=ORANGE, linewidth=1.6, zorder=3, label="NE unsafe (P_c > 10⁻⁶)")
ax.plot(R, ce, color=BLUE, lw=2, marker="o", ms=5, zorder=4, label="CE")

ax.set_xscale("log")
TICKS = [50, 100, 180, 300, 500, 1000, 2000, 5000, 10000]   # every grid point is plotted; only these are labeled
ax.set_xticks(TICKS)
ax.set_xticklabels([str(t) for t in TICKS], fontsize=7.5)
ax.minorticks_off()
ax.set_xlim(min(R) * 0.9, max(R) * 1.1)
ax.set_ylim(900, 3500)
ax.set_xlabel("Collision sensitivity R = λ·P̄  (same for both operators)")
ax.set_ylabel("Expected coordinator cost  E[J₁ + J₂]")
ax.set_title("Coordinator cost vs. collision sensitivity (σ = 0)", fontsize=10, color=INK, loc="left")
ax.legend(fontsize=7.5, loc="upper left", bbox_to_anchor=(0.2, 1.0))
fig.text(0.01, 0.01, "R = 0 omitted (log axis; NE cost 0.0, unsafe). Raw cost units; case modified_case_9, P̄ = 10⁻⁶.",
         fontsize=6.5, color=INK2)
fig.tight_layout(rect=(0, 0.03, 1, 1))
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(RES, f"fig_ce_vs_ne_R.{ext}"), dpi=200)
print("wrote results/fig_ce_vs_ne_R.{png,pdf}")
