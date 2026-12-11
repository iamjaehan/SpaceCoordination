"""Experiment 2 figure (asymmetric R1 x R2, σ = 0): CE cost reduction over NE.

Usage: python scripts/plot_ce_vs_ne_asym.py
Reads results/ce_sweep_R_asym.csv (scripts/ce_sweep_R_asym.jl) and writes
results/fig_asym_heatmap.{png,pdf}: (NE − CE) / NE per cell, NE = mean coordinator
cost over the pure NE (each equilibrium equally likely). Zero-reduction cells are left white.
"""
import csv
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle

ZERO = 0.05   # [%] below this a cell counts as "no reduction" and is left white

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
BLUE, ORANGE = "#257de0", "#f47230"
INK, INK2, GRID, SHADE = "#191919", "#666666", "#e5e5e5", "#f0f0f0"
RAMP = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]   # blue 100→700

plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False,
})

rows = list(csv.DictReader(open(os.path.join(RES, "ce_sweep_R_asym.csv"))))
cell = {(int(r["R1"]), int(r["R2"])): r for r in rows}
G = sorted({k[0] for k in cell})

# ---------------------------------------------------------------- (1) heatmap
fig, ax = plt.subplots(figsize=(6.2, 5.2))
cmap = LinearSegmentedColormap.from_list("blue", RAMP)
vals = [[math.nan] * len(G) for _ in G]
vmax = 0.0
for i, R1 in enumerate(G):
    for j, R2 in enumerate(G):
        r = cell[(R1, R2)]
        if r["status"] == "optimal":
            ne, ce = float(r["ne_mean"]), float(r["safe_ce"])
            vals[i][j] = 100 * (ne - ce) / ne
            vmax = max(vmax, vals[i][j])
vmax = math.ceil(vmax / 5) * 5
for i, R1 in enumerate(G):
    for j, R2 in enumerate(G):
        v = vals[i][j]
        if math.isnan(v):
            ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor=SHADE, hatch="///",
                                  edgecolor="#bdbdbd", lw=0))
            ax.text(j, i, "infeas.", ha="center", va="center", fontsize=6.5, color=INK2,
                    bbox=dict(facecolor=SHADE, edgecolor="none", pad=1))
        elif v < ZERO:
            continue                                   # no reduction: plain white, no box, no label
        else:
            ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor=cmap(v / vmax), edgecolor="white", lw=2))
            ax.text(j, i, f"{v:.1f}", ha="center", va="center", fontsize=7,
                    color="white" if v / vmax > 0.55 else INK)
ax.set_xlim(-0.5, len(G) - 0.5)
ax.set_ylim(len(G) - 0.5, -0.5)
ax.set_xticks(range(len(G)))
ax.set_xticklabels([str(g) for g in G], fontsize=7.5)
ax.set_yticks(range(len(G)))
ax.set_yticklabels([str(g) for g in G], fontsize=7.5)
ax.tick_params(length=0)
for s in ax.spines.values():
    s.set_visible(False)
ax.set_xlabel("R₂")
ax.set_ylabel("R₁")
ax.set_title("CE cost reduction over NE [%]", fontsize=10, color=INK, loc="center")
sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0, vmax))
cb = fig.colorbar(sm, ax=ax, fraction=0.04, pad=0.02)
cb.set_label("Cost reduction [%]")
cb.outline.set_visible(False)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(RES, f"fig_asym_heatmap.{ext}"), dpi=200)

print("wrote results/fig_asym_heatmap.{png,pdf}")
