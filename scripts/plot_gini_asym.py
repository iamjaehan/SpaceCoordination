"""Experiment 2 fairness figure (asymmetric R1 x R2, σ = 0): Gini reduction of CE over NE,
Gini(NE) − Gini(CE), of the operators' expected individual costs (positive = CE is fairer).

Usage: python scripts/plot_gini_asym.py
Reads results/ce_sweep_R_asym.csv (scripts/ce_sweep_R_asym.jl); writes results/fig_asym_gini.{png,pdf}.
Gini = Σ_i Σ_j |c_i − c_j| / (2 n² mean(c)) (CorrelatedCoordination.gini); for n = 2:
|J1 − J2| / (2 (J1 + J2)), range [0, 0.5]. NE costs are averaged uniformly over the pure NE.
Near-zero cells (no change) are left white. Negative values would need a diverging scale:
the script stops if one appears.
"""
import csv
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
INK, INK2, SHADE = "#191919", "#666666", "#f0f0f0"
RAMP = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]   # blue 100→700
ZERO = 0.005   # |ΔGini| below this counts as "no change" and is left white

plt.rcParams.update({"font.size": 9, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2})


def gini(c):
    n, m = len(c), sum(c) / len(c)
    return 0.0 if m == 0 else sum(abs(a - b) for a in c for b in c) / (2 * n * n * m)


rows = list(csv.DictReader(open(os.path.join(RES, "ce_sweep_R_asym.csv"))))
cell = {(int(r["R1"]), int(r["R2"])): r for r in rows}
G = sorted({k[0] for k in cell})
cmap = LinearSegmentedColormap.from_list("blue", RAMP)


vals = {}
for k, r in cell.items():
    if r["status"] != "optimal":
        vals[k] = None                                  # CE infeasible (all NE unsafe there)
    else:
        vals[k] = gini([float(r["ne_mean_J1"]), float(r["ne_mean_J2"])]) - gini([float(r["J1"]), float(r["J2"])])
neg = [k for k, v in vals.items() if v is not None and v < -ZERO]
if neg:
    raise SystemExit(f"negative Gini reduction at {neg}: switch to a diverging color scale")
VMAX = math.ceil(max(v for v in vals.values() if v is not None) * 10) / 10

fig, ax = plt.subplots(figsize=(6.2, 5.2))
for i, R1 in enumerate(G):
    for j, R2 in enumerate(G):
        v = vals[(R1, R2)]
        if v is None:
            ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor=SHADE, hatch="///",
                                   edgecolor="#bdbdbd", lw=0))
            ax.text(j, i, "infeas.", ha="center", va="center", fontsize=6.5, color=INK2,
                    bbox=dict(facecolor=SHADE, edgecolor="none", pad=1))
        elif v >= ZERO:
            ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor=cmap(v / VMAX), edgecolor="white", lw=2))
            ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=7,
                    color="white" if v / VMAX > 0.55 else INK)
ax.set_xlim(-0.5, len(G) - 0.5)
ax.set_ylim(len(G) - 0.5, -0.5)
ax.set_xticks(range(len(G)))
ax.set_xticklabels([str(g) for g in G], fontsize=7.5)
ax.set_yticks(range(len(G)))
ax.set_yticklabels([str(g) for g in G], fontsize=7.5)
ax.tick_params(length=0)
for sp in ax.spines.values():
    sp.set_visible(False)
ax.set_xlabel("R₂")
ax.set_ylabel("R₁")
ax.set_title("CE Gini reduction over NE", fontsize=10, color=INK, loc="center")
sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0, VMAX))
cb = fig.colorbar(sm, ax=ax, fraction=0.04, pad=0.02)
cb.set_label("Gini reduction  (Gini NE − Gini CE)")
cb.outline.set_visible(False)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(RES, f"fig_asym_gini.{ext}"), dpi=200)
print("wrote results/fig_asym_gini.{png,pdf}")
