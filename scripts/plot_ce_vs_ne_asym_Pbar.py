"""Experiment 2 for several safety limits P̄ (σ = 0): CE cost reduction over NE mean, one heatmap per P̄.

Usage: python scripts/plot_ce_vs_ne_asym_Pbar.py
Reads results/ce_sweep_R_asym_Pbar.csv (scripts/ce_sweep_R_asym_Pbar.jl); writes results/fig_asym_heatmap_Pbar.{png,pdf}.
R_i = λ_i · 1e-6 for every panel (operator preferences fixed; only the mediator's safety limit changes).
Same style as fig_asym_heatmap: zero cells white, infeasible cells hatched, common color scale.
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
ZERO = 0.05   # [%] below this a cell counts as "no reduction" and is left white
SUP = {"1e-07": "10⁻⁷", "1e-06": "10⁻⁶", "1e-05": "10⁻⁵"}

plt.rcParams.update({"font.size": 9, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2})
cmap = LinearSegmentedColormap.from_list("blue", RAMP)

rows = list(csv.DictReader(open(os.path.join(RES, "ce_sweep_R_asym_Pbar.csv"))))
pbars = sorted({r["Pbar"] for r in rows}, key=float)
G = sorted({int(r["R1"]) for r in rows})
val = {}
for r in rows:
    k = (r["Pbar"], int(r["R1"]), int(r["R2"]))
    if r["status"] != "optimal":
        val[k] = None
    else:
        ne, ce = float(r["ne_mean"]), float(r["safe_ce"])
        val[k] = 100 * (ne - ce) / ne
neg = [k for k, v in val.items() if v is not None and v < -ZERO]
if neg:
    raise SystemExit(f"negative reduction at {neg}: switch to a diverging color scale")
VMAX = math.ceil(max(v for v in val.values() if v is not None) / 5) * 5

fig, axes = plt.subplots(1, len(pbars), figsize=(5.0 * len(pbars), 5.0))
for ax, pb in zip(axes, pbars):
    for i, R1 in enumerate(G):
        for j, R2 in enumerate(G):
            v = val[(pb, R1, R2)]
            if v is None:
                ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor=SHADE, hatch="///",
                                       edgecolor="#bdbdbd", lw=0))
                ax.text(j, i, "infeas.", ha="center", va="center", fontsize=6, color=INK2,
                        bbox=dict(facecolor=SHADE, edgecolor="none", pad=1))
            elif v >= ZERO:
                ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor=cmap(v / VMAX), edgecolor="white", lw=2))
                ax.text(j, i, f"{v:.1f}", ha="center", va="center", fontsize=6.5,
                        color="white" if v / VMAX > 0.55 else INK)
    ax.set_xlim(-0.5, len(G) - 0.5)
    ax.set_ylim(len(G) - 0.5, -0.5)
    ax.set_xticks(range(len(G)))
    ax.set_xticklabels([str(g) for g in G], fontsize=7, rotation=45)
    ax.set_yticks(range(len(G)))
    ax.set_yticklabels([str(g) for g in G], fontsize=7)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_aspect("equal")
    ax.set_xlabel("R₂")
    ax.set_ylabel("R₁")
    ax.set_title(f"P̄ = {SUP.get(pb, pb)}", fontsize=10, color=INK, loc="center")
sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0, VMAX))
cb = fig.colorbar(sm, ax=axes, fraction=0.015, pad=0.015)
cb.set_label("Cost reduction [%]")
cb.outline.set_visible(False)
fig.suptitle("CE cost reduction over NE [%]", fontsize=11, color=INK)
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(RES, f"fig_asym_heatmap_Pbar.{ext}"), dpi=200, bbox_inches="tight")
print("wrote results/fig_asym_heatmap_Pbar.{png,pdf}")
