"""Plot results/sweeps.csv (from scripts/experiment_sweeps.jl).

Usage: python scripts/plot_sweeps.py [results/sweeps.csv]
Writes results/fig_sweeps.{png,pdf} and results/fig_burden.{png,pdf}.
Means are paired: only trials where BOTH methods solved; bands are 95% CI over trials.
"""
import csv
import math
import os
import sys
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "results", "sweeps.csv")
OUT = os.path.join(HERE, "..", "results")

BLUE, ORANGE = "#257de0", "#f47230"          # categorical slots 1, 2 (CCCE, Naive-CE)
INK, INK2, GRID = "#191919", "#666666", "#e5e5e5"
COLOR = {"CCCE": BLUE, "Naive-CE": ORANGE}
LABEL = {"CCCE": "CCCE (α = 0.99)", "Naive-CE": "Naive-CE"}
CENTRAL = 1667.46  # centralized safe optimum (lower bound)

plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "legend.frameon": False,
})

rows = []
with open(SRC) as f:
    for r in csv.DictReader(f):
        for k in r:
            if k not in ("sweep", "method"):
                r[k] = float(r[k])
        rows.append(r)

# pair the two methods of each (sweep, x, trial)
by = defaultdict(dict)
for r in rows:
    x = r["R"] if r["sweep"] == "R" else r["sigma_max"]
    by[(r["sweep"], x, r["trial"])][r["method"]] = r


def stats(vals):
    n = len(vals)
    if n == 0:
        return math.nan, math.nan
    m = sum(vals) / n
    sd = math.sqrt(sum((v - m) ** 2 for v in vals) / (n - 1)) if n > 1 else 0.0
    return m, 1.96 * sd / math.sqrt(n)


METRICS = {
    "nominal": lambda r: r["nominal"],
    "realized": lambda r: r["realized"],
    "gap": lambda r: abs(r["realized1"] - r["realized2"]),
    "dev": lambda r: r["deviation_rate"],
    "unsafe": lambda r: r["unsafe_rate"],
}


def series(sweep):
    xs = sorted({k[1] for k in by if k[0] == sweep})
    out = {m: {k: ([], []) for k in METRICS} for m in COLOR}
    solved = {m: [] for m in COLOR}
    ntr = []
    for x in xs:
        trials = [v for k, v in by.items() if k[0] == sweep and k[1] == x]
        ntr.append(len(trials))
        for m in COLOR:
            solved[m].append(sum(t[m]["solved"] for t in trials) / len(trials))
        both = [t for t in trials if all(t[m]["solved"] == 1 for m in COLOR)]
        for m in COLOR:
            own = [t for t in trials if t[m]["solved"] == 1]
            for k, f in METRICS.items():
                # safety is reported over each method's own solved trials (pairing would hide
                # Naive-CE's unsafe outcomes in trials where CCCE is infeasible)
                mu, ci = stats([f(t[m]) for t in (own if k == "unsafe" else both)])
                out[m][k][0].append(mu)
                out[m][k][1].append(ci)
    return xs, out, solved


def band(ax, xs, mu, ci, color, ls="-", label=None, marker="o"):
    ax.plot(xs, mu, ls=ls, color=color, lw=2, marker=marker, ms=4, label=label)
    lo = [a - b for a, b in zip(mu, ci)]
    hi = [a + b for a, b in zip(mu, ci)]
    ax.fill_between(xs, lo, hi, color=color, alpha=0.15, lw=0)


fig, axes = plt.subplots(5, 2, figsize=(8.0, 11.5), sharex="col")
cols = [("R", "Collision sensitivity R = λ·P̄  (risk cost at P_c = 10⁻⁶)", "σ_i ~ U(0, 50)"),
        ("sigma", "Noise level σ_max  (σ_i ~ U(0, σ_max), cost units)", "R = 1000")]
for j, (sweep, xlabel, fixed) in enumerate(cols):
    xs, s, solved = series(sweep)
    ax = axes[0, j]
    for m in ("Naive-CE", "CCCE"):
        band(ax, xs, *s[m]["realized"], COLOR[m], "-", f"{LABEL[m]} realized")
        band(ax, xs, *s[m]["nominal"], COLOR[m], "--", f"{LABEL[m]} nominal", marker=None)
    ax.axhline(CENTRAL, color=INK2, lw=1, ls=":")
    ax.text(xs[-1], CENTRAL, "centralized optimum", color=INK2, fontsize=7, ha="right", va="bottom")
    ax.set_ylabel("Coordinator cost  E[J₁+J₂]")
    ax.set_title(f"Sweep over {'R' if sweep == 'R' else 'σ_max'}  ({fixed}, α = 0.99, 100 trials)",
                 fontsize=9, color=INK, loc="left")

    for row, key, ylab in ((1, "gap", "Fairness gap  |E[J₁] − E[J₂]|  (realized)"),
                           (2, "dev", "Deviation rate"),
                           (3, "unsafe", "Unsafe-outcome rate  P(P_c > 10⁻⁶)\n(each method's solved trials)")):
        ax = axes[row, j]
        for m in ("Naive-CE", "CCCE"):
            band(ax, xs, *s[m][key], COLOR[m], "-", LABEL[m])
        ax.set_ylabel(ylab)
    for row in (2, 3):
        axes[row, j].set_ylim(-0.03, 0.8)
    if sweep == "R":   # direct label for the one non-zero safety point
        k = 0
        mu = s["Naive-CE"]["unsafe"][0][k]
        axes[3, j].annotate(f"Naive-CE {mu:.2f}", (xs[k], mu), xytext=(8, 4), textcoords="offset points",
                            fontsize=7, color=INK)

    ax = axes[4, j]
    for m in ("Naive-CE", "CCCE"):
        ax.plot(xs, solved[m], color=COLOR[m], lw=2, marker="o", ms=4, label=LABEL[m])
    ax.set_ylim(-0.05, 1.05)
    ax.set_ylabel("Fraction of trials solved")
    ax.set_xlabel(xlabel)
    if sweep == "R":
        for a in axes[:, j]:
            a.set_xscale("log")
        ax.set_xticks(xs)
        ax.set_xticklabels([f"{int(x)}" for x in xs], rotation=0, fontsize=7)
        ax.minorticks_off()

axes[0, 0].legend(fontsize=7, loc="upper left")
axes[1, 0].legend(fontsize=7, loc="upper left")
fig.text(0.01, 0.004, "Rows 1–3: means over trials where both methods solved; bands: 95% CI over trials. "
         "Realized = exact expectation under agents' noisy deviation\n(CCCE paper, Eqs. 5–7). "
         "Case: modified_case_9; recommendations restricted to P_c ≤ 10⁻⁶; deviations unrestricted.",
         fontsize=6.5, color=INK2)
fig.tight_layout(rect=(0, 0.02, 1, 1))
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUT, f"fig_sweeps.{ext}"), dpi=200)
print("wrote results/fig_sweeps.{png,pdf}")

# --- burden allocation: who carries the avoidance under CCCE? -------------
fig, ax = plt.subplots(figsize=(4.0, 3.0))
pts = [r for r in rows if r["sweep"] == "sigma" and r["method"] == "CCCE" and r["solved"] == 1 and r["sigma_max"] > 0]
ax.scatter([r["sigma1"] - r["sigma2"] for r in pts], [r["nominal1"] - r["nominal2"] for r in pts],
           s=10, color=BLUE, alpha=0.6, edgecolors="none")
ax.axhline(0, color=INK2, lw=0.8)
ax.axvline(0, color=INK2, lw=0.8)
ax.set_xlabel("σ₁ − σ₂  (noise of SC1 minus SC2)")
ax.set_ylabel("E[J₁] − E[J₂]  under CCCE")
ax.set_title("CCCE burden split vs. noise asymmetry (R = 1000)", fontsize=9, color=INK, loc="left")
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUT, f"fig_burden.{ext}"), dpi=200)
same = sum((r["sigma1"] - r["sigma2"]) * (r["nominal1"] - r["nominal2"]) < 0 for r in pts)
print(f"wrote results/fig_burden.{{png,pdf}}; noisier operator carries LESS burden in {same}/{len(pts)} trials")
