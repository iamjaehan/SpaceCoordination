"""Convert Quentin's trajectory-game pickle into a plain JSON file for Julia.

Usage: python -I scripts/export_pkl.py "case9_11_control_profiles (1).pkl" data/case9.json
Only unpickle trusted files (deserialization can execute code).
"""
import json
import pickle
import sys

import numpy as np

src, dst = sys.argv[1], sys.argv[2]
with open(src, "rb") as f:
    d = pickle.load(f)

profiles = d["profiles"]
cross = d["cross_strategy_collision_probability"]
labels = [p["label"] for p in profiles]
assert labels == list(cross["labels"])

J = np.asarray([p["total_cost"] for p in profiles], dtype=float).T          # (2, 11)
Ju = np.asarray([p["control_input_cost"] for p in profiles], dtype=float).T
Jf = np.asarray([p["final_deviation_cost"] for p in profiles], dtype=float).T
P = np.asarray(cross["probability"], dtype=float)                           # (11, 11) rows: sc1, cols: sc2
P_se = np.asarray(cross["replicate_se"], dtype=float)
assert J.shape == (2, 11) and P.shape == (11, 11)
assert np.allclose(J, Ju + Jf)
assert np.all(np.isfinite(J)) and np.all(np.isfinite(P)) and np.all((P >= 0) & (P <= 1))

# cross-check matrix orientation against the per-cell records
for r in cross["records"]:
    assert r["player1_label"] == labels[r["row"]] and r["player2_label"] == labels[r["column"]]
    assert np.isclose(P[r["row"], r["column"]], r["probability"])

out = {
    "scenario": d["scenario"],
    "schema_version": d["schema_version"],
    "labels": labels,
    "kappa": [float(p["kappa"]) for p in profiles],
    "sampled_kkt_pass": [bool(p["sampled_kkt_pass"]) for p in profiles],
    "duration_min": np.asarray([p["duration_min"] for p in profiles]).T.tolist(),
    "total_cost": J.tolist(),
    "control_input_cost": Ju.tolist(),
    "final_deviation_cost": Jf.tolist(),
    "normalization_scale": float(d["cost_metadata"]["objective_normalization_scale"]),
    "probability": P.tolist(),            # P[r][s]: row r = sc1 action, col s = sc2 action
    "replicate_se": P_se.tolist(),
    "risk_limit": float(cross["records"][0]["risk_limit"]),
    "protected_distance_m": float(cross["records"][0]["protected_distance_m"]),
}
with open(dst, "w") as f:
    json.dump(out, f, indent=1)
print(f"wrote {dst}")
