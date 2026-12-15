"""Spacetime proxy of the l=3 catalogue against the synthillation construction we built.

In the Pauli-based (Litinski) model each rotation is one step and Clifford gates, D among them,
are commuted into the final check measurements at no cost, so a factory occupies N qubits for
n steps. This compares N and n*N of the smallest factory found (outputs/staged_best.json) with
the strongest synthillation instance (outputs/synthillation_strongest_l3.json) for the 766
classes with k<=6, and writes outputs/checks/spacetime_proxy.json.
"""
import collections
import json
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
rows = [x for x in json.load(open(ROOT / "outputs/staged_best.json"))["rows"]
        if x["l"] == 3 and x["k"] <= 6]
syn = {x["spec"]: x for x in json.load(open(ROOT / "outputs/synthillation_strongest_l3.json"))}
assert len(rows) == 766 and all(x["spec"] in syn for x in rows)

counts = collections.Counter()
ratio = []
for x in rows:
    s = syn[x["spec"]]
    v = "fewer" if x["n"] < s["best_n"] else "same" if x["n"] == s["best_n"] else "more"
    w = "N_less" if x["N"] < s["best_N"] else "N_equal" if x["N"] == s["best_N"] else "N_more"
    counts[f"{v}|{w}"] += 1
    if v == "fewer":
        ratio.append(x["n"] * x["N"] / (s["best_n"] * s["best_N"]))

out = {
    "classes": len(rows),
    "counts_inputs_vs_qubits": dict(sorted(counts.items())),
    "nN_ratio_on_fewer": {"count": len(ratio), "median": statistics.median(ratio),
                          "min": min(ratio), "max": max(ratio)},
}
(ROOT / "outputs/checks/spacetime_proxy.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
