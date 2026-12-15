"""Minimality on the factory's own number of qubits N, by strongest proof, over the 766 l=3 classes with k<=6.
Bound: n = tau + 1 (Proposition 1). Coset: the exact coset decision on N <= 6 (searches/coset_certify.py, rerun here)
or the capped decision on N = 7 (outputs/checks/coset_n7/capped_n7.json). z3 only: free SAT unsatisfiable on N
(searches/free_sat_proofs.py records) and no exact proof. Deterministic.
    python searches/check_minimality_split.py   -> outputs/checks/minimality_split.json
"""
import os, sys, json, glob, collections
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); O = os.path.join(ROOT, "outputs")
sys.path.insert(0, HERE)
import coset_certify as cc
best = {(r["k"], str(r["orbit"])): r for r in json.load(open(os.path.join(O, "staged_best.json")))["rows"] if r["l"] == 3}
mx = collections.defaultdict(int)
for k in range(1, 7):
    src = os.path.join(O, "staged_pc" if k <= 4 else "staged_A", f"l3_k{k}")
    for f in glob.glob(os.path.join(src, "free_coef*", "*.json")):
        for o, v in json.load(open(f))["per_class"].items():
            mx[(k, o)] = max(mx[(k, o)], max([s["N"] for s in v.get("steps") or [] if s["last"] == "unsat"], default=0))
n7 = {r["target"]: r for r in json.load(open(os.path.join(O, "checks", "coset_n7", "capped_n7.json")))["rows"]}
rows = []; cnt = collections.Counter()
for key, r in sorted(best.items()):
    own = r["N"]; how = None
    if r["n"] == r["tau"] + 1:
        how = "bound"
    elif own <= 6:
        c = cc.certify(cc.parse_target(r["spec"]), r["k"], own, log=lambda *a: None)
        if c["feasible"] and c["Nmin"] == r["n"]:
            how = "coset_le6"
        elif mx.get(key, 0) >= own:
            how = "z3_only"
        rows.append(dict(spec=r["spec"], k=r["k"], N=own, n=r["n"], coset_min=c["Nmin"], z3_unsat_to=mx.get(key, 0), proof=how))
    elif own == 7 and r["spec"] in n7 and n7[r["spec"]]["exists"] is False and n7[r["spec"]]["N_cap"] == r["n"]:
        how = "coset_n7"
    elif mx.get(key, 0) >= own:
        how = "z3_only"
    if how: cnt[how] += 1
    if how and own > 6: rows.append(dict(spec=r["spec"], k=r["k"], N=own, n=r["n"], z3_unsat_to=mx.get(key, 0), proof=how))
out = dict(classes=len(best), proved_on_own_N=sum(cnt.values()), by_strongest_proof=dict(cnt),
           exact=cnt["bound"] + cnt["coset_le6"] + cnt["coset_n7"], rows=rows,
           sources=["outputs/staged_best.json", "outputs/staged_pc|staged_A free_coef records", "outputs/checks/coset_n7/capped_n7.json", "searches/coset_certify.py"])
json.dump(out, open(os.path.join(O, "checks", "minimality_split.json"), "w"), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != "rows"})); [print(x) for x in rows]

# l = 2 and 4 (Fig. 3 squares there): free SAT (z3) proofs only, no exact coset decision at these levels
SB = [r for r in json.load(open(os.path.join(O, "staged_best.json")))["rows"] if r["l"] in (2, 4) and not r.get("third_level_target")]
mx24 = {}
def note(key, steps):
    mx24[key] = max(mx24.get(key, 0), max([s["N"] for s in steps or [] if s.get("last") == "unsat"], default=0))
for src in ("staged_A", "staged_pc"):
    for f in glob.glob(os.path.join(O, src, "l*_k*", "free_coef*", "*.json")):
        d = json.load(open(f))
        for o, v in d["per_class"].items(): note((int(d["L"]), int(d["k"]), o), v.get("steps"))
for f in glob.glob(os.path.join(O, "staged_small", "l*_k*", "iii_f.json")) + glob.glob(os.path.join(O, "staged_l4fix", "l*_k*", "iii_f.json")):
    d = json.load(open(f))
    for o, v in (d.get("steps") or {}).items(): note((d["L"], d["k"], o), v if isinstance(v, list) else v.get("steps"))
c24 = collections.Counter()
for r in SB:
    if mx24.get((r["l"], r["k"], str(r["orbit"])), 0) >= r["N"]:
        c24[f"l{r['l']}_" + ("bound" if r["tau"] is not None and r["n"] == r["tau"] + 1 else "z3_only")] += 1
out["l2_l4_proved_on_own_N"] = dict(sorted(c24.items()))
json.dump(out, open(os.path.join(O, "checks", "minimality_split.json"), "w"), indent=1)
print(out["l2_l4_proved_on_own_N"])
