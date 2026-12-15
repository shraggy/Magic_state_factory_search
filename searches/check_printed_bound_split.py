"""Full fewer/same/more split of the smallest factory found against the
'printed bound': the least input count Table I of Campbell-Howard prints
for a class, with case 2 taken as valid (synthillation_bound.thm1 with the
printed Delta), floored at tau+1. Writes outputs/checks/printed_bound_split.json."""
import sys, os, json, collections
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "searches"))
import synthillation_bound as sb
S = json.load(open(os.path.join(ROOT, "outputs", "synthillation_strongest_l3.json")))
M = {(x["k"], x["spec"]): x for x in json.load(open(os.path.join(ROOT, "outputs", "staged_best.json")))["rows"] if x["l"] == 3}
split = collections.Counter(); bench_minus_bound = collections.Counter(); by = collections.Counter()
CASE = {True: {(0, 0): 1, (0, 1): 2, (1, 0): 3, (1, 1): 4}, False: {(0, 0): 5, (0, 1): 6, (1, 0): 7, (1, 1): 8}}
def argcase(tau, mu, lin, DL, DN):
    D = DL if lin else DN
    return min((a + 2 * b + D[(a % 2, b % 2)], CASE[lin][(a % 2, b % 2)]) for a in (tau, tau + 1) for b in (mu, mu + 1) if (a % 2, b % 2) in D)
below = collections.Counter(); more_by_case = collections.Counter(); c2only = collections.Counter()
for o in S:
    lin = any(g.startswith("T") for g in o["spec"].split(","))
    lb = max(sb.thm1(o["tau"], o["mu"], lin, sb.DL_PRINTED, sb.DN_PRINTED), o["tau"] + 1)
    n = M[(o["k"], o["spec"])]["n"]
    bench_minus_bound[o["best_n"] - lb] += 1
    s = "fewer" if n < lb else ("same" if n == lb else "more")
    split[s] += 1
    if n != lb: by[(s, abs(n - lb))] += 1
    real = max(sb.thm1(o["tau"], o["mu"], lin, sb.DL_REAL, sb.DN_REAL), o["tau"] + 1)
    if lb < real:   # the printed minimum is below every valid construction: which printed case gives it
        case = argcase(o["tau"], o["mu"], lin, sb.DL_PRINTED, sb.DN_PRINTED)[1]
        below[case] += 1
        if n > lb: more_by_case[case] += 1
    # reading with only case 2 as printed (case 6 at its real Delta = 2), padding into case 2 allowed
    q = max(sb.thm1(o["tau"], o["mu"], lin, sb.DL_PRINTED, sb.DN_REAL), o["tau"] + 1)
    c2only["fewer" if n < q else ("same" if n == q else "more")] += 1
out = {"classes": len(S), "factory_vs_printed_bound": dict(split),
       "by_margin": {f"{s}_{m}": v for (s, m), v in sorted(by.items())},
       "printed_below_valid_by_case": {f"case{k}": v for k, v in sorted(below.items())},
       "factory_more_than_printed_by_case": {f"case{k}": v for k, v in sorted(more_by_case.items())},
       "factory_vs_case2_only_printed": dict(c2only),
       "benchmark_minus_printed_bound": {str(k): v for k, v in sorted(bench_minus_bound.items())},
       "sources": ["outputs/synthillation_strongest_l3.json", "outputs/staged_best.json", "searches/synthillation_bound.py"]}
json.dump(out, open(os.path.join(ROOT, "outputs", "checks", "printed_bound_split.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
