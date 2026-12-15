"""Independent check of the worked example of Sec. V A: the [[24,5,2]]_8 factory for T1 CCZ123 CS45 (spec 'T0,CS34,CCZ012'
in outputs/staged_best.json). Checks, without the search code:
  - the factory condition by Moebius inversion of the phase table on all 2^8 basis states (l = 3 thresholds pi/2, pi, 2pi
    for monomials of degree 1, 2, 3 that touch a check);
  - n = 24 inputs, distance 2 (every rotation has a nonzero check part);
  - kappa = number of fault pairs with equal check parts and different output parts;
  - the Clifford correction D (the nonzero check-touching monomials);
  - the stated structure of the 24 rotations (6 + 6 + 9 + 3).
The output class is checked separately with side_projects/resource_estimate/block_class.py (an independent labelling).
    python searches/check_example_24_5_2.py  -> outputs/checks/example_24_5_2.json
"""
import os, json, itertools
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
rows = json.load(open(os.path.join(ROOT, "outputs", "staged_best.json")))["rows"]
r = [x for x in rows if x["l"] == 3 and x["spec"] == "T0,CS34,CCZ012"][0]
G = [(frozenset(S), c) for S, c in r["gates"]]
k, N = 5, 8
O, C = frozenset(range(k)), frozenset(range(k, N))
ph = [sum(2 * c for S, c in G if sum((x >> q) & 1 for q in S) % 2) % 16 for x in range(1 << N)]   # units of pi/8
viol, D = 0, []
for t in range(1, 4):
    for T in itertools.combinations(range(N), t):
        if set(T) <= O:
            continue
        coef = sum((-1) ** (t - len(U)) * ph[sum(1 << q for q in U)]
                   for s in range(t + 1) for U in itertools.combinations(T, s)) % 16
        viol += coef % {1: 4, 2: 8, 3: 16}[t] != 0
        if coef:
            D.append([list(T), coef])
A = [(S & O, S & C) for S, _ in G]
kappa = sum(1 for i, j in itertools.combinations(range(len(A)), 2) if A[i][1] == A[j][1] and A[i][0] != A[j][0])
undetected = sum(1 for i, j in itertools.combinations(range(len(A)), 2) if A[i][1] == A[j][1])
q123, q45 = frozenset({0, 1, 2}), frozenset({3, 4})
groups = dict(
    q123_with_one_or_two_checks=sum(1 for o, c in A if o == q123 and 1 <= len(c) <= 2),
    proper_subsets_of_q123_with_all_checks=sum(1 for o, c in A if o and o < q123 and c == C),
    q45_q4_q5_with_two_checks=sum(1 for o, c in A if o and o <= q45 and len(c) == 2),
    checks_alone=sum(1 for o, c in A if not o and len(c) == 1))
res = dict(spec=r["spec"], n=sum(1 for _, c in G if c % 2), all_coeff_one=all(c == 1 for _, c in G), N=N,
           factory_condition_violations=viol, every_rotation_has_check_part=all(c for _, c in A),
           kappa=kappa, undetected_pairs=undetected, D=D, structure=groups, catalogue_kappa=r.get("c"), syn_n=r.get("syn_n"))
assert viol == 0 and res["n"] == 24 and kappa == 36 and sum(groups.values()) == 24, res
json.dump(res, open(os.path.join(ROOT, "outputs", "checks", "example_24_5_2.json"), "w"), indent=1)
print(res)
