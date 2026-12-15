"""n-capped exact decision on the Reed-Muller coset of coset_certify.py, with the inner loop in C.

Same logic as coset_certify.capped_exists: m disjoint information sets of the coset's generators; a vector of
weight < N_cap has at most floor((N_cap-1)/m) nonzeros on one of them, so enumerating every subset of at most
that many generators in systematic form on each set is complete. The enumeration runs in bz_kernel.c.
Prints one JSON line: target, k, n (circuit qubits), N_cap, dim, sets, w_max, exists (a factory with fewer than
N_cap inputs on n circuit qubits), best weight seen, visited subsets, seconds.

usage: python coset_capped.py --target T0,T1,T2,T3 --k 4 --n 7 --cap 20
"""
import argparse
import json
import os
import random
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from coset_certify import affine_space, gf2_rref, parse_target  # noqa: E402

KERNEL = os.path.join(HERE, "bz_kernel")


def build_kernel():
    src = KERNEL + ".c"
    if not os.path.exists(KERNEL) or os.path.getmtime(KERNEL) < os.path.getmtime(src):
        subprocess.run(["cc", "-O2", "-o", KERNEL, src], check=True)


def info_sets(C0, ncoord, seed=1):
    """Disjoint information sets: each is the pivot set of a reduction that puts the coordinates not yet used
    first (in a seeded random order), kept only if every pivot falls among them. Pivots are positions in the
    permuted order and are mapped back to original coordinates.

    coset_certify.capped_exists used the permuted positions as original coordinates and never checked that
    the set is systematic, so its n=7 decisions are not guaranteed complete; this replaces it."""
    d = len(C0)
    rnd = random.Random(seed)
    used, sets = set(), []
    while True:
        free = [c for c in range(ncoord) if c not in used]
        if len(free) < d:
            break
        rnd.shuffle(free)
        cols = free + sorted(used)
        perm = {c: i for i, c in enumerate(cols)}
        G = [sum(1 << perm[c] for c in range(ncoord) if v >> c & 1) for v in C0]
        R, piv = gf2_rref(G, ncoord)
        assert len(R) == d
        info = {cols[p] for p in piv}
        if info & used:
            break
        sets.append(info)
        used |= info
    return sets


def decide(b, C0, ncoord, N_cap):
    d = len(C0)
    if d == 0:
        w = bin(b).count("1")
        return dict(exists=w < N_cap, best=w, sets=0, w_max=0, visited=1)
    sets = info_sets(C0, ncoord)
    m = len(sets)
    w_max = (N_cap - 1) // m
    best, visited = None, 0
    for s in sets:
        order = sorted(s) + [c for c in range(ncoord) if c not in s]
        perm = {c: i for i, c in enumerate(order)}

        def remap(v):
            return sum(1 << perm[c] for c in range(ncoord) if v >> c & 1)

        G, piv = gf2_rref([remap(v) for v in C0], ncoord)
        assert len(G) == d and sorted(piv) == list(range(d)), "information set is not systematic"
        bb = remap(b)
        for g, p in zip(G, piv):
            if bb >> p & 1:
                bb ^= g
        mask = (1 << 64) - 1
        lines = [f"{d} {ncoord} {N_cap} {w_max}", f"{bb & mask} {bb >> 64}"]
        lines += [f"{g & mask} {g >> 64}" for g in G]
        out = subprocess.run([KERNEL], input="\n".join(lines) + "\n", capture_output=True, text=True,
                             check=True).stdout.split()
        wt, vis = int(out[1]), int(out[3])
        visited += vis
        best = wt if best is None else min(best, wt)
        if out[0] == "found":
            return dict(exists=True, best=best, sets=m, w_max=w_max, visited=visited)
    return dict(exists=False, best=best, sets=m, w_max=w_max, visited=visited)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", required=True)
    ap.add_argument("--k", type=int, required=True)
    ap.add_argument("--n", type=int, required=True, help="circuit qubits")
    ap.add_argument("--cap", type=int, required=True, help="ask for a factory with fewer inputs than this")
    a = ap.parse_args()
    build_kernel()
    t = time.time()
    sp = affine_space(parse_target(a.target), a.k, a.n)
    if sp is None:
        res = dict(feasible=False)
    else:
        b, C0, ncoord = sp
        res = dict(feasible=True, dim=len(C0), ncoord=ncoord, **decide(b, C0, ncoord, a.cap))
    res = dict(target=a.target, k=a.k, n=a.n, N_cap=a.cap, **res, seconds=round(time.time() - t, 2))
    print(json.dumps(res), flush=True)


if __name__ == "__main__":
    main()
