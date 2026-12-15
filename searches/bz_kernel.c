/* Exact inner loop of coset_certify.capped_exists, in C.

Reads from stdin: d ncoord N_cap w_max, then the reduced coset representative bb and the d systematic
generators G[i], each as two 64-bit words (low, high; ncoord <= 128). Enumerates, depth first, every subset
of at most w_max generators, and prints "found <weight>" as soon as a vector bb ^ sum(G) has weight < N_cap,
or "none <best>" with the least weight seen when no subset gives one. Deterministic. */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>

static int d, ncoord, N_cap, w_max, best = 1 << 30;
static uint64_t G[256][2];
static unsigned long long visited = 0;

static int dfs(int start, int left, uint64_t a0, uint64_t a1) {
    int wt = __builtin_popcountll(a0) + __builtin_popcountll(a1);
    visited++;
    if (wt < best) best = wt;
    if (wt < N_cap) return 1;
    if (left == 0) return 0;
    for (int i = start; i < d; i++)
        if (dfs(i + 1, left - 1, a0 ^ G[i][0], a1 ^ G[i][1])) return 1;
    return 0;
}

int main(void) {
    uint64_t b0, b1;
    if (scanf("%d %d %d %d", &d, &ncoord, &N_cap, &w_max) != 4 || d > 256 || ncoord > 128) return 2;
    if (scanf("%llu %llu", (unsigned long long *)&b0, (unsigned long long *)&b1) != 2) return 2;
    for (int i = 0; i < d; i++)
        if (scanf("%llu %llu", (unsigned long long *)&G[i][0], (unsigned long long *)&G[i][1]) != 2) return 2;
    int found = dfs(0, w_max, b0, b1);
    if (found) printf("found %d visited %llu\n", best, visited);
    else printf("none %d visited %llu\n", best, visited);
    return 0;
}
