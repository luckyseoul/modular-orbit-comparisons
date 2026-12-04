/* Independent check of the prime-length exclusions in FLAT.md, Section 5.
   Written separately from verify_scale_search.cpp: it builds each ranking from the top
   down and normalizes by symmetry differently. Translation puts the largest entry at
   position 0; multiplication by a square then puts the second largest at position 1 or p-1.
   A table over subsets of {1, ..., p-1} holds the least number of falls at square lags
   inside the subset. At p = 31 the table uses 1 GiB. Needs GCC or Clang for the bit builtins.

   cc -O3 verify_scale_search_topdown.c -o /tmp/verify_scale_search_topdown
   /tmp/verify_scale_search_topdown 23 3 SAT
   /tmp/verify_scale_search_topdown 23 5 UNSAT
   /tmp/verify_scale_search_topdown 31 7 UNSAT

   The optional last argument sets the expected answer; a mismatch exits with status 1. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int p, c, nsq, sq[16];
static uint32_t out_edges[32]; /* vertices v + q for nonzero squares q */
static uint8_t *least_falls;   /* bit u-1 of the index stands for vertex u */
static long long nodes;
static int order[32];

static int extend(uint32_t rest, int depth, int fall_budget, const int *rises_left, const int *falls_left) {
    nodes++;
    if (!rest) {
        for (int i = 0; i < nsq; i++)
            if (rises_left[i] || falls_left[i]) return 0;
        return 1;
    }
    uint32_t choices = depth == 0 ? 1u : depth == 1 ? rest & ((1u << 1) | (1u << (p - 1))) : rest;
    for (; choices; choices &= choices - 1) {
        int v = __builtin_ctz(choices);
        uint32_t below = rest & ~(1u << v); /* everything not yet placed lies below v */
        int budget = fall_budget - __builtin_popcount(below & out_edges[v]);
        if (depth >= 1 && budget < least_falls[below >> 1]) continue;
        int up[16], down[16], fits = 1;
        for (int i = 0; i < nsq && fits; i++) {
            up[i] = rises_left[i] - (int)((below >> ((v - sq[i] + p) % p)) & 1);
            down[i] = falls_left[i] - (int)((below >> ((v + sq[i]) % p)) & 1);
            fits = up[i] >= 0 && down[i] >= 0;
        }
        if (!fits) continue;
        order[depth] = v;
        if (extend(below, depth + 1, budget, up, down)) return 1;
    }
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 3 || argc > 4) {
        fprintf(stderr, "usage: verify_scale_search_topdown PRIME POSITIVE_ODD_SCALE [SAT|UNSAT]\n");
        return 2;
    }
    p = atoi(argv[1]);
    c = atoi(argv[2]);
    const char *expected = argc == 4 ? argv[3] : NULL;
    int prime = p >= 3 && p <= 31 && p % 4 == 3;
    for (int d = 3; prime && d * d <= p; d += 2) prime = p % d != 0;
    if (!prime || c < 1 || c > p - 2 || c % 2 == 0
        || (expected && strcmp(expected, "SAT") && strcmp(expected, "UNSAT"))) return 2;

    int is_square[32] = {0};
    for (int x = 1; x < p; x++) is_square[x * x % p] = 1;
    for (int q = 1; q < p; q++)
        if (is_square[q]) sq[nsq++] = q;
    for (int v = 0; v < p; v++)
        for (int i = 0; i < nsq; i++) out_edges[v] |= 1u << ((v + sq[i]) % p);

    size_t size = (size_t)1 << (p - 1);
    least_falls = malloc(size);
    if (!least_falls) {
        fprintf(stderr, "cannot allocate the subset table\n");
        return 1;
    }
    least_falls[0] = 0;
    for (size_t subset = 1; subset < size; subset++) {
        uint32_t vertices = (uint32_t)subset << 1;
        int best = 255;
        for (uint32_t pick = vertices; pick; pick &= pick - 1) {
            int v = __builtin_ctz(pick);
            uint32_t rest = vertices & ~(1u << v);
            int cost = least_falls[rest >> 1] + __builtin_popcount(rest & out_edges[v]);
            if (cost < best) best = cost;
        }
        least_falls[subset] = (uint8_t)best; /* at most 217 on 30 vertices */
    }
    int fewest_falls = nsq + least_falls[size - 1]; /* largest entry at position 0 */
    int excess = p * (p - 1) / 2 - 2 * fewest_falls;

    int rises[16], falls[16];
    for (int i = 0; i < nsq; i++) {
        rises[i] = (p + c) / 2;
        falls[i] = (p - c) / 2;
    }
    int found = extend((1u << p) - 1u, 0, nsq * (p - c) / 2, rises, falls);
    printf("%s p=%d scale=%d F=%d nodes=%lld\n", found ? "SAT" : "UNSAT", p, c, excess, nodes);
    if (found) {
        int ranks[32];
        for (int depth = 0; depth < p; depth++) ranks[order[depth]] = p - 1 - depth;
        for (int i = 0; i < nsq; i++) {
            int margin = 0;
            for (int j = 0; j < p; j++) margin += ranks[(j + sq[i]) % p] > ranks[j] ? 1 : -1;
            if (margin != c) return 1;
        }
        for (int j = 0; j < p; j++) printf("%d ", ranks[j]);
        printf("\n");
    }
    free(least_falls);
    return !expected || !strcmp(expected, found ? "SAT" : "UNSAT") ? 0 : 1;
}
