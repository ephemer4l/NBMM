/* Independent brute force for N = 2: counts bilinear monomial embeddings with coefficient readout over
   Z[x]/Phi_m(x), with f(0,0) = 0. mode 0: integer condition (every odd p), mode 2: condition mod 2.
   Phi_m from x^m - 1 by exact division, remainders of x^a by repeated multiplication by x. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXM 200
static long cyc[MAXM + 1][MAXM + 2]; static int deg[MAXM + 1]; static int done_[MAXM + 1];
static void Phi(int m) {
  if (done_[m]) return;
  long num[MAXM + 2]; memset(num, 0, sizeof num); num[0] = -1; num[m] = 1; int dn = m;
  for (int d = 1; d < m; d++) if (m % d == 0) {
    Phi(d); long q[MAXM + 2]; memset(q, 0, sizeof q); int dd = deg[d];
    for (int i = dn - dd; i >= 0; i--) { long c = num[i + dd]; q[i] = c; for (int j = 0; j <= dd; j++) num[i + j] -= c * cyc[d][j]; }
    for (int i = 0; i < dd; i++) if (num[i] != 0) { fprintf(stderr, "not exact\n"); exit(1); }
    dn -= dd; memcpy(num, q, sizeof q);
  }
  memcpy(cyc[m], num, sizeof num); deg[m] = dn; done_[m] = 1;
}
static int m, n, mode; static int R[MAXM][MAXM];
static int ok(int a, int c, int want) { int v = R[a % m][c]; if (mode == 2) v = ((v % 2) + 2) % 2; return v == want; }
int main(int argc, char **argv) {
  m = atoi(argv[1]); mode = atoi(argv[2]); Phi(m); n = deg[m];
  long r[MAXM]; memset(r, 0, sizeof r); r[0] = 1;
  for (int a = 0; a < m; a++) {
    for (int c = 0; c < n; c++) R[a][c] = (int)r[c];
    long top = r[n - 1]; for (int c = n - 1; c > 0; c--) r[c] = r[c - 1]; r[0] = 0;
    for (int c = 0; c < n; c++) r[c] -= top * cyc[m][c];
  }
  if (r[0] != 1) { fprintf(stderr, "x^m != 1\n"); return 1; }
  for (int c = 1; c < n; c++) if (r[c] != 0) { fprintf(stderr, "x^m != 1\n"); return 1; }
  long count = 0;
  int f[2][2], g[2][2], cc[2][2];
  f[0][0] = 0;
  /* full check of one target (i,l) at c over all 16 pairs, given all f and g */
  for (f[0][1] = 0; f[0][1] < m; f[0][1]++)
  for (f[1][0] = 0; f[1][0] < m; f[1][0]++)
  for (f[1][1] = 0; f[1][1] < m; f[1][1]++)
  for (g[0][0] = 0; g[0][0] < m; g[0][0]++)
  for (g[1][0] = 0; g[1][0] < m; g[1][0]++) {
    /* targets (0,0) and (1,0) only involve g(.,0) for l = 0 pairs; check partial conditions with l' = l = 0 */
    int cand[2][MAXM], nc[2] = {0, 0};
    for (int i = 0; i < 2; i++) for (int c = 0; c < n; c++) {
      int good = 1;
      for (int i1 = 0; i1 < 2 && good; i1++) for (int j = 0; j < 2 && good; j++) for (int k = 0; k < 2 && good; k++)
        if (!ok(f[i1][j] + g[k][0], c, (i1 == i && j == k) ? 1 : 0)) good = 0;
      if (good) cand[i][nc[i]++] = c;
    }
    if (!nc[0] || !nc[1]) continue;
    for (g[0][1] = 0; g[0][1] < m; g[0][1]++)
    for (g[1][1] = 0; g[1][1] < m; g[1][1]++) {
      int cand1[2][MAXM], nc1[2] = {0, 0};
      for (int i = 0; i < 2; i++) for (int c = 0; c < n; c++) {
        int good = 1;
        for (int i1 = 0; i1 < 2 && good; i1++) for (int j = 0; j < 2 && good; j++) for (int k = 0; k < 2 && good; k++)
          for (int l1 = 0; l1 < 2 && good; l1++)
            if (!ok(f[i1][j] + g[k][l1], c, (i1 == i && j == k && l1 == 1) ? 1 : 0)) good = 0;
        if (good) cand1[i][nc1[i]++] = c;
      }
      if (!nc1[0] || !nc1[1]) continue;
      for (int i = 0; i < 2; i++) for (int t = 0; t < nc[i]; t++) {
        /* target (i,0) at cand[i][t]: also check pairs with l1 = 1 */
        int c = cand[i][t], good = 1;
        for (int i1 = 0; i1 < 2 && good; i1++) for (int j = 0; j < 2 && good; j++) for (int k = 0; k < 2 && good; k++)
          if (!ok(f[i1][j] + g[k][1], c, 0)) good = 0;
        if (good) { cc[i][0] = c; goto next_i; }
      }
      continue;
      next_i:;
      /* recheck both targets (0,0) and (1,0) have a full candidate */
      {
        int have[2] = {0, 0};
        for (int i = 0; i < 2; i++) for (int t = 0; t < nc[i] && !have[i]; t++) {
          int c = cand[i][t], good = 1;
          for (int i1 = 0; i1 < 2 && good; i1++) for (int j = 0; j < 2 && good; j++) for (int k = 0; k < 2 && good; k++)
            if (!ok(f[i1][j] + g[k][1], c, 0)) good = 0;
          if (good) have[i] = 1;
        }
        if (have[0] && have[1]) count++;
      }
    }
  }
  printf("m %d n %d mode %s embeddings_with_f00_0 %ld\n", m, n, mode == 2 ? "p=2" : "odd p", count);
  return 0;
}
