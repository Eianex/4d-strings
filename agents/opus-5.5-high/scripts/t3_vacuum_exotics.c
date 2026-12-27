/* All order-3 characters of the fields of a model, counting light half-charged states (task t3-vacuum).
   Input (from t3_vacuum_exotics.py): D nc nk / sizes of the nk column blocks / D rows of the linear part and one of the offset, values mod 3.
   Blocks: neutral fields, hidden roots, then for each kind: fields, W - conjugates, broken roots of the two.  Kinds 1, 3, 5 are the half-charged ones.
   Prints digits, n0 n1 n2 r0 r1 and the massless pairs of each kind for the characters with at most mx half-charged pairs; histogram on stderr. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define K 7
typedef struct { uint64_t a[K], b[K]; } t3;
static int nk, sz[64], off[64];
static inline void add(t3 *r, const t3 *x, const t3 *y) {
  for (int k = 0; k < K; k++) {
    uint64_t p = x->a[k], q = x->b[k], s = y->a[k], t = y->b[k];
    r->a[k] = (p & ~(s | t)) | (s & ~(p | q)) | (q & t);
    r->b[k] = (q & ~(s | t)) | (t & ~(p | q)) | (p & s);
  }
}
static inline void cnt(const t3 *s, int k, int *n) {
  int lo = off[k], hi = off[k] + sz[k], c1 = 0, c2 = 0;
  for (int w = lo / 64; w <= (hi - 1) / 64 && sz[k]; w++) {
    uint64_t m = ~0ull;
    if (w == lo / 64) m &= ~0ull << (lo % 64);
    if (w == (hi - 1) / 64 && hi % 64) m &= (1ull << (hi % 64)) - 1;
    c1 += __builtin_popcountll(s->a[w] & m);
    c2 += __builtin_popcountll(s->b[w] & m);
  }
  n[0] = sz[k] - c1 - c2, n[1] = c1, n[2] = c2;
}
int main(int c, char **v) {
  FILE *f = fopen(v[1], "r");
  int D, nc, o = 0, smin = atoi(v[2]), mx = atoi(v[3]), maxF = atoi(v[4]), dg[64] = {0};
  static long hist[200];
  static t3 F[64], s[64];
  if (c < 5 || !f || fscanf(f, "%d %d %d", &D, &nc, &nk) != 3 || nc > 64 * K) return 1;
  for (int i = 0; i < nk; i++) {
    if (fscanf(f, "%d", &sz[i]) != 1) return 1;
    off[i] = o, o += sz[i];
  }
  for (int i = 0; i <= D; i++)
    for (int j = 0; j < nc; j++) {
      int x;
      if (fscanf(f, "%d", &x) != 1) return 1;
      if (x) (x == 1 ? F[i].a : F[i].b)[j / 64] |= 1ull << (j % 64);
    }
  for (int i = 0; i <= D; i++) s[i] = F[D];
  for (;;) {
    int n[3], r[3], i = 0, tot = 0, e[16], nz = (nk - 2) / 4;
    cnt(&s[0], 0, n), cnt(&s[0], 1, r);
    if (n[0] >= smin && n[0] - D - r[0] >= 0 && n[1] - r[1] <= maxF) {
      for (int z = 0; z < nz; z++) {
        int A[3], B[3], g[3], h[3], p = 0, m = 0;
        cnt(&s[0], 2 + 4 * z, A), cnt(&s[0], 3 + 4 * z, B), cnt(&s[0], 4 + 4 * z, g), cnt(&s[0], 5 + 4 * z, h);
        for (int q = 0; q < 3; q++) {
          int d = (B[q] - h[q]) - (A[q] - g[q]);
          d > 0 ? (p += d) : (m -= d);
        }
        e[z] = z ? p : m;
        if (z == 1 || z == 3 || z == 5) tot += p;
      }
      if (tot < 200) hist[tot]++;
      if (tot <= mx) {
        for (int j = 0; j < D; j++) putchar('0' + dg[j]);
        printf(" %d %d %d %d %d", n[0], n[1], n[2], r[0], r[1]);
        for (int z = 0; z < nz; z++) printf(" %d", e[z]);
        puts("");
      }
    }
    while (i < D) {
      if (++dg[i] < 3) {
        add(&s[i], &s[i], &F[i]);
        break;
      }
      dg[i++] = 0;
    }
    if (i == D) break;
    for (int j = i - 1; j >= 0; j--) s[j] = s[i];
  }
  for (int i = 0; i < 200; i++)
    if (hist[i]) fprintf(stderr, "%d:%ld ", i, hist[i]);
  fprintf(stderr, "\n");
}
