/* Order-3 R characters of T3 on the fields kept by one gauge Z2, with the condition "every pair massless in W can get a mass from K" inside the loop (task t3-small).
   Input: digits, columns, blocks; block sizes; matrix (one row per digit, then the offset).  Blocks: neutral fields kept, roots kept, then for each kind and coset of the Z2: X, W - conjugate, broken
   roots like X, W - broken roots like the conjugate; preceded by the kind of every group of four.  argv: file, rank, smallest N, most conditions, most coloured pairs (u, t, d, Q).
   In a class q the excess e_q = X - (W - conjugate) stays massless in W.  K joins an X of class q with a conjugate counted in class q + 1.
   Prints digits, n0, n1, r0, r1, N, massless pairs of the eight kinds.   gcc -O3 -march=native */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define K 8
typedef struct { uint64_t a[K], b[K]; } t3;
static int nk, sz[512], off[512], kind[128], nw;
static inline void add(t3 *r, const t3 *x, const t3 *y) {
  for (int k = 0; k < nw; k++) {
    uint64_t p = x->a[k], q = x->b[k], s = y->a[k], t = y->b[k];
    r->a[k] = (p & ~(s | t)) | (s & ~(p | q)) | (q & t);
    r->b[k] = (q & ~(s | t)) | (t & ~(p | q)) | (p & s);
  }
}
static inline void cnt(const t3 *s, int k, int *n) {
  int lo = off[k], hi = off[k] + sz[k], c1 = 0, c2 = 0;
  for (int w = lo / 64; sz[k] && w <= (hi - 1) / 64; w++) {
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
  int D, nc, o = 0, rk = atoi(v[2]), nmin = atoi(v[3]), most = atoi(v[4]), col = atoi(v[5]), dg[64] = {0};
  static t3 F[64], s[64];
  if (c < 6 || !f || fscanf(f, "%d %d %d", &D, &nc, &nk) != 3 || nc > 64 * K) return 1;
  nw = (nc + 63) / 64;
  int ng = (nk - 2) / 4;
  for (int i = 0; i < ng; i++)
    if (fscanf(f, "%d", &kind[i]) != 1) return 1;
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
  long seen = 0, kept = 0;
  for (;;) {
    int n[3], r[3], i = 0;
    cnt(&s[0], 0, n);
    if (n[0] > rk) {
      cnt(&s[0], 1, r);
      int nD = n[0] - rk - r[0], nF = n[1] - r[1], N = nD - nF;
      if (nD >= 0 && N >= nmin && nF <= most) {
        int pos[8] = {0}, neg[8] = {0}, mat[8] = {0}, ok = 1;
        seen++;
        for (int z = 0; z < ng; z++) {
          int A[3], B[3], g[3], h[3], e[3];
          cnt(&s[0], 2 + 4 * z, A), cnt(&s[0], 3 + 4 * z, B), cnt(&s[0], 4 + 4 * z, g), cnt(&s[0], 5 + 4 * z, h);
          for (int q = 0; q < 3; q++) e[q] = (A[q] - g[q]) - (B[q] - h[q]);
          for (int q = 0; q < 3; q++) {
            int p = e[q], m = -e[(q + 1) % 3];
            if (p > 0) pos[kind[z]] += p;
            else neg[kind[z]] -= p;
            if (p > 0 && m > 0) mat[kind[z]] += p < m ? p : m;
          }
        }
        for (int z = 0; z < 8 && ok; z++) ok = mat[z] >= (pos[z] < neg[z] ? pos[z] : neg[z]);
        if (ok && mat[4] + mat[5] + mat[6] + mat[7] <= col) {
          kept++;
          for (int j = 0; j < D; j++) putchar('0' + dg[j]);
          printf(" %d %d %d %d %d", n[0], n[1], r[0], r[1], N);
          for (int z = 0; z < 8; z++) printf(" %d", mat[z]);
          puts("");
        }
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
  fprintf(stderr, "%ld with N >= %d and at most %d conditions, %ld kept\n", seen, nmin, most, kept);
}
