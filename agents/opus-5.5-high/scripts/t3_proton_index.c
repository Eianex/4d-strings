/* All gauge characters of order 3 of T3 (W neutral): index of every kind and class, and which operators of the three chiral families they forbid (task t3-proton).
   Input: digits, columns, kinds; for each kind the numbers of fields X and of conjugates; matrix, one row per digit (columns: neutral fields, then for each kind X and minus the conjugates).
   Kinds in the order Q u d L e, then the others.  In each class: index = X - conjugates; kept if no index is negative.
   Prints digits, neutral fields kept, index of Q u d L e by class, number of udd, QdL, LLe, QQQL, uude products of the families allowed.   gcc -O3 -march=native */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#define K 8
typedef struct { uint64_t a[K], b[K]; } t3;
static int nw, off[64], sz[64];
static inline void add(t3 *r, const t3 *x, const t3 *y) {
  for (int k = 0; k < nw; k++) {
    uint64_t p = x->a[k], q = x->b[k], s = y->a[k], t = y->b[k];
    r->a[k] = (p & ~(s | t)) | (s & ~(p | q)) | (q & t);
    r->b[k] = (q & ~(s | t)) | (t & ~(p | q)) | (p & s);
  }
}
static inline void cnt(const t3 *s, int k, int *n) {
  int lo = off[k], hi = lo + sz[k], c1 = 0, c2 = 0;
  for (int w = lo / 64; sz[k] && w <= (hi - 1) / 64; w++) {
    uint64_t m = ~0ull;
    if (w == lo / 64) m &= ~0ull << (lo % 64);
    if (w == (hi - 1) / 64 && hi % 64) m &= (1ull << (hi % 64)) - 1;
    c1 += __builtin_popcountll(s->a[w] & m), c2 += __builtin_popcountll(s->b[w] & m);
  }
  n[0] = sz[k] - c1 - c2, n[1] = c1, n[2] = c2;
}
int main(int c, char **v) {
  FILE *f = fopen(v[1], "r");
  int D, nc, nk, dg[64] = {0};
  static t3 F[64], s[65];
  if (c < 2 || !f || fscanf(f, "%d %d %d", &D, &nc, &nk) != 3 || nc > 64 * K) return 1;
  nw = (nc + 63) / 64;
  for (int i = 0, o = 0; i <= 2 * nk; i++) {
    if (fscanf(f, "%d", &sz[i]) != 1) return 1;
    off[i] = o, o += sz[i];
  }
  for (int i = 0; i < D; i++)
    for (int j = 0; j < nc; j++) {
      int x;
      if (fscanf(f, "%d", &x) != 1) return 1;
      if (x) (x == 1 ? F[i].a : F[i].b)[j / 64] |= 1ull << (j % 64);
    }
  long all = 0, kept = 0;
  for (;;) {
    int e[32][3], ok = 1, i = 0, n[3];
    all++;
    for (int k = 0; k < nk && ok; k++) {
      int A[3], B[3];
      cnt(&s[0], 1 + 2 * k, A), cnt(&s[0], 2 + 2 * k, B);
      for (int q = 0; q < 3; q++) ok &= (e[k][q] = A[q] - B[q]) >= 0;
    }
    if (ok) {
      int *Q = e[0], *u = e[1], *d = e[2], *L = e[3], *E = e[4], o[5] = {0};
      kept++;
      for (int a = 0; a < 3; a++)
        for (int b = 0; b < 3; b++) {
          int g = (6 - a - b) % 3;
          o[1] += Q[a] * d[b] * L[g];
          if (a <= b) {
            int dd = a == b ? d[a] * (d[a] - 1) / 2 : d[a] * d[b], ll = a == b ? L[a] * (L[a] - 1) / 2 : L[a] * L[b], uu = a == b ? u[a] * (u[a] - 1) / 2 : u[a] * u[b];
            o[0] += u[g] * dd, o[2] += E[g] * ll;
            for (int x = 0; x < 3; x++) o[4] += uu * d[x] * E[(g + 3 - x) % 3];
          }
          for (int x = 0; x < 3; x++) o[3] += Q[a] * Q[b] * Q[x] * L[(g + 3 - x) % 3];
        }
      cnt(&s[0], 0, n);
      for (int j = 0; j < D; j++) putchar('0' + dg[j]);
      printf(" %d", n[0]);
      for (int k = 0; k < 5; k++) printf(" %d%d%d", e[k][0], e[k][1], e[k][2]);
      for (int k = 0; k < 5; k++) printf(" %d", o[k]);
      puts("");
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
  fprintf(stderr, "%ld characters, %ld without negative index\n", all, kept);
}
