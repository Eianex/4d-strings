// t2_vacuum_scan.c for up to 256 fields plus roots (T3 has 171 + 38).  Same input, same output:
// dim nf nr ; dim direction rows, then the base row; one digit 0-2 per field and per root.  argv: file, smallest |S|, largest n_F, print
// gcc -O3 -march=native -o scan t3_vacuum_scan.c
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define K 4
typedef struct { uint64_t a[K], b[K]; } t3;
static inline void add(t3 *r, const t3 *x, const t3 *y) {
  for (int k = 0; k < K; k++) {
    uint64_t p = x->a[k], q = x->b[k], s = y->a[k], t = y->b[k];
    r->a[k] = (p & ~(s | t)) | (s & ~(p | q)) | (q & t);
    r->b[k] = (q & ~(s | t)) | (t & ~(p | q)) | (p & s);
  }
}
int main(int c, char **v) {
  int D, nf, nr;
  FILE *f = fopen(v[1], "r");
  int smin = atoi(v[2]), marg = atoi(v[3]);
  if (fscanf(f, "%d %d %d", &D, &nf, &nr) != 3 || nf + nr > 64 * K) return 1;
  t3 F[64], s[64];
  uint64_t mf[K] = {0}, mr[K] = {0};
  for (int j = 0; j < nf + nr; j++) (j < nf ? mf : mr)[j / 64] |= 1ull << (j % 64);
  for (int i = 0; i <= D; i++) {
    memset(&F[i], 0, sizeof(t3));
    for (int j = 0; j < nf + nr; j++) {
      int x;
      if (fscanf(f, "%d", &x) != 1) return 1;
      if (x) (x == 1 ? F[i].a : F[i].b)[j / 64] |= 1ull << (j % 64);
    }
  }
  int dg[64] = {0};
  for (int i = 0; i <= D; i++) s[i] = F[D];
  while (1) {
    int n1 = 0, n2 = 0, r1 = 0, r2 = 0;
    for (int k = 0; k < K; k++) {
      n1 += __builtin_popcountll(s[0].a[k] & mf[k]); n2 += __builtin_popcountll(s[0].b[k] & mf[k]);
      r1 += __builtin_popcountll(s[0].a[k] & mr[k]); r2 += __builtin_popcountll(s[0].b[k] & mr[k]);
    }
    int n0 = nf - n1 - n2, r0 = nr - r1 - r2;
    if (n0 >= smin && n0 - D - r0 >= 0 && n1 - r1 <= marg && c > 4) {
      for (int i = 0; i < D; i++) putchar('0' + dg[i]);
      printf(" %d %d %d %d %d %d\n", n0, n1, n2, r0, r1, r2);
    }
    int i = 0;
    while (i < D) {
      dg[i]++;
      if (dg[i] < 3) { add(&s[i], &s[i], &F[i]); break; }
      dg[i] = 0; i++;
    }
    if (i == D) break;
    for (int j = i - 1; j >= 0; j--) s[j] = s[i];
  }
}
