// Second character on the lattice of a protected set S (task t3-vacuum).  Input: p (2 or 3), dim, four sizes (fields of S, F sources, unbroken roots, roots of
// the class of W), then dim rows of digits mod p.  Prints every element psi (one of each pair psi, -psi) with |S'| >= smin, n_D = |S'| - rank - r0' >= 0 and
// n_F = X' - r1' <= min(maxF, n_D + slack).  Primes count what stays with psi = 0.   argv: file smin rank maxF slack
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define K 4
typedef struct { uint64_t a[K], b[K]; } t3;
int main(int c, char **v) {
  int p, D, n[4], tot = 0;
  FILE *f = fopen(v[1], "r");
  int smin = atoi(v[2]), rank = atoi(v[3]), maxF = atoi(v[4]), slack = atoi(v[5]);
  if (c < 6 || fscanf(f, "%d %d %d %d %d %d", &p, &D, n, n + 1, n + 2, n + 3) != 6) return 1;
  static t3 F[64], s[65];
  uint64_t m[4][K];
  memset(m, 0, sizeof m);
  for (int k = 0; k < 4; k++) for (int j = 0; j < n[k]; j++, tot++) m[k][tot / 64] |= 1ull << (tot % 64);
  if (tot > 64 * K) return 1;
  for (int i = 0; i < D; i++) for (int j = 0; j < tot; j++) {
    int x;
    if (fscanf(f, "%d", &x) != 1) return 1;
    if (x) (x == 1 ? F[i].a : F[i].b)[j / 64] |= 1ull << (j % 64);
  }
  int dg[64] = {0};
  while (1) {
    int z[4] = {0};
    for (int k = 0; k < K; k++) { uint64_t u = ~(s[0].a[k] | s[0].b[k]); for (int q = 0; q < 4; q++) z[q] += __builtin_popcountll(u & m[q][k]); }
    int nD = z[0] - rank - z[2], nF = z[1] - z[3];
    if (z[0] >= smin && nD >= 0 && nF <= maxF && nF <= nD + slack) {
      int i = D - 1;
      while (i >= 0 && !dg[i]) i--;
      if (i < 0 || dg[i] == 1) {
        for (i = 0; i < D; i++) putchar('0' + dg[i]);
        printf(" %d %d %d %d\n", z[0], z[1], z[2], z[3]);
      }
    }
    int i = 0;
    while (i < D) {
      if (++dg[i] < p) {
        for (int k = 0; k < K; k++) {
          uint64_t P = s[i].a[k], q = s[i].b[k], S = F[i].a[k], t = F[i].b[k];
          if (p == 2) s[i].a[k] = P ^ S;
          else { s[i].a[k] = (P & ~(S | t)) | (S & ~(P | q)) | (q & t); s[i].b[k] = (q & ~(S | t)) | (t & ~(P | q)) | (P & S); }
        }
        break;
      }
      dg[i++] = 0;
    }
    if (i == D) break;
    for (int j = i - 1; j >= 0; j--) s[j] = s[i];
  }
  return 0;
}
