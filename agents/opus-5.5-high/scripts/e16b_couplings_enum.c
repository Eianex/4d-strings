// Port to C of z4r_e16b_enum.cs (task z4r-e16b, sister thread): complete search over subsets of at most 62 vevs. Same protocol on stdin/stdout:
//   n limit maxout nx | per equation: 0 and the masks of its supports | 0 and hitting masks | 0 and pairs (mask A, mask B)
// A subset passes if every hitting mask meets it, every "all of A on => some of B on" holds and (equations with a support inside) - (vevs on) <= limit.
// Build: gcc -O2 -o OUT FILE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned long long u64;
static int n, limit, maxout, nx, outn; static long long nodes;
typedef struct { u64 *a; int *x; u64 *b; int len, cap; } vec;
static vec sm[64], hit[64], im[64];
static void push(vec *v, u64 a, int x, u64 b) {
    if (v->len == v->cap) { v->cap = v->cap ? 2 * v->cap : 8; v->a = realloc(v->a, 8 * v->cap); v->x = realloc(v->x, 4 * v->cap); v->b = realloc(v->b, 8 * v->cap); }
    v->a[v->len] = a; v->x[v->len] = x; v->b[v->len++] = b;
}
static int top(u64 m) { int k = -1; while (m) { m >>= 1; k++; } return k; }
static void go(int d, u64 on, int off, u64 act, int na) {
    if (outn >= maxout) return;
    nodes++;
    if (na - (n - off) > limit) return;
    if (d == n) { printf("%llu\n", on); outn++; return; }
    for (int b = 1; b >= 0; b--) {
        u64 o = b ? on | (1ULL << d) : on, a = act; int k = na, ok = 1;
        if (b) { for (int i = 0; i < sm[d].len; i++) if (!(sm[d].a[i] & ~o) && !(a >> sm[d].x[i] & 1)) { a |= 1ULL << sm[d].x[i]; k++; } }
        else for (int i = 0; i < hit[d].len && ok; i++) if (!(hit[d].a[i] & o)) ok = 0;
        for (int i = 0; i < im[d].len && ok; i++) if (!(im[d].b[i] & ~o) && !(im[d].a[i] & o)) ok = 0;   // b = A (all on), a = B (some on)
        if (ok) go(d + 1, o, off + 1 - b, a, k);
    }
}
static int row(u64 **out) {
    static char *line = NULL; static size_t cap = 0; static u64 *buf = NULL; static int bc = 0;
    if (getline(&line, &cap, stdin) < 0) return -1;
    int m = 0; char *p = line, *e;
    for (;;) { long long v = strtoll(p, &e, 10); if (e == p) break; if (m == bc) { bc = bc ? 2 * bc : 64; buf = realloc(buf, 8 * bc); } buf[m++] = (u64)v; p = e; }
    *out = buf; return m;
}
int main(void) {
    u64 *w; int m;
    while ((m = row(&w)) >= 4) {
        n = (int)w[0]; limit = (int)(long long)w[1]; maxout = (int)w[2]; nx = (int)w[3];
        for (int i = 0; i < 64; i++) sm[i].len = hit[i].len = im[i].len = 0;
        for (int j = 0; j < nx; j++) { m = row(&w); for (int i = 0; i < m; i++) if (w[i]) push(&sm[top(w[i])], w[i], j, 0); }
        m = row(&w); for (int i = 0; i < m; i++) if (w[i]) push(&hit[top(w[i])], w[i], 0, 0);
        m = row(&w); for (int i = 1; i + 1 < m; i += 2) { int t = top(w[i]) > top(w[i + 1]) ? top(w[i]) : top(w[i + 1]); push(&im[t], w[i + 1], 0, w[i]); }
        outn = 0; nodes = 0; go(0, 0, 0, 0, 0);
        printf("end %lld\n", nodes); fflush(stdout);
    }
    return 0;
}
