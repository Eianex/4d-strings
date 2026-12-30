// CORE-60: all vectors z + t (z integer) with norm <= B of a lattice given by its Gram matrix (Fincke-Pohst, plain depth first).
// stdin: n B m, Gram matrix (n x n), then m targets t.   stdout: index of the target and z, one vector per line.
#include <cmath>
#include <cstdio>
#include <vector>
using namespace std;
int n, m, now; double B, q[64][64], t[64], x[64]; int z[64];
void go(int i, double left) {
    if (i < 0) { printf("%d", now); for (int j = 0; j < n; j++) printf(" %d", z[j]); puts(""); return; }
    double c = 0;
    for (int j = i + 1; j < n; j++) c += q[i][j] * x[j];
    double r = sqrt(max(0., left / q[i][i])) + 1e-7;
    for (int k = (int)ceil(-c - r - t[i]); k <= (int)floor(-c + r - t[i]); k++) {
        z[i] = k; x[i] = k + t[i];
        double y = x[i] + c, l = left - q[i][i] * y * y;
        if (l > -1e-6) go(i - 1, l);
    }
}
int main() {
    if (scanf("%d %lf %d", &n, &B, &m) != 3) return 1;
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) if (scanf("%lf", &q[i][j]) != 1) return 1;
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) { q[j][i] = q[i][j]; q[i][j] /= q[i][i]; }
        for (int k = i + 1; k < n; k++) for (int l = k; l < n; l++) q[k][l] -= q[k][i] * q[i][l];
    }
    for (now = 0; now < m; now++) {
        for (int i = 0; i < n; i++) if (scanf("%lf", &t[i]) != 1) return 1;
        go(n - 1, B);
    }
}
