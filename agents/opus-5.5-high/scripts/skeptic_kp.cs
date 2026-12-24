// Independent check of R6443 (task skeptic): "Z6-I, N = 1, det 768, outside SU(5), no net exotics:
// k_P even => N = k/2 mod 2", over ALL classes of shifts h of the 25 stored lattices of det 768.
//
// Everything lives in the invariant lattice I' (rank 14, Gram G). A point is an integer row P with
// p = P/6 in the basis of I'; norms and phases are exact integers. L' (rank 22) is I' + E8(2) glued
// along the 2-part D2 of I'*, and theta is -1 on E8(2), so with x = p + j:
//   U   p in I', p^2 = 2 (one state, sign +) or p in D2, p^2 = 1 (one state of each sign);
//       planes (1/6, 1/6, -1/3): net 2 or 1 if p.h = 1/6 or 2/3; net 3 if 2 p.h = 1/3
//   T2  p in D3 + 2h, p^2 = 2: three fixed points, net 1 or 2; p in I'* + 2h, p^2 = 1: net 3
//   T1  p in I'* + h, p^2 = 1: net 1
//   T3  p in D2 + 3h, p^2 = 1: net 0 or +-1 from the phase
// Check of the whole spectrum: sum n (p.v)^3 = v^2/4 sum n (p.v) for a random v, in every model.
// Classes of h: h = t/6, t = 2 t3 + 3 t2, modulo I'* and the reflections of I' (union-find).
// Build: csc /o+ /platform:x64 /out:OUT.exe FILE     Run: OUT.exe lat.txt out.json [STEP START]
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;

class Lat {                                   // short vectors of a coset of a lattice (rows over 6)
    public int[][] b; double[,] inv; double[,] mu = new double[14, 14]; double[] d = new double[14];
    int[] n = new int[14]; double[] c = new double[14]; int[] p0; int norm; int[][] G; List<int[]> res;
    public Lat(int[][] rows, int[][] g) {
        b = rows; G = g; double[,] a = new double[14, 28];
        for (int i = 0; i < 14; i++) { for (int j = 0; j < 14; j++) a[i, j] = rows[i][j]; a[i, 14 + i] = 1; }
        for (int i = 0; i < 14; i++) {
            int k = i; for (int r = i; r < 14; r++) if (Math.Abs(a[r, i]) > Math.Abs(a[k, i])) k = r;
            for (int j = 0; j < 28; j++) { double x = a[i, j]; a[i, j] = a[k, j]; a[k, j] = x; }
            double q = a[i, i]; for (int j = 0; j < 28; j++) a[i, j] /= q;
            for (int r = 0; r < 14; r++) if (r != i && a[r, i] != 0) { double f = a[r, i]; for (int j = 0; j < 28; j++) a[r, j] -= f * a[i, j]; }
        }
        inv = new double[14, 14]; for (int i = 0; i < 14; i++) for (int j = 0; j < 14; j++) inv[i, j] = a[i, 14 + j];
        double[,] m = new double[14, 14];
        for (int i = 0; i < 14; i++) for (int j = 0; j < 14; j++) m[i, j] = K.Dot(rows[i], rows[j], g);
        for (int i = 13; i >= 0; i--) { }     // form = sum_i d_i (x_i + sum_{j>i} mu_ij x_j)^2
        for (int i = 0; i < 14; i++) {
            d[i] = m[i, i]; for (int j = i + 1; j < 14; j++) mu[i, j] = m[i, j] / d[i];
            for (int j = i + 1; j < 14; j++) for (int k = i + 1; k < 14; k++) m[j, k] -= d[i] * mu[i, j] * mu[i, k];
        }
    }
    public List<int[]> Short(int[] off, int norm36) {          // all p0 + lattice with P G P = norm36
        res = new List<int[]>(); p0 = off; norm = norm36;
        for (int j = 0; j < 14; j++) { double s = 0; for (int i = 0; i < 14; i++) s += off[i] * inv[i, j]; c[j] = s; }
        Rec(13, norm36 + 1e-6); return res;
    }
    void Rec(int i, double left) {
        if (i < 0) {
            int[] p = (int[])p0.Clone();
            for (int k = 0; k < 14; k++) if (n[k] != 0) for (int j = 0; j < 14; j++) p[j] += n[k] * b[k][j];
            if (K.Dot(p, p, G) == norm) res.Add(p);
            return;
        }
        double m = c[i]; for (int j = i + 1; j < 14; j++) m += mu[i, j] * (n[j] + c[j]);
        double r = Math.Sqrt(left / d[i]);
        int hi = (int)Math.Floor(r - m + 1e-9);
        for (int x = (int)Math.Ceiling(-r - m - 1e-9); x <= hi; x++) {
            double l = left - d[i] * (x + m) * (x + m);
            if (l < -1e-7) continue;
            n[i] = x; Rec(i - 1, Math.Max(l, 0));
        }
        n[i] = 0;
    }
}

static class K {
    public static int Dot(int[] x, int[] y, int[][] g) {
        int s = 0; for (int i = 0; i < 14; i++) { if (x[i] == 0) continue; int t = 0; int[] gi = g[i]; for (int j = 0; j < 14; j++) t += gi[j] * y[j]; s += x[i] * t; }
        return s;
    }
    public static int[] Low(int[] y, int[][] g) { int[] r = new int[14]; for (int i = 0; i < 14; i++) for (int j = 0; j < 14; j++) r[i] += g[i][j] * y[j]; return r; }
    public static int D(int[] x, int[] low) { int s = 0; for (int i = 0; i < 14; i++) s += x[i] * low[i]; return s; }
    public static int Mod(int a, int m) { a %= m; return a < 0 ? a + m : a; }
    static int Find(int[] u, int i) { while (u[i] != i) { u[i] = u[u[i]]; i = u[i]; } return i; }
    static void Join(int[] u, int i, int j) { i = Find(u, i); j = Find(u, j); if (i < j) u[j] = i; else u[i] = j; }

    class Refl { public int[] low, r; public int div; }        // t -> t - (t.low/div) r

    static int[] Act(Refl f, int[] t) { int c = D(t, f.low); if (c % f.div != 0) throw new Exception("reflection"); c /= f.div; int[] o = new int[14]; for (int i = 0; i < 14; i++) o[i] = t[i] - c * f.r[i]; return o; }

    static int[] Orbits(int p, List<Refl> gens, List<int[]> shifts) {   // union-find on F_p^14
        int size = 1; int[] w = new int[14]; for (int i = 0; i < 14; i++) { w[i] = size; size *= p; }
        int[] u = new int[size]; for (int i = 0; i < size; i++) u[i] = i;
        int[] t = new int[14];
        for (int e = 0; e < size; e++) {
            int x = e; for (int i = 0; i < 14; i++) { t[i] = x % p; x /= p; }
            foreach (Refl f in gens) {
                int c = D(t, f.low); if (c % f.div != 0) throw new Exception("reflection"); c /= f.div; if (c % p == 0) continue;
                int k = 0; for (int i = 0; i < 14; i++) k += Mod(t[i] - c * f.r[i], p) * w[i];
                Join(u, e, k);
            }
            foreach (int[] s in shifts) { int k = 0; for (int i = 0; i < 14; i++) k += Mod(t[i] + s[i], p) * w[i]; Join(u, e, k); }
        }
        for (int e = 0; e < size; e++) u[e] = Find(u, e);
        return u;
    }
    static int[] Digits(int e, int p) { int[] t = new int[14]; for (int i = 0; i < 14; i++) { t[i] = e % p; e /= p; } return t; }
    static int[] Mul(int[] x, int k) { return x.Select(v => v * k).ToArray(); }
    static int[][] Read(string line) { int[] v = line.Split(' ').Select(int.Parse).ToArray(); return Enumerable.Range(0, 14).Select(i => v.Skip(14 * i).Take(14).ToArray()).ToArray(); }

    static readonly int[][] FAM = { new[] { 0, 1, 1, 1 }, new[] { 1, 0, 0, -4 }, new[] { 1, 0, 0, 2 }, new[] { 0, 0, 1, -3 }, new[] { 0, 0, 0, 6 } };
    static int Key(int a, int b, int w, int y) { return ((a + 20) * 41 + b + 20) * 41 * 401 + (w + 20) * 401 + y + 200; }

    static void Main(string[] arg) {
        string[] line = File.ReadAllLines(arg[0]); int types = int.Parse(line[0]);
        int step = arg.Length > 2 ? int.Parse(arg[2]) : 1, start = arg.Length > 3 ? int.Parse(arg[3]) : 0;
        Random rnd = new Random(11); double[] H = Enumerable.Range(0, 14).Select(i => rnd.NextDouble() - .5).ToArray();
        double[] V = Enumerable.Range(0, 14).Select(i => rnd.NextDouble() - .5).ToArray();
        StreamWriter o = new StreamWriter(arg[1]); o.WriteLine("[");
        for (int q = 0; q < types; q++) {
            DateTime t0 = DateTime.Now;
            int type = int.Parse(line[1 + 6 * q]); int[][] G = Read(line[2 + 6 * q]);
            Lat I = new Lat(Read(line[3 + 6 * q]), G), Du = new Lat(Read(line[4 + 6 * q]), G), D2 = new Lat(Read(line[5 + 6 * q]), G), D3 = new Lat(Read(line[6 + 6 * q]), G);
            int[] zero = new int[14];
            List<int[]> r1 = I.Short(zero, 72), r2 = D2.Short(zero, 36), four = I.Short(zero, 144).Select(x => x.Select(v => v / 6).ToArray()).ToList();
            Func<int[], double> height = x => { double s = 0; for (int i = 0; i < 14; i++) s += x[i] * H[i]; return s; };
            List<Refl> all = new List<Refl>(); List<int[]> pos = r1.Concat(r2).Where(x => height(x) > 0).ToList();
            foreach (int[] x in pos) {
                bool lng = Dot(x, x, G) == 72; int[] r = x.Select(v => lng ? v / 6 : v / 3).ToArray();
                all.Add(new Refl { r = r, low = Low(r, G), div = lng ? 1 : 2 });
            }
            List<Refl> simple = all.Where((f, i) => pos.Count(x => { int c = D(x, f.low); return height(x) - (double)c / f.div * height(f.r) < 0; }) == 1).ToList();
            int[] rad = D3.b.Select(x => x.Select(v => v / 2).ToArray()).First(x => x.Any(v => v % 3 != 0));
            List<int[]> two = D2.b.Select(x => x.Select(v => v / 3).ToArray()).Where(x => x.Any(v => v % 2 != 0)).ToList();
            int[] u3 = Orbits(3, simple, new List<int[]> { rad });
            List<int[]> hs = new List<int[]>(); int orb3 = 0;
            for (int e = 0; e < u3.Length; e++) {
                if (u3[e] != e) continue; int[] t3 = Digits(e, 3); if (Dot(t3, t3, G) % 3 != 0) continue; orb3++;
                List<Refl> stab = all.Where(f => { int[] s = Act(f, t3); for (int k = 0; k < 3; k++) { bool ok = true; for (int i = 0; i < 14 && ok; i++) ok = Mod(s[i] - t3[i] - k * rad[i], 3) == 0; if (ok) return true; } return false; }).ToList();
                int[] u2 = Orbits(2, stab, two);
                for (int g = 0; g < u2.Length; g++) if (u2[g] == g) { int[] t2 = Digits(g, 2); if (Dot(t2, t2, G) % 4 == 0) hs.Add(Enumerable.Range(0, 14).Select(i => 2 * t3[i] + 3 * t2[i]).ToArray()); }
            }
            u3 = null;
            double[] GV = new double[14]; double vv = 0; for (int i = 0; i < 14; i++) for (int j = 0; j < 14; j++) { GV[i] += G[i][j] * V[j]; vv += V[i] * G[i][j] * V[j]; }
            double worst = 0; int withFrame = 0, cls = 0; string prev = ""; List<int[]> t2a = null, t2b = null;
            SortedDictionary<string, int[]> tab = new SortedDictionary<string, int[]>(); Dictionary<string, string> ex = new Dictionary<string, string>();
            SortedDictionary<int, int>[] fam = { new SortedDictionary<int, int>(), new SortedDictionary<int, int>() };
            for (int ih = start; ih < hs.Count; ih += step) {
                int[] t = hs[ih], tl = Low(t, G); cls++;
                if (Dot(t, t, G) % 12 != 0) throw new Exception("level matching");
                List<int[]> P = new List<int[]>(); List<int> n = new List<int>(), sec = new List<int>();   // n doubled; sec 0 = U, T2; 1 = T1, T3
                foreach (int[] x in r1) { int v = Mod(D(x, tl), 36); if (v == 6 || v == 24) { P.Add(x); n.Add(v == 6 ? 4 : 2); sec.Add(0); } }
                foreach (int[] x in r2) { int v = Mod(D(x, tl), 36); if (v == 6 || v == 24) { P.Add(x); n.Add(6); sec.Add(0); } }
                int[] tt = Mul(t, 2); string key3 = string.Join(",", t.Select(v => Mod(v, 3)));
                if (key3 != prev) { t2a = Du.Short(t.Select(v => Mod(2 * v, 6)).ToArray(), 36); t2b = D3.Short(t.Select(v => Mod(2 * v, 6)).ToArray(), 72); prev = key3; }
                foreach (int[] x in t2a) { P.Add(x); n.Add(6); sec.Add(0); }
                // x is in D3 + 2t up to a vector of I' (integer shift 6 m): p.h needs no correction, p itself is the momentum
                foreach (int[] x in t2b) { int v = Mod(D(x, tl), 12); if (v % 6 != 0) throw new Exception("theta^2 phase"); P.Add(x); n.Add(v == 0 ? 2 : 4); sec.Add(0); }
                foreach (int[] x in Du.Short(t, 36)) { P.Add(x); n.Add(2); sec.Add(1); }
                foreach (int[] x in D2.Short(Mul(t, 3), 36)) {
                    int[] w = new int[14]; for (int i = 0; i < 14; i++) w[i] = x[i] - 3 * t[i];
                    int f = Mod(3 * Dot(w, w, G) + 2 * D(x, tl) - 3 * D(t, tl), 72); if (f % 6 != 0) throw new Exception("theta^3 phase");
                    if (f == 12 || f == 60) { P.Add(x); n.Add(f == 12 ? -1 : 1); sec.Add(1); }
                }
                double c3 = 0, c1 = 0, big = 1; for (int i = 0; i < P.Count; i++) { double y = 0; for (int j = 0; j < 14; j++) y += P[i][j] * GV[j]; y /= 6; c3 += n[i] * y * y * y; c1 += n[i] * y; big += Math.Abs(n[i] * y * y * y); }
                worst = Math.Max(worst, Math.Abs(c3 - vv / 4 * c1) / big);
                List<int[]> R = r1.Where(x => Mod(D(x, tl), 36) == 0).Concat(r2.Where(x => Mod(D(x, tl), 18) == 0)).ToList();
                List<int[]> RP = R.Where(x => height(x) > 0).ToList(), lev2 = R.Where(x => Dot(x, x, G) == 36).ToList();
                if (lev2.Count < 8) continue;
                bool any = false; HashSet<int>[] seen = { new HashSet<int>(), new HashSet<int>() }; HashSet<string> cl = new HashSet<string>();
                foreach (int[] F in four) {
                    if (D(F, tl) % 6 != 0) continue; int[] fl = Low(F, G); if (RP.Any(x => D(x, fl) < 0)) continue;
                    List<int[]> s0 = RP.Where(x => D(x, fl) == 0).ToList(), one = lev2.Where(x => D(x, fl) == 6).ToList(), nul = lev2.Where(x => D(x, fl) == 0).ToList();
                    foreach (int[] a in one) {
                        int[] al = Low(a, G); if (s0.Any(x => D(x, al) < 0)) continue; List<int[]> s1 = s0.Where(x => D(x, al) == 0).ToList();
                        foreach (int[] b in nul) {
                            if (D(b, al) != -18) continue; int[] bl = Low(b, G); if (s1.Any(x => D(x, bl) < 0)) continue; List<int[]> s2 = s1.Where(x => D(x, bl) == 0).ToList();
                            foreach (int[] w in one) {
                                if (D(w, al) != 0 || D(w, bl) != 0) continue; int[] wl = Low(w, G); if (s2.Any(x => D(x, wl) < 0)) continue;
                                int span = 0; foreach (int[] x in R) { double ra = D(x, al) / 36.0, rb = D(x, bl) / 36.0, rw = D(x, wl) / 36.0, ry = D(x, fl) / 6.0 - (4 * ra + 2 * rb) / 3 - rw; if (Math.Abs(4 / 3.0 * (ra * ra + ra * rb + rb * rb) + rw * rw + ry * ry * .6 - Dot(x, x, G) / 36.0) < 1e-9) span++; }
                                int outside = span == 8 ? 1 : 0; any |= outside == 1;
                                int[,] c = new int[5, 2]; int m = P.Count; int[] L = new int[4 * m];
                                for (int i = 0; i < m; i++) {
                                    int la = D(P[i], al), lb = D(P[i], bl), lw = D(P[i], wl), lf = D(P[i], fl); if (la % 18 != 0 || lb % 18 != 0 || lw % 18 != 0 || lf % 6 != 0) throw new Exception("label");
                                    la /= 18; lb /= 18; lw /= 18; int y = lf - 4 * la - 2 * lb - 3 * lw; L[4 * i] = la; L[4 * i + 1] = lb; L[4 * i + 2] = lw; L[4 * i + 3] = y;
                                    for (int k = 0; k < 5; k++) { int[] z = FAM[k]; if (la == z[0] && lb == z[1] && lw == z[2] && y == z[3]) c[k, sec[i]] += n[i]; else if (la == -z[0] && lb == -z[1] && lw == -z[2] && y == -z[3]) c[k, sec[i]] -= n[i]; }
                                }
                                int[] tot = new int[5], pp = new int[5]; for (int k = 0; k < 5; k++) { if ((c[k, 0] + c[k, 1]) % 2 != 0 || c[k, 0] % 2 != 0) throw new Exception("half"); tot[k] = (c[k, 0] + c[k, 1]) / 2; pp[k] = c[k, 0] / 2; }
                                if (tot.All(v => v == tot[0])) seen[outside].Add(Math.Abs(tot[0]));
                                int N = tot[0], kk = tot[2] - N; bool form = tot[1] == N - kk && tot[3] == N - 2 * kk && tot[4] == N + kk;
                                if (form) {                    // no exotics: every other net weight vanishes
                                    Dictionary<int, int> net = new Dictionary<int, int>();
                                    for (int i = 0; i < m; i++) { int k1 = Key(L[4 * i], L[4 * i + 1], L[4 * i + 2], L[4 * i + 3]), k2 = Key(-L[4 * i], -L[4 * i + 1], -L[4 * i + 2], -L[4 * i + 3]); int z; net.TryGetValue(k1, out z); net[k1] = z + n[i]; net.TryGetValue(k2, out z); net[k2] = z - n[i]; }
                                    int[][] w3 = { new[] { 0, 1 }, new[] { 1, -1 }, new[] { -1, 0 } };
                                    Action<int, int, int, int, int> sub = (la, lb, lw, y, k) => { int z; int k1 = Key(la, lb, lw, y), k2 = Key(-la, -lb, -lw, -y); net.TryGetValue(k1, out z); net[k1] = z - 2 * k; net.TryGetValue(k2, out z); net[k2] = z + 2 * k; };
                                    foreach (int[] z in w3) { sub(z[0], z[1], 1, 1, tot[0]); sub(z[0], z[1], -1, 1, tot[0]); sub(-z[0], -z[1], 0, -4, tot[1]); sub(-z[0], -z[1], 0, 2, tot[2]); }
                                    sub(0, 0, 1, -3, tot[3]); sub(0, 0, -1, -3, tot[3]); sub(0, 0, 0, 6, tot[4]);
                                    form = net.Values.All(v => v == 0);
                                }
                                if (pp[0] % 3 != 0 || pp[2] % 3 != 0) throw new Exception("P not a multiple of 3");
                                int kp = (pp[2] - pp[0]) / 3, s = Math.Sign(tot.FirstOrDefault(v => v != 0)); if (s == 0) s = 1;
                                string key = form ? string.Format("{0},1,{1},{2},{3}", outside, s * N, s * kk, s * kp) : string.Format("{0},0,{1},{2},", outside, Mod(tot[0] + tot[2], 4), Mod(kp, 2));
                                int[] cnt; if (!tab.TryGetValue(key, out cnt)) { tab[key] = cnt = new int[2]; ex[key] = string.Join(",", t); }
                                cnt[0]++; if (cl.Add(key)) cnt[1]++;
                            }
                        }
                    }
                }
                if (any) withFrame++;
                for (int k = 0; k < 2; k++) foreach (int f in seen[k]) { int z; fam[k].TryGetValue(f, out z); fam[k][f] = z + 1; }
            }
            Console.WriteLine("type {0}: roots {1}+{2}, h3 orbits {3}, classes {4}, run {5}, outside SU(5) {6}, GS {7:e1}, families out {8} in {9}, {10:f0} s", type, r1.Count, r2.Count, orb3, hs.Count, cls, withFrame, worst,
                string.Join(" ", fam[1].Select(x => x.Key + ":" + x.Value)), string.Join(" ", fam[0].Select(x => x.Key + ":" + x.Value)), (DateTime.Now - t0).TotalSeconds);
            o.WriteLine("{0}{{\"type\": {1}, \"classes\": {2}, \"run\": {3}, \"outside\": {4}, \"GS\": {5}, \"rows\": [{6}]}}", q == 0 ? "" : ",", type, hs.Count, cls, withFrame, worst.ToString("e2", System.Globalization.CultureInfo.InvariantCulture),
                string.Join(", ", tab.Select(x => "[\"" + x.Key + "\", " + x.Value[0] + ", " + x.Value[1] + ", [" + ex[x.Key] + "]]")));
            o.Flush();
        }
        o.WriteLine("]"); o.Close();
    }
}
