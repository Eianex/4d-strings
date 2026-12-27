// Net index and family readings of the A2^3 class, compiled (task a2cubed-wide). Same formulas as a2cubed_index.py
// (task a2cubed); input written by a2cubed_wide_blocks.py. The coefficient tables depend on the shifts only through
// their Gram matrix modulo integers, so they are solved once per value and kept.
// Build: csc /o+ /platform:x64 /out:OUT.exe FILE
// Run:   OUT.exe test CASE.txt MODELS.txt OUT.txt          net charges of given (h, s), to compare with the Python index
//        OUT.exe scan CASE.txt OUT.jsonl [SEED FRACTION]   every class with a frame, or a seeded random part of the classes
//        OUT.exe draw CASE.txt OUT.jsonl SEED COUNT        COUNT random tuples with a frame, uniform (for the largest cases)
using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Text;

struct Cx {
    public double r, i;
    public Cx(double a, double b) { r = a; i = b; }
    public static Cx operator *(Cx a, Cx b) { return new Cx(a.r * b.r - a.i * b.i, a.r * b.i + a.i * b.r); }
    public static Cx operator *(Cx a, double b) { return new Cx(a.r * b, a.i * b); }
    public static Cx operator +(Cx a, Cx b) { return new Cx(a.r + b.r, a.i + b.i); }
    public static Cx E(double x) { x = 2 * Math.PI * x; return new Cx(Math.Cos(x), Math.Sin(x)); }
}

class VecList { public int n; public int[] norm, chk; public long[] syn; public double[] x; }        // coset vectors of a block
class Row { public int n; public int[] norm, chk; public long[] syn; public double[] x, w, s, v; }   // with products
class Part { public double[] h, s; public Row[,] e0; public Row[] e1; }                         // an orbit of blocks with its shifts

class Model {
    const double EPS = 1e-6; const int U = 1296;
    public Dictionary<string, double[][]> D = new Dictionary<string, double[][]>();
    public int n, B; double detI, K; public int[] kinds, off, nuIdx; double[,] G; public double[] chi; double[][] R;
    double[][] code, fix, roots; public double[][] F, FG; bool[] rootFix; public int[][] orbits; char[] type;
    double[][][] pts; int[][] ptc; double[][] ptn; static readonly double[] BOUND = { 8, 12, 12 };
    double[][][] outPts; double[][] outN;
    public static int[][] HALF = { new[] { 0, 0 }, new[] { 1, 0 }, new[] { 0, 1 }, new[] { 1, 1 }, new[] { 2, 1 } };

    static double Parse(string t) { return double.Parse(t, CultureInfo.InvariantCulture); }
    static int KindId(int k) { return k == 8 ? 0 : k == 6 ? 1 : 2; }

    public Model(string file) {
        using (StreamReader f = new StreamReader(file)) {
            string line;
            while ((line = f.ReadLine()) != null) {
                string[] t = line.Split(' '); int r = int.Parse(t[1]); double[][] m = new double[r][];
                for (int i = 0; i < r; i++) m[i] = f.ReadLine().Split(' ').Select(Parse).ToArray();
                D[t[0]] = m;
            }
        }
        n = (int)D["n_det"][0][0]; detI = D["n_det"][0][1]; K = Math.Pow(2, n / 2.0) / Math.Sqrt(detI);
        kinds = D["kinds"][0].Select(x => (int)x).ToArray(); B = kinds.Length;
        off = new int[B + 1]; for (int i = 0; i < B; i++) off[i + 1] = off[i] + kinds[i];
        G = new double[22, 22]; nuIdx = new int[22];
        for (int i = 0; i < 22; i++) for (int j = 0; j < 22; j++) { G[i, j] = D["gram"][i][j]; if (D["nu"][i][j] == 1) nuIdx[i] = j; }
        chi = D["chi"][0]; R = D["R"]; code = D["code"]; fix = D["fixed"]; roots = D["roots"]; F = D["F"];
        FG = F.Select(Low).ToArray(); rootFix = roots.Select(IsFix).ToArray();
        pts = new double[3][][]; ptc = new int[3][]; ptn = new double[3][];
        foreach (int k in new[] { 8, 6, 2 }) {
            int id = KindId(k), at = Array.IndexOf(kinds, k); if (at < 0) continue;
            double[][] m = D["points" + k]; double[][] p = m.Select(r => r.Take(k).ToArray()).ToArray(); double[] nm = p.Select(x => Norm(x, off[at])).ToArray();
            int[] o = Enumerable.Range(0, m.Length).OrderBy(i => nm[i]).ToArray();
            pts[id] = o.Select(i => p[i]).ToArray(); ptc[id] = o.Select(i => (int)m[i][k]).ToArray(); ptn[id] = o.Select(i => nm[i]).ToArray();
            D.Remove("points" + k);
        }
        List<int[]> orb = new List<int[]>(); for (int i = 0; D.ContainsKey("orbit" + i); i++) orb.Add(D["orbit" + i][0].Select(x => (int)x).ToArray());
        orbits = orb.ToArray(); type = orbits.Select(o => o.Length == 2 ? 's' : D["sign"][0][o[0]] < 0 ? 'o' : 'f').ToArray();
        outPts = new double[orbits.Length][][]; outN = new double[orbits.Length][];
        for (int o = 0; o < orbits.Length; o++) if (type[o] == 'o') { int at = off[orbits[o][0]]; outPts[o] = D["outer" + o]; outN[o] = outPts[o].Select(x => Norm(x, at)).ToArray(); }
        c0 = new Dictionary<string, VecList>[B]; for (int i = 0; i < B; i++) c0[i] = new Dictionary<string, VecList>();
        c1 = new Dictionary<string, VecList>[orbits.Length]; for (int i = 0; i < c1.Length; i++) c1[i] = new Dictionary<string, VecList>();
        if (MU.i == 0) { Constants(); Digits(); }
    }
    public double[] Low(double[] x) { double[] y = new double[22]; for (int j = 0; j < 22; j++) if (x[j] != 0) for (int i = 0; i < 22; i++) y[i] += G[i, j] * x[j]; return y; }
    bool IsFix(double[] x) { for (int i = 0; i < 22; i++) if (Math.Abs(x[i] - x[nuIdx[i]]) > 1e-6) return false; return true; }
    public static double Dot(double[] a, double[] b) { double t = 0; for (int i = 0; i < 22; i++) t += a[i] * b[i]; return t; }
    double Norm(double[] x, int at) { double t = 0; int d = x.Length; for (int i = 0; i < d; i++) { double u = 0; for (int j = 0; j < d; j++) u += G[at + i, at + j] * x[j]; t += u * x[i]; } return t; }
    public static bool Int(double x) { return Math.Abs(x - Math.Round(x)) < 1e-5; }
    static int Mod3(double x) { double y = Math.Round(x); if (Math.Abs(x - y) > 1e-4) throw new Exception("class"); int k = (int)y % 3; return k < 0 ? k + 3 : k; }

    // ------------------------------------------------------------------ short vectors of cosets
    Dictionary<string, VecList>[] c0, c1;
    static string Key(double[] a) { StringBuilder s = new StringBuilder(); foreach (double x in a) { s.Append((long)Math.Round(x * 1e6)); s.Append(','); } return s.ToString(); }

    double[] Greedy(double[] a, int at, double[][] v, double[] vn, Func<int, bool> use) {
        double[] t = (double[])a.Clone(); double best = Norm(t, at);
        while (true) {
            double[] kb = null;
            for (int i = 0; i < v.Length; i++) {
                if (vn[i] > 2.1) { if (use != null) break; continue; }
                if (vn[i] < 1e-9 || (use != null && !use(i))) continue;
                double[] y = new double[t.Length]; for (int j = 0; j < y.Length; j++) y[j] = t[j] + v[i][j];
                double m = Norm(y, at); if (m < best - 1e-9) { best = m; kb = y; }
            }
            if (kb == null) return t; t = kb;
        }
    }
    double[] Reduce(double[] a, int id, int at) { return Greedy(a, at, pts[id], ptn[id], i => ptc[id][i] == 0 && ptn[id][i] > 1.9); }
    int Form(int b) { return kinds[b] == 6 ? 4 : kinds[b] == 2 ? 2 : 0; }
    double[] Gen(int k) { if (k == 8) return new double[8]; int id = KindId(k); return pts[id][Array.IndexOf(ptc[id], 1)]; }  // a weight of class 1
    double With(double[] w, int at, double[] full) { double t = 0; for (int i = 0; i < w.Length; i++) for (int j = 0; j < w.Length; j++) t += w[i] * G[at + i, at + j] * full[at + j]; return t; }

    VecList Coset0(int b, double[] a) {              // weights of block b + a, norm <= 2; digits: code checks, then classes r1, r2, r3
        string key = Key(a); VecList v; if (c0[b].TryGetValue(key, out v)) return v;
        int id = KindId(kinds[b]), at = off[b], d = kinds[b]; double[] t = Reduce(a, id, at); double need = Math.Pow(Math.Sqrt(2) + Math.Sqrt(Norm(t, at)), 2);
        if (need > BOUND[id] + EPS) throw new Exception("shift not reduced");
        double[] w = Gen(d); long[] syn = new long[3];
        for (int c = 0; c < 3; c++) {
            for (int r = 0; r < code.Length; r++) syn[c] += (long)((c * (int)code[r][b] * Form(b)) % 3) << (5 * r);
            for (int i = 0; i < 3; i++) syn[c] += (long)Mod3(-3 * c * With(w, at, R[i])) << (5 * (code.Length + i));
        }
        List<int> nn = new List<int>(); List<long> ss = new List<long>(); List<double> xx = new List<double>(); double[] y = new double[d];
        for (int i = 0; i < pts[id].Length && ptn[id][i] <= need + EPS; i++) {
            for (int j = 0; j < d; j++) y[j] = t[j] + pts[id][i][j];
            double m = Norm(y, at); if (m > 2 + EPS) continue;
            nn.Add(Units(m)); ss.Add(syn[ptc[id][i]]); xx.AddRange(y);
        }
        v = Sorted(nn, ss, xx, d, code.Length); if (c0[b].Count > 3000) c0[b].Clear(); c0[b][key] = v; return v;
    }
    static int Units(double m) { double u = Math.Round(m * U); if (Math.Abs(m * U - u) > 1e-3) throw new Exception("norm " + m); return (int)u; }
    static VecList Sorted(List<int> nn, List<long> ss, List<double> xx, int d, int checks) {
        int[] o = Enumerable.Range(0, nn.Count).OrderBy(i => nn[i]).ToArray(); VecList v = new VecList();
        v.n = o.Length; v.norm = o.Select(i => nn[i]).ToArray(); v.syn = o.Select(i => ss[i]).ToArray(); v.chk = v.syn.Select(s => { int q = 0; for (int i = 0; i < checks; i++) q = 3 * q + (int)((s >> (5 * i)) & 31) % 3; return q; }).ToArray(); v.x = new double[v.n * d];
        for (int i = 0; i < v.n; i++) for (int j = 0; j < d; j++) v.x[i * d + j] = xx[o[i] * d + j];
        return v;
    }
    // e = 1: P_I(weights of the orbit) + a, coordinates of the first block only (nu gives the second)
    VecList Coset1(int o, double[] a, double bound) {
        string key = Key(a); VecList v; if (c1[o].TryGetValue(key, out v)) return v;
        int b = orbits[o][0], id = KindId(kinds[b]), at = off[b], d = kinds[b]; double f = type[o] == 's' ? 2 : 1; double[] t;
        double[][] P = pts[id]; double[] N = ptn[id]; int[] C = ptc[id]; double lim = BOUND[id];
        if (type[o] == 'f') t = Reduce(a, id, at);
        else if (type[o] == 's') t = Reduce(a.Select(x => 2 * x).ToArray(), id, at).Select(x => x / 2).ToArray();
        else { P = outPts[o]; N = outN[o]; C = null; lim = 6; t = Greedy(a, at, P, N, null); }
        double need = f * Math.Pow(Math.Sqrt(bound) + Math.Sqrt(f * Norm(t, at)), 2);      // the projection of x has norm x^2 / f
        if (need > lim + EPS) throw new Exception("shift not reduced (projected)");
        double[] w = Gen(d); long[] syn = new long[3];
        for (int c = 0; c < 3; c++) {
            for (int r = 0; r < fix.Length; r++) syn[c] += (long)((c * (int)fix[r][b] * Form(b)) % 3) << (5 * r);
            if (C != null) syn[c] += (long)Mod3(-3 * c * With(w, at, R[2])) << (5 * fix.Length);
        }
        List<int> nn = new List<int>(); List<long> ss = new List<long>(); List<double> xx = new List<double>(); double[] y = new double[d];
        for (int i = 0; i < P.Length; i++) {
            if (N[i] > need + EPS) { if (C != null) break; continue; }
            for (int j = 0; j < d; j++) y[j] = t[j] + P[i][j] / f;
            double m = f * Norm(y, at); if (m > bound + EPS) continue;
            nn.Add(Units(m)); ss.Add(C == null ? 0 : syn[C[i]]); xx.AddRange(y);
        }
        v = Sorted(nn, ss, xx, d, fix.Length); if (c1[o].Count > 4000) c1[o].Clear(); c1[o][key] = v; return v;
    }
    public Part MakePart(int o, double[] h, double[] s) {
        Part p = new Part(); p.h = h; p.s = s; double[] W = new double[22], S = new double[22], V = new double[22];
        foreach (int b in orbits[o]) for (int i = off[b]; i < off[b + 1]; i++) { W[i] = 4 * h[i] + 2 * chi[i]; S[i] = 4 * s[i]; V[i] = 3 * h[i] + chi[i]; }
        double[] gw = Low(W), gs = Low(S), gv = Low(V); p.e0 = new Row[orbits[o].Length, 5]; p.e1 = new Row[5];
        for (int g = 0; g < 5; g++) {
            int j = HALF[g][0], k = HALF[g][1];
            for (int m = 0; m < orbits[o].Length; m++) {
                int b = orbits[o][m]; double[] a = new double[kinds[b]];
                for (int i = 0; i < a.Length; i++) a[i] = j * W[off[b] + i] + k * S[off[b] + i];
                p.e0[m, g] = Fill(Coset0(b, a), b, gw, gs, gv, 1);
                if (m > 0) continue;
                for (int i = 0; i < a.Length; i++) a[i] += V[off[b] + i];
                p.e1[g] = Fill(Coset1(o, a, 2 - n / 8.0), b, gw, gs, gv, type[o] == 's' ? 2 : 1);
            }
        }
        return p;
    }
    Row Fill(VecList v, int b, double[] gw, double[] gs, double[] gv, double f) {
        Row r = new Row(); r.n = v.n; r.norm = v.norm; r.syn = v.syn; r.chk = v.chk; r.x = v.x; r.w = new double[v.n]; r.s = new double[v.n]; r.v = new double[v.n]; int d = kinds[b], at = off[b];
        for (int i = 0; i < v.n; i++) {
            double x = 0, y = 0, z = 0;
            for (int j = 0; j < d; j++) { double c = v.x[i * d + j]; x += c * gw[at + j]; y += c * gs[at + j]; z += c * gv[at + j]; }
            r.w[i] = f * x; r.s[i] = f * y; r.v[i] = f * z;
        }
        return r;
    }

    // ------------------------------------------------------------------ coefficient tables
    static Cx[,] RHO1 = new Cx[3, 3], RHO3 = new Cx[27, 27]; static Cx[] T1 = new Cx[3], T3 = new Cx[27]; static Cx MU1, MU; static Cx[,][] PL = new Cx[3, 3][];
    static readonly int[] Q3 = { 0, 1, 1 };
    static Cx[] Mul(Cx[,] m, Cx[] v) {
        int d = v.Length; Cx[] o = new Cx[d];
        for (int i = 0; i < d; i++) { double a = 0, b = 0; for (int j = 0; j < d; j++) { a += m[i, j].r * v[j].r - m[i, j].i * v[j].i; b += m[i, j].r * v[j].i + m[i, j].i * v[j].r; } o[i] = new Cx(a, b); }
        return o;
    }
    static Cx[] Scale(Cx[] v, Cx c) { return v.Select(x => x * c).ToArray(); }
    static Cx[] Had(Cx[] v, Cx[] t) { Cx[] o = new Cx[v.Length]; for (int i = 0; i < o.Length; i++) o[i] = v[i] * t[i]; return o; }
    static double Dist(Cx[] a, Cx[] b) { double m = 0; for (int i = 0; i < a.Length; i++) m = Math.Max(m, Math.Abs(a[i].r - b[i].r) + Math.Abs(a[i].i - b[i].i)); return m; }
    static Cx Mu(Cx[,] rho, Cx[] t) {               // (S T)^3 = S^2 fixes the multiplier +-i
        foreach (double sg in new[] { 1.0, -1.0 }) {
            Cx mu = new Cx(0, sg); double worst = 0;
            for (int c = 0; c < t.Length; c++) {
                Cx[] v = new Cx[t.Length]; v[c] = new Cx(1, 0); Cx[] a = v;
                for (int i = 0; i < 3; i++) a = Scale(Mul(rho, Had(a, t)), mu);
                worst = Math.Max(worst, Dist(a, Scale(Mul(rho, Scale(Mul(rho, v), mu)), mu)));
            }
            if (worst < EPS) return mu;
        }
        throw new Exception("multiplier");
    }
    static void Constants() {
        for (int c = 0; c < 3; c++) { T1[c] = Cx.E(Q3[c] / 3.0); for (int d = 0; d < 3; d++) RHO1[d, c] = Cx.E(-2.0 * c * d / 3) * (1 / Math.Sqrt(3)); }
        for (int i = 0; i < 27; i++) { T3[i] = T1[i / 9] * T1[i / 3 % 3] * T1[i % 3]; for (int j = 0; j < 27; j++) RHO3[i, j] = RHO1[i / 9, j / 9] * RHO1[i / 3 % 3, j / 3 % 3] * RHO1[i % 3, j % 3]; }
        MU1 = Mu(RHO1, T1); MU = Mu(RHO3, T3);
        Queue<int[]> todo = new Queue<int[]>();
        Action<int, int, Cx[]> put = (a, b, v) => {
            a = ((a % 3) + 3) % 3; b = ((b % 3) + 3) % 3;
            if (PL[a, b] != null) { if (Dist(PL[a, b], v) > EPS) throw new Exception("plane"); } else { PL[a, b] = v; todo.Enqueue(new[] { a, b }); }
        };
        for (int b = 1; b < 3; b++) put(0, b, new[] { new Cx(0, 2 * Math.Sin(2 * Math.PI * b / 3)), new Cx(), new Cx() });
        while (todo.Count > 0) { int[] q = todo.Dequeue(); Cx[] v = PL[q[0], q[1]]; put(q[0], q[0] + q[1], Had(v, T1)); put(q[1], -q[0], Scale(Mul(RHO1, v), MU1)); }
    }
    static readonly double[][] ANG = { new[] { 4 / 6.0, 4 / 6.0, -8 / 6.0 }, new[] { -4 / 6.0, 4 / 6.0, 0 }, new[] { 3 / 6.0, 3 / 6.0, -1.0 } };
    static readonly int[] PA = { -1, 1, 0 }, PB = { 1, 1, -2 };
    static int Fl(int a) { return a >= 0 ? a / 3 : -((2 - a) / 3); }
    static int Id(int a, int b, int c) { return 9 * c + 3 * a + b; }
    Dictionary<string, Cx[][][]> tabs = new Dictionary<string, Cx[][][]>(); public int solved;

    static double Snap(double x) { return Math.Round(x * 1296) / 1296; }
    Cx[][][] Tables3(double[,] la, double[,] ll, double[] ax, double sc) {
        StringBuilder sb = new StringBuilder();
        Action<double, int> q = (x, m) => { double y = Math.Round(x * 1296); if (Math.Abs(x * 1296 - y) > 1e-2) throw new Exception("grid"); long k = (long)y % (1296 * m); if (k < 0) k += 1296 * m; sb.Append(k); sb.Append(' '); };
        for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) { q(la[i, j], 2); q(ll[i, j], 2); }
        for (int i = 0; i < 3; i++) q(ax[i], 2);
        q(sc, 1);
        string key = sb.ToString(); Cx[][][] r; if (tabs.TryGetValue(key, out r)) return r;
        for (int i = 0; i < 3; i++) { ax[i] = Snap(ax[i]); for (int j = 0; j < 3; j++) { la[i, j] = Snap(la[i, j]); ll[i, j] = Snap(ll[i, j]); } }
        r = new Cx[3][][]; for (int k = 0; k < 3; k++) r[k] = Solve(la, ll, ax, sc, k);
        if (tabs.Count > 300) tabs.Clear();
        solved++; tabs[key] = r; return r;
    }
    Cx[][] Solve(double[,] la, double[,] ll, double[] ax, double sc, int kappa) {
        Cx[][] T = new Cx[324][]; Queue<int[]> todo = new Queue<int[]>(); double worst = 0; int[] zero = new int[3]; double n16 = n / 16.0; Cx sign = Cx.E(sc) * -1.0; int count = 0;
        Action<int[], int[], int[], int[], Cx[]> put = (u1, m1, u2, m2, v) => {
            int[] ma = { Fl(u1[0]) + m1[0], Fl(u1[1]) + m1[1], m1[2] }, mb = { Fl(u2[0]) + m2[0], Fl(u2[1]) + m2[1], m2[2] };
            int[] a = { u1[0] - 3 * Fl(u1[0]), u1[1] - 3 * Fl(u1[1]), u1[2] }, b = { u2[0] - 3 * Fl(u2[0]), u2[1] - 3 * Fl(u2[1]), u2[2] };
            double ph = 0; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) ph += a[i] * la[j, i] * mb[j] - ma[i] * la[i, j] * b[j] + ma[i] * ll[i, j] * mb[j];
            v = Scale(v, Cx.E(ph / 2)); int key = Id(a[0], a[1], a[2]) * 18 + Id(b[0], b[1], b[2]);
            if (T[key] != null) worst = Math.Max(worst, Dist(T[key], v)); else { T[key] = v; todo.Enqueue(new[] { a[0], a[1], a[2], b[0], b[1], b[2] }); count++; }
        };
        for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) for (int c = 0; c < 2; c++) {
            Cx r = new Cx(1, 0); for (int i = 0; i < 3; i++) r = r * new Cx(0, 2 * Math.Sin(Math.PI * (j * ANG[0][i] + k * ANG[1][i] + c * ANG[2][i])));
            Cx[] v = new Cx[c == 0 ? 27 : 3]; v[0] = r; put(new[] { 0, 0, 0 }, zero, new[] { j, k, c }, zero, v);
        }
        for (int m = 1; m < 3; m++) {
            Cx[][] f = new Cx[3][]; for (int i = 0; i < 3; i++) f[i] = PL[(PA[i] + 3) % 3, ((m * PB[i]) % 3 + 3) % 3];
            Cx ph = Cx.E(m * kappa / 3.0); Cx[] v = new Cx[27]; for (int i = 0; i < 27; i++) v[i] = f[0][i / 9] * f[1][i / 3 % 3] * f[2][i % 3] * ph;
            put(new[] { 0, 1, 0 }, zero, new[] { m, 0, 0 }, zero, v);
            put(new[] { 0, 1, 0 }, zero, new[] { m, 0, 1 }, zero, Scale(f[2], f[0][0] * f[1][0] * ph * sign));
        }
        Cx[] Q2 = Q3.Select(x => Cx.E(2 * x / 3.0)).ToArray();
        while (todo.Count > 0) {
            int[] u = todo.Dequeue(); int[] x = { u[0], u[1], u[2] }, y = { u[3], u[4], u[5] }; Cx[] v = T[Id(x[0], x[1], x[2]) * 18 + Id(y[0], y[1], y[2])];
            int[] xy = { x[0] + y[0], x[1] + y[1], x[2] + y[2] }, mx = { -x[0], -x[1], -x[2] }; double yax = 0, xax = 0; for (int i = 0; i < 3; i++) { yax += y[i] * ax[i]; xax += x[i] * ax[i]; }
            if (x[2] == 0) {
                put(x, zero, xy, zero, Had(v, y[2] == 0 ? T3 : T1));
                if (y[2] == 0) put(y, zero, mx, zero, Scale(Mul(RHO3, v), MU)); else put(y, zero, mx, zero, Scale(Mul(RHO1, v), MU * (K * Math.Sqrt(3))));
            } else if (y[2] == 0) {
                put(x, zero, xy, zero, Scale(v, Cx.E(n16)));
                put(y, zero, new[] { -x[0], -x[1], 1 }, new[] { 0, 0, -1 }, Scale(Mul(RHO1, v), MU * (Math.Sqrt(3) / (3 * K)) * Cx.E(yax / 2)));
            } else put(x, zero, new[] { x[0] + y[0], x[1] + y[1], 0 }, new[] { 0, 0, 1 }, Scale(Had(v, Q2), Cx.E(n16 - xax / 2)));
        }
        if (count != 324 || worst > EPS) throw new Exception("closure " + count + " " + worst);
        return T;
    }

    // ------------------------------------------------------------------ net spectrum
    public List<double[]> P = new List<double[]>(), N = new List<double[]>(); public bool trivial;   // charges; net numbers for the three torsions
    double[] cur = new double[22]; Row[] rows = new Row[12]; int[] rb = new int[12], low = new int[13]; int depth, target, e, gNow, rowsN; double weightF;
    Cx[][][] tabG = new Cx[3][][], tabH = new Cx[3][][]; Cx[] c00 = new Cx[9], c01 = new Cx[9];

    static int[,] ADD; int[][] least = new int[13][]; int states;      // least[i][q]: least norm of blocks i.. that brings the glue checks q to zero
    static void Digits() {
        ADD = new int[81, 81]; for (int a = 0; a < 81; a++) for (int b = 0; b < 81; b++) { int r = 0, m = 1, x = a, y = b; for (int i = 0; i < 4; i++) { r += m * ((x + y) % 3); x /= 3; y /= 3; m *= 3; } ADD[a, b] = r; }
        // digits are added without carry, so x / 3 and y / 3 are independent of the order
    }
    void Suffix() {
        states = 1; for (int i = 0; i < rowsN; i++) states *= 3;
        for (int i = 0; i <= depth; i++) if (least[i] == null) least[i] = new int[81];
        for (int q = 0; q < states; q++) least[depth][q] = q == 0 ? 0 : 1 << 28;
        for (int i = depth - 1; i >= 0; i--) {
            Row r = rows[i]; int s0 = -1, s1 = -1, s2 = -1, n0 = 0, n1 = 0, n2 = 0;       // a block has at most three glue values
            for (int k = 0; k < r.n && s2 < 0; k++) { int c = r.chk[k]; if (c == s0 || c == s1) continue; if (s0 < 0) { s0 = c; n0 = r.norm[k]; } else if (s1 < 0) { s1 = c; n1 = r.norm[k]; } else { s2 = c; n2 = r.norm[k]; } }
            int[] y = least[i + 1], z = least[i];
            for (int q = 0; q < states; q++) { int m = n0 + y[ADD[q, s0]]; if (s1 >= 0) m = Math.Min(m, n1 + y[ADD[q, s1]]); if (s2 >= 0) m = Math.Min(m, n2 + y[ADD[q, s2]]); z[q] = m; }
        }
    }
    static bool Check(long s, int cnt) { for (int i = 0; i < cnt; i++) if (((s >> (5 * i)) & 31) % 3 != 0) return false; return true; }

    void Dfs(int i, int norm, int q, long syn, double w, double s, double v) {
        if (i == depth) { Leaf(syn, w, s, v); return; }
        Row r = rows[i]; int b = rb[i], d = kinds[b], at = off[b], cap = target - norm, k = 0; int[] y = least[i + 1]; bool end = i == depth - 1;
        if (end) { int hi = r.n; while (k < hi) { int md = (k + hi) / 2; if (r.norm[md] < cap) k = md + 1; else hi = md; } }    // the last block has the exact norm
        for (; k < r.n; k++) {
            if (r.norm[k] > cap) break; int z = ADD[q, r.chk[k]]; if (r.norm[k] + y[z] > cap) continue;
            for (int j = 0; j < d; j++) cur[at + j] = r.x[k * d + j];
            Dfs(i + 1, norm + r.norm[k], z, syn + r.syn[k], w + r.w[k], s + r.s[k], v + r.v[k]);
        }
    }
    void Leaf(long syn, double w, double s, double v) {
        if (!Check(syn, rowsN)) return;
        double[] tot = new double[3]; double im = 0; Cx ew = Cx.E(w), es = Cx.E(s), one = new Cx(1, 0); Cx[] pw = { one, ew, ew * ew }, ps = { one, es, es * es };
        int d1 = (int)((syn >> (5 * rowsN)) & 31) % 3;
        if (e == 0) {
            int d2 = (int)((syn >> (5 * rowsN + 5)) & 31) % 3, d3 = (int)((syn >> (5 * rowsN + 10)) & 31) % 3, id = 9 * d1 + 3 * d2 + d3; Cx ev = Cx.E(v);
            bool fx = IsFix(cur);
            for (int q = 0; q < 3; q++) {
                Cx t = new Cx();
                for (int k = 0; k < 9; k++) { Cx f = pw[k / 3] * ps[k % 3]; t += tabG[q][k][id] * f * c00[k]; if (fx) t += tabH[q][k][d3] * f * ev * c01[k]; }
                tot[q] = t.r / 18; im = Math.Max(im, Math.Abs(t.i));
            }
        } else for (int q = 0; q < 3; q++) {
            Cx t = new Cx(); for (int k = 0; k < 9; k++) t += tabG[q][k][d1] * pw[k / 3] * ps[k % 3] * c00[k];
            tot[q] = t.r / 9; im = Math.Max(im, Math.Abs(t.i));
        }
        if (im > 1e-4) throw new Exception("complex index");
        for (int q = 0; q < 3; q++) { double t = tot[q] * (e == 1 ? 1 : 2); if (Math.Abs(t - Math.Round(t)) > 1e-4) throw new Exception("index not integer"); tot[q] *= weightF; }
        if (Math.Abs(tot[0]) + Math.Abs(tot[1]) + Math.Abs(tot[2]) < 1e-6) return;
        double[] p = (double[])cur.Clone();
        if (e == 1) foreach (int[] o in orbits) if (o.Length == 2) for (int j = off[o[0]]; j < off[o[0] + 1]; j++) p[nuIdx[j]] = p[j];
        P.Add(p); N.Add(tot);
    }
    public double[] hh, ss; double[] rnd;
    public void Net(Part[] part) {
        double[] h = new double[22], s = new double[22]; foreach (Part p in part) for (int i = 0; i < 22; i++) { h[i] += p.h[i]; s[i] += p.s[i]; }
        hh = h; ss = s; double[][] A = new double[3][], L = new double[3][]; for (int i = 0; i < 3; i++) { A[i] = new double[22]; L[i] = new double[22]; }
        for (int i = 0; i < 22; i++) { A[0][i] = 4 * h[i] + 2 * chi[i]; A[1][i] = 4 * s[i]; A[2][i] = 3 * h[i] + chi[i]; L[0][i] = 3 * A[0][i]; L[1][i] = 3 * A[1][i]; L[2][i] = 6 * h[i] + 3 * chi[i]; }
        double[][] AG = A.Select(Low).ToArray(), LG = L.Select(Low).ToArray(); double[] cg = Low(chi); double[,] la = new double[3, 3], ll = new double[3, 3], aa = new double[3, 3]; double[] ax = new double[3];
        for (int i = 0; i < 3; i++) { ax[i] = Dot(A[i], cg); for (int j = 0; j < 3; j++) { la[i, j] = Dot(L[i], AG[j]); ll[i, j] = Dot(L[i], LG[j]); aa[i, j] = Dot(A[i], AG[j]); } }
        Cx[][][] T = Tables3(la, ll, ax, Dot(s, cg)); P.Clear(); N.Clear(); trivial = false;
        for (int g = 0; g < 5; g++) for (e = 0; e < 2; e++) {
            int j = HALF[g][0], k = HALF[g][1]; gNow = g; depth = 0; bool empty = false;
            for (int o = 0; o < orbits.Length; o++) for (int m = 0; m < (e == 0 ? orbits[o].Length : 1); m++) { Row r = e == 0 ? part[o].e0[m, g] : part[o].e1[g]; rows[depth] = r; rb[depth++] = orbits[o][m]; if (r.n == 0) empty = true; }
            if (empty) continue;
            for (int i = 1; i < depth; i++) for (int q = i; q > 0 && rows[q].n < rows[q - 1].n; q--) { Row t = rows[q]; rows[q] = rows[q - 1]; rows[q - 1] = t; int u = rb[q]; rb[q] = rb[q - 1]; rb[q - 1] = u; }
            low[depth] = 0; for (int i = depth - 1; i >= 0; i--) low[i] = low[i + 1] + rows[i].norm[0];
            int ga = Id(j, k, e) * 18; rowsN = e == 0 ? code.Length : fix.Length; Suffix();
            for (int q = 0; q < 3; q++) { tabG[q] = new Cx[9][]; tabH[q] = new Cx[9][]; for (int x = 0; x < 9; x++) { tabG[q][x] = T[q][ga + x]; tabH[q][x] = T[q][ga + 9 + x]; } }
            for (int x = 0; x < 9; x++) {
                int a = x / 3, b = x % 3; double c = (a * (j * aa[0, 0] + k * aa[1, 0] + e * aa[2, 0]) + b * (j * aa[0, 1] + k * aa[1, 1] + e * aa[2, 1])) / 2;
                c00[x] = Cx.E(-c); c01[x] = Cx.E(-c - (j * aa[0, 2] + k * aa[1, 2] + e * aa[2, 2]) / 2);
            }
            double half = g == 0 ? 0.5 : 1;
            if (e == 0 && g > 0 && low[0] == 0) { long z = 0; for (int i = 0; i < depth; i++) z += rows[i].syn[0]; if (Check(z, code.Length)) trivial = true; }   // the element is trivial on the left
            if (e == 0) { target = 2 * U; weightF = half; if (least[0][0] <= target) Dfs(0, 0, 0, 0, 0, 0, 0); }
            else for (int w = 2; w > 0; w--) { double nm = w - n / 8.0; if (nm < EPS) continue; target = Units(nm); weightF = half * (w == 2 ? 1 : n); if (least[0][0] <= target) Dfs(0, 0, 0, 0, 0, 0, 0); }
        }
    }
    public List<double[]> Q = new List<double[]>(), QN = new List<double[]>();
    public void Merge() {                           // charges are told apart by their product with a random invariant direction
        Defect(0); Q.Clear(); QN.Clear(); Dictionary<long, int> at = new Dictionary<long, int>();
        for (int i = 0; i < P.Count; i++) {
            double y = Dot(P[i], rnd); int sg = y < 0 ? -1 : 1; long k = (long)Math.Round(sg * y * 1e11); if (k == 0) continue; int j;
            if (!at.TryGetValue(k, out j) && !at.TryGetValue(k + 1, out j) && !at.TryGetValue(k - 1, out j)) { at[k] = j = Q.Count; Q.Add(sg > 0 ? P[i] : P[i].Select(x => -x).ToArray()); QN.Add(new double[3]); }
            for (int q = 0; q < 3; q++) QN[j][q] += sg * N[i][q];
        }
        int m = 0; for (int i = 0; i < Q.Count; i++) if (Math.Abs(QN[i][0]) + Math.Abs(QN[i][1]) + Math.Abs(QN[i][2]) > 1e-6) { Q[m] = Q[i]; QN[m++] = QN[i]; }
        Q.RemoveRange(m, Q.Count - m); QN.RemoveRange(m, QN.Count - m);
    }
    public double[][] Trace() {                     // sum of n p for the three torsions
        double[][] m = { new double[22], new double[22], new double[22] };
        for (int i = 0; i < Q.Count; i++) for (int q = 0; q < 3; q++) { double x = QN[i][q]; if (x != 0) for (int j = 0; j < 22; j++) m[q][j] += x * Q[i][j]; }
        return m;
    }
    public double Defect(int q) {                   // Green-Schwarz along a random invariant direction
        if (rnd == null) { Random r = new Random(3); double[] v = new double[22], w = new double[22]; for (int i = 0; i < 22; i++) v[i] = r.NextDouble() - 0.5; for (int i = 0; i < 22; i++) w[i] = (v[i] + v[nuIdx[i]]) / 2; double[] g = Low(w); double m = Math.Sqrt(Dot(w, g)); rnd = g.Select(x => x / m).ToArray(); }
        double a = 0, b = 0, c = 1; for (int i = 0; i < P.Count; i++) { double y = Dot(P[i], rnd); a += N[i][q] * y * y * y; b += N[i][q] * y; c += Math.Abs(N[i][q]); }
        return Math.Abs(a - b / 4) / c;
    }

    // ------------------------------------------------------------------ gauge group and frames
    public List<double[]> UR = new List<double[]>(), URG = new List<double[]>(); List<double> UN = new List<double>();
    double[][] rootsG, rootP, rootPG; double[] rootN; string[] rootK;
    public void Unbroken() {                        // roots of the massless gauge bosons, projected on I
        if (rootsG == null) {
            rootsG = roots.Select(Low).ToArray(); rootP = roots.Select(x => { double[] p = new double[22]; for (int j = 0; j < 22; j++) p[j] = (x[j] + x[nuIdx[j]]) / 2; return p; }).ToArray();
            rootPG = rootP.Select(Low).ToArray(); rootN = rootP.Select((x, i) => Dot(x, rootPG[i])).ToArray(); rootK = rootP.Select(Key).ToArray();
        }
        UR.Clear(); URG.Clear(); UN.Clear(); HashSet<string> seen = new HashSet<string>(); double[] cg = chi;
        for (int i = 0; i < roots.Length; i++) {
            double t = Dot(rootsG[i], hh); if (!rootFix[i]) t = 2 * t + Dot(rootsG[i], cg);
            if (!Int(t) || !Int(Dot(rootsG[i], ss)) || !seen.Add(rootK[i])) continue;
            UR.Add(rootP[i]); URG.Add(rootPG[i]); UN.Add(rootN[i]);
        }
    }
    static List<List<int>> Comps(List<int> l, Func<int, int, double> ip) {
        List<List<int>> o = new List<List<int>>(); HashSet<int> left = new HashSet<int>(l);
        foreach (int i in l) {
            if (!left.Remove(i)) continue; List<int> c = new List<int> { i };
            for (int k = 0; k < c.Count; k++) foreach (int j in l) if (left.Contains(j) && Math.Abs(ip(c[k], j)) > 1e-6) { left.Remove(j); c.Add(j); }
            o.Add(c);
        }
        return o;
    }
    public string Group() {                         // simple factors: roots / level / short roots
        List<List<int>> c = Comps(Enumerable.Range(0, UR.Count).ToList(), (i, j) => Dot(UR[i], URG[j]));
        return string.Join(" ", c.Select(x => { double m = x.Max(i => UN[i]); return x.Count + "/" + Math.Round(2 / m) + "/" + x.Count(i => UN[i] < m - 1e-6); }).OrderBy(x => x, StringComparer.Ordinal).ToArray());
    }
    public class Frame { public double[] a, b, w, ag, bg, wg; public int f; public int[][] lab; }
    public List<Frame> Frames() {                   // one colour and one weak for each orbit of the unbroken Weyl group, every F
        List<Frame> o = new List<Frame>(); List<int> u1 = Enumerable.Range(0, UR.Count).Where(i => Math.Abs(UN[i] - 1) < 1e-6).ToList(); if (u1.Count < 8) return o;
        List<int> fs = new List<int>(); for (int i = 0; i < F.Length; i++) if (Int(Dot(FG[i], hh)) && Int(Dot(FG[i], ss))) fs.Add(i);
        if (fs.Count == 0) return o;
        Func<int, int, double> ip = (i, j) => Dot(UR[i], URG[j]);
        foreach (List<int> c in Comps(u1, ip)) {
            if (c.Count < 6) continue; int a = c[0], b = c.First(j => Math.Abs(ip(a, j) + 0.5) < 1e-6);
            List<int> ws = u1.Where(j => Math.Abs(ip(a, j)) < 1e-6 && Math.Abs(ip(b, j)) < 1e-6).ToList();
            foreach (List<int> cw in Comps(ws, ip)) for (int turn = 0; turn < 2; turn++) {
                int x = turn == 0 ? a : b, y = turn == 0 ? b : a, w = cw[0];
                foreach (int f in fs) {
                    if (Math.Abs(Dot(UR[x], FG[f]) - 1) > 1e-5 || Math.Abs(Dot(UR[y], FG[f])) > 1e-5 || Math.Abs(Dot(UR[w], FG[f]) - 1) > 1e-5) continue;
                    double[] yy = new double[22]; for (int j = 0; j < 22; j++) yy[j] = F[f][j] - (4 * UR[x][j] + 2 * UR[y][j]) / 3 - UR[w][j];
                    double yn = Dot(yy, Low(yy)); int inside = 0;
                    for (int r = 0; r < UR.Count; r++) {
                        double ra = Dot(UR[r], URG[x]), rc = Dot(UR[r], URG[y]), rw = Dot(UR[r], URG[w]), ry = Dot(yy, URG[r]);
                        if (Math.Abs(4 / 3.0 * (ra * ra + ra * rc + rc * rc) + rw * rw + ry * ry / yn - UN[r]) < 1e-5) inside++;
                    }
                    if (inside != 8) continue;
                    o.Add(new Frame { a = UR[x], b = UR[y], w = UR[w], ag = URG[x], bg = URG[y], wg = URG[w], f = f });
                }
            }
        }
        return o;
    }
    static readonly int[][] FAM = { new[] { 0, 1, 1, 1 }, new[] { 1, -1, 1, 1 }, new[] { -1, 0, 1, 1 }, new[] { 0, 1, -1, 1 }, new[] { 1, -1, -1, 1 }, new[] { -1, 0, -1, 1 },
        new[] { 1, 0, 0, -4 }, new[] { -1, 1, 0, -4 }, new[] { 0, -1, 0, -4 }, new[] { 1, 0, 0, 2 }, new[] { -1, 1, 0, 2 }, new[] { 0, -1, 0, 2 }, new[] { 0, 0, 1, -3 }, new[] { 0, 0, -1, -3 }, new[] { 0, 0, 0, 6 } };
    static int Pack(int a, int b, int t, int y) { return (((a + 8) * 16 + b + 8) * 16 + t + 8) * 256 + y + 128; }
    static readonly HashSet<int> FAMK = new HashSet<int>(FAM.Select(x => Pack(x[0], x[1], x[2], x[3])));
    public int[][] Labels(Frame f, List<double[]> P) {     // (l1, l2, 2 T3, 6 Y) of a list of charges
        int[][] lab = new int[P.Count][];
        for (int i = 0; i < P.Count; i++) {
            double a = 2 * Dot(P[i], f.ag), b = 2 * Dot(P[i], f.bg), t = 2 * Dot(P[i], f.wg), y = 6 * Dot(P[i], FG[f.f]) - 4 * a - 2 * b - 3 * t;
            int[] l = { (int)Math.Round(a), (int)Math.Round(b), (int)Math.Round(t), (int)Math.Round(y) };
            if (Math.Abs(a - l[0]) + Math.Abs(b - l[1]) + Math.Abs(t - l[2]) + Math.Abs(y - l[3]) > 1e-3) throw new Exception("label");
            lab[i] = l;
        }
        return lab;
    }
    public string Norms(Frame f, int q) {           // finer label of a model: norms of the net charges by Standard Model weight, and of the trace
        SortedDictionary<string, double> d = new SortedDictionary<string, double>(StringComparer.Ordinal); double z, m = 0; double[] tr = Trace()[q], g = Low(tr); m = Dot(tr, g);
        for (int i = 0; i < Q.Count; i++) { if (Math.Abs(QN[i][q]) < 1e-6) continue; int[] l = f.lab[i]; string k = Math.Abs(l[0]) + "," + Math.Abs(l[1]) + "," + Math.Abs(l[2]) + "," + Math.Abs(l[3]) + "," + Math.Round(1296 * Dot(Q[i], Low(Q[i]))) + "," + Math.Round(Math.Abs(Dot(Q[i], g)) * 36); d.TryGetValue(k, out z); d[k] = z + Math.Abs(QN[i][q]); }
        return Math.Round(m * 36) + "|" + string.Join(";", d.Select(x => x.Key + ":" + Math.Round(x.Value)).ToArray());
    }
    public int Families(Frame f, int q) {           // number of complete net families, or -1 if anything else is net
        Dictionary<int, double> d = new Dictionary<int, double>();
        for (int i = 0; i < Q.Count; i++) {
            double x = QN[i][q], z; if (x == 0) continue; int[] l = f.lab[i]; int k = Pack(l[0], l[1], l[2], l[3]), m = Pack(-l[0], -l[1], -l[2], -l[3]);
            if (k == m) continue; if (k < m) { k = m; x = -x; } d.TryGetValue(k, out z); d[k] = z + x;
        }
        double num = double.NaN; int seen = 0;
        foreach (KeyValuePair<int, double> kv in d) {
            if (Math.Abs(kv.Value) < 1e-6) continue; int k = kv.Key; double x = kv.Value;
            if (!FAMK.Contains(k)) { k = Pack(8 - (k >> 16), 8 - ((k >> 12) & 15), 8 - ((k >> 8) & 15), 128 - (k & 255)); x = -x; if (!FAMK.Contains(k)) return -1; }
            if (double.IsNaN(num)) num = x; else if (Math.Abs(num - x) > 1e-6) return -1;
            seen++;
        }
        return seen == 0 ? 0 : seen == 15 ? (int)Math.Round(Math.Abs(num)) : -1;
    }
    public string Table(Frame f, int q) {           // left-handed weights with |net| of each sector, up to a total conjugation
        SortedDictionary<int, double> d = new SortedDictionary<int, double>(), c = new SortedDictionary<int, double>(); int[][] lab = Labels(f, P);
        for (int i = 0; i < P.Count; i++) {
            double x = N[i][q], z; if (Math.Abs(x) < 1e-6) continue; int g = x > 0 ? 1 : -1; int[] l = lab[i]; int k = Pack(g * l[0], g * l[1], g * l[2], g * l[3]), m = Pack(-g * l[0], -g * l[1], -g * l[2], -g * l[3]);
            d.TryGetValue(k, out z); d[k] = z + Math.Abs(x); c.TryGetValue(m, out z); c[m] = z + Math.Abs(x);
        }
        string s = string.Join(";", d.Select(kv => kv.Key + ":" + Math.Round(kv.Value)).ToArray()), t = string.Join(";", c.Select(kv => kv.Key + ":" + Math.Round(kv.Value)).ToArray());
        return string.CompareOrdinal(s, t) < 0 ? s : t;
    }
}

static class Program {
    static string Str(double[] x) { return "[" + string.Join(",", x.Select(y => ((long)Math.Round(432 * y)).ToString()).ToArray()) + "]"; }

    static void Main(string[] a) {
        System.Threading.Thread.CurrentThread.CurrentCulture = CultureInfo.InvariantCulture; Process.GetCurrentProcess().PriorityClass = ProcessPriorityClass.BelowNormal;
        M = new Model(a[1]); if (a[0] == "test") Test(a[2], a[3]); else Scan(a);
    }
    static double[] Cut(int o, double[] x) { double[] y = new double[22]; foreach (int b in M.orbits[o]) for (int i = M.off[b]; i < M.off[b + 1]; i++) y[i] = x[i]; return y; }
    static void Test(string file, string outf) {
        int cnt = 0; string[] lines = File.ReadAllLines(file); sw.Restart();
        using (StreamWriter w = new StreamWriter(outf)) foreach (string line in lines) {
            double[] v = line.Split(' ').Select(x => double.Parse(x, CultureInfo.InvariantCulture) / 432).ToArray(), h = v.Take(22).ToArray(), s = v.Skip(22).ToArray(); Part[] p = new Part[M.orbits.Length];
            for (int o = 0; o < p.Length; o++) p[o] = M.MakePart(o, Cut(o, h), Cut(o, s));
            M.Net(p); cnt++; w.WriteLine("model " + M.P.Count + " " + (M.trivial ? 1 : 0) + " " + M.Defect(0).ToString("e1"));
            for (int i = 0; i < M.P.Count; i++) w.WriteLine(string.Join(" ", M.P[i].Concat(M.N[i]).Select(x => x.ToString("r")).ToArray()));
        }
        Console.WriteLine(cnt + " models " + sw.ElapsedMilliseconds + " ms");
    }

    class Cls { public double[] h, s; public long state; public int flag; }
    static Cls[][] cls; static int[] order, pick; static int[][][] perms; static int[][] gkey; static int c2; static long goal; static Dictionary<long, List<int>> last;
    static Model M; static Dictionary<int, Part>[] parts; static long classes, withF, trivialN, models; static SortedDictionary<int, long> fam = new SortedDictionary<int, long>();
    static Dictionary<string, object[]> hits = new Dictionary<string, object[]>(); static Random rng; static double frac = 1; static Stopwatch sw = Stopwatch.StartNew(); static double worst;

    static int Md(double x, int m) { int k = (int)x % m; return k < 0 ? k + m : k; }
    static long Enc(double[] v) { long q = 0; for (int i = 0; i < c2; i++) q = q * 3 + Md(v[i], 3); for (int i = 0; i < 3; i++) q = q * 432 + Md(v[c2 + i], 432); return q; }
    static long Add(long a, long b, int sg) { long r = 0, m = 1; for (int i = 0; i < 3 + c2; i++) { int k = i < 3 ? 432 : 3; long x = a % k, y = b % k; a /= k; b /= k; r += m * ((x + sg * y + k) % k); m *= k; } return r; }
    static int Join(int f, int g) { return 6 * ((f / 6) | (g / 6)) + 3 * (((f / 3) % 2) | ((g / 3) % 2)) + Math.Min(2, f % 3 + g % 3); }
    static bool Ok(int f) { return f >= 6 || (f / 3 == 1 && f % 3 == 2); }

    static void Scan(string[] a) {
        outFile = a[2]; Model m = M; int no = m.orbits.Length; c2 = (int)m.D["checks"][0][0]; goal = Enc(m.D["goal"][0]); cls = new Cls[no][]; bool draw = a[0] == "draw";
        if (a.Length > 3) rng = new Random(int.Parse(a[3])); if (a.Length > 4 && !draw) frac = double.Parse(a[4], CultureInfo.InvariantCulture);
        for (int o = 0; o < no; o++) {
            cls[o] = m.D["class" + o].Select(r => new Cls { h = r.Take(22).Select(x => x / 432).ToArray(), s = r.Skip(22).Take(22).Select(x => x / 432).ToArray(), state = Enc(r.Skip(44).Take(c2 + 3).ToArray()), flag = (int)(6 * r[47 + c2] + 3 * r[48 + c2] + r[49 + c2]) }).ToArray();
            m.D.Remove("class" + o);
        }
        order = Enumerable.Range(0, no).OrderBy(o => cls[o].Length).ToArray(); int[] free = m.D["free"][0].Select(x => (int)x).Where(x => x >= 0).ToArray();
        perms = new int[no][][];
        for (int o = 0; o < no; o++) {
            double[][] sy = m.D["sym" + o]; int nc = cls[o].Length; perms[o] = new int[36][];
            for (int k = 0; k < 36; k++) {
                int[] p = Enumerable.Range(0, nc).ToArray(); int hg = k / 12, sg = (k / 4) % 3;
                for (int i = 0; i < hg; i++) p = p.Select(x => (int)sy[2][x]).ToArray();
                for (int i = 0; i < sg; i++) p = p.Select(x => (int)sy[3][x]).ToArray();
                if ((k & 2) != 0) p = p.Select(x => (int)sy[0][x]).ToArray();
                if ((k & 1) != 0) p = p.Select(x => (int)sy[1][x]).ToArray();
                perms[o][k] = p; if (Array.IndexOf(free, o) < 0 && k == 3) break;
            }
            m.D.Remove("sym" + o);
        }
        gkey = m.D["group"].Select(g => { int[] k = new int[no]; for (int o = 0; o < no; o++) { int j = Array.IndexOf(free, o); k[o] = (int)(2 * g[0] + g[1]) + (j < 0 ? 0 : (int)(12 * g[2 + j] + 4 * g[2 + free.Length + j])); } return k; }).ToArray();
        int lo = order[no - 1]; last = new Dictionary<long, List<int>>(); for (int i = 0; i < cls[lo].Length; i++) { List<int> l; if (!last.TryGetValue(cls[lo][i].state, out l)) last[cls[lo][i].state] = l = new List<int>(); l.Add(i); }
        parts = Enumerable.Range(0, no).Select(o => new Dictionary<int, Part>()).ToArray(); pick = new int[no];
        if (draw) Draw(long.Parse(a[4])); else { Prepare(); Rec(0, goal, 0, gkey); }
        Report("END");
    }
    static void Report(string tag) {
        Console.WriteLine(tag + " classes " + classes + " with F " + withF + " trivial " + trivialN + " models " + models + " | complete families: models " + string.Join(" ", fam.Select(k => k.Key + ":" + k.Value).ToArray()) + " | three: distinct " + hits.Count + " | GS " + worst.ToString("e1") + " | " + sw.ElapsedMilliseconds / 1000 + " s " + Process.GetCurrentProcess().WorkingSet64 / 1048576 + " MB");
        Console.Out.Flush();
        using (StreamWriter w = new StreamWriter(outFile)) foreach (KeyValuePair<string, object[]> kv in hits.OrderBy(x => x.Key, StringComparer.Ordinal)) w.WriteLine("{\"times\": " + kv.Value[0] + ", " + kv.Value[1] + "}");
    }
    static string outFile;
    // Depth first over the orbits. `rest` tells whether the remaining orbits can reach the needed state with a frame; `tie` holds the
    // elements of the residual group that fix the classes chosen so far: a class moved to a smaller one is not the representative.
    static Dictionary<long, int>[] rest;             // needed state -> bit mask of the flags available
    static void Prepare() {
        int no = order.Length; rest = new Dictionary<long, int>[no + 1]; rest[no] = new Dictionary<long, int> { { 0, 1 } };
        for (int i = no - 1; i > 0; i--) {
            rest[i] = new Dictionary<long, int>(); HashSet<long> own = new HashSet<long>(cls[order[i]].Select(c => c.state * 12 + c.flag));
            foreach (long x in own) foreach (KeyValuePair<long, int> y in rest[i + 1]) {
                long k = Add(x / 12, y.Key, 1); int mask, m = 0; for (int f = 0; f < 12; f++) if ((y.Value >> f & 1) != 0) m |= 1 << Join((int)(x % 12), f);
                rest[i].TryGetValue(k, out mask); rest[i][k] = mask | m;
            }
        }
    }
    static bool Reach(int i, long need, int fl) { int m; if (!rest[i].TryGetValue(need, out m)) return false; for (int f = 0; f < 12; f++) if ((m >> f & 1) != 0 && Ok(Join(fl, f))) return true; return false; }
    static void Rec(int i, long need, int fl, int[][] tie) {
        int o = order[i], no = order.Length; bool end = i == no - 1; List<int> l = null; if (end && !last.TryGetValue(need, out l)) return; int[][] keep = new int[tie.Length][];
        for (int j = 0, m = end ? l.Count : cls[o].Length; j < m; j++) {
            int k = end ? l[j] : j; Cls c = cls[o][k]; long nx = Add(need, c.state, -1); int f = Join(fl, c.flag); if (!Reach(i + 1, nx, f)) continue;
            int n = 0; bool ok = true; foreach (int[] g in tie) { int x = perms[o][g[o]][k]; if (x < k) { ok = false; break; } if (x == k) keep[n++] = g; }
            if (!ok) continue; pick[o] = k;
            if (end) { classes++; if (rng == null || rng.NextDouble() < frac) Visit(); } else { int[][] t = new int[n][]; Array.Copy(keep, t, n); Rec(i + 1, nx, f, t); }
        }
    }
    // Uniform among tuples with a frame, by rejection: random classes on all orbits but two, the matching pairs of those two from a table;
    // a trial with w pairs is accepted with probability w / (largest w). The mean of w also estimates the number of tuples.
    static void Draw(long count) {
        int no = order.Length, u = 0, v = 1; long best = -1;
        for (int i = 0; i < no; i++) for (int j = i + 1; j < no; j++) { long z = (long)cls[i].Length * cls[j].Length; if (z <= 1000000 && z > best) { best = z; u = i; v = j; } }
        int nu = cls[u].Length, nv = cls[v].Length; long[] st = new long[nu * nv]; int[] id = new int[nu * nv];
        for (int i = 0; i < nu; i++) for (int j = 0; j < nv; j++) { st[i * nv + j] = Add(cls[u][i].state, cls[v][j].state, 1); id[i * nv + j] = i * nv + j; }
        Array.Sort(st, id); Dictionary<long, int> at = new Dictionary<long, int>(); int wmax = 0;
        for (int i = 0, b = 0; i < st.Length; i++) { if (i == 0 || st[i] != st[i - 1]) { at[st[i]] = i; b = i; } wmax = Math.Max(wmax, i - b + 1); }
        int[] rest2 = Enumerable.Range(0, no).Where(o => o != u && o != v).ToArray(); double pre = 1; foreach (int o in rest2) pre *= cls[o].Length;
        double sum = 0, sq = 0; long trials = 0; List<int> ok = new List<int>();
        while (classes < count) {
            long need = goal; int fl = 0, k; trials++; ok.Clear();
            foreach (int o in rest2) { k = pick[o] = rng.Next(cls[o].Length); need = Add(need, cls[o][k].state, -1); fl = Join(fl, cls[o][k].flag); }
            if (!at.TryGetValue(need, out k)) continue;
            for (; k < st.Length && st[k] == need; k++) if (Ok(Join(fl, Join(cls[u][id[k] / nv].flag, cls[v][id[k] % nv].flag)))) ok.Add(id[k]);
            sum += ok.Count; sq += (double)ok.Count * ok.Count; if (rng.NextDouble() * wmax >= ok.Count) continue;
            k = ok[rng.Next(ok.Count)]; pick[u] = k / nv; pick[v] = k % nv; classes++; Visit();
        }
        double mean = sum / trials; Console.WriteLine("trials " + trials + " tuples with a frame " + (pre * mean).ToString("e4") + " +- " + (pre * Math.Sqrt((sq / trials - mean * mean) / trials)).ToString("e1") + " residual group " + gkey.Length);
    }
    static string Digest(string s) { using (System.Security.Cryptography.MD5 m = System.Security.Cryptography.MD5.Create()) return BitConverter.ToString(m.ComputeHash(Encoding.ASCII.GetBytes(s))).Replace("-", ""); }
    static Part Get(int o) { Part p; if (parts[o].TryGetValue(pick[o], out p)) return p; if (parts[o].Count > 200) parts[o].Clear(); return parts[o][pick[o]] = M.MakePart(o, cls[o][pick[o]].h, cls[o][pick[o]].s); }
    static void Visit() {
        int no = order.Length; double[] h = new double[22], s = new double[22]; for (int o = 0; o < no; o++) for (int j = 0; j < 22; j++) { h[j] += cls[o][pick[o]].h[j]; s[j] += cls[o][pick[o]].s[j]; }
        M.hh = h; M.ss = s; M.Unbroken(); List<Model.Frame> fr = M.Frames(); if (fr.Count == 0) return; withF++;
        Part[] p = new Part[no]; for (int o = 0; o < no; o++) p[o] = Get(o);
        M.Net(p); if (M.trivial) { trivialN++; return; }
        M.Merge(); double[][] tr = M.Trace(); string grp = null;
        for (int q = 0; q < 3; q++) {
            models++; double g = M.Defect(q); worst = Math.Max(worst, g); if (g > 1e-6) throw new Exception("Green-Schwarz"); HashSet<int> got = new HashSet<int>(); HashSet<string> own = new HashSet<string>();
            foreach (Model.Frame f in fr) {
                if (Math.Abs(Model.Dot(tr[q], M.FG[f.f])) > 1e-4) continue;     // complete families have Tr Y = 0
                if (f.lab == null) f.lab = M.Labels(f, M.Q); int nf = M.Families(f, q); if (nf < 0) continue; got.Add(nf); if (nf != 3) continue;
                string tb = M.Table(f, q); grp = grp ?? M.Group(); string key = Digest(grp + "|" + tb + "|" + M.Norms(f, q)); if (!own.Add(key)) continue; object[] r; if (hits.TryGetValue(key, out r)) { r[0] = (int)r[0] + 1; continue; }
                hits[key] = new object[] { 1, "\"key\": \"" + key.Substring(0, 12) + "\", \"kappa\": " + q + ", \"group\": \"" + grp + "\", \"h\": " + Str(h) + ", \"s\": " + Str(s) + ", \"frame\": [" + Str(f.a) + ", " + Str(f.b) + ", " + Str(f.w) + ", " + Str(M.F[f.f]) + "], \"class\": [" + string.Join(",", pick.Select(x => x.ToString()).ToArray()) + "], \"left\": \"" + tb + "\"" };
            }
            foreach (int nf in got) { long z; fam.TryGetValue(nf, out z); fam[nf] = z + 1; }
        }
        if (withF % 10000 == 0) Report("...");
    }
}
