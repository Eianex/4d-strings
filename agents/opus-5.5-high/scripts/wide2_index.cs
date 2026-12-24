// Additions to a2cubed_wide_index.cs (task wide-2): the block permutations of L, a quark-doublet filter, bounded memory.
// Built together with the original by wide2_build.py, which only opens the hooks named there; the charge calculation is unchanged.
//   full CASE.txt OUT.jsonl CLASSES|0 [SEED FRACTION]   one class for each orbit of the whole group (or a random part of these orbits)
//   rand CASE.txt OUT.jsonl SEED COUNT                  COUNT random tuples with a frame, uniform (as `draw`)
//   same CASE.txt OUT.txt SEED COUNT                    controls: quark filter against the full index; images under the automorphisms
//   orbits CASE.txt - brute|count                       number of classes by the canonical test (and by brute force)
using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.IO;
using System.Linq;
using System.Text;

partial class Model {
    bool quarks; int side, weakLabel = 1; double[] qa, qb, qw; int qco, qwo; string qkey;
    int[] rb2 = new int[12];
    public void Forget() { tabs.Clear(); foreach (Dictionary<string, VecList> d in c0) d.Clear(); foreach (Dictionary<string, VecList> d in c1) d.Clear(); }

    public int OrbitOf(double[] r) { for (int o = 0; o < orbits.Length; o++) for (int i = off[orbits[o][0]]; i < off[orbits[o][0] + 1]; i++) if (Math.Abs(r[i]) > 1e-6) return o; throw new Exception("root"); }

    bool Load(Part[] part, int g) {
        for (int o = 0; o < orbits.Length; o++) {
            if (quarks && (o == qco || o == qwo)) {
                Row r = Cut(part[o], o, g); if (r.n == 0) return false; rb2[depth] = e == 0 && orbits[o].Length == 2 ? orbits[o][1] : -1; rows[depth] = r; rb[depth++] = orbits[o][0]; continue;
            }
            for (int m = 0; m < (e == 0 ? orbits[o].Length : 1); m++) { Row r = e == 0 ? part[o].e0[m, g] : part[o].e1[g]; if (r.n == 0) return false; rb2[depth] = -1; rows[depth] = r; rb[depth++] = orbits[o][m]; }
        }
        int sum = 0; for (int i = 0; i < depth; i++) sum += rows[i].norm[0]; return sum <= Units(e == 0 ? 2 : 2 - n / 8.0);
    }
    // Vectors of the colour (weak) orbit with labels side * (0, 1) (side * 1); in the sectors without nu a swapped pair of blocks is one row.
    Row Cut(Part p, int o, int g) {
        string key = o + "|" + g + "|" + e + "|" + side + "|" + (o == qco ? qkey : weakLabel.ToString()); Row r;
        if (p.cut.TryGetValue(key, out r)) return r;
        int b = orbits[o][0], d = kinds[b]; bool two = orbits[o].Length == 2; List<int> nn = new List<int>(), cc = new List<int>(); List<long> sy = new List<long>(); List<double> x = new List<double>(), w = new List<double>(), s = new List<double>(), v = new List<double>();
        Row A = e == 0 ? p.e0[0, g] : p.e1[g], B = e == 0 && two ? p.e0[1, g] : null; double f = e == 1 && two ? 2 : 1;
        for (int i = 0; i < A.n; i++) for (int j = 0; j < (B == null ? 1 : B.n); j++) {
            int norm = A.norm[i] + (B == null ? 0 : B.norm[j]); if (norm > 2 * U) break;
            Func<double[], double> lab = root => { double t = 0; for (int k = 0; k < d; k++) t += f * A.x[i * d + k] * root[off[b] + k]; if (B != null) for (int k = 0; k < d; k++) t += B.x[j * d + k] * root[off[orbits[o][1]] + k]; return 2 * t; };
            if (o == qco ? Math.Abs(lab(qa)) > 1e-4 || Math.Abs(lab(qb) - side) > 1e-4 : Math.Abs(lab(qw) - side * weakLabel) > 1e-4) continue;
            nn.Add(norm); cc.Add(B == null ? A.chk[i] : ADD[A.chk[i], B.chk[j]]); sy.Add(A.syn[i] + (B == null ? 0 : B.syn[j]));
            for (int k = 0; k < d; k++) x.Add(A.x[i * d + k]); if (B != null) for (int k = 0; k < d; k++) x.Add(B.x[j * d + k]);
            w.Add(A.w[i] + (B == null ? 0 : B.w[j])); s.Add(A.s[i] + (B == null ? 0 : B.s[j])); v.Add(A.v[i] + (B == null ? 0 : B.v[j]));
        }
        int[] q = Enumerable.Range(0, nn.Count).OrderBy(i => nn[i]).ToArray(); int D = B == null ? d : 2 * d; r = new Row();
        r.n = q.Length; r.norm = q.Select(i => nn[i]).ToArray(); r.chk = q.Select(i => cc[i]).ToArray(); r.syn = q.Select(i => sy[i]).ToArray(); r.x = q.SelectMany(i => x.Skip(i * D).Take(D)).ToArray();
        r.w = q.Select(i => w[i]).ToArray(); r.s = q.Select(i => s[i]).ToArray(); r.v = q.Select(i => v[i]).ToArray(); p.cut[key] = r; return r;
    }
    // As Merge, with the charges projected on I. The original keeps the whole momentum in the sectors without nu, and the first one it meets
    // stands for its charge: the fine label Norms then depends on the order, and one content can carry several labels.
    public void MergeI() { Merge(); foreach (double[] p in Q) for (int j = 0; j < 22; j++) if (nuIdx[j] >= j) p[j] = p[nuIdx[j]] = (p[j] + p[nuIdx[j]]) / 2; }
    void Suffix2() {
        states = 1; for (int i = 0; i < rowsN; i++) states *= 3; for (int i = 0; i <= depth; i++) if (least[i] == null) least[i] = new int[81];
        for (int q = 0; q < states; q++) least[depth][q] = q == 0 ? 0 : 1 << 28;
        for (int i = depth - 1; i >= 0; i--) {
            Row r = rows[i]; if (r.glue == null) { List<int> l = new List<int>(), m = new List<int>(); for (int k = 0; k < r.n && l.Count < 81; k++) if (!l.Contains(r.chk[k])) { l.Add(r.chk[k]); m.Add(r.norm[k]); } r.glue = l.ToArray(); r.least = m.ToArray(); }
            int[] y = least[i + 1], z = least[i];
            for (int q = 0; q < states; q++) { int m = 1 << 28; for (int c = 0; c < r.glue.Length; c++) m = Math.Min(m, r.least[c] + y[ADD[q, r.glue[c]]]); z[q] = m; }
        }
    }
    void Start() { if (quarks) Dfs2(0, 0, 0, 0, 0, 0, 0); else Dfs(0, 0, 0, 0, 0, 0, 0); }
    void Dfs2(int i, int norm, int q, long syn, double w, double s, double v) {
        if (i == depth) { Leaf(syn, w, s, v); return; }
        Row r = rows[i]; int b = rb[i], d = kinds[b], at = off[b], c = rb2[i], cap = target - norm, k = 0, D = c < 0 ? d : 2 * d; int[] y = least[i + 1];
        if (i == depth - 1) { int hi = r.n; while (k < hi) { int md = (k + hi) / 2; if (r.norm[md] < cap) k = md + 1; else hi = md; } }
        for (; k < r.n; k++) {
            if (r.norm[k] > cap) break; int z = ADD[q, r.chk[k]]; if (r.norm[k] + y[z] > cap) continue;
            for (int j = 0; j < d; j++) cur[at + j] = r.x[k * D + j]; if (c >= 0) for (int j = 0; j < d; j++) cur[off[c] + j] = r.x[k * D + d + j];
            Dfs2(i + 1, norm + r.norm[k], z, syn + r.syn[k], w + r.w[k], s + r.s[k], v + r.v[k]);
        }
    }
    static bool Close(double[] a, double[] b) { for (int i = 0; i < 22; i++) if (Math.Abs(a[i] - b[i]) > 1e-6) return false; return true; }

    // For each frame and torsion (bit 3 * frame + torsion): are the net numbers of quark doublets, and then of coloured singlets of the weak group,
    // those of three families, with nothing else at any other Y? Only states with one colour weight are generated, so this is much cheaper than Net.
    public bool[] Quarks(Part[] part, List<Frame> fr) {
        bool[] ok = new bool[3 * fr.Count]; int[] sign = new int[3 * fr.Count]; bool[] done = new bool[fr.Count];
        for (int i0 = 0; i0 < fr.Count; i0++) {
            if (done[i0]) continue; Frame f0 = fr[i0]; qa = f0.ag; qb = f0.bg; qw = f0.wg; qco = OrbitOf(f0.a); qwo = OrbitOf(f0.w); if (qco == qwo) throw new Exception("colour and weak in one orbit"); qkey = Key(f0.a) + Key(f0.b);
            List<int> mine = new List<int>(); List<bool> turn = new List<bool>();
            for (int i = i0; i < fr.Count; i++) {
                Frame f = fr[i]; if (done[i] || !Close(f.w, f0.w)) continue; if (Close(f.a, f0.a) && Close(f.b, f0.b)) turn.Add(false); else if (Close(f.a, f0.b) && Close(f.b, f0.a)) turn.Add(true); else continue;
                done[i] = true; mine.Add(i);
            }
            weakLabel = 1; Partial(part); for (int m = 0; m < mine.Count; m++) { double[][] net = Table1(fr[mine[m]], f0, turn[m], 5, 7); for (int q = 0; q < 3; q++) { double x = net[q][65]; if (Math.Abs(Math.Abs(x) - 3) < 1e-4 && Rest(net[q], 65, 65)) { ok[3 * mine[m] + q] = true; sign[3 * mine[m] + q] = Math.Sign(x); } } }
            if (!mine.Any(i => ok[3 * i] || ok[3 * i + 1] || ok[3 * i + 2])) continue;
            weakLabel = 0; Partial(part); for (int m = 0; m < mine.Count; m++) { double[][] net = Table1(fr[mine[m]], f0, turn[m], 2, 4); for (int q = 0; q < 3; q++) { int k = 3 * mine[m] + q; if (ok[k]) ok[k] = Math.Abs(net[q][68] + 3 * sign[k]) < 1e-4 && Math.Abs(net[q][62] + 3 * sign[k]) < 1e-4 && Rest(net[q], 68, 62); } }
            weakLabel = 1;
        }
        return ok;
    }
    static bool Rest(double[] n, int a, int b) { for (int k = 0; k < 128; k++) if (k != a && k != b && Math.Abs(n[k]) > 1e-4) return false; return true; }
    void Partial(Part[] part) { quarks = true; try { Net(part); } finally { quarks = false; } }
    // Net numbers by 6 Y + 64 of the weights (0, 1; weakLabel). States with the opposite weight are the conjugates; if the frame has the other orientation of colour, all are conjugated.
    double[][] Table1(Frame f, Frame f0, bool turn, int c0, int c1) {
        double[][] net = { new double[128], new double[128], new double[128] };
        for (int j = 0; j < P.Count; j++) {
            int sg = 2 * Dot(P[j], f0.bg) > 0 ? 1 : -1; double y = 6 * sg * Dot(P[j], FG[f.f]), z = turn ? c1 - y : y - c0; int k = (int)Math.Round(z); if (Math.Abs(k - z) > 1e-3) throw new Exception("label");
            for (int q = 0; q < 3; q++) net[q][k + 64] += (turn ? -sg : sg) * N[j][q];
        }
        return net;
    }

    // Number of extra pairs of an index table (lower bound of the true number) and its content: highest weights by the Weyl formula.
    static readonly int[][] RHO = { new[] { 0, 0, 1 }, new[] { 2, -1, -1 }, new[] { -1, 2, -1 }, new[] { 3, 0, 1 }, new[] { 0, 3, 1 }, new[] { 2, 2, -1 } };
    public static int Pairs(string table, out string content, out bool help) {
        Dictionary<int, int> d = new Dictionary<int, int>(), m = new Dictionary<int, int>(); foreach (string x in table.Split(';')) { string[] t = x.Split(':'); d[int.Parse(t[0])] = int.Parse(t[1]); }
        foreach (int k in d.Keys) {
            int a = (k >> 16) - 8, b = ((k >> 12) & 15) - 8, t = ((k >> 8) & 15) - 8, y = (k & 255) - 128; if (a < 0 || b < 0 || t < 0) continue; int n = 0, z;
            foreach (int[] r in RHO) { if (a + r[0] > 7 || b + r[1] > 7 || b + r[1] < -8 || a + r[0] < -8) continue; if (d.TryGetValue(Pack(a + r[0], b + r[1], t, y), out z)) n += r[2] * z; if (d.TryGetValue(Pack(a + r[0], b + r[1], t + 2, y), out z)) n -= r[2] * z; }
            if (n < 0) throw new Exception("multiplicity"); if (n > 0) m[k] = n;
        }
        int p = 0; help = false; SortedDictionary<string, int> c = new SortedDictionary<string, int>(StringComparer.Ordinal);
        foreach (KeyValuePair<int, int> kv in m) {
            int k = kv.Key, a = (k >> 16) - 8, b = ((k >> 12) & 15) - 8, t = ((k >> 8) & 15) - 8, y = (k & 255) - 128, u = Pack(b, a, t, -y), z = 0; if (a == 0 && b == 0 && t == 0 && y == 0) continue;
            if (u != k && (!m.TryGetValue(u, out z) || u > k)) continue; int n = u == k ? kv.Value : Math.Min(kv.Value, z);
            int s = FAMK.Contains(k) ? k : u; bool sm = FAMK.Contains(s) && ((s >> 16) - 8) >= 0; string nm = ((s >> 16) - 8) + "," + (((s >> 12) & 15) - 8) + "," + (((s >> 8) & 15) - 8) + "," + ((s & 255) - 128);
            if (nm == "0,0,1,-3") n--; if (n == 0) continue; p += n; c[nm] = n; if (nm != "0,0,1,-3" && nm != "1,0,0,2" && nm != "1,0,0,-4" && nm != "0,0,0,6") help = true;
        }
        content = string.Join(" ", c.Select(x => x.Key + ":" + x.Value).ToArray()); return p;
    }
    // unbroken roots outside the Standard Model that carry its charges: types (l1, l2, 2T, 6Y) of the highest weights, both signs
    public string Extra(Frame f) {
        SortedDictionary<string, int> c = new SortedDictionary<string, int>(StringComparer.Ordinal);
        for (int i = 0; i < UR.Count; i++) {
            double a = 2 * Dot(UR[i], f.ag), b = 2 * Dot(UR[i], f.bg), t = 2 * Dot(UR[i], f.wg), y = 6 * Dot(UR[i], FG[f.f]) - 4 * a - 2 * b - 3 * t; int[] l = { (int)Math.Round(a), (int)Math.Round(b), (int)Math.Round(t), (int)Math.Round(y) };
            if (l.All(x => x == 0) || l[0] < 0 || l[1] < 0 || l[2] < 0) continue; bool own = l[3] == 0 && ((l[0] == 1 && l[1] == 1 && l[2] == 0) || (l[0] == 0 && l[1] == 0 && l[2] == 2)); if (own) continue; string k = string.Join(",", l.Select(x => x.ToString()).ToArray()); int z; c.TryGetValue(k, out z); c[k] = z + 1;
        }
        return string.Join(" ", c.Select(x => x.Key + ":" + x.Value).ToArray());
    }
}

static partial class Program {
    static int[][] aperm; static int[][][] amap; static int[][] lab; static bool canon = true; static long quarkOk, tuples, visits; static StreamWriter log;
    static readonly SortedDictionary<int, long> hist = new SortedDictionary<int, long>(); static long three, stopAt; static Stopwatch budget = Stopwatch.StartNew(); static Dictionary<ulong, byte> times = new Dictionary<ulong, byte>();

    static void Setup() {                            // block permutations: aperm[a][o] = image orbit, amap[a][o][k] = image class
        Model m = M; int no = m.orbits.Length; double[][] ap = m.D["autperm"]; aperm = ap.Select(r => r.Select(x => (int)x).ToArray()).ToArray(); amap = new int[aperm.Length][][]; int[][][] maps = new int[no][][];
        for (int o = 0; o < no; o++) { maps[o] = m.D["automap" + o].Select(r => r.Select(x => (int)x).ToArray()).ToArray(); m.D.Remove("automap" + o); }
        double[][] ai = m.D["autindex"]; for (int a = 0; a < aperm.Length; a++) amap[a] = Enumerable.Range(0, no).Select(o => maps[o][(int)ai[a][o]]).ToArray();
        tree = Tree(gkey.ToList(), 0);
        // labels: classes joined by every local symmetry and every map between orbits
        int[] start = new int[no + 1]; for (int o = 0; o < no; o++) start[o + 1] = start[o] + cls[o].Length; int[] up = Enumerable.Range(0, start[no]).ToArray();
        Func<int, int> root = null; root = x => { while (up[x] != x) x = up[x] = up[up[x]]; return x; }; Action<int, int> join = (x, y) => { x = root(x); y = root(y); if (x < y) up[y] = x; else up[x] = y; };
        for (int o = 0; o < no; o++) { for (int e = 0; e < 36; e++) if ((e & 2) == 0 && perms[o][e] != null) for (int k = 0; k < cls[o].Length; k++) join(start[o] + k, start[o] + perms[o][e][k]); for (int a = 0; a < aperm.Length; a++) for (int k = 0; k < cls[o].Length; k++) join(start[o] + k, start[aperm[a][o]] + amap[a][o][k]); }
        lab = Enumerable.Range(0, no).Select(o => Enumerable.Range(0, cls[o].Length).Select(k => root(start[o] + k)).ToArray()).ToArray();
    }
    static int[] flagsLeft;                          // flags the orbits from position i on can still give, whatever their states
    // As Prepare, but only the tables that stay small; without a table only the flags are used to cut the search.
    static void Prepare2() {
        int no = order.Length; rest = new Dictionary<long, int>[no + 1]; rest[no] = new Dictionary<long, int> { { 0, 1 } }; flagsLeft = new int[no + 1]; flagsLeft[no] = 1;
        for (int i = no - 1; i > 0; i--) {
            for (int f = 0; f < 12; f++) if ((flagsLeft[i + 1] >> f & 1) != 0) foreach (int g in cls[order[i]].Select(c => c.flag).Distinct()) flagsLeft[i] |= 1 << Join(g, f);
            HashSet<long> own = new HashSet<long>(cls[order[i]].Select(c => c.state * 12 + c.flag)); if (rest[i + 1] == null || (double)own.Count * rest[i + 1].Count > 3e7) continue; Dictionary<long, int> d = new Dictionary<long, int>();
            foreach (long x in own) { foreach (KeyValuePair<long, int> y in rest[i + 1]) { long k = Add(x / 12, y.Key, 1); int mask, m = 0; for (int f = 0; f < 12; f++) if ((y.Value >> f & 1) != 0) m |= 1 << Join((int)(x % 12), f); d.TryGetValue(k, out mask); d[k] = mask | m; } if (d.Count > 1000000) { d = null; break; } }
            rest[i] = d; Console.WriteLine("table " + i + " " + (d == null ? "left out" : d.Count.ToString()));
        }
        GC.Collect();
    }
    static bool ReachFlags(int i, int fl) { for (int f = 0; f < 12; f++) if ((flagsLeft[i] >> f & 1) != 0 && Ok(Join(fl, f))) return true; return false; }
    static int[] imageBuf = new int[12];
    class Node { public int[] g; public Node[] kids; }    // elements of the old residual group, by their action on order[0], order[1], ...
    static Node tree;
    static Node Tree(List<int[]> els, int i) {
        if (i == order.Length) return null; Node n = new Node(); var by = els.GroupBy(g => g[order[i]]).ToArray(); n.g = by.Select(x => x.Key).ToArray(); n.kids = by.Select(x => Tree(x.ToList(), i + 1)).ToArray(); return n;
    }
    static bool Smaller(Node n, int i) {            // is some image of imageBuf smaller than the picked tuple?
        if (n == null) return false; int o = order[i], im = imageBuf[o], p = pick[o];
        for (int k = 0; k < n.g.Length; k++) { int x = perms[o][n.g[k]][im]; if (x < p) return true; if (x == p && Smaller(n.kids[k], i + 1)) return true; }
        return false;
    }
    static bool Least() {                            // is the picked tuple the representative of its orbit under the whole group? order: labels, then the order of Rec
        int no = order.Length;
        for (int a = 0; a < aperm.Length; a++) {
            for (int o = 0; o < no; o++) imageBuf[aperm[a][o]] = amap[a][o][pick[o]]; int cmp = 0;
            for (int o = 0; o < no && cmp == 0; o++) cmp = lab[o][imageBuf[o]].CompareTo(lab[o][pick[o]]);
            if (cmp > 0) continue; if (cmp < 0) return false;
            if (Smaller(tree, 0)) return false;
        }
        return true;
    }
    static void Wide2(string[] a) {
        GC.Collect(); GC.WaitForPendingFinalizers(); GC.Collect(); Console.WriteLine("after reading " + Process.GetCurrentProcess().WorkingSet64 / 1048576 + " MB, managed " + GC.GetTotalMemory(true) / 1048576);
        if (a[0] == "full") { stopAt = long.Parse(a[3]); if (a.Length > 4) rng = new Random(int.Parse(a[4])); if (a.Length > 5) frac = double.Parse(a[5]); }
        else if (a[0] != "orbits") rng = new Random(int.Parse(a[3]));
        if (a[0] == "full" || a[0] == "rand") log = new StreamWriter(a[2]);
        Visitor = a[0] == "orbits" ? (Action)delegate { classes--; if ((++tuples & 0xfffff) == 0) Memory(); if (Least()) classes++; if (a[3] == "brute") keysAll.Add(Canon()); } : a[0] == "same" ? (Action)Same : Visit2;
        if (a[0] == "same") sameOut = new StreamWriter(a[2]);
        if (a[0] == "full" || a[0] == "orbits") { try { Prepare2(); rest2Check(); Rec(0, goal, 0, gkey); } catch (OperationCanceledException) { Console.WriteLine("stopped"); } } else { canon = false; Draw(long.Parse(a[4])); }
        if (a[0] == "orbits") Console.WriteLine("tuples of the old group " + tuples + " classes by the test " + classes + " by brute force " + keysAll.Count);
        Report2("END"); if (log != null) log.Close(); if (sameOut != null) { sameOut.Close(); for (int i = 0; i < aperm.Length; i++) Console.WriteLine("element " + i + " (" + string.Join(" ", aperm[i].Select(x => x.ToString()).ToArray()) + ") same " + elem[i, 0] + " different " + elem[i, 1]); Console.WriteLine("models " + sameN + " frames that pass the filter " + sameGood + " three-family frames " + sameThree + " bad " + sameBad); }
    }
    static void rest2Check() { Console.WriteLine("automorphisms " + aperm.Length + " " + Process.GetCurrentProcess().WorkingSet64 / 1048576 + " MB"); }
    static HashSet<string> keysAll = new HashSet<string>();
    static string Canon() {                          // least image under every element, by brute force
        int no = order.Length; string best = null; int[] im = new int[no], z = new int[no];
        for (int a = 0; a < aperm.Length; a++) { for (int o = 0; o < no; o++) im[aperm[a][o]] = amap[a][o][pick[o]]; foreach (int[] g in gkey) { for (int o = 0; o < no; o++) z[o] = perms[o][g[o]][im[o]]; string s = string.Join(",", z.Select(x => x.ToString("D5")).ToArray()); if (best == null || string.CompareOrdinal(s, best) < 0) best = s; } }
        return best;
    }
    static Action Visitor; static long[] clock = new long[8]; static long lastT; static void T(int i) { long n = Stopwatch.GetTimestamp(); clock[i] += n - lastT; lastT = n; }
    static long skip = long.Parse(Environment.GetEnvironmentVariable("W2SKIP") ?? "0"); static long cap = long.Parse(Environment.GetEnvironmentVariable("W2CAP") ?? "190");    // MB
    static void Memory() {
        long mb = Process.GetCurrentProcess().WorkingSet64 / 1048576;
        if (mb > cap - 20) { M.Forget(); foreach (Dictionary<int, Part> d in parts) d.Clear(); GC.Collect(); GC.WaitForPendingFinalizers(); GC.Collect(); mb = Process.GetCurrentProcess().WorkingSet64 / 1048576; }
        if (mb > cap) throw new Exception("memory " + mb + " MB");
    }
    static void Report2(string tag) {
        Console.WriteLine(tag + " classes " + classes + " visited " + visits + " with F " + withF + " quark filter " + quarkOk + " trivial " + trivialN + " | three families: models " + three + " | kept: contents " + times.Count + " once " + times.Count(x => x.Value == 1) + " | models by P " + string.Join(" ", hist.Select(k => k.Key + ":" + k.Value).ToArray()) + " | GS " + worst.ToString("e1") + " | " + budget.ElapsedMilliseconds / 1000 + " s " + Process.GetCurrentProcess().WorkingSet64 / 1048576 + " MB");
        Console.WriteLine("ms: rest, roots, frames, parts, quarks, net " + string.Join(" ", clock.Take(6).Select(x => (x * 1000 / Stopwatch.Frequency).ToString()).ToArray()) + " solved " + M.solved);
        Console.Out.Flush(); if (log != null) log.Flush();
    }
    static void Shifts(out double[] h, out double[] s) { h = new double[22]; s = new double[22]; for (int o = 0; o < order.Length; o++) { short[] r = cls[o][pick[o]].raw; for (int j = 0; j < 22; j++) { h[j] += r[j] / 432.0; s[j] += r[22 + j] / 432.0; } } }
    static void Visit2() {
        // called once for each representative under the old group; `classes` was already increased
        if (canon && (++tuples & 0xffff) == 0 && stopAt > 0 && budget.ElapsedMilliseconds / 1000 > stopAt) throw new OperationCanceledException();
        if (canon && !Least()) { classes--; return; }
        if (rng != null && canon && rng.NextDouble() >= frac) return; if (canon && classes <= skip) return;
        visits++; if ((visits & 1023) == 0) Memory(); if (visits % 100000 == 0) Report2("...");
        if (stopAt > 0 && budget.ElapsedMilliseconds / 1000 > stopAt) throw new OperationCanceledException();
        T(0); double[] h, s; Shifts(out h, out s); M.hh = h; M.ss = s; M.Unbroken(); T(1); List<Model.Frame> fr = M.Frames(); T(2); if (fr.Count == 0) return; withF++;
        Part[] p = new Part[order.Length]; for (int o = 0; o < p.Length; o++) p[o] = Get(o); T(3);
        bool[] ok = M.Quarks(p, fr); T(4); if (!ok.Contains(true)) return; quarkOk++;
        M.Net(p); T(5); if (M.trivial) { trivialN++; return; }
        M.MergeI(); double[][] tr = M.Trace(); string grp = null;
        for (int q = 0; q < 3; q++) {
            HashSet<string> own = null; bool counted = false;
            for (int i = 0; i < fr.Count; i++) {
                Model.Frame f = fr[i]; if (!ok[3 * i + q] || Math.Abs(Model.Dot(tr[q], M.FG[f.f])) > 1e-4) continue; if (f.lab == null) f.lab = M.Labels(f, M.Q); if (M.Families(f, q) != 3) continue;
                if (own == null) { own = new HashSet<string>(); double g = M.Defect(q); worst = Math.Max(worst, g); if (g > 1e-6) throw new Exception("Green-Schwarz"); }
                string tb = M.Table(f, q); if (!own.Add(tb)) continue; string content, extra = M.Extra(f); bool help; int np = Model.Pairs(tb, out content, out help); long z; if (!counted) { counted = true; three++; hist.TryGetValue(np, out z); hist[np] = z + 1; }
                if (np > 25 && !(np <= 28 && extra != "")) continue; if (!help && extra == "" && np > 18) continue; grp = grp ?? M.Group(); string key = Digest(grp + "|" + tb + "|" + M.Norms(f, q)); if (!own.Add(key)) continue; ulong id = Convert.ToUInt64(key.Substring(0, 16), 16); byte n; times.TryGetValue(id, out n); if (n < 255) times[id] = (byte)(n + 1); if (n > 0) continue;
                log.WriteLine("{\"key\": \"" + key.Substring(0, 12) + "\", \"P\": " + np + ", \"content\": \"" + content + "\", \"extra\": \"" + extra + "\", \"kappa\": " + q + ", \"group\": \"" + grp + "\", \"h\": " + Str(h) + ", \"s\": " + Str(s) + ", \"frame\": [" + Str(f.a) + ", " + Str(f.b) + ", " + Str(f.w) + ", " + Str(M.F[f.f]) + "], \"class\": [" + string.Join(",", pick.Select(x => x.ToString()).ToArray()) + "], \"left\": \"" + tb + "\"}");
            }
        }
    }

    // ------------------------------------------------------------------ controls
    static StreamWriter sameOut; static long sameGood, sameN, sameThree, sameImages, sameBad; static int[,] elem = new int[200, 2];
    static string Sig(Part[] p, bool[] want) {      // for the three torsions together: number of pairs and complete families of every frame, group, norms
        M.Net(p); M.MergeI(); List<Model.Frame> fr = M.Frames(); double[][] tr = M.Trace(); List<string> o = new List<string>();
        for (int q = 0; q < 3; q++) { double[] g = M.Low(tr[q]); SortedDictionary<string, double> d = new SortedDictionary<string, double>(StringComparer.Ordinal); for (int i = 0; i < M.Q.Count; i++) { string k = Math.Round(1296 * Model.Dot(M.Q[i], M.Low(M.Q[i]))) + "," + Math.Round(Math.Abs(Model.Dot(M.Q[i], g)) * 36); double z; d.TryGetValue(k, out z); d[k] = z + Math.Abs(M.QN[i][q]); } o.Add(string.Join(";", d.Select(x => x.Key + ":" + Math.Round(x.Value)).ToArray())); }
        for (int i = 0; i < fr.Count; i++) { fr[i].lab = M.Labels(fr[i], M.Q); for (int q = 0; q < 3; q++) if (M.Families(fr[i], q) == 3) { sameThree++; if (want != null && !want[3 * i + q]) { sameBad++; Console.WriteLine("LOST by the quark filter"); } } }
        o.Sort(StringComparer.Ordinal); return M.Group() + "|" + string.Join("/", o.ToArray());
    }
    static void Same() {
        double[] h, s; Shifts(out h, out s); M.hh = h; M.ss = s; M.Unbroken(); List<Model.Frame> fr = M.Frames(); if (fr.Count == 0) return; Part[] p = new Part[order.Length]; for (int o = 0; o < p.Length; o++) p[o] = Get(o); sameN++; if (sameN % 50 == 0) Memory();
        bool one = fr.Any(f => M.OrbitOf(f.a) == M.OrbitOf(f.w)); bool[] ok = one ? null : M.Quarks(p, fr); M.Net(p); M.MergeI();        // net doublets from the full index, frame by frame
        if (!one) for (int i = 0; i < fr.Count; i++) {
            int[][] l = M.Labels(fr[i], M.Q);
            for (int q = 0; q < 3; q++) {
                Dictionary<int, double> d = new Dictionary<int, double>(); for (int j = 0; j < l.Length; j++) { int sg = l[j][0] == 0 && l[j][1] == 1 && (l[j][2] == 1 || l[j][2] == 0) ? 1 : l[j][0] == 0 && l[j][1] == -1 && (l[j][2] == -1 || l[j][2] == 0) ? -1 : 0; if (sg == 0) continue; int k = 1000 * sg * l[j][2] + sg * l[j][3]; double z; d.TryGetValue(k, out z); d[k] = z + sg * M.QN[j][q]; }
                double y1, y2, y3; d.TryGetValue(1001, out y1); d.TryGetValue(4, out y2); d.TryGetValue(-2, out y3); bool good = Math.Abs(Math.Abs(y1) - 3) < 1e-4 && Math.Abs(y1 + y2) < 1e-4 && Math.Abs(y1 + y3) < 1e-4 && d.All(x => x.Key == 1001 || x.Key == 4 || x.Key == -2 || Math.Abs(x.Value) < 1e-4);
                if (good != ok[3 * i + q]) { sameBad++; Console.WriteLine("DIFFERENT net number"); } if (good) sameGood++;
            }
        }
        string a0 = Sig(p, ok); int[] keep = (int[])pick.Clone(); int a = rng.Next(aperm.Length); for (int o = 0; o < p.Length; o++) pick[aperm[a][o]] = amap[a][o][keep[o]];
        Shifts(out h, out s); M.hh = h; M.ss = s; M.Unbroken(); for (int o = 0; o < p.Length; o++) p[o] = Get(o); string a1 = Sig(p, null); sameImages++; elem[a, a0 == a1 ? 0 : 1]++; if (a0 != a1) { sameBad++; sameOut.WriteLine(a + "\n" + a0 + "\n" + a1); }
        Array.Copy(keep, pick, keep.Length); if (sameN % 200 == 0) Console.WriteLine("models " + sameN + " three-family frames " + sameThree + " images " + sameImages + " bad " + sameBad);
    }
}
