// Complete search over subsets of at most 62 vevs (task z4r-e16b, called by z4r_e16b_all.py). stdin/stdout, one problem per block:
//   n limit maxout | nx, then per equation: count and masks of its supports | hitting masks | implications (mask A, mask B)
// A subset passes if every hitting mask meets it, every implication "all of A on => some of B on" holds, and
// (equations with a support inside) - (vevs on) <= limit. Prints up to maxout passing subsets (all best ones first found) and "end nodes".
// Build: csc /o+ /platform:x64 /out:OUT.exe FILE
using System;
using System.Collections.Generic;
using System.Linq;

class P {
    static int n, limit, maxout, nx, outn; static long nodes;
    static ulong[][] sm; static int[][] sx; static ulong[][] hit; static ulong[][] im; static ulong[][] iv;
    static long[] Read() { return Console.ReadLine().Split(new[] {' '}, StringSplitOptions.RemoveEmptyEntries).Select(long.Parse).ToArray(); }
    static int Top(ulong m) { int k = -1; while (m != 0) { m >>= 1; k++; } return k; }
    static int Pop(ulong x) { int c = 0; while (x != 0) { x &= x - 1; c++; } return c; }

    static void Go(int d, ulong on, int off, ulong act, int na) {
        if (outn >= maxout) return;
        nodes++;
        if (na - (n - off) > limit) return;
        if (d == n) { Console.WriteLine(on); outn++; return; }
        for (int b = 1; b >= 0; b--) {
            ulong o = b == 1 ? on | (1UL << d) : on; ulong a = act; int k = na; bool ok = true;
            if (b == 1) {
                ulong[] s = sm[d]; int[] x = sx[d];
                for (int i = 0; i < s.Length; i++) if ((s[i] & ~o) == 0 && (a >> x[i] & 1) == 0) { a |= 1UL << x[i]; k++; }
            } else { ulong[] h = hit[d]; for (int i = 0; i < h.Length && ok; i++) if ((h[i] & o) == 0) ok = false; }
            if (ok) { ulong[] h = im[d]; ulong[] v = iv[d]; for (int i = 0; i < h.Length && ok; i++) if ((v[i] & ~o) == 0 && (h[i] & o) == 0) ok = false; }
            if (ok) Go(d + 1, o, off + 1 - b, a, k);
        }
    }

    static void Main() {
        string line;
        while ((line = Console.ReadLine()) != null) {
            long[] a = line.Split(' ').Select(long.Parse).ToArray(); n = (int)a[0]; limit = (int)a[1]; maxout = (int)a[2]; nx = (int)a[3];
            List<ulong>[] m = new List<ulong>[n], h = new List<ulong>[n], q = new List<ulong>[n]; List<ulong>[] v = new List<ulong>[n]; List<int>[] x = new List<int>[n];
            for (int i = 0; i < n; i++) { m[i] = new List<ulong>(); h[i] = new List<ulong>(); q[i] = new List<ulong>(); x[i] = new List<int>(); v[i] = new List<ulong>(); }
            for (int j = 0; j < nx; j++) foreach (long z in Read()) if (z != 0) { int t = Top((ulong)z); m[t].Add((ulong)z); x[t].Add(j); }
            foreach (long z in Read()) if (z != 0) h[Top((ulong)z)].Add((ulong)z);
            long[] w = Read();
            for (int i = 1; i + 1 < w.Length; i += 2) { int t = Math.Max(Top((ulong)w[i]), Top((ulong)w[i + 1])); q[t].Add((ulong)w[i + 1]); v[t].Add((ulong)w[i]); }
            sm = m.Select(z => z.ToArray()).ToArray(); sx = x.Select(z => z.ToArray()).ToArray(); hit = h.Select(z => z.ToArray()).ToArray();
            im = q.Select(z => z.ToArray()).ToArray(); iv = v.Select(z => z.ToArray()).ToArray();
            outn = 0; nodes = 0; Go(0, 0, 0, 0, 0);
            Console.WriteLine("end " + nodes); Console.Out.Flush();
        }
    }
}
