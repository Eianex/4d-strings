# ruff: noqa: E501
r"""Audit of the coefficients of W (task degree6-audit): is every calculated amplitude invariant under the hidden gauge group, and independent of the order and pictures of its operators?

Ward identity of a root generator E (matrix r[j, i], from the lattice and its cocycles, no amplitude used): for every list t of k fields   sum over places p, sum_j r[j, t_p] D(t with t_p -> j) = 0,
D = d^k W. The exchange of massless fields is itself invariant, so it cannot cause a violation at any degree.

low FIELDS.pkl NAME OUT.jsonl [STEP]          degree 3: every cubic, every choice of pictures, all identities; the generators close; degree 4: every STEP-th quartic with at most two twist fields in several orders
stored                                        degrees 3 and 4: identities of the stored files that keep their generators, and the least violation when one sign is changed
high FIELDS.pkl LABELS.pkl ROWS.json NAME OUT.json SAMPLES [DEGREES] [SECONDS]       degree 5 to 7: every stored value of a file of m4_exact_coefficients again, with its partners in the identities
fields FIELDS.pkl NAME OUT.json SAMPLES MOST FILE[:KEY] ...     the same for the older files (field numbers, mu)
"""

import itertools
import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"


def load(path):
    """(amplitude without oscillator states, data with its numbers, Ward generators)"""
    import pickle

    import higher_couplings_amplitude as h
    import higher_couplings_run as hr

    d = pickle.load(open(path, "rb"))
    g = np.array(d["gram"]) / 432**2
    osc = {i for i, f in enumerate(d["f"]) if f[0][0] % 2 and 0.75 - float(np.array(f[1]) @ g @ np.array(f[1])) / 2 > 0.4} | {i for i, x in enumerate(d.get("lev", ())) if x and not d["f"][i][0][0] % 2}
    keep = [i for i in range(len(d["f"])) if i not in osc]
    new = {i: k for k, i in enumerate(keep)}
    d = {**d, "f": [d["f"][i] for i in keep], "terms": {n: [tuple(new[i] for i in t) for t in v if not osc & set(t)] for n, v in d["terms"].items()}, "new": new, "left out": len(osc)}
    amp = h.Amplitude(d)
    return amp, d, hr.Ward(amp, d["vec"]).gen


class Identities:
    def __init__(self, gens, cut=None):
        self.gens, self.cut = gens, cut or [set()] * len(gens)          # CUT: fields that the generator takes to a state left out: their identities are incomplete
        self.down = [defaultdict(list) for _ in gens]              # i -> [(j, r[j, i])]
        self.up = [defaultdict(list) for _ in gens]
        for d, u, r in zip(self.down, self.up, gens, strict=True):
            for (j, i), z in r.items():
                d[i].append((j, z))
                u[j].append((i, z))

    def of(self, m):
        """Every identity that contains the monomial M: {(generator, list t): {monomial: weight}}."""
        out = {}
        for g, u in enumerate(self.up):
            for j in set(m):
                for i, _ in u[j]:
                    t = list(m)
                    t.remove(j)
                    t = tuple(sorted((*t, i)))
                    if not self.cut[g] & set(t):
                        out[g, t] = self.one(g, t)
        return out

    def one(self, g, t):
        row = defaultdict(complex)
        for p, i in enumerate(t):
            for j, z in self.down[g][i]:
                row[tuple(sorted((*t[:p], *t[p + 1 :], j)))] += z
        return {m: z for m, z in row.items() if abs(z) > 1e-12}

    def worst(self, coef):
        """(largest |sum|, identities, those with two or more non-zero terms) for a complete table of coefficients."""
        w, n, k = 0.0, 0, 0
        seen = set()
        for m in coef:
            for key, row in self.of(m).items():
                if key in seen:
                    continue
                seen.add(key)
                v = [z * coef.get(q, 0) for q, z in row.items()]
                w, n, k = max(w, abs(sum(v))), n + 1, k + (sum(abs(x) > 1e-6 for x in v) > 1)
        return float(w), n, k


def algebra(amp, gens):
    """(largest error of [E, E^T*] = charge under the root, [fields where it fails for every generator]): the matrices are those of the group (Clebsch-Gordan factors), checked without any amplitude.
    It must fail only next to a state with an oscillator, which has no place in the matrices."""
    al, n, worst, cut = amp.al, len(amp.al.fields), 0.0, []
    q = np.array([al.e(al.vec(i))[:22] for i in range(n)])
    g = al.met[:22, :22] / 432**2
    for r in gens:
        e = np.zeros((n, n), complex)
        for (j, i), z in r.items():
            e[j, i] = z
        c = e @ e.conj().T - e.conj().T @ e
        (j, i) = next(iter(r))
        a = q[j] - q[i]
        h = q @ g @ a
        s = abs(c[j, j]) / max(abs(h[j]), 1e-9) if abs(h[j]) > 1e-9 else abs(c[i, i]) / abs(h[i])
        x = np.abs(c - np.diag(h * s)).max(1) / s
        cut.append(set(np.flatnonzero(x > 1e-6).tolist()))
        worst = max(worst, x[x < 1e-6].max())
    return float(worst), cut


def low(path, name, out, step=6):
    import mpmath as mp

    mp.mp.dps = 30
    t0 = time.time()
    amp, d, gens = load(path)
    al, (err, cut) = amp.al, algebra(amp, gens)
    w = Identities(gens, cut)
    c3, spread, picks = {}, 0.0, 0
    for t in d["terms"][3]:
        v = [complex(amp.cubic(o)) for o in sorted(set(itertools.permutations(t)))]
        c3[t], picks = v[0], picks + len(v)
        spread = max(spread, max(abs(x - v[0]) for x in v))
    bad, n3, k3 = w.worst(c3)
    s, sp4, num, rng = mp.mpf("1e-10"), 0.0, 0, np.random.default_rng(1)
    for q in d["terms"][4][:: int(step)]:
        tw, ev = [i for i in q if al.tw[i]], [i for i in q if not al.tw[i]]
        if len(tw) > 2:
            continue
        o = [(*a, *b) for a in itertools.permutations(tw) for b in itertools.permutations(ev)] if tw else sorted(set(itertools.permutations(q)))
        o = [o[k] for k in rng.permutation(len(o))[:6]]
        v = [complex(amp.quartic(x, s, -3 * s)[0]) / 2 / np.pi for x in o]
        sp4, num = max(sp4, max(abs(x - v[0]) for x in v)), num + 1
    r = {"content": name, "oscillator states left out": d["left out"], "generators": len(gens), "generators against the algebra": err, "fields next to an oscillator state (generator, field)": sum(map(len, cut)), "cubics": len(c3), "cubics, different when the pictures change": spread, "cubic amplitudes calculated": picks,
         "cubics, largest violation": bad, "cubic identities": n3, "with two or more terms": k3, "quartics in the sample": num, "quartics, different when order and pictures change": sp4, "seconds": round(time.time() - t0)}
    print(r, flush=True)
    with open(out, "a") as f:
        f.write(json.dumps(r) + "\n")


FILES = {"M3": ("b565_top_rule_quartic.json", "B565D9970A05"), "M4": ("c14c_chosen_quartic.json", "C14C91A0588D"), "M1": ("chosen_551d_quartic.json", "551D40AD725A"), "M2": ("m2_exact_quartic.json", "0D0A9B9832EE"),
         "M15": ("relations4_3D9BBDB6B447_quartic.json", "3D9BBDB6B447")}
OSCILLATOR = {"M3": (32, 44, 51, 255)}                                       # numbers of the states with an oscillator (b565_descent_zeros.amplitude)


def stored(write=True):
    out = []
    for name, f in FILES.items():
        d = json.loads((DATA / f[0]).read_text())
        ch = [np.array(x["charge"]) for x in json.loads((DATA / f"a2cubed_{f[1]}_fields.json").read_text())["fields"]]
        to = {tuple(ch[o]) for o in OSCILLATOR.get(name, ())}
        gens = [{(j, i): complex(x, y) for j, i, x, y in m} for _, m in d["generators"]]
        root = [np.array(r) for r, _ in d["generators"]]
        w = Identities(gens, [{i for i, q in enumerate(ch) if tuple(q + r) in to or tuple(q - r) in to} for r in root])
        r = {"content": name, "file": f[0]}
        for key, k in (("C3", 3), ("lambda", 4)):
            c = {tuple(sorted(t)): z for t, z in d[key]}
            no = {tuple(sorted(t[0] if isinstance(t[0], list) else t)) for t in [*d["unknown"], *d["C3 oscillator"]]}
            seen, bad, n, m2, left, single = set(), 0.0, 0, 0, 0, {}
            for m in c:
                for key2, row in w.of(m).items():
                    if key2 in seen:
                        continue
                    seen.add(key2)
                    if no & set(row):
                        left += 1
                        continue
                    v = [z * c.get(q, 0) for q, z in row.items()]
                    bad, n = max(bad, abs(sum(v))), n + 1
                    big = [q for q, x in zip(row, v, strict=True) if abs(x) > 1e-6]
                    m2 += len(big) > 1
                    for q in big:
                        single[q] = max(single.get(q, 0), 2 * abs(row[q] * c[q]))
            r |= {f"degree {k}: terms": len(c), f"degree {k}: largest violation": bad, f"degree {k}: identities": n, f"degree {k}: with two or more terms": m2, f"degree {k}: identities with an unknown term": left,
                  f"degree {k}: non-zero terms in some identity": f"{len(single)} of {sum(abs(z) > 1e-6 for z in c.values())}", f"degree {k}: least violation after one sign change": min(single.values(), default=None)}
        out.append(r)
        print(json.dumps(r) if write else r["content"], flush=True)
    if write:
        (DATA / "degree6_audit_stored.json").write_text(json.dumps(out, indent=0) + "\n")
    return out


class Values:
    """Coefficients of degree 5 to 7 over Lambda^(k-3) in the numbers of the amplitude: exact (degree 5), closed with the guarded recognition (degree 6), Monte Carlo; one integral per class of proportional
    symmetrised integrands."""

    def __init__(self, amp, samples, file):
        self.amp, self.samples, self.file, self.vol = amp, int(float(samples)), Path(file), {}
        self.memo, self.group = {}, []
        if self.file.exists():
            for m, v in json.loads(self.file.read_text()):
                self.memo[tuple(m)] = v

    def save(self):
        self.file.write_text(json.dumps([[list(map(int, m)), v] for m, v in self.memo.items()]))

    def orders(self, m, most=4, seed=0):
        tw, ev = [i for i in m if self.amp.al.tw[i]], [i for i in m if not self.amp.al.tw[i]]
        o = [(*a, *b) for a in itertools.permutations(tw) for b in itertools.permutations(ev)] if tw else list(itertools.permutations(m))
        o = sorted(set(o))
        return [o[k] for k in np.random.default_rng(seed).permutation(len(o))[:most]]

    def __call__(self, m):
        """{"exact": [value, spread over orders, orders], "closed": [...], "mc": [value, error, margin]}; {"zero": why}; {} if nothing works."""
        m = tuple(sorted(int(x) for x in m))
        if m not in self.memo:
            self.memo[m] = self.find(m)
        return self.memo[m]

    def find(self, m):
        import coefficient_rule as cr
        import coefficient_rule_value as cv
        import coefficient_rule_zero as cz
        import higher_couplings_mc as mc
        import m12_higher as mh
        import m12_higher_zero as hz

        k, tw = len(m), sum(self.amp.al.tw[i] for i in m)
        if tw > 2:
            return {}
        os = self.orders(m)
        acc = [mh.pieces(self.amp, o) for o in os]
        if not all(acc):
            return {"zero": "an order without any piece"}
        fp = hz.fingerprint(acc[0], k - 3, tw > 0)
        if (np.abs(fp[:, 0]) <= 1e-11 * np.abs(fp[:, 1])).all():
            return {"zero": "vanishes when symmetrised"}
        for g, val in self.group:
            if len(g) and val[0] == k:
                x = fp[:, 0] / g
                if np.abs(x / x[0] - 1).max() < 1e-8:
                    return {a: [b[0] * float(x[0].real), abs(b[1] * x[0]), *b[2:]] for a, b in val[1].items()}
        out = {}
        if k == 5:
            v = []
            for o in os:
                try:
                    v.append(cr.five(cr.plane(self.amp, o)[0])[0].real / float(cr.lam()) ** 2)
                except (AssertionError, ValueError, ZeroDivisionError):
                    pass
            if v:
                out["exact"] = [v[0], max(abs(x - v[0]) for x in v), len(v)]
        if k == 6:
            v = []
            for o in os:
                try:
                    f, n = cz.forms(self.amp, o)
                    r = cv.solve(f, n, self.vol)
                except (AssertionError, ValueError, ZeroDivisionError):
                    continue
                if not isinstance(r, str) and isinstance(r[0], float):
                    v.append(r[0])
            if v:
                out["closed"] = [v[0], max(abs(x - v[0]) for x in v), len(v)]
        if k > 5 or not out:
            c = []
            for o in mh.orders(self.amp, m, 24):
                x = mh.pieces(self.amp, o)
                c.append((-round(min(mc.margin(x, k - 3, tw > 0), 0.4), 2), len(x), len(c), o))
            c = [x for x in sorted(c)[:3] if x[0] < -0.05]
            if c:
                t = [(lambda r: r[1] * r[2] ** 0.5)(mh.montecarlo(self.amp, x[3], 40000, 5)) for x in c]
                x = c[int(np.argmin(t))]
                v, e, _ = mh.montecarlo(self.amp, x[3], self.samples, 11)
                out["mc"] = [v, e, -x[0]]
        self.group.append((fp[:, 0], (k, out)))
        return out


def best(v):
    if "zero" in v:
        return 0.0, 0.0
    for a in ("exact", "closed", "mc"):
        if a in v:
            return v[a][0], v[a][1]
    return None


def numbers(amp, d, labels):
    """name of a component -> its number in the amplitude"""
    import m1_m4_vacuum as mv

    c, at = mv.Model(labels).c, defaultdict(list)
    for i, f in enumerate(d["f"]):
        at[tuple(map(int, f[1]))].append(i)
    return {c.name[j]: at[tuple(c.q[j].tolist())][0] for j in range(len(c.name)) if len(at[tuple(c.q[j].tolist())]) == 1}


def high(path, labels, rows, name, out, samples=400000, degrees="5,6,7", seconds=1e9):
    t0 = time.time()
    amp, d, gens = load(path)
    w = Identities(gens, algebra(amp, gens)[1])
    no, val = numbers(amp, d, labels), Values(amp, samples, str(out) + ".values")
    deg = set(map(int, degrees.split(",")))
    seen, res, table = set(), [], []
    for r in json.loads(Path(rows).read_text())["rows"]:
        if r["degree"] not in deg or r["twist fields"] > 2 or time.time() - t0 > float(seconds):
            continue
        try:
            m = tuple(sorted(no[x] for x in (r["F of"], *r["vevs"])))
        except KeyError:
            table.append({"names": [r["F of"], *r["vevs"]], "skipped": "two fields of equal charge"})
            continue
        v, old = val(m), r["r"] if r["r"] is not None else r.get("r not used")
        q = {"names": [r["F of"], *r["vevs"]], "degree": r["degree"], "twist": r["twist fields"], "stored": old, "stored error": r["error"], "how": r["how"][:8], "now": v}
        b = best(v)
        if old is not None and b:
            q["difference"], q["its error"] = abs(b[0]) - abs(old), float(np.hypot(b[1], r["error"] or 0))
        n = 0
        for key, row in w.of(m).items():
            if len(row) < 2:
                continue
            n += 1
            if key in seen:
                continue
            seen.add(key)
            x = [(z, best(val(t))) for t, z in row.items()]
            if any(y is None for _, y in x):
                res.append({"degree": r["degree"], "terms": len(x), "sum": None})
                continue
            s = abs(sum(z * y[0] for z, y in x))
            res.append({"degree": r["degree"], "terms": len(x), "sum": float(s), "error": float(np.sqrt(sum(abs(z * y[1]) ** 2 for z, y in x))), "largest term": float(max(abs(z * y[0]) for z, y in x)), "monomials": [list(map(int, t)) for t in row]})
        q["identities"] = n
        table.append(q)
        val.save()
        print(r["degree"], r["twist fields"], *q["names"], "stored", old and round(old, 5), "now", {a: (np.round(b, 6).tolist() if a != "zero" else b) for a, b in v.items()}, "identities", n, f"{time.time() - t0:.0f} s", flush=True)
        Path(out).write_text(json.dumps({"content": name, "samples": val.samples, "rows": table, "identities": res}, indent=0) + "\n")
    for k in sorted(deg):
        x = [r for r in res if r["degree"] == k]
        y = [r for r in x if r["sum"] is not None]
        ex = [r for r in y if r["error"] < 1e-6]
        mo = [r for r in y if r["error"] >= 1e-6]
        print("degree", k, "identities", len(x), "complete", len(y), "| exact", len(ex), "largest", max((r["sum"] for r in ex), default=None), "| with integrals", len(mo), "largest in errors", max((r["sum"] / r["error"] for r in mo), default=None), flush=True)


def fields(path, name, out, samples, most, *files):
    """The older files, with field numbers and mu = d^k W: FILE[:KEY]. Every stored value (at most MOST per file, evenly spaced) against a new calculation, sign included, and in its identities (partners: stored value if there is one, else
    calculated now)."""
    t0 = time.time()
    amp, d, gens = load(path)
    lam = 2.235260532105804
    no = {int(n): d["new"][i] for i, n in enumerate(d.get("number", range(len(d["new"]) + d["left out"]))) if i in d["new"]}
    w, val, res = Identities(gens, algebra(amp, gens)[1]), Values(amp, samples, str(out) + ".values"), {}
    for file in files:
        f, key = (file.split(":") + ["rows"])[:2]
        st, rows = {}, json.loads((DATA / f).read_text())[key.replace("_", " ")]
        for r in rows:
            q, v, e = (r["fields"], r.get("mu"), r.get("error", r.get("spread")) or 0) if isinstance(r, dict) else (r[0], r[1], r[2] if len(r) > 2 else 1e-7)
            if v is not None and all(i in no for i in q) and (e or 0) < 100:
                st[tuple(sorted(no[i] for i in q))] = v / lam ** (len(q) - 3), (e or 0) / lam ** (len(q) - 3)
        stat, off, bad, seen, worst = Counter(), [], [], set(), [0.0, 0.0]
        for m in list(st)[:: max(1, len(st) // int(most))]:
            b, (v, e) = best(val(m)), st[m]
            if b is None:
                stat["not calculated now"] += 1
            else:
                same = [abs(b[0] - v), abs(b[0] + v)]
                lim = max(4 * np.hypot(b[1], e), 1e-6)
                zero = max(abs(b[0]), abs(v)) < lim
                word = "both zero" if zero else "agrees" if same[0] < lim else "opposite sign" if same[1] < lim else "DIFFERENT"
                stat[word] += 1
                if word not in ("agrees", "both zero"):
                    off.append([list(map(int, m)), v, e, val(m), word])
            for k, row in w.of(m).items():
                if k in seen or len(row) < 2:
                    continue
                seen.add(k)
                x = [(z, st[t] if t in st else best(val(t))) for t, z in row.items()]
                if any(y is None for _, y in x):
                    stat["identities incomplete"] += 1
                    continue
                r, dr = abs(sum(z * y[0] for z, y in x)), float(np.sqrt(sum(abs(z * y[1]) ** 2 for z, y in x)))
                n = r / max(dr, 1e-7)
                worst[dr > 1e-6] = max(worst[dr > 1e-6], n if dr > 1e-6 else r)
                stat["identities satisfied" if n < 4 or r < 1e-5 else "identities VIOLATED"] += 1
                if not (n < 4 or r < 1e-5):
                    y = [(z, best(val(t))) for t, z in row.items()]
                    bad.append({"sum": float(r), "error": dr, "terms": [[list(map(int, t)), st.get(t), val(t)] for t in row], "sum with the new values": None if any(z is None for _, z in y) else [float(abs(sum(a * z[0] for a, z in y))), float(np.sqrt(sum(abs(a * z[1]) ** 2 for a, z in y)))]})
            val.save()
        res[file] = {"stored": len(st), "counts": dict(stat), "largest sum, exact identities": worst[0], "largest sum in errors, with integrals": worst[1], "values that differ": off, "violated": bad}
        print(name, file, len(st), dict(stat), "largest", worst, f"{time.time() - t0:.0f} s", flush=True)
        for x in off[:6]:
            print("   ", x, flush=True)
        Path(out).write_text(json.dumps(res, indent=0) + "\n")


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
