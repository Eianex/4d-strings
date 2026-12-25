# ruff: noqa: E501
"""Walk along the vacua F = D = 0 of any entry of the 169, looking for good masses (a2cubed-filters-91; the idea of a2cubed_28_joint_walk.py, own code).

One draw of the coefficients of W (all terms of 3 to K fields that the rules allow, modulus 0.5 to 1.5, random phases) is fixed. One hidden component per
multiplet can be on, so the D terms of the hidden roots vanish; F = 0 is asked for ALL invariant components. Start: a D-flat point, relaxed to V = 0.
Step: along the null directions of the Jacobian, then Newton back to V < 1e-20. Accepted by a cost: triplets below 1e16 GeV, open pairs, one-loop
forces with the octet (or sextet) and one weak triplet free, top 0.5 or more, every
extra U(1) broken (gauge boson masses squared within 1e-5 of the largest), the other Yukawas within about half a decade of their values at the string
scale up to one common factor for down and lepton (tan beta), mu below 1e10 GeV, |v| below 0.3. Masses and Yukawas: all terms with up to KM vevs, another
draw of coefficients. The last lines use draws that the walk never saw.
Run: python FILE KEY P NAME K KM SECONDS SEED OUT.json [index among the D-flat characters with top] [Z3 floor for d, u in GeV]
"""

import json
import sys
import time
from collections import Counter, defaultdict
from math import log, log10
from pathlib import Path

import a2cubed_51_check_rules as ru
import a2cubed_filters_all as al
import a2cubed_filters_natural as na
import a2cubed_filters_protect as pr
import numpy as np
from scipy.optimize import least_squares, linprog

MASS = ("Qb Q", "db d", "ub u", "eb e", "H L", "W3 W3", "octet octet", "Xb X", "sixb six")
YUK = ("Q u H", "Q d L", "L L e")
GOAL = {"up": (0.5, 2e-3, 6e-6), "down": (1, 2e-2, 1e-3), "lepton": (1, 6e-2, 3e-4)}


class Model:
    def __init__(self, key, p, chi, h, el, k, km, seed, floor):
        v = self.v = pr.Vac(key)
        c, con = v.c, v.ru
        self.p, self.floor, self.rng = p, floor, np.random.default_rng(seed)
        self.val, even = al.even(c, chi, p)
        self.even = even
        self.N = len(even)
        comps = [con.neutral[a] for a, _ in even]
        ix = {j: n for n, j in enumerate(comps)}
        self.f = ru.Finder(con, comps, (max(k, km) + 1) // 2)
        self.t = {m: np.array([[ix[j] for j in t] for t in self.f.terms([], m)], int).reshape(-1, m) for m in range(3, k + 1)}
        self.w = {m: self.rng.uniform(0.5, 1.5, len(t)) * np.exp(2j * np.pi * self.rng.random(len(t))) for m, t in self.t.items()}
        u, z, _ = np.linalg.svd(np.c_[c.a[[i for _, i in even]].T, c.t], full_matrices=False)
        u = u[:, z > 1e-8 * z[0]]
        self.a, self.b = u.T @ c.a[[i for _, i in even]].T, -(u.T @ c.t) / 48 / np.pi**2
        self.choose()
        kq = next(q for q in range(p) if sum(self.val[c.top[t]] == q for t in c.top if c.name[t] == "Q") - sum(self.val[c.top[t]] == -q % p for t in c.top if c.name[t] == "Qb") == 3)
        self.hu, self.hd, self.l = (h + 3 * kq) % p, (-h - 3 * kq) % p, (el - 3 * kq) % p
        self.table(con, ix, km)

    def choose(self):
        """One component per hidden multiplet, with a D-flat point."""
        mult = defaultdict(list)
        for i, (k, _) in enumerate(self.even):
            mult[k[0]].append(i)
        best = None
        for _ in range(400):
            on = sorted(int(self.rng.choice(z)) for z in mult.values())
            n = len(on)
            r = linprog(np.r_[np.zeros(n), 1], A_eq=np.c_[self.a[:, on], np.zeros(len(self.a))], b_eq=self.b, A_ub=np.c_[np.eye(n), -np.ones(n)], b_ub=np.zeros(n), bounds=[*[(1e-3, None)] * n, (0, None)], method="highs")
            if r.x is not None and (best is None or r.x[-1] < best[0]):
                best = float(r.x[-1]), on, r.x[:-1]
        assert best, "no D-flat point with one component per multiplet"
        self.top_v, self.on, self.start = best[0] ** 0.5, best[1], best[2]
        self.n = len(self.on)

    def table(self, con, ix, km):
        self.shape, self.legs, mono, where, size, slot = {}, {}, [], [], 0, {}
        pos = {i: n for n, i in enumerate(self.on)}
        for o in (*MASS, *YUK):
            if not all(con.by.get(r) for r, _ in ru.OPS[o]):
                continue
            lg = self.legs[o] = [(z, [self.v.c.top[k] for k, _ in z]) for z in ru.legs(con, o)]
            self.shape[o] = tuple(len(z) for z, _ in lg)
            slot[o] = size
            for t in np.ndindex(*self.shape[o]):
                if sum(self.val[lg[a][1][i]] for a, i in enumerate(t)) % self.p or (o in ("W3 W3", "octet octet") and t[0] > t[1]) or (o == "L L e" and t[0] >= t[1]):
                    continue
                ids = [lg[a][0][i][1] for a, i in enumerate(t)]
                for m in range(max(0, 3 - len(t)), km + 1):
                    for z in self.f.terms(ids, m):
                        z = [ix[j] for j in z]
                        if all(j in pos for j in z):
                            mono.append([pos[j] for j in z] + [self.n] * (km - m))
                            where.append(size + int(np.ravel_multi_index(t, self.shape[o])))
            size += int(np.prod(self.shape[o]))
        self.mono, self.where, self.size, self.slot = np.array(mono).reshape(-1, km), np.array(where), size, slot

    def draw(self, seed):
        r = np.random.default_rng(seed)
        return np.exp(r.uniform(-np.log(2), np.log(2), len(self.where))) * np.exp(2j * np.pi * r.random(len(self.where)))

    def eq(self, y):
        """Residual (F of all invariant components, D) and Jacobian in (Re v, Im v) of the n that are on."""
        n, N = self.n, self.N
        v = np.zeros(N, complex)
        v[self.on] = y[:n] + 1j * y[n:]
        g, h = np.zeros(N, complex), np.zeros((N, N), complex)
        for m, t in self.t.items():
            if not len(t):
                continue
            x, w = v[t], self.w[m]
            for i in range(m):
                rest = np.delete(x, i, 1)
                np.add.at(g, t[:, i], w * rest.prod(1))
                for j in range(m):
                    if j != i:
                        np.add.at(h, (t[:, i], t[:, j]), w * np.delete(x, [i, j], 1).prod(1))
        h = h[:, self.on]
        a, vv = self.a[:, self.on], v[self.on]
        res = np.r_[g.real, g.imag, (a @ abs(vv) ** 2 - self.b) / 2**0.5]
        jac = np.r_[np.c_[h.real, -h.imag], np.c_[h.imag, h.real], np.c_[2 * a * vv.real, 2 * a * vv.imag] / 2**0.5]
        return res, jac

    def newton(self, y, steps=12):
        for _ in range(steps):
            r, j = self.eq(y)
            if (r**2).sum() < 1e-22:
                break
            d = np.linalg.pinv(j, rcond=1e-8) @ r
            y = y - d * min(1, 0.1 / np.abs(d).max())
        return y, float((self.eq(y)[0] ** 2).sum())

    def flat(self, y):
        s, vt = np.linalg.svd(self.eq(y)[1])[1:]
        return vt[np.r_[s, np.zeros(len(vt) - len(s))] < 1e-6]

    def numbers(self, y, co):
        n, v = self.n, np.r_[y[:self.n] + 1j * y[self.n:], 1]
        x = co * v[self.mono].prod(1)
        x = np.bincount(self.where, x.real, self.size) + 1j * np.bincount(self.where, x.imag, self.size)
        del n
        ten = {o: x[s:s + int(np.prod(self.shape[o]))].reshape(self.shape[o]) for o, s in self.slot.items()}
        for o in ("W3 W3", "octet octet"):
            if o in ten:
                ten[o] = ten[o] + ten[o].T
        light, m = {}, {}
        for o in MASS:
            if o not in ten or o == "H L":
                continue
            _, s, vt = np.linalg.svd(ten[o])
            m[o] = s.tolist()
            light[o.split()[1]] = vt[len(vt) - 3:].conj()
        for r in "Qdue":
            if r not in light:
                light[r] = np.eye(3)
        ph = [[self.val[i] % self.p for i in z[1]] for z in self.legs["H L"]]
        hh, ll = np.array(ph[0]), np.array(ph[1])
        a, b = np.flatnonzero(hh == self.hu), np.flatnonzero(ll == self.hd)
        u, s, vt = np.linalg.svd(ten["H L"][np.ix_(a, b)])
        k = min(len(a), len(b)) - 1
        hu, hd = np.zeros(len(hh), complex), np.zeros(len(ll), complex)
        hu[a], hd[b] = u[:, k].conj(), vt[k].conj()
        m["H L"], m["mu"] = s[:k].tolist(), [float(s[k])]
        lep = [np.zeros((0, len(ll)))]
        if self.hd == self.l:                                          # leptons share the phase of H_d: the exact null vectors
            z = np.zeros((len(vt) - k - 1, len(ll)), complex)
            z[:, b] = vt[k + 1:].conj()
            lep.append(z)
        for q in set(ll.tolist()) - {self.hd}:
            i, j = np.flatnonzero(hh == -q % self.p), np.flatnonzero(ll == q)
            if not len(i):
                z = np.zeros((len(j), len(ll)))
                z[np.arange(len(j)), j] = 1
                lep.append(z)
                continue
            _, s, vt = np.linalg.svd(ten["H L"][np.ix_(i, j)])
            m["H L"] += s.tolist()
            if len(j) > len(i):
                z = np.zeros((len(j) - len(i), len(ll)), complex)
                z[:, j] = vt[len(i):].conj()
                lep.append(z)
        light["L"] = np.concatenate(lep)[:3]
        e = lambda t, *w: np.linalg.svd(np.einsum("ijk,ai,bj,k->ab", t, *w), compute_uv=False).tolist()  # noqa: E731
        yuk = {"up": e(ten["Q u H"], light["Q"], light["u"], hu), "down": e(ten["Q d L"], light["Q"], light["d"], hd)}
        t = ten["L L e"] - ten["L L e"].transpose(1, 0, 2)
        yuk["lepton"] = np.linalg.svd(np.einsum("ijk,ai,j,bk->ab", t, light["L"], hd, light["e"]), compute_uv=False).tolist()
        return m, yuk

    def force(self, m):
        """Miss with one octet or sextet and one weak triplet free (parity), or one Q and one d free (Z3); m_S = 3 TeV."""
        want = ["octet octet" if "octet octet" in m else "sixb six" if "sixb six" in m else "Qb Q", "W3 W3"] if self.p == 2 else ["Qb Q" if "Qb Q" in m else "W3 W3", "db d"]
        want = [o for o in want if o in m]
        fixed = [(o, log(max(t, 1e-15)) / log(0.5)) for o, z in m.items() if o != "mu" for i, t in enumerate(sorted(z)) if not (o in want and i == 0)]
        f, w, x = na.miss(fixed, want, 0.5, 3e3, self.floor)
        return f, dict(zip(want, w, strict=True)), x

    def cost(self, y, cos):
        """Mean over the draws of the masses; parts of the last draw."""
        tot = 0.0
        for co in cos:
            m, yk = self.numbers(y, co)
            part = {"pairs": sum(min(10, max(0, log10((7e-3 if o in ("db d", "ub u") and self.p == 2 else 1e-6) / (t + 1e-30)))) for o, z in m.items() if o not in ("mu", "octet octet", "W3 W3", "sixb six") for t in z),
                    "mu": 0.5 * max(0, log10(m["mu"][0] + 1e-30) + 8), "top": 4 * max(0, log10(0.5 / (yk["up"][0] + 1e-30)))}
            for r, g in GOAL.items():
                for i in (1, 2):
                    part[f"{r} {i}"] = 0.5 * max(0, min(8, abs(log10((yk[r][i] + 1e-30) / (yk[r][0] + 1e-30) / g[i] * g[0]))) - 0.5)
            part["bottom"] = max(0, log10(5e-3 / (yk["down"][0] + 1e-30)))
            part["tau / bottom"] = 0.5 * max(0, min(8, abs(log10((yk["lepton"][0] + 1e-30) / (yk["down"][0] + 1e-30)))) - 0.5)
            part["forces"] = min(8, max(0, self.force(m)[0] - 0.3))
            part = {a: min(b, 12) for a, b in part.items()}
            tot += sum(part.values()) / len(cos)
        size = np.hypot(y[:self.n], y[self.n:])
        g = np.linalg.eigvalsh((self.a[:, self.on] * size**2) @ self.a[:, self.on].T)
        part["U(1) left"] = sum(min(3, max(0, -log10(max(z, 1e-99) / g[-1]) - 5)) for z in g)
        return tot + part["U(1) left"] + 15 * max(0, size.max() - 0.3), part, m, yk


def main(key, p, name, k, km, seconds, seed, out, which=0, floor=None):
    p, k, km, seconds, seed = int(p), int(k), int(km), float(seconds), int(seed)
    floor = float(floor) if floor else (1e16 if p == 2 else 2.5e3)
    good = json.loads((ru.DATA / "a2cubed_filters_all.json").read_text())[key]["symmetries"][name]
    chis = [z for a, q in good.items() if a.startswith("D = 0") and "top" in a for z in q["chi"]]
    h, el = {"matter parity": (1, 0), "baryon triality": (1, 2), "B+L-2Y": (1, 1)}[name]
    c = pr.Vac(key).c
    chi, h, el = next(z for z in al.characters(c, p) if z[0].tolist() == chis[int(which)] and al.TYPE.get((p, *z[1:])) == name)
    m = Model(key, p, chi, h, el, k, km, seed, floor)
    print(key, name, "character", which, "of", len(chis), "invariant", m.N, "multiplets", m.n, "terms of W", {a: len(b) for a, b in m.t.items()}, "mass monomials", len(m.where), "smallest largest |v|", round(m.top_v, 3), flush=True)
    rng = m.rng
    y, best0, seen, t0, tries = None, 1e9, Counter(), time.time(), 0
    while time.time() - t0 < seconds / 3:                              # many starts: the vacua have branches, in which other fields are off
        tries += 1
        v0 = np.sqrt(m.start) * np.exp(rng.normal(size=m.n) * rng.choice([0, 0.5, 1, 1.5])) * np.exp(2j * np.pi * rng.random(m.n))
        v0 = v0 * (rng.random(m.n) > rng.choice([0, 0.2, 0.4])) + 1e-4 * rng.normal(size=m.n)
        try:
            s = least_squares(lambda z: m.eq(z)[0] * 1e3, np.r_[v0.real, v0.imag], jac=lambda z: m.eq(z)[1] * 1e3, max_nfev=150, xtol=1e-15, ftol=1e-15, gtol=1e-15).x
            s, V = m.newton(s, 20)
        except np.linalg.LinAlgError:
            continue
        size = np.hypot(s[:m.n], s[m.n:])
        if V > 1e-20 or size.max() > 0.7:
            seen["V > 1e-20 or |v| > 0.7"] += 1
            continue
        big = size > 1e-4 * size.max()
        cur = m.cost(s, [m.draw(1), m.draw(2)])
        seen[f"U(1) broken {np.linalg.matrix_rank(m.a[:, np.array(m.on)[big]], 1e-7)}, fields on {big.sum() // 5 * 5}+"] += 1
        if cur[0] < best0:
            y, best0 = s, cur[0]
    print("   starts", tries, dict(seen.most_common(8)), "best cost", round(best0, 1), flush=True)
    if y is None:
        print("   no vacuum with V < 1e-20")
        return
    cos = [m.draw(1), m.draw(2)]
    c0, step, base = best0, 0.05, m.flat(y)
    best, t0, tried, ok, last = (c0, y), time.time(), 0, 0, time.time()
    print("   flat directions", len(base), "broken U(1)", int(np.linalg.matrix_rank(m.a[:, [i for i, a in zip(m.on, np.hypot(y[:m.n], y[m.n:]), strict=True) if a > 1e-5]], 1e-7)), "of", m.v.c.rk - 4, flush=True)
    while (t := time.time() - t0) < seconds:
        temp = 0.7 * (1 - t / seconds) ** 2 + 0.02
        size = np.tile(np.hypot(y[:m.n], y[m.n:]) + 1e-3, 2)
        tried += 1
        try:
            x, V = m.newton(y + step * (base.T @ (base @ (size * rng.normal(size=2 * m.n)))))
        except np.linalg.LinAlgError:
            step = max(step * 0.9, 1e-3)
            continue
        if c0 > best[0] + 4:
            y, c0, step = best[1], best[0], 0.05
            base = m.flat(y)
            continue
        if V > 1e-20 or np.abs(x).max() > 1.5:
            step = max(step * 0.9, 1e-3)
            continue
        c1 = m.cost(x, cos)[0]
        if c1 < c0 - temp * np.log(rng.random() + 1e-300):
            y, c0, ok, step, base = x, c1, ok + 1, min(step * 1.15, 0.5), m.flat(x)
            if c1 < best[0]:
                best = c1, x
        else:
            step = max(step * 0.96, 1e-3)
        if time.time() - last > 60:
            last = time.time()
            print("  ", round(t), "s", tried, ok, "step", round(step, 3), "cost", round(c0, 1), "best", round(best[0], 1), flush=True)
    y = best[1]
    r = {"key": key, "symmetry": name, "chi": chi.tolist(), "degree of W": k, "KM": km, "seed": seed, "cost": best[0], "V": m.newton(y, 1)[1], "largest |v|": float(np.hypot(y[:m.n], y[m.n:]).max()),
         "on": [list(m.even[i][0]) for i in m.on], "v": [[float(a), float(b)] for a, b in zip(y[:m.n], y[m.n:], strict=True)], "draws not seen by the walk": []}
    r["U(1) broken"] = int(np.linalg.matrix_rank(m.a[:, [i for i, a in zip(m.on, np.hypot(y[:m.n], y[m.n:]), strict=True) if a > 1e-4 * r["largest |v|"]]], 1e-7))
    print("best cost", round(best[0], 2), "V", f"{r['V']:.0e}", "largest |v|", round(r["largest |v|"], 2), "U(1) broken", r["U(1) broken"], "of", m.v.c.rk - 4)
    for d in range(100, 106):
        co, part, ma, yk = m.cost(y, [m.draw(d)])
        f = m.force(ma)
        r["draws not seen by the walk"].append({"cost": co, "parts": part, "masses": ma, "Yukawas": yk, "forces": f})
        if d < 103:
            print("  cost", round(co, 1), {a: round(b, 1) for a, b in part.items() if b > 0.05}, "\n    masses", {o: [float(f"{t:.1e}") for t in z] for o, z in ma.items()}, "\n    Yukawas", {o: [float(f"{t:.1e}") for t in z] for o, z in yk.items()}, "forces", round(f[0], 2), f[1], flush=True)
    q = Path(out)
    old = json.loads(q.read_text()) if q.exists() else {}
    old[f"{key} {name} {which} K{k} s{seed}"] = r
    q.write_text(json.dumps(old, separators=(",", ":"), default=float).replace('}]},"', '}]},\n"') + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
