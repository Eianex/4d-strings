r"""S5c, point 3 of s5c-joint: own vacuum solver with the Kahler metric where it belongs.

K = sum u_i + sum_(i<j) zeta_ij u_i u_j + sum_i zeta_ii u_i^2 / 4,   u_i = |s_i|^2 (holomorphic
fields s_i, normal coordinates; zeta_ii is the curvature, hence the 4).  D = 0 fixes the moments
     x_i = s_i dK/ds_i = u_i (1 + sum_(j != i) zeta_ij u_j + zeta_ii u_i / 2),   sum q x = -xi,
and F = 0 holds for the holomorphic s_i. The physical Yukawa coupling is
     y = g^3 |I s s'| / 4 pi^2 x exp(kappa^2 K / 2) / sqrt(K_Q K_u K_H).
To first order the own term of s and s' is therefore zeta_ii x_i / 4 and not zeta_ii x_i / 2, as
e6_s5c_joint has it. `scheme`: how x -> u is inverted and the factors are expanded; they differ at
order |v|^4: "old" (s5c-joint, for comparison), "own" (the same with the own term corrected),
"linear", "exp", "full".
Data: data/s5c_point3_zeta.json (from s5c_point3_zeta.py) and the W, I of e6_s5c_joint.json.
Charges are read from e6_v21_fields.json. No function of the e6 scripts is used.
Run: python FILE [--save]
"""

import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares, linprog, minimize

DATA = Path(__file__).resolve().parents[1] / "data"
FIELDS = json.loads((DATA / "e6_v21_fields.json").read_text())
JOINT = json.loads((DATA / "e6_s5c_joint.json").read_text())
G, PI = 1.38, math.pi
LOW, WIN = .01, {"b": (.0055, .089), "tau": (.0088, .145)}


class Point:
    def __init__(self, zeta, row=None, g=G, w=None):
        row = row or JOINT["candidate 3"]
        self.on = on = row["verdict"]["supports"]
        self.n, self.at, self.g = len(on), {i: k for k, i in enumerate(on)}, g
        self.i, self.cap = row["I"], min(row["lightest"][0], .7 / 1.41) / g
        self.cap = min(self.cap, row["lightest"][0] / 1.42)              # as s5c-joint
        self.q = np.array([FIELDS["fields"][FIELDS["singlets"][i]][3] for i in on], float)
        self.xi = np.array(FIELDS["trace 6q"], float) / (48 * PI**2)
        self.k2 = g * g / 4
        self.zz = self.k2 * np.array([[zeta[f"s{min(i, j)}"][str(max(i, j))] for j in on]
                                      for i in on])
        self.zm = {k: self.k2 * np.array([zeta[k][str(j)] for j in on])
                   for k in ("Q132", "u155", "Hu")}
        # F equations as a list of (field, [(coefficient, exponents of the vevs)])
        self.eq = {}
        for mon, c in w or row["W"]:
            c = complex(*c) * (g if len(mon) == 5 else 1)
            for k in set(mon):
                rest = list(mon)
                rest.remove(k)
                if all(i in self.at for i in rest):
                    e = np.bincount([self.at[i] for i in rest], minlength=self.n)
                    self.eq.setdefault(k, []).append((c * mon.count(k), e))
        self.c = [np.array([t[0] for t in v]) for v in self.eq.values()]
        self.e = [np.array([t[1] for t in v], float) for v in self.eq.values()]
        half = self.zz.copy()
        np.fill_diagonal(half, np.diag(self.zz) / 2)
        self.half = half                                           # x = u (1 + half u)

    # -------------------------------------------------------- moments -> holomorphic fields
    def logs(self, x, scheme):
        """ln |s_i| from the moments x_i."""
        if scheme in ("old", "own"):        # s5c-joint: F and D in the same fields, factors later
            return np.log(x) / 2
        a = self.half @ x
        if scheme == "linear":
            return np.log(x) / 2 + np.log(np.maximum(1 - a / 2, .05))
        if scheme == "exp":
            return np.log(x) / 2 - a / 2
        u = x.copy()
        for _ in range(200):
            new = x / np.maximum(1 + self.half @ u, .05)
            if abs(new - u).max() < 1e-13:
                break
            u = (u + new) / 2
        return np.log(u) / 2

    def factor(self, x, scheme, a=20, b=40):
        """ln(y / y with metric 1 and |s| = sqrt(x)), and its first-order value -delta / 2."""
        a, b = self.at[a], self.at[b]
        zm = sum(self.zm.values())
        own = self.zz if scheme == "old" else self.half
        first = (self.k2 * x.sum() - zm @ x - (own[a] + own[b]) @ x) / 2
        if scheme in ("old", "own", "linear"):
            return math.log(max(1 + first, 1e-3)), first
        if scheme == "exp":
            return first, first
        ls = self.logs(x, scheme)
        u = np.exp(2 * ls)
        k = u.sum() + (u @ self.half @ u) / 2
        out = ls[a] + ls[b] - np.log(x[a] * x[b]) / 2 + self.k2 * k / 2
        return out - sum(math.log(max(1 + z @ u, .05)) for z in self.zm.values()) / 2, first

    def residual(self, y, scheme):
        """F over its largest term, D x 3; y = (ln of sqrt x, phases)."""
        n = self.n
        ls, out = self.logs(np.exp(2 * y[:n]), scheme), []
        for c, e in zip(self.c, self.e, strict=True):
            t = c * np.exp(e @ ls + 1j * e @ y[n:])
            out.append(t.sum() / abs(t).max())
        return np.r_[np.real(out), np.imag(out), 3 * (self.q.T @ np.exp(2 * y[:n]) + self.xi)]

    def jac(self, y, scheme, h=1e-6):
        return np.array([(self.residual(y + h * e, scheme) - self.residual(y - h * e, scheme))
                         / 2 / h for e in np.eye(len(y))]).T

    def yukawa(self, y, scheme):
        x = np.exp(2 * y[:self.n])
        f, first = self.factor(x, scheme)
        y0 = self.g**3 * self.i["t"] * math.sqrt(x[self.at[20]] * x[self.at[40]]) / 4 / PI**2
        return y0, y0 * math.exp(f), -2 * first

    def ratios(self, y, scheme):
        """bottom / top and tau / top, metric of the light fields left at 1 as in s5c-joint."""
        ls, at = self.logs(np.exp(2 * y[:self.n]), scheme), self.at
        r = math.exp(ls[at[10]] + ls[at[27]] - ls[at[20]] - ls[at[40]])
        return {k: r * self.i[k] / self.i["t"] for k in WIN}

    def best(self, scheme, delta=None, seeds=8, start=(), cap=None, fmax=None, least=False):
        """Largest corrected y_t with F = D = 0, vevs below the cap, windows, |delta| < limit;
        least: smallest |delta| instead."""
        n, cap = self.n, cap or self.cap
        rng, found = np.random.default_rng(8), []
        box = [(math.log(LOW), math.log(cap))] * n + [(None, None)] * n
        lo = np.r_[np.full(n, math.log(LOW)), np.full(n, -np.inf)]
        hi = np.r_[np.full(n, math.log(cap)), np.full(n, np.inf)]
        starts = [np.array(s, float) for s in start]
        while len(starts) < seeds:
            ends = [linprog(-rng.exponential(size=n), A_eq=self.q.T, b_eq=-self.xi,
                            bounds=[(LOW**2, cap**2)] * n).x for _ in range(3)]
            if ends[0] is None:
                return []
            v = rng.dirichlet([1, 1, 1]) @ np.array(ends)
            starts.append(np.r_[np.log(np.clip(v, 1.1 * LOW**2, .98 * cap**2)) / 2,
                                2 * PI * rng.random(n)])
        for y in starts:
            y = np.clip(y, lo + 1e-9, hi - 1e-9)
            y = least_squares(self.residual, y, args=(scheme,), bounds=(lo, hi), max_nfev=60).x
            nf, keep = len(self.c), [i for i, k in enumerate(self.eq) if k not in (5, 28)]
            dq, sq, _ = np.linalg.svd(self.q.T, full_matrices=False)
            u = np.zeros((2 * nf + len(self.xi), 2 * len(keep) + (r := int((sq > 1e-9).sum()))))
            for a, i in enumerate(keep):                     # F of 5 and 28 follow from the others
                u[i, 2 * a] = u[nf + i, 2 * a + 1] = 1
            u[2 * nf:, 2 * len(keep):] = dq[:, :r]
            for _ in range(2):
                con = [{"type": "eq", "fun": lambda z, u=u: u.T @ self.residual(z, scheme),
                        "jac": lambda z, u=u: u.T @ self.jac(z, scheme)}]
                for k, (a, b) in WIN.items():
                    con += [{"type": "ineq", "fun": lambda z, k=k, a=a: math.log(
                        self.ratios(z, scheme)[k] / a)},
                        {"type": "ineq", "fun": lambda z, k=k, b=b: math.log(
                            b / self.ratios(z, scheme)[k])}]
                if delta:
                    con.append({"type": "ineq", "fun": lambda z: delta - abs(
                        self.yukawa(z, scheme)[2])})
                m = minimize((lambda z: self.yukawa(z, scheme)[2]**2) if least else (
                    lambda z: -math.log(self.yukawa(z, scheme)[1])), y, bounds=box,
                             method="SLSQP", constraints=con,
                             options={"maxiter": 200, "ftol": 1e-8})
                y = m.x
            r = self.residual(y, scheme)
            nf = 2 * len(self.c)
            f = np.hypot(r[:nf // 2], r[nf // 2:nf])
            d = abs(r[nf:]).max() / 3
            t = self.ratios(y, scheme)
            if f.max() < (fmax or 5e-3) and d < 1e-6 and all(
                    a * .999 < t[k] < b * 1.001 for k, (a, b) in WIN.items()) and (
                        not delta or abs(self.yukawa(y, scheme)[2]) < delta + 1e-3):
                found.append((self.yukawa(y, scheme)[1], y, float(f.max()), float(d)))
        return sorted(found, key=lambda z: abs(self.yukawa(z[1], scheme)[2]) if least else -z[0])


def main(save):
    """Points 3, 2, 1 of s5c-joint: largest y_t, and with |delta| < 0.5, in every scheme."""
    zeta = json.loads((DATA / "s5c_point3_zeta.json").read_text())
    out = {}
    for k in (3, 2, 1):
        row = JOINT[f"candidate {k}"]
        p = Point(zeta[f"zeta / kappa^2 at point {k}"], row, 1.35)
        old = row["verdict"]
        y = np.r_[np.log(old["vevs"]), old["phases"]]
        rows = {"vevs of s5c-joint": {s: p.yukawa(y, s) for s in ("old", "own")}}
        for s in ("old", "own", "linear", "exp"):
            free = p.best(s, None, seeds=5, start=(y,))
            low = p.best(s, None, seeds=3, least=True)
            held = p.best(s, .5, seeds=4, start=[low[0][1]]) if low else []
            rows[s] = {n: b and {"y_t with metric 1, y_t, delta": p.yukawa(b[0][1], s), **p.ratios(
                b[0][1], s), "worst F": b[0][2], "vevs": np.exp(b[0][1][:p.n]).round(4).tolist()}
                       for n, b in (("largest y_t", free), ("least |delta|", low),
                                    ("largest y_t, |delta| < 0.5", held))}
            print(k, s, {n: b and np.round(b["y_t with metric 1, y_t, delta"], 3).tolist()
                         for n, b in rows[s].items()}, flush=True)
        out[f"point {k}"] = rows
    if save:
        text = json.dumps(out, default=float, indent=1)
        (DATA / "s5c_point3_vacuum.json").write_text(text + "\n")


if __name__ == "__main__":
    main("--save" in sys.argv)
