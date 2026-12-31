# ruff: noqa: E501
"""core-opening: how fast does the joining of strings grow with the energy, leg by leg?

Own method, not the one of core_exists3.py.  On a chain of N sites, cutting one ring in two and
gluing two rings in one act on the SAME space of fields: the joining is the identity, only the
energy changes.  All norms are then determinants.  Norms squared go as t^(-p), both sides together;
hand value: p = c/4 (neck joins two sheets), p = c/36 (three sheets, one short leg kept in one state).

  fermion   one Dirac field (c = 1 on each side): joining, opening, turned by a third, nearly R
  fixed_leg one of the two outgoing legs kept in one state
  boson     one position (real) and one turned plane: joining, opening, the d(X) field at the joint
  insert    control: fields of higher weight at the joint (still a power, larger)
  general   || exp(-tH) V exp(-sH) || over ALL states
  levels    continuum, exact Neumann matrices, truncated at M: norm below a level, and exp(sqrt(level)) by hand
Usage: python core_opening.py [part ...]        (one process)
"""
import sys

import mpmath as mp
import numpy as np


# ------------------------------------------------------------------ chains
def rings(n, n1, w1, w2, hop, diag, joint):
    """(one ring of n sites, two rings of n1 and n - n1).  The turns w1, w2 sit on the SAME inner bonds in
    both, so that nothing happens there; only the bonds at the joint change.  joint = -1 for NS fermions
    (rings antiperiodic; a full tour of the 4 pi point gives -1), +1 for positions."""
    h = np.zeros((n, n), complex)

    def bond(m, i, j, z):
        m[i, j] += hop * z
        m[j, i] += hop * np.conj(z)
    for i in range(n):
        if i in (n1 - 1, n - 1):
            continue
        bond(h, i, i + 1, w1 if i == n1 // 2 else w2 if i == n1 + (n - n1) // 2 else 1)
    h += diag * np.eye(n)
    one, two = h.copy(), h
    bond(one, n1 - 1, n1, 1)
    bond(one, n - 1, 0, joint)
    bond(two, n1 - 1, 0, joint)
    bond(two, n - 1, n1, joint)
    return one, two


def local_power(ts, ln):
    """-d ln N / d ln t between neighbours."""
    return -(np.diff(ln) / np.diff(np.log(ts)))


def fit(ts, ln, powers=(1, 2, -1, -2)):
    """p in ln N = -p ln t + const + corrections t^k: k > 0 for the length, k < 0 for the lattice."""
    ts = np.array(ts, float)
    m = np.stack([-np.log(ts), np.ones_like(ts), *[ts ** float(k) for k in powers]], 1)
    c, *_ = np.linalg.lstsq(m / np.linalg.norm(m, axis=0), np.array(ln), rcond=None)
    return c[0] / np.linalg.norm(m[:, 0])


def log_slope(ts, ln):
    """If N = t^(-1/4) (ln(s/t))^(-1/2), then 1/(2 (1/4 - p_local)) = ln(s/t): slope -1 against ln t.  Returns -slope."""
    mid = np.sqrt(ts[1:] * ts[:-1])
    y = .5 / (.25 - local_power(ts, ln))
    return -np.diff(y) / np.diff(np.log(mid))


# ------------------------------------------------------------------ fermions, velocity 1, half filling
def fermion_norm(h_in, h_out, ts, keep=None):
    """ln <in| exp(-2t(H_out - E_in)) |in>, E_in = energy of 'in' (E_out if one leg is kept);
    keep = sites whose ring is projected on its lowest state."""
    n = len(h_in)
    ei, ci = np.linalg.eigh(h_in)
    ci = ci[:, :n // 2]
    if keep is None:
        e, u = np.linalg.eigh(h_out)
        slow = np.ones(n)
    else:
        a = np.array([i for i in range(n) if i not in set(keep)])
        b = np.array(keep)
        e, u, slow = np.zeros(n), np.zeros((n, n), complex), np.ones(n)
        for k, idx in enumerate((a, b)):
            ee, uu = np.linalg.eigh(h_out[np.ix_(idx, idx)])
            s = slice(0, len(a)) if k == 0 else slice(len(a), n)
            e[s], u[idx, s] = ee, uu
            slow[s] = 1 if k == 0 else np.inf
        o = np.argsort(e, kind="stable")
        e, u, slow = e[o], u[:, o], slow[o]
    neg = e < 0
    assert neg.sum() == n // 2
    x, y = u[:, neg].conj().T @ ci, u[:, ~neg].conj().T @ ci
    z = np.linalg.solve(x.T, y.T).T                       # y x^-1
    base = 2 * np.linalg.slogdet(x)[1]
    gap = 0 if keep is not None else ei[:n // 2].sum() - e[neg].sum()
    out = []
    for t in ts:
        ep = np.exp(-t * np.abs(e) * slow)
        w = ep[~neg][:, None] * z * ep[neg][None, :]
        out.append(base + 2 * t * gap + np.linalg.slogdet(np.eye(n // 2) + w.conj().T @ w)[1])
    return np.array(out)


def fermion():
    print("FERMION (Dirac, c = 1 on each side).  norm^2 ~ t^(-p), both sides")
    third, r = np.exp(2j * np.pi / 3), np.exp(2j * np.pi * .499)
    cases = [("all rings NS", 1, 1), ("strings 1 and 3 turned a third", third, 1),
             ("1 turned a third, 2 by minus a third", third, np.conj(third)),
             ("three turned a third", third, third), ("strings 1 and 3 nearly R", r, 1)]
    for name, p1, p2 in cases:
        for tag, exp in (("joining 2 -> 1", .25), ("opening 1 -> 2", .25)):
            res = []
            for n in (120, 240, 480):
                n1 = n // 3 // 4 * 4
                h3, h12 = rings(n, n1, p1, p2, -.5, 0, -1)
                ts = np.geomspace(3, n / 12, 14)
                if tag[0] == "j":
                    ln = fermion_norm(h12, h3, ts)
                else:
                    ln = fermion_norm(h3, h12, ts)
                res.append(fit(ts, ln))
            print(f"  {name:38s} {tag:34s} N=120,240,480: {res[0]:.4f} {res[1]:.4f} {res[2]:.4f} | hand {exp:.4f}")


def fixed_leg():
    print("ONE LEG KEPT IN ITS LOWEST STATE, opening, all rings NS: local power p(x), x = t/N, chain spacing sent to 0")
    xs = np.geomspace(.01, .08, 10)
    ns = (240, 480, 960)
    for leg in (1, 2):
        rows = []
        for n in ns:
            n1 = n // 3
            h3, h12 = (h.real for h in rings(n, n1, 1, 1, -.5, 0, -1))
            rows.append(fermion_norm(h3, h12, xs * n, range(n1, n) if leg == 2 else range(n1)))
        # spacing: differences in x lose 1/N and 1/N^2
        v = np.linalg.solve(np.array([[1, 1 / n, 1 / n**2] for n in ns]), np.array([local_power(xs, r) for r in rows]))[0]
        x = np.sqrt(xs[1:] * xs[:-1])
        out = []
        for pw in ((2 / 3, 1), (2 / 3, 1, 4 / 3), (2 / 3, 1, 4 / 3, 2)):
            m = np.stack([np.ones_like(x), *[x**k for k in pw]], 1)
            out.append(np.linalg.lstsq(m, v, rcond=None)[0][0])
        print(f"  leg {leg} kept: p(x) = {np.round(v[[0, 4, 8]], 4)} at x = {np.round(x[[0, 4, 8]], 3)}; limit x -> 0 with 2, 3, 4 corrections {np.round(out, 4)} | hand {1 / 36:.4f}")


# ------------------------------------------------------------------ positions
def boson_norm(k_in, k_out, ts, zero_in, zero_out, cplx, probe=None):
    """ln <in|exp(-2t(H_out - E_in))|in>, H = (p^2 + x K x)/2, by the Mehler kernel.  A zero mode common
    to both is removed by the caller; a zero mode of 'in' is a plane wave of momentum 0 (delta norm)."""
    ei, ui = np.linalg.eigh(k_in)
    a = (ui * np.sqrt(np.clip(ei, 0, None))) @ ui.conj().T
    eo, uo = np.linalg.eigh(k_out)
    w = np.sqrt(np.clip(eo, 0, None))
    if zero_out:
        w[0] = 0
    gap = .5 * (np.sqrt(np.clip(ei, 0, None)).sum() - w.sum())
    a = uo.conj().T @ a @ uo
    pr = None if probe is None else uo.conj().T @ probe
    out, two = [], []
    lna = .5 * np.log(ei[1:] if zero_in else ei).sum()
    for t in ts:
        tau = 2 * t
        x = w * tau
        big = x > 1e-9
        tanh, coth = np.zeros_like(w), np.full_like(w, 2 / tau)
        tanh[big] = w[big] * np.tanh(x[big] / 2)
        coth[big] = w[big] / np.tanh(x[big] / 2)
        # ln(w/sinh x) + x
        ls = np.full_like(w, -np.log(tau))
        ls[big] = np.log(2 * w[big]) - np.log1p(-np.exp(-2 * x[big]))
        mu, mv = a + np.diag(tanh), a + np.diag(coth)
        val = lna + tau * gap + .5 * ls.sum() - .5 * np.linalg.slogdet(mu)[1] - .5 * np.linalg.slogdet(mv)[1]
        out.append(val * (2 if cplx else 1))
        if pr is not None:
            two.append(float((pr.conj() @ (np.linalg.solve(mu, pr) - np.linalg.solve(mv, pr))).real / 2))
    return np.array(out), np.array(two)


def boson():
    print("POSITION (c = 1 on each side).  norm^2 ~ t^(-p); an open momentum in the neck adds (ln(s/t))^(-1/2)")
    third = np.exp(2j * np.pi / 3)
    for n in (150, 300, 600):
        n1 = n // 3
        k3, k12 = (k.real for k in rings(n, n1, 1, 1, -1, 2, 1))
        q = np.linalg.qr(np.column_stack([np.ones(n), np.eye(n)[:, 1:]]))[0][:, 1:]     # drop the common zero mode
        kk3, kk12 = q.T @ k3 @ q, q.T @ k12 @ q
        ts = np.geomspace(3, n / 15, 12)
        d = q.T @ (np.eye(n)[0] - np.eye(n)[-1])                    # difference of X across the joint
        j, dj = boson_norm(kk12, kk3, ts, True, False, False, d)
        o, do = boson_norm(kk3, kk12, ts, False, True, False, d)
        t3, t12 = rings(n, n1, third, 1, -1, 2, 1)
        t33, tt = rings(n, n1, third, third, -1, 2, 1)
        a = boson_norm(t12, t3, ts, True, False, True)[0] / 2
        b = boson_norm(tt, t33, ts, False, False, True)[0] / 2
        c = boson_norm(t33, tt, ts, False, False, True)[0] / 2
        print(f"  N={n:4d}  no open momentum: joining {fit(ts, j):.4f}, joining 1/3 + 0 -> 1/3 {fit(ts, a):.4f} | hand .2500;"
              f"  d(X) at the joint adds {fit(ts, np.log(dj)):.4f}, {fit(ts, np.log(do)):.4f} (joining, opening) | hand 1")
        print("          open momentum, slope of 1/(2(1/4 - p_local)) against ln(1/t), must be 1:" + "".join(
            f"  {k} {np.round(log_slope(ts, v)[[1, 4, 7]], 2)}" for k, v in (("opening", o), ("joining 1/3 + 1/3", b), ("opening into 1/3 + 1/3", c))))


# ------------------------------------------------------------------ controls
def insert():
    print("CONTROL: k fermions created at the joint.  Extra power: weight on the smooth sheet, 1/2, 1, 4 for k = 1, 2, 4")
    for n in (120, 240, 480):
        h3, h12 = rings(n, n // 3 // 4 * 4, 1, 1, -.5, 0, -1)
        ts = np.geomspace(4, n / 12 if n > 120 else 14, 14)
        for tag, hi, ho in (("joining", h12, h3), ("opening", h3, h12)):
            c = np.linalg.eigh(hi)[1][:, :n // 2]
            e, u = np.linalg.eigh(ho)
            neg = e < 0
            x, y = u[:, neg].conj().T @ c, u[:, ~neg].conj().T @ c
            z = np.linalg.solve(x.T, y.T).T
            row = []
            for sites in ([0], [0, n - 1], [0, 1, n - 1, n - 2]):
                s = u.conj().T @ np.eye(n)[:, sites]
                v = s[~neg] - z @ s[neg]                        # only decaying exponentials are left
                ln = []
                for t in ts:
                    ep = np.exp(-t * np.abs(e))
                    w, vv = ep[~neg][:, None] * z * ep[neg][None, :], ep[~neg][:, None] * v
                    k = w.conj().T @ vv
                    ln.append(np.linalg.slogdet(vv.conj().T @ vv - k.conj().T @ np.linalg.solve(np.eye(n // 2) + w.conj().T @ w, k))[1])
                row.append(fit(ts, ln))
            print(f"  N={n} {tag}: extra {row[0]:.3f} {row[1]:.3f} {row[2]:.3f}")


def general():
    print("ALL STATES: || exp(-t(H_out-E)) V exp(-s(H_in-E)) ||, one Dirac field, as the shorter time m -> 0; hand: m^(-1/8)")
    for n in (120, 240, 480):
        h3, h12 = rings(n, n // 3 // 4 * 4, 1, 1, -.5, 0, -1)
        (e3, u3), (e12, u12) = np.linalg.eigh(h3), np.linalg.eigh(h12)
        g3, g12 = e3[e3 < 0].sum(), e12[e12 < 0].sum()
        for lab, rt, rs in (("s = t", 1, 1), ("t = 3s", 3, 1), ("s = 3t", 1, 3)):
            ts, ln = np.geomspace(2, 6, 10), []
            for m in ts:
                t, s = rt * m, rs * m
                sv = np.linalg.svd(np.exp(-t * e3)[:, None] * (u3.conj().T @ u12) * np.exp(-s * e12)[None, :], compute_uv=False)
                ln.append(np.log(sv[sv > 1]).sum() + t * g3 + s * g12)
            print(f"  N={n} {lab}: power {fit(ts, ln, (1, -1, -2)):.4f} (plain slope at the end {local_power(ts, ln)[-1]:.4f}) | hand .1250")


# ------------------------------------------------------------------ continuum, level by level
def neumann(top, a1):
    """Exponents (1/2) a^+ S a^+ (unit oscillators) of the made state, one position, one side, momenta 0:
    joining (string 3) and opening (strings 1 and 2)."""
    al = [a1, 1 - a1, -1.0]
    tau0 = sum(a * np.log(abs(a)) for a in al)
    m = np.arange(1, top + 1)
    f = []
    for r in range(3):
        g = -al[(r + 1) % 3] / al[r]
        f.append(np.array([float(mp.gammaprod([k * mp.mpf(g)], [k + 1, k * mp.mpf(g) + 1 - k]) * mp.exp(k * mp.mpf(tau0) / al[r]) / al[r]) for k in m.tolist()]))

    def block(r, s):
        return -al[0] * al[1] * al[2] * np.outer(m * f[r], m * f[s]) * np.sqrt(np.outer(m, m)) / (m[:, None] * al[s] + m[None, :] * al[r])
    return m, block(2, 2), np.concatenate([m, m]), np.block([[block(0, 0), block(0, 1)], [block(1, 0), block(1, 1)]])


def levels(top=192):
    print(f"LEVEL BY LEVEL (continuum, one position, ONE side, momenta 0, lengths 1/2 + 1/2; exact for levels < {top})")
    m, s33, m12, s12 = neumann(top, .5)
    for tag, lev, s in (("joining", m, s33), ("opening", m12, s12)):
        npts, rad = 2 * top, np.exp(-6.0 / top)
        ang, mod = [], []
        for k in range(npts // 2 + 1):
            d = (rad * np.exp(2j * np.pi * k / npts)) ** lev.astype(float)
            d = rad ** lev * np.exp(2j * np.pi * ((k * lev) % npts) / npts)
            sg, ld = np.linalg.slogdet(np.eye(len(s)) - (s * d[None, :]) @ s * d[None, :])
            ang.append(np.angle(sg))
            mod.append(ld)
        vals = np.exp(-.5 * (np.array(mod) + 1j * np.unwrap(ang)))
        p = (np.fft.fft(np.concatenate([vals, vals[1:-1][::-1].conj()])).real / npts / rad ** np.arange(npts))[:top]
        cum = np.cumsum(p)
        ks = np.array([5, 11, 23, 47, 95, 190])
        print(f"  {tag}: largest |eigenvalue| of the exponent {np.abs(np.linalg.eigvalsh(s)).max():.4f} (< 1), smallest weight {p.min():.1e}")
        print("     norm^2 below level n, power of n, n = 6 ... 191 doubling:", np.round(np.diff(np.log(cum[ks])) / np.diff(np.log(ks + 1)), 4), "| hand 1/8" + (" - 1/(2 ln)" if tag == "opening" else ""))
        if tag == "opening":
            y = .5 / (.125 - np.diff(np.log(cum[ks])) / np.diff(np.log(ks + 1)))
            print("     logarithm: slope of 1/(2(1/8 - power)) against ln n, must be 1:", np.round(np.diff(y) / np.log(2), 3))
        by = np.cumsum(p * np.exp(np.sqrt(np.arange(top))))
        print("     the same with exp(+sqrt(level)) put by hand:             ", np.round(np.diff(np.log(by[ks])) / np.diff(np.log(ks + 1)), 3), "(runs away)")


if __name__ == "__main__":
    parts = {"fermion": fermion, "fixed_leg": fixed_leg, "boson": boson, "insert": insert, "general": general, "levels": levels}
    for name in sys.argv[1:] or parts:
        parts[name]()
