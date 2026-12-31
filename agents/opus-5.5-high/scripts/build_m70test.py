# ruff: noqa: E501, E701, E702, E731, E741, B023
r"""build-m70test: what the top asks of the light content  (report build-m70test.md)

n complete extra families 5 + 5bar at M, superpartners and second Higgs at m_S, one octet and one weak triplet whose masses make the three forces meet at the string.
Starts at the string with y_t = c g (c = sqrt 2) and falls to M_t: two loops (forces and top, bottom, tau), extra matter in the forces and in the g^4 terms of the Yukawa couplings; no coupling of the extra matter to the top.
Machinery below m_S, matching and Higgs mass: build_topbottom.py.  Brake: formula of build_brake / build_m70two (one hidden SU(N) under two copies of ours).

brake : 1/alpha asked by each hidden force;   control : n = 0 without octet and triplet against build-topbottom;   pushes : what each error and choice moves
table : the 3 x (1 + 4 x 5) points, with the marks written before;   below, high : looked at afterwards, a share below 1 and heavier superpartners
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_m70test.py <command>
"""
import json
import sys

import build_topbottom as T
import numpy as np
from scipy.optimize import brentq

L, PI, R2, MP = T.L, np.pi, 2**0.5, 2.435e18
OUT = T.ROOT / "agents/opus-5.5-high/data/build_m70test.json"
B0 = np.array([33 / 5, 1, -3.0])
ADD = {"five": (np.array([1.0, 1, 1]), np.array([[7 / 15, 9 / 5, 32 / 15], [3 / 5, 7, 0], [4 / 15, 0, 34 / 3]])),      # one 5 + 5bar = pair D + pair of doublets
       "octet": (np.array([0, 0, 3.0]), np.diag([0, 0, 54.0])), "triplet": (np.array([0, 2.0, 0]), np.diag([0, 24.0, 0]))}
CG4 = np.array([[13 / 15, 3, 16 / 3], [7 / 15, 3, 16 / 3], [9 / 5, 3, 0]])                                              # 2 (sum of Casimirs) of the three legs of y_t, y_b, y_tau


def rhs(db, dB):
    def f(t, z):
        g = z[:3] ** 2; r = T.mssm(t, z); r[:3] += L * z[:3] * g * (db + L * (dB @ g)); r[3:] += L * L * z[3:] * (CG4 @ (db * g * g)); return r
    return f


def drop(z, s, ms, th, n=60):
    """from the string s down to ms; th = [(mass, kind, number)]"""
    cuts = sorted({min(max(m, ms), s) for m, _, _ in th} | {ms}, reverse=True); hi = s
    for lo in cuts:
        if lo >= hi: continue
        on = [(k, a) for m, k, a in th if m < hi * (1 - 1e-12)]
        db = sum((a * ADD[k][0] for k, a in on), np.zeros(3)); dB = sum((a * ADD[k][1] for k, a in on), np.zeros((3, 3)))
        z = T.rk(rhs(db, dB), np.log(hi), np.log(lo), z, max(8, int(n * np.log(hi / lo) / 25))); hi = lo
    return z


LAST = {}


def fall(ms, n=0, M=1e16, tb=2.0, c=R2, meet=True, a3=T.A3, et=0.0, gaug=None, rough=1e-5):
    """top mass and what goes with it for a share tan b.  gaug: mass of gauginos and higgsinos below m_S, only in the forces (one loop)"""
    key = (ms, n, M, meet); G, mt, lo, lt, yb, ye = LAST.get(key, (np.full(3, 0.7 + 0.03 * n), 172.0, 27.0, 26.0, 0.02, 0.02)); be = np.arctan(tb); k = 0
    fix = np.array([2 / 5, 2, 2]) * np.log(ms / gaug) / 8 / PI**2 if gaug else np.zeros(3)                               # wino, gluino, higgsino pair
    if gaug: fix[1] = (4 / 3 + 2 / 3) * np.log(ms / gaug) / 8 / PI**2
    for k in range(300):                                                                                                                       # noqa: B007
        g = (G[1] + G[2]) / 2 if not meet else G.mean(); s = 5.27e17 * R2 * g; th = [(M, "five", n)] * (n > 0) + ([(np.exp(lo), "octet", 1), (np.exp(lt), "triplet", 1)] if meet else [])
        x = drop(np.r_[G, c * g, yb, ye], s, ms, th); z = T.match(mt, ms, a3, T.MB); z[:3] = (1 / z[:3] ** 2 - fix) ** -0.5
        if not np.isfinite(x).all(): return None
        new = (1 / G**2 + 1 / z[:3] ** 2 - 1 / x[:3] ** 2); d = np.zeros(2)
        if meet:                                                                                                                                # move the two masses until weak and colour equal hypercharge
            d = np.array([(new[2] - new[0]) * 8 * PI**2 / 3, (new[1] - new[0]) * 8 * PI**2 / 2]); lo -= 0.7 * d[0]; lt -= 0.7 * d[1]; new = np.full(3, new[0])
        if (new <= 0).any(): return None
        new = new**-0.5; yb *= z[4] / (x[4] * np.cos(be)); ye *= z[5] / (x[5] * np.cos(be)); want = x[3] * np.sin(be) * (1 + et)
        top = T.grid(ms, a3, T.MB)[0].x[-1]; q = lambda m: T.match(m, ms, a3, T.MB)[3] - want; t1 = brentq(q, 60, min(300, top), xtol=2e-3) if q(60) * q(min(300, top)) < 0 else np.nan
        if np.isnan(t1): return None
        ok = abs(new - G).max() < rough and abs(t1 - mt) < 0.01 and abs(d).max() < 1e-3; G, mt = 0.3 * G + 0.7 * new, t1
        if ok: break
    LAST[key] = (G, mt, lo, lt, yb, ye)
    return dict(top=float(mt), share=float(tb), alpha=float(4 * PI / G.mean() ** 2), each=(4 * PI / G**2).tolist(), octet=float(np.exp(lo)), triplet=float(np.exp(lt)), s=float(s), ytS=float(x[3]), g3S=float(x[2]), yb=float(yb / (c * g)), turns=k)


def point(ms, n=0, M=1e16, mh=T.MH, mix=0.0, least=1e-4, **kw):
    """share from the Higgs mass (tan b between 1 and 40; least = its lowest logarithm); off = Higgs mass that is too much when even 1 is too heavy"""
    def f(w):
        r = fall(ms, n, M, float(np.exp(w)), **kw)
        if r is None: raise ArithmeticError
        return T.higgs(r["top"], np.exp(w), ms, kw.get("a3", T.A3), mix) - mh
    try:
        a, b = f(least), f(np.log(40))
        w, off = (least, a) if a > 0 else (np.log(40), b) if b < 0 else (brentq(f, least, np.log(40), xtol=4e-3), 0.0)
        return {**fall(ms, n, M, float(np.exp(w)), **kw), "off": float(off)}
    except ArithmeticError: return None


def scale(x): return 5.27e17 * R2 * np.sqrt(4 * PI / x)
def grav(x, N, P=1.0): return P * scale(x) ** 3 / MP**2 * np.exp(-PI * x / N) * 2 * PI * x / N / np.sqrt(x / 4 / PI)
def asked(m, N, P=1.0): return brentq(lambda x: np.log(grav(x, N, P) / m), 3, 120)


WIDE = {2: 1.3, 3: 2.0, 4: 2.7}
MS = (1e6, 1e7, 1e8)


def brake():
    for N in (2, 3, 4): print(f"SU({N})", {f"{m:.0e}": round(asked(m, N), 1) for m in MS}, "; hidden matter that gives P = 0.1, 0.01:", {f"{m:.0e}": [round(asked(m, N, p), 1) for p in (.1, .01)] for m in MS})


def control():
    for ms, ref in ((1e6, 180), (1e8, 176)): r = point(ms, meet=False); print(f"n = 0, no octet or triplet, m_S {ms:.0e}: top {r['top']:.1f} (build-topbottom {ref}), share {r['share']:.2f}, 1/alpha of each {np.round(r['each'], 1)}", flush=True)
    r = point(1e7); print("with octet and triplet, 1e7:", {k: (f"{v:.3g}" if isinstance(v, float) else v) for k, v in r.items() if k != "each"}, "each", np.round(r["each"], 3), "; window of build-sixthree, hypercharge alone: about 25, octet and triplet 2-5e12")
    x = np.r_[r["each"]]; z = drop(np.r_[np.sqrt(4 * PI / x), R2 * np.sqrt(4 * PI / x).mean(), 0.01, 0.01], r["s"], 1e7, [(r["octet"], "octet", 1), (r["triplet"], "triplet", 1)], 60); y = drop(np.r_[np.sqrt(4 * PI / x), R2 * np.sqrt(4 * PI / x).mean(), 0.01, 0.01], r["s"], 1e7, [(r["octet"], "octet", 1), (r["triplet"], "triplet", 1)], 400); print("steps 60 against 400:", abs(z - y).max())


def mark(r, ms):
    N = {k: round(r["alpha"] - asked(ms, k), 1) for k in WIDE}; return dict(top_ok=bool(abs(r["top"] - T.MT) <= 4), higgs=r["off"] <= 2, brake=[k for k in WIDE if abs(N[k]) <= WIDE[k]], sure=r["alpha"] >= 5, far=N)


def table(only=None):
    D = json.loads(OUT.read_text()) if OUT.exists() else {}
    for ms in MS if only is None else (float(only),):
        for n in range(5):
            for M in ((1e16,) if n == 0 else (ms, 1e10, 1e12, 1e14, 1e16)):
                r = point(ms, n, M)
                if r is None: print(f"m_S {ms:.0e} n {n} M {M:.0e}: blows up", flush=True); D[f"{ms:.0e} {n} {M:.0e}"] = None; continue
                q = mark(r, ms); D[f"{ms:.0e} {n} {M:.0e}"] = {**r, **q}
                print(f"m_S {ms:.0e} n {n} M {M:.0e}: top {r['top']:.1f} share {r['share']:.2f} Higgs off {r['off']:+.1f} 1/alpha {r['alpha']:.1f} octet {r['octet']:.0e} triplet {r['triplet']:.0e} y_t, g3 at m_S {r['ytS']:.3f} {r['g3S']:.3f} | passes", [k for k in ("top_ok", "higgs", "sure") if q[k]], "brake SU", q["brake"], q["far"], flush=True)
    OUT.write_text(json.dumps(D, indent=1) + "\n")


def below():
    """looked at after the table: a share below 1 allowed (down to 0.7), for the points where a share of 1 gives a Higgs too heavy"""
    D = json.loads(OUT.read_text())
    for k, r in list(D.items()):
        if " " not in k or r is None or r["off"] <= 0: continue
        ms, n, M = float(k.split()[0]), int(k.split()[1]), float(k.split()[2]); r = point(ms, n, M, least=np.log(0.7))
        if r is None: print(k, "no solution", flush=True); continue
        q = mark(r, ms); D["below"] = D.get("below", {}) | {k: {**r, **q}}; print(f"m_S {ms:.0e} n {n} M {M:.0e}: share {r['share']:.2f} top {r['top']:.1f} Higgs off {r['off']:+.1f} 1/alpha {r['alpha']:.1f} brake SU", q["brake"], q["far"], "ALL" if q["top_ok"] and q["higgs"] and q["sure"] and q["brake"] else "", flush=True)
    OUT.write_text(json.dumps(D, indent=1) + "\n")


def high(only=None):
    """looked at after the table: which superpartner mass gives the measured top, with a share of 1 or more"""
    for ms in (1e8, 3e8, 1e9, 3e9, 1e10) if only is None else (float(only),):
        for n, M in ((0, 1e16), (3, 1e12)):
            r = point(ms, n, M, least=np.log(0.7)); print(f"m_S {ms:.0e} n {n} M {M:.0e}: top {r['top']:.1f} share {r['share']:.2f} Higgs off {r['off']:+.1f} 1/alpha {r['alpha']:.1f} asked", {N: round(asked(ms, N), 1) for N in WIDE}, flush=True)


def pushes(ms="1e8", n="0", M="1e16"):
    """what moves the top, the Higgs and 1/alpha of one point"""
    a = (float(ms), int(n), float(M)); o = point(*a); A = o["g3S"] ** 2 / 4 / PI / 3 / PI * 6**0.5; print("base", {k: round(o[k], 2) for k in ("top", "share", "off", "alpha")})
    for nm, kw in {"alpha_3 +0.0009": dict(a3=0.1189), "alpha_3 -0.0009": dict(a3=0.1171), "coupling x 0.9": dict(c=0.9 * R2), "coupling x 1.1": dict(c=1.1 * R2), "coupling of one copy, g": dict(c=1.0), "stop mixing in the top +": dict(et=A), "stop mixing in the top -": dict(et=-A), "stop mixing in the Higgs, largest": dict(mix=6.0), "Higgs +2": dict(mh=T.MH + 2), "Higgs -2": dict(mh=T.MH - 2), "gauginos at m_S / 20, forces only": dict(gaug=a[0] / 20), "no octet or triplet": dict(meet=False)}.items():
        LAST.clear(); r = point(*a, **kw); print(f"   {nm:36s}", "no solution" if r is None else {k: round(r[k] - o[k], 2) for k in ("top", "share", "off", "alpha")}, flush=True)


if __name__ == "__main__":
    print("==", *sys.argv[1:], flush=True); globals()[sys.argv[1]](*sys.argv[2:])
