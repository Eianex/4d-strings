# ruff: noqa: E501
"""Ceiling with every invariant field on, for the characters kept by lr_protected_survey.py (task lr-protected).

An entry of a mass or Yukawa matrix exists if some term with up to K vevs passes every rule of a2cubed_51_check_rules.py. Each entry gets its own random number,
so the ranks are the largest that any vacuum with this symmetry and terms of up to K vevs can have (F and D can only lower them).
"1": only the singlets of SU(2)_R x U(1)_X on (step 1). "v": the fields chi of step 2 too; the columns count how many chi the first term needs.
One H is kept light at a time (it must have a cubic Q u H with the light phases); H_d and the leptons are the light combinations of L, chosen at random.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE WIDE2.json SURVEY.jsonl OUT.json K NAME[,NAME] [symmetry words] [MAX characters]
"""

import json
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import a2cubed_51_check_rules as ru
import a2cubed_filters_second as se
import lr_protected_survey as sv
import numpy as np

TMP = Path("/tmp/lr/fields")
OPS = {"MQ": "Qb Q", "Mu": "ub u", "Md": "db d", "Me": "eb e", "ML": "H L", "M6": "sixb six", "M8": "octet octet", "M3": "W3 W3", "Yu": "Q u H", "Yd": "Q d L", "Ye": "L L e"}


def fields(name, c):
    """Field list in the format of a2cubed_51_check_fields.json, with se.dump on the model that the survey used."""
    p = TMP / f"{name.replace(':', '_')}.json"
    if not p.exists():
        TMP.mkdir(parents=True, exist_ok=True)
        old, se.study = se.study, lambda key: (None, SimpleNamespace(mod=c.mod, fr=c.fr))
        try:
            se.dump(name, p)
        finally:
            se.study = old
    return ru.Content(p)


def case(name, wide2):
    make = next(m for n, _, m in sv.contents(wide2) if n == name)
    import a2cubed_check_models as cm
    import a2cubed_rank_fields as rf

    keep, old = {}, rf.Fields

    def spy(mod, fr, key):
        keep.update(mod=mod, fr=fr)
        return old(mod, fr, key)
    rf.Fields = spy
    try:
        c = make()
    finally:
        rf.Fields = old
    assert cm and keep
    c.mod, c.fr = keep["mod"], keep["fr"]
    return c


class Ceiling:
    def __init__(self, con, one, chi, k):
        self.c, self.k = con, k
        self.f1, self.f2 = ru.Finder(con, one, (k + 1) // 2), ru.Finder(con, [*one, *chi], (k + 1) // 2)
        self.chi, self.memo = set(chi), {}

    def first(self, legs, k0):
        """(fewest vevs with step 1 only, (fewest vevs, chi among them) with chi on); None if there is no term up to K."""
        key = tuple(sorted(legs))
        if key not in self.memo:
            a = next((n for n in range(k0, self.k + 1) if self.f1.terms(legs, n, True)), None)
            b = None
            if a is None:
                for n in range(k0, self.k + 1):
                    t = self.f2.terms(legs, n)
                    if t:
                        b = (n, min(sum(i in self.chi for i in x) for x in t))
                        break
            self.memo[key] = a, b
        return self.memo[key]


def run(con, c, st, w, e, k, rng):
    """All matrices for one character: orders and ranks."""
    p = e["p"]
    v = c.co @ np.array(e["chi"]) % p
    x = {key: int(v[i]) for key, i in c.top.items()}
    assert set(x) == set(con.top), "numbering"
    one, chi = [con.neutral[z] for z in con.by["1"] if not x[z] and not w[z]], [con.neutral[z] for z in con.by["1"] if not x[z] and w[z]]
    ce = Ceiling(con, one, chi, k)
    m1, m2, orders = {}, {}, {}
    for t, op in OPS.items():
        names = op.split()
        if any(r not in con.by for r in names):
            continue
        legs = ru.legs(con, op)
        shape = tuple(map(len, legs))
        a, b = np.zeros(shape, complex), np.zeros(shape, complex)
        rows = []
        for idx in np.ndindex(*shape):
            z = [legs[j][i] for j, i in enumerate(idx)]
            if sum(x[q] for q, _ in z) % p or (t == "Ye" and idx[0] == idx[1]):
                continue
            g = ce.first([i for _, i in z], 1 if len(z) == 2 else 0)
            r = rng.normal() + 1j * rng.normal()
            if g[0] is not None:
                a[idx] = r
            if g[0] is not None or g[1] is not None:
                b[idx] = r
                rows.append([*map(int, idx), g[0], g[1]])
        m1[t], m2[t], orders[t] = a, b, rows
    h, el = next((a, b) for x0, a, b in c.light(np.array([e["chi"]]), p) if a or b)
    lw = (el + h) % p                                                    # charge of L H_u; an N of the light neutrinos has the opposite one
    nn = [sum(x[z] == q for z in con.by["1"]) for q in range(p)]
    out = {"p": p, "net N": nn[-lw % p] - nn[lw] if lw and p == 3 else None, "h, l": e["h, l"], "chi": e["chi"], "invariant": [len(one), len(chi)]}
    for tag, m in (("1", m1), ("v", m2)):
        out[tag] = ranks(con, m, x, p, e, rng, m2)
    out["orders"] = orders
    return out


def null(a):
    u, s, vh = np.linalg.svd(a)
    return vh[int((s > 1e-9).sum()):].conj().T


def ranks(con, m, x, p, e, rng, full):
    """Extra pairs without mass, and for each H with a cubic top the ranks of the light Yukawas."""
    less = {}
    for t in ("MQ", "Mu", "Md", "Me", "M6", "M8", "M3"):
        if t in m:
            less[t] = min(m[t].shape) - int(np.linalg.matrix_rank(m[t], 1e-9))
    li = {t: null(m["M" + t]) if "M" + t in m else np.eye(len(con.by[t])) for t in "Qude"}
    hs, best = con.by["H"], []
    for j in range(len(hs)):
        yu = np.einsum("ab,ai,bj->ij", m["Yu"][:, :, j], li["Q"], li["u"])
        cubic = any(True for q, _ in con_legs(con, "Q") for u, _ in con_legs(con, "u") if ce_cubic(con, q, u, hs[j]))
        ml = np.delete(m["ML"], j, 0)
        no = min(ml.shape) - int(np.linalg.matrix_rank(ml, 1e-9))
        ll = null(ml)
        ph = np.array([x[z] for z in con.by["L"]])
        hd = -x[hs[j]] % p                                               # H_d has the phase that allows mu with this H_u
        part = ll @ rng.normal(size=ll.shape[1])
        d = np.where(ph == hd, part, 0)
        yd = np.einsum("abc,ai,bj,c->ij", m["Yd"], li["Q"], li["d"], d)
        rest = ll - np.outer(d, d.conj() @ ll) / max(np.vdot(d, d).real, 1e-30)
        ye = np.einsum("abc,ai,cj,b->ij", m["Ye"] - m["Ye"].transpose(1, 0, 2), rest, li["e"], d) if "Ye" in m else np.zeros((3, 3))
        rk = [int(np.linalg.matrix_rank(y, 1e-9)) for y in (yu, yd, ye)]
        best.append({"H_u": list(hs[j]), "cubic top": cubic, "doublet pairs without mass": no, "rank up down lepton": rk})
    best.sort(key=lambda z: (-z["cubic top"], z["doublet pairs without mass"], -sum(z["rank up down lepton"])))
    return {"without mass": less, "H_u": best[:4]}


def con_legs(con, r):
    return [(k, None) for k in con.by[r]]


def ce_cubic(con, q, u, h):
    memo = con.__dict__.setdefault("cub", {})
    if (q, u, h) not in memo:
        memo[q, u, h] = con.allowed([con.comp(q, 0, 1, 1), con.comp(u, 0, -1, 0), con.comp(h, 0, 0, -1)])
    return memo[q, u, h]


def main(wide2, survey, out, k, names, words="B+L,baryon", most=100):
    old = json.loads(Path(out).read_text()) if Path(out).exists() else []
    for name in names.split(","):
        c = case(name, wide2)
        con, st = fields(name, c), sv.Step(c)
        z = next(r for r in map(json.loads, open(survey, encoding="utf8")) if r["name"] == name)
        for r in z["step 1"]:
            w, seen = st.weight(st.rho[r["rho"]]), {}
            for e in r.get("examples", []):
                ty = sv.sc.KNOWN.get((e["p"], *e["h, l"]), "?")
                if not any(a in ty for a in words.split(",")):
                    continue
                v = c.co @ np.array(e["chi"]) % e["p"]
                sig = tuple(sorted((c.name[q], int(v[i]), abs(w.get(q, 0)), round(float(c.a[i] @ c.t), 4)) for q, i in c.top.items()))
                if sig in seen or len(seen) >= int(most):
                    seen[sig] = seen.get(sig, 0) + 1
                    continue
                seen[sig] = 1
                t0 = time.time()
                y = {"name": name, "rho": r["rho"], "level": r["level"], "symmetry": ty} | run(con, c, st, w, e, int(k), np.random.default_rng(0))
                old.append(y)
                print(name, "rho", r["rho"], ty, "net N", y["net N"], y["invariant"], "step 1:", y["1"]["without mass"], y["1"]["H_u"][:2], "| with chi:", y["v"]["without mass"], y["v"]["H_u"][:2], round(time.time() - t0), "s", flush=True)
                Path(out).write_text(json.dumps(old, separators=(",", ":"), default=int) + "\n")
            print(name, "rho", r["rho"], "classes by number of fields of each phase", sorted(seen.values(), reverse=True), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
