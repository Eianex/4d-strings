"""Baryon and lepton number violation of the light fields in given sets of content 5 (a2cubed-5).

Random coefficients (modulus 1/3 to 3) for every real term up to KMAX vevs; vevs at a random D = 0 point, either of the
size the Fayet-Iliopoulos term fixes, |v|^2 = x M_s^2 / (48 pi^2) with sum x q = -Tr q, or with the largest set to eps.
Light fields = null spaces of the mass matrices. Operators in units of 1/M_s; triplet exchange -B (M^T)^+ A.
Run: python FILE FIELDS SET.json [KMAX] [DRAWS]
"""

import itertools
import json
import sys
from math import comb, pi, sqrt

import a2cubed_5_evaluate as ev
import a2cubed_5_lib as lib
import numpy as np


class Couple:
    def __init__(self, d, on, h, kmax):
        self.z = ev.Set(d, on, h, kmax)
        self.d, self.h, o = d, h, d.of
        half = (kmax + 1) // 2
        while comb(len(on) + half - 1, half) > 60000:
            half -= 1
        self.pool = lib.Pool(d, half, sorted(on))
        k = min(kmax, 2 * half)
        two = itertools.combinations
        self.bases = {
            "udd": [(u, a, b) for u in o["u"] for a, b in two(o["d"], 2)],
            "QLd": [(q, x, a) for q in o["Q"] for x in o["L"] for a in o["d"]],
            "LLe": [(a, b, e) for a, b in two(o["L"], 2) for e in o["e"]],
            "QQdb": [(*q, a) for q in itertools.combinations_with_replacement(o["Q"], 2) for a in o["db"]],
            "uedb": [(u, e, a) for u in o["u"] for e in o["e"] for a in o["db"]],
            "QdL": [], "Qu": [(q, u, h) for q in o["Q"] for u in o["u"]],
            "QQQL": [(*q, x) for q in itertools.combinations_with_replacement(o["Q"], 3) if len(set(q)) > 1
                     for x in o["L"]],
            "uude": [(*u, a, e) for u in two(o["u"], 2) for a in o["d"] for e in o["e"]],
        }
        self.t = {n: {b: [(j, tuple(m)) for j, x in enumerate(self.pool.terms(b, k)) for m in x.tolist()]
                      for b in bs} for n, bs in self.bases.items()}

    def low(self):
        out = {}
        for n, t in self.t.items():
            c = {}
            for b, x in t.items():
                if x:
                    c.setdefault(min(k for k, _ in x), []).append(b)
            out[n] = {k: len(v) for k, v in sorted(c.items())}
        return out

    def tensor(self, name, v, rng):
        out = {}
        for b, x in self.t[name].items():
            if x:
                out[b] = sum(3 ** rng.uniform(-1, 1) * np.exp(2j * pi * rng.random()) * np.prod([v[i] for i in m])
                             for _, m in x)
        return out

    def draw(self, rng, eps=None):
        d, on, o = self.d, self.z.on, self.d.of
        x = ev.point(d, on, rng)
        size = np.sqrt(x / 48) / pi if eps is None else eps * np.sqrt(x / x.max())
        v = dict(zip(on, size * np.exp(2j * pi * rng.random(len(x))), strict=True))
        m, null = {}, {}
        for n in ("Q", "d", "e", "L"):
            m[n] = self.z.matrix(n, v, rng)
            u, s, _ = np.linalg.svd(m[n])
            r = int((s > 1e-12 * s[0]).sum())
            r = min(r, len(s) - (n == "L") - (n == "e"))  # one light Higgs pair; one e pair is eaten
            null[n] = u[:, r:].conj()
            m[n + " masses"] = s
        at = {n: {i: k for k, i in enumerate(o[n])} for n in o}
        nq, nd, nl = null["Q"], null["d"], null["L"]
        nu = np.eye(3)

        def full(name, shape, pos):
            t = np.zeros(shape, complex)
            for b, z in self.tensor(name, v, rng).items():
                for p in pos(b):
                    t[p] = z
            return t

        A = full("QQdb", (6, 6, 9), lambda b: [(at["Q"][b[0]], at["Q"][b[1]], at["db"][b[2]]),
                                              (at["Q"][b[1]], at["Q"][b[0]], at["db"][b[2]])])
        B = full("QLd", (6, 9, 12), lambda b: [(at["Q"][b[0]], at["L"][b[1]], at["d"][b[2]])])
        C = full("udd", (3, 12, 12), lambda b: [(at["u"][b[0]], at["d"][b[1]], at["d"][b[2]])])
        C = C - C.transpose(0, 2, 1)
        E = full("uedb", (3, 5, 9), lambda b: [(at["u"][b[0]], at["e"][b[1]], at["db"][b[2]])])
        LL = full("LLe", (9, 9, 5), lambda b: [(at["L"][b[0]], at["L"][b[1]], at["e"][b[2]])])
        LL = LL - LL.transpose(1, 0, 2)
        D3 = full("QQQL", (6, 6, 6, 9), lambda b: [(*(at["Q"][i] for i in p), at["L"][b[3]])
                                                  for p in itertools.permutations(b[:3])])
        inv = np.linalg.pinv(m["d"].T, rcond=1e-13)  # 12 x 9
        ne = null["e"][:, -3:]
        a = np.einsum("ijc,ip,jq->pqc", A, nq, nq)
        b = np.einsum("ilr,ip,lx->pxr", B, nq, nl)
        ex = np.einsum("pqc,rc,sxr->pqsx", a, inv, b)
        c = np.einsum("urs,sp->urp", C, nd)
        eu = np.einsum("uec,ex->uxc", E, ne)
        ex2 = np.einsum("uxc,rc,wrp->uxwp", eu, inv, c)
        for i in range(3):
            ex2[i, :, i] = 0  # colour: two different u
        up = full("Qu", (6, 3), lambda b: [(at["Q"][b[0]], at["u"][b[1]])])
        out = {
            "udd": np.abs(np.einsum("urp,rq->uqp", c, nd)).max(),
            "QLd": np.abs(np.einsum("pxr,rq->pxq", b, nd)).max(),
            "LLe": np.abs(np.einsum("abe,ap,bq,ex->pqx", LL, nl, nl, ne)).max(),
            "QQQL direct": np.abs(np.einsum("ijkl,ip,jq,kr,lx->pqrx", D3, nq, nq, nq, nl)).max(),
            "QQQL triplets": np.abs(ex).max(),
            "uude triplets": np.abs(ex2).max(),
            "lightest d pair": m["d masses"][-1],
            "largest vev": size.max(),
            "smallest vev": size.min(),
        }
        out["up"] = np.linalg.svd(nq.T @ up @ nu, compute_uv=False)
        return out, m


def main(fields, path, kmax=6, draws=100):
    d = lib.Data(fields)
    with open(path, encoding="utf8") as fo:
        s = json.load(fo)
    on = [d.at[tuple(v)] for v in s["vevs"]]
    c = Couple(d, on, d.at[tuple(s["H_u"])], int(kmax))
    print("lowest orders over all fields, {order: number}:", c.low())
    for eps in (None, 0.1, 0.2):
        rng = np.random.default_rng(0)
        r = [c.draw(rng, eps)[0] for _ in range(int(draws))]
        print("size", "FI" if eps is None else eps)
        for k in r[0]:
            if k == "up":
                print("  up", ["%.1e" % v for v in np.median([x[k] for x in r], 0)])
            else:
                q = np.quantile([x[k] for x in r], (0.16, 0.5, 0.84))
                print("  ", k, " ".join("%.1e" % v for v in q))
    assert sqrt(4) == 2


if __name__ == "__main__":
    main(*sys.argv[1:])
