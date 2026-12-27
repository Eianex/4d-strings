"""Extension of local-larger-groups: every hypercharge of a spectrum, allowed to act on any root.

Colour: one A2 of roots for each simple factor and root length; weak: one root for each simple
factor and length of what is orthogonal to it (all factors are of type A, so these are all the
choices up to the Weyl group). Y in the Cartan directions orthogonal to colour, weak and Tr q,
k_Y <= 26/3, net content exactly three families. The search is `Search` of z3xz6_sib_hyper.py,
complete unless the node limit is hit. Readings with equal fingerprints are listed once.
Families of Y (free directions) are kept as they are found: singlets fix Y there or a U(1) stays.
Run: PYTHONPATH=CHECK_SCRIPTS python FILE SPECTRA OUT NODES NAME,NAME... [T LIFT]
"""

import json
import sys
import time

import numpy as np
import z3xz6_check_content as ct
import z3xz6_sib_hyper as hy
from larger_groups_table import fingerprint


def one_a2(x):
    """[(a, b)]: one A2 for each root length of a simple factor (a + b is a root)."""
    out, n2 = [], np.round((x**2).sum(1), 4)
    for n in np.unique(n2):
        y = x[np.abs(n2 - n) < 1e-3]
        i, j = np.nonzero(np.abs(y @ y.T + n / 2) < 1e-4)
        if len(i):
            out.append((y[i[0]], y[j[0]], round(2 / n)))
    return out


class Spec(hy.Spec):
    def choices(self):
        for _, _, s in self.factors:
            for a, b, k3 in one_a2(s):
                rest = self.root[(np.abs(self.root @ a) < 1e-5) & (np.abs(self.root @ b) < 1e-5)]
                for _, _, z in ct.factors(rest) if len(rest) else ():
                    n2 = np.round((z**2).sum(1), 4)
                    for n in np.unique(n2):
                        yield np.array([a, b, z[np.argmin(np.abs(n2 - n))]]), (k3, round(2 / n))

    def use(self, frame):
        """U(1) space = Cartan directions orthogonal to the frame."""
        p = frame @ self.span.T
        _, _, v = np.linalg.svd(p)
        self.u = v[3:] @ self.span
        self.trace = self.n @ self.q @ self.u.T


def main(spectra, out, limit, names, *tl):
    want, t00 = names.split(","), time.time()
    for line in open(spectra, encoding="utf8"):
        if line[:20].split('"')[3] not in want:
            continue
        d = json.loads(line)
        if tl and [d["torsion"], d["lift"]] != [int(a) for a in tl]:
            continue
        x = Spec(d)
        for frame, lev in x.choices():
            x.use(frame)
            co = [2 * a / (a @ a) for a in frame]
            net = hy.orient(x.entries(co))
            if net is None:
                continue
            t0 = time.time()
            z = hy.Search(net, x.trace, int(limit))
            seen = {}
            for y, f in sorted(z.found, key=lambda s: s[0] @ s[0]):
                yy = y @ x.u
                k = fingerprint(x, frame, yy), len(f)
                seen.setdefault(
                    k, {"kY": round(2 * y @ y, 5), "free": len(f), "Y": yy.tolist(),
                        "dirs": (f @ x.u).tolist()})  # fmt: skip
            row = {
                "model": [d["name"], d["torsion"], d["lift"]],
                "group": " ".join(f"{a}({k})" for a, k, _ in x.factors),
                "levels": lev,
                "a, b, w": frame.tolist(),
                "full": z.full,
                "nodes": z.nodes,
                "readings": list(seen.values()),
            }
            with open(out, "a", encoding="utf8") as g:
                g.write(json.dumps(row) + "\n")
            print(row["model"], row["group"], lev, "nodes", z.nodes, z.full, "found", len(z.found),
                  "distinct", [(r["kY"], r["free"]) for r in seen.values()][:14], len(seen),
                  round(time.time() - t0), "s", flush=True)  # fmt: skip
    print("done", round(time.time() - t00), "s")


if __name__ == "__main__":
    main(*sys.argv[1:])
