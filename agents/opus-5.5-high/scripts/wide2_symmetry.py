# ruff: noqa: E501
r"""Block permutations of L as symmetries of the models (h, s) (task wide-2).

g permutes the simple roots: blocks of one kind go to one another, each with or without its diagram automorphism. If g preserves the
glue code and commutes with nu it is an automorphism of L that commutes with nu. Its action on L*/L = <r1, r2> + <r3> is orthogonal, so it
is r_i -> +-r_i, possibly after exchanging r1 and r2. On the right the same action is made by half turns of the planes (they commute with both twists)
and by the exchange of planes 1 and 2, which fixes theta_R = (1/6, 1/6, -1/3) and inverts phi_R = (1/3, -1/3, 0). So g + (right part) is an
automorphism of the whole lattice that sends the model (h, s) to (g h, g s), or to (g h, -g s) with phi -> phi^-1 if r1 and r2 are exchanged.
The standard lift of nu (trivial on fixed vectors) goes to itself; chi is fixed up to I, so x = 6 h + chi goes to g x + chi - g chi. The three torsions are permuted among themselves.
Appended to the input of the compiled index: for every g (up to nu, the inverse, and equal actions) the images of the classes.
Run: python FILE CASE CASE.txt OUT.txt
"""

import itertools
import sys

import a2cubed_lattices as al
import a2cubed_wide_blocks as wb
import numpy as np


def group(lat):
    """(image of each orbit, 22 x 22 matrix, sign on s)."""
    n = len(lat.kinds)
    words = {tuple(x) for x in al.span3(lat.code).tolist()}
    orbs, _ = lat.fixed_checks()
    kind = [lat.kinds[o[0]] + ("s" if len(o) == 2 else "o" if lat.sign[o[0]] < 0 else "f") for o in orbs]
    two = [i for i, o in enumerate(orbs) if len(o) == 2]
    out = []
    for p in itertools.permutations(range(len(orbs))):
        if any(kind[i] != kind[j] for i, j in enumerate(p)):
            continue
        for sw in itertools.product((0, 1), repeat=len(two)):
            pi, t = [0] * n, dict(zip(two, sw, strict=True))
            for i, a in enumerate(orbs):
                b = orbs[p[i]]
                for x, y in zip(a, b[::-1] if t.get(i) else b, strict=True):
                    pi[x] = y
            for e in itertools.product((1, -1), repeat=len(orbs)):
                s = [0] * n
                for i, a in enumerate(orbs):
                    s[a[0]] = e[i]
                    if len(a) == 2:
                        s[a[1]] = e[i] * lat.sign[a[0]] * lat.sign[pi[a[0]]]
                im = np.zeros_like(lat.code)
                for x in range(n):
                    im[:, pi[x]] = s[x] * lat.code[:, x] % 3
                if not all(tuple(w) in words for w in im.tolist()):
                    continue
                g = np.zeros((22, 22))
                for x, k in enumerate(lat.kinds):
                    for u, v in enumerate(range(al.RANK[k]) if s[x] == 1 else al.FLIP[k]):
                        g[lat.off[x] + u, lat.off[pi[x]] + v] = 1
                assert np.array_equal(g @ lat.nu, lat.nu @ g)
                m = lat.cls(lat.R @ g)
                assert not m[:2, 2].any() and not m[2, :2].any() and m[2, 2]
                diag = bool(m[0, 0])
                assert (m[0, 1] == 0 and m[1, 0] == 0 and m[1, 1]) if diag else (m[1, 1] == 0 and m[0, 1] and m[1, 0])
                out.append((p, g, 1 if diag else -1))
    return out


def locate(q, x, y):
    """Orbit.locate for many pairs at once."""
    k, x = wb.index(x, q.mh)
    x = x.copy()
    while True:
        par = q.parent[k]
        todo = np.flatnonzero(par != 100)
        if not len(todo):
            break
        for j in np.unique(par[todo]):
            i = np.flatnonzero(par == j)
            x[i], y[i] = x[i] @ q.gens[j] + q.off[j], y[i] @ q.gens[j]
        k, x = wb.index(x, q.mh)
    s, out = wb.index(y, q.ms)[0], np.zeros(len(k), np.int64)
    for h in np.unique(q.hid[k]):
        i = np.flatnonzero(q.hid[k] == h)
        out[i] = q.smap[h][s[i]]
    return out


def images(case):
    lat, orbits = case.lat, case.orbits
    memo, seen, res = {}, {}, []
    gs = group(lat)
    for p, g, sg in gs:
        maps = []
        for i, o in enumerate(orbits):
            q = orbits[p[i]]
            m = lat.ip(o.X @ g, q.X) @ np.linalg.inv(q.g)
            c = np.round(m).astype(np.int64)
            assert np.abs(m - c).max() < 1e-6
            d = lat.ip((lat.chi - lat.chi @ g)[None], q.X) @ np.linalg.inv(q.g)
            shift = np.round(d).astype(np.int64)[0]
            assert np.abs(d - shift).max() < 1e-6
            key = i, p[i], sg, c.tobytes(), shift.tobytes()
            if key not in memo:
                memo[key] = locate(q, o.x @ c + shift, sg * (o.y @ c))
                few = range(0, len(o.x), 997)
                assert all(memo[key][j] == q.locate(o.x[j] @ c + shift, sg * (o.y[j] @ c)) for j in few)
                assert np.array_equal(np.sort(memo[key]), np.arange(len(o.x)))
            maps.append(memo[key])
        inv = [orbits[p[i]].sym["inverse"][m] for i, m in enumerate(maps)]
        a, b = (p, *(m.tobytes() for m in maps)), (p, *(m.tobytes() for m in inv))
        if a in seen or b in seen:
            continue
        seen[a] = 1
        res.append((p, maps))
    return len(gs), res


def main(ic, src, out):
    lat = list(al.cases().values())[int(ic)]
    case = wb.Case(lat)
    n, res = images(case)
    print(ic, lat.kinds, "group", n, "different actions up to the inverse", len(res), f"{al.memory():.0f} MB", flush=True)
    text = open(src, encoding="utf8").read().rstrip("\n").split("\n")
    text += [f"autperm {len(res)} {len(case.orbits)}"] + [" ".join(map(str, p)) for p, _ in res]
    index, extra = [[0] * len(case.orbits) for _ in res], []
    for k in range(len(case.orbits)):
        ids = {}
        for a, (_, m) in enumerate(res):
            index[a][k] = ids.setdefault(m[k].tobytes(), len(ids))
        extra += [f"automap{k} {len(ids)} {len(case.orbits[k].x)}"] + [" ".join(map(str, np.frombuffer(b, res[0][1][k].dtype))) for b in ids]
    text += [f"autindex {len(res)} {len(case.orbits)}"] + [" ".join(map(str, r)) for r in index] + extra
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        fo.write("\n".join(text) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
