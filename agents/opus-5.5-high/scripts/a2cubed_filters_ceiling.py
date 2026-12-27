# ruff: noqa: E501
"""Ceiling test: every field that the symmetry leaves invariant on at once at |v| = V, all terms with up to K vevs, random coefficients (a2cubed-filters-91).

F = 0 and D = 0 can only make it worse, except by a cancellation. Per character that is D-flat with a cubic top: extra pairs lighter than 1e-10, Yukawa
singular values with the light states, and mu. Characters with the same line are counted together. Medians of 7 draws.
Run: python FILE KEY P K [V = 0.2] [names of symmetries, comma] [most different numbers of invariant fields per symmetry = 4]
"""

import json
import sys
from collections import Counter
from pathlib import Path

import a2cubed_filters_all as al
import a2cubed_filters_minimum as mi
import a2cubed_filters_protect as pr

OUT = Path(__file__).resolve().parents[1] / "data" / "a2cubed_filters_ceiling.json"


def main(key, p, k, size=0.2, names="", most=4):
    p, k, size = int(p), int(k), float(size)
    v = pr.Vac(key)
    c, seen, rows = v.c, Counter(), []
    good = json.loads((OUT.parent / "a2cubed_filters_all.json").read_text())[key]["symmetries"]
    flat = {n: [q["chi"] for a, q in s.items() if a.startswith("D = 0") and "top" in a] for n, s in good.items()}
    for chi, h, el in al.characters(c, p):
        name = al.TYPE.get((p, h, el))
        if not name or name not in (names or name).split(",") or not any(chi.tolist() in q for q in flat.get(name, [])):
            continue
        val, even = al.even(c, chi, p)
        net = sum(1 if val[i] == el else -1 if val[i] == -el % p else 0 for _, i in c.neutral) if p == 3 else 0
        if seen[name, net, len(even)] or sum(1 for q in seen if q[:2] == (name, net)) >= int(most):
            seen[name, net, len(even)] += 1
            continue
        seen[name, net, len(even)] += 1
        kq = next(q for q in range(p) if sum(val[c.top[t]] == q for t in c.top if c.name[t] == "Q") - sum(val[c.top[t]] == -q % p for t in c.top if c.name[t] == "Qb") == 3)
        hu = next(t[2] for t in v.cubic if (val[c.top[t[0]]], val[c.top[t[1]]], val[c.top[t[2]]]) == (kq, (-h - 4 * kq) % p, (h + 3 * kq) % p))
        s = {"phases": {str(z): int(val[i]) for z, i in c.top.items()}, "p": p, "H_u": hu}
        x = mi.spectrum(v.ru, s, {v.ru.neutral[a]: size for a, _ in even}, k)
        m = x["masses, medians"]
        zero = {o: sum(t < 1e-10 for t in z) - (o == "H L" and m["mu"][0] < 1e-10) for o, z in m.items() if o != "mu"}
        r = {"symmetry": name, "net": int(net), "invariant": len(even), "K": k, "|v|": size, "without mass": {o: n for o, n in zero.items() if n}, "mu": m["mu"][0], "Yukawas": x["Yukawas, medians"], "masses": m}
        rows.append(r)
        print(key, {a: b for a, b in r.items() if a != "masses"}, flush=True)
    d = json.loads(OUT.read_text()) if OUT.exists() else {}
    d[f"{key} Z{p} K{k} v{size}"] = rows
    OUT.write_text(json.dumps(d, separators=(",", ":")).replace('}],"', '}],\n"') + "\n")
    print("characters", dict(seen))


if __name__ == "__main__":
    main(*sys.argv[1:])
