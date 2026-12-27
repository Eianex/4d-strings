# ruff: noqa: E501
"""551D40AD725A, character 39: first-code check of points of the task 551d-levers (last step of task 551d-rsym).

point  X.pkl QUOTED.json NAME POINTS.jsonl      their vevs (58 digits, matched by field NAME and by the 22 charges) in our W_R (variant Z0, draw A0, degree 7) in 80 digits:
                                                coefficients compared, V, F, D with their constant (double precision Fayet-Iliopoulos vector) and with the exact one
                                                -trace / 48 pi^2; one line written for real_551d_mp.py cert / checks
neutral X.pkl CERT.json.gz NAME OUT.json [DRAWS]  the odd neutral states at a certified point: charge under the unbroken U(1), Goldstone directions of the hidden roots removed in
                                                multiprecision, singular values of the Majorana matrix in every charge sector, coupling L H_u N of the massless ones
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE COMMAND ...
"""

import json
import sys

import a2cubed_alist_walk as aw
import b565_walk as bk
import climb_551d as cl
import mpmath as mp
import numpy as np
import real_551d as rl
import real_551d_mp as rm


def point(path, quoted, name, out):
    c = json.load(open(quoted))
    f = c["fields (order of every list; name = (multiplet, component), 22 lattice charges)"]
    d, m, p = rl.build(path, "Z0", "A0", 7)
    keys = [str(a) for a in d["keys"]]
    assert [z["name"] for z in f] == keys and (np.array([z["charges"] for z in f]) == np.asarray(d["charges"])).all(), "field dictionary"
    y = [mp.mpc(mp.mpf(a), mp.mpf(b)) for a, b in c["points"][name]["v (re, im)"]]
    v = np.array([complex(z) for z in y])
    coef = rl.tz.sharp(m)
    x = np.asarray(m.x)
    ours = {tuple((int(i), int(r[i])) for i in np.flatnonzero(r)): rm.mpc(z) for r, z in zip(x, coef, strict=True)}
    theirs = {tuple(map(tuple, e)): mp.mpc(mp.mpf(a), mp.mpf(b)) for e, (a, b) in zip(c["W"]["exponents"], c["W"]["coefficients"], strict=True)}
    print(name, "| field names and charges agree | monomials ours, theirs, common", len(ours), len(theirs), len(ours.keys() & theirs.keys()), "largest difference of a coefficient",
          mp.nstr(max(abs(ours[k] - theirs[k]) for k in ours.keys() & theirs.keys()), 3))
    integer = rm.integer_d(d)
    for label, ig in (("exact 48 pi^2", integer), ("their Q and constant", None)):
        sy = rm.System(x, [rm.mpc(z) for z in coef], m.Q, m.xi, m.op, ig)
        if ig is None:
            sy.q = [[mp.mpf(a) for a in row] for row in c["D: Q (field, direction)"]]
            sy.xi = [mp.mpf(a) for a in c["D: xi, 58 digits (sum of Q |v|^2 at the stored point of the source)"]]
        V, rf, rd, _, neq = sy.measure(y)
        if ig is None:                                                   # as in their file: the D term along the unbroken U(1) (rounding noise of Q) is dropped
            f_, _, dd, _, oo = sy.parts(y)
            u = [mp.mpf(a) for a in c["D: direction of the unbroken hidden U(1) (no field of the support is charged; Q along it is rounding noise of 1e-17)"]]
            nu = mp.sqrt(sum(a * a for a in u))
            al = sum(a * b for a, b in zip(u, dd, strict=True)) / nu
            V2 = sum(abs(z) ** 2 for z in f_) + sum((b - al * a / nu) ** 2 for a, b in zip(u, dd, strict=True)) / 2 + sum(abs(z) ** 2 for z in oo)
            print("   their convention (D along the unbroken U(1) dropped): V", mp.nstr(V2, 3))
        print(f"   {label}: V {mp.nstr(V, 3)} relative F {mp.nstr(rf, 3)} D {mp.nstr(rd, 3)} F equations with a term {neq}, fields on {sum(z != 0 for z in y)}, largest vev {float(max(abs(z) for z in y)):.3f}")
    with open(out, "a") as h:
        h.write(json.dumps({"tag": f"levers {name}", "degree": 7, "variant": "Z0", "wdraw": "A0", "solved": True, "start": "s551d_levers_points_quoted.json @ ebc38b6c", "v": [[z.real, z.imag] for z in v.tolist()]}) + "\n")


def neutral(path, file, name, out, draws=6):
    rec, sy, y, keys = rm.stored(file, name)
    d, m, p = rl.build(path, rec["variant"], rec["wdraw"], rec["degree"], show=False)
    on = np.array([z != 0 for z in y])
    q, tr, T = rm.integer_d(d)
    s, vt = np.linalg.svd(np.asarray(d["Q"])[on])[1:]
    null = vt[int((s > 1e-9 * s[0]).sum()):]
    assert len(null) == 1, "one unbroken U(1) expected"
    c = bk.ce.pr.Vac(d["key"]).ru
    ch = (np.asarray(c.q) @ T) @ null[0]
    ch = np.round(ch / np.abs(ch[np.abs(ch) > 1e-9]).min()).astype(int)
    odd = [c.neutral[k] for k in c.by["1"] if d["parity"][k]]
    qn = ch[odd]
    gold = [[sum(a[i, j] * y[j] for j in np.flatnonzero(a[i])) for i in range(a.shape[0])] for a in d["vec N"]]
    gold = [g for g in gold if mp.sqrt(sum(abs(z) ** 2 for z in g)) > mp.mpf("1e-30")]
    gq = [sorted({int(qn[i]) for i, z in enumerate(g) if abs(z) > mp.mpf("1e-30")}) for g in gold]
    res = {"point": rec["name"], "odd N by charge +1, -1, 0": [int((qn == a).sum()) for a in (1, -1, 0)], "Goldstone directions": len(gold), "their charges": gq}
    tm = rm.Terms(d, p, y)
    for law in "AB":
        cl.law(law)
        for seed in range(100, 100 + int(draws)):
            p.draw(np.random.default_rng(seed))
            rl.so.cut(p, d, rec["degree"])
            t = tm.tensors(p.c)
            nn = t["MN"] + t["MN"].T
            ph = d["phase"]
            ml = t["ML"]
            u = rm.svd(ml[np.ix_(p.oh, p.ol)])[0]
            hu = rm.conj(u[:, p.ol.size - 1])
            la, lb = p.r["L"] != ph["Hu"], p.co["L"] == ph["L"]
            yn = np.einsum("abc,ai,b->ic", t["yn"], rm.null(ml[np.ix_(la, lb)], 3), hu)
            row = {}
            blocks = {"charged": np.flatnonzero(qn != 0), "neutral": np.flatnonzero(qn == 0)}
            cross = max([abs(nn[i, j]) for i in blocks["charged"] for j in blocks["neutral"]], default=mp.mpf(0))
            for lab, idx in blocks.items():
                g = [[z[i] for i in idx] for z in gold if any(abs(z[i]) > mp.mpf("1e-30") for i in idx)]
                pr, eaten = rm.complement(g, len(idx))
                a = pr.T @ nn[np.ix_(idx, idx)] @ pr
                w = rm.svd(a)
                sv = [float(z) for z in w[1]]
                top = max(sv)
                zero = [i for i, z in enumerate(w[1]) if z < rm.ZERO * top]
                vec = pr @ rm.conj(w[2]).T
                cp = [mp.sqrt(sum(abs(sum(yn[a_, idx[b]] * vec[b, i] for b in range(len(idx)))) ** 2 for a_ in range(3))) for i in zero]
                row[lab] = {"states": len(idx) - eaten, "eaten": eaten, "exactly massless": len(zero), "their coupling to L H_u": [float(f"{float(z):.3g}") for z in cp], "Dirac mass GeV": [float(f"{float(z) * aw.VH:.3g}") for z in cp],
                            "lightest with mass, GeV": [float(f"{z * aw.MS:.3g}") for i, z in sorted(enumerate(sv), key=lambda q: q[1]) if i not in zero][:3]}
                if zero and lab == "neutral":
                    w2 = [abs(vec[b, zero[0]]) ** 2 for b in range(len(idx))]
                    best = np.argsort([-float(z) for z in w2])[:4]
                    names = [k for k in c.by["1"] if d["parity"][k]]
                    row[lab]["fields of the massless neutral state (weight)"] = [[str(names[idx[b]]), round(float(w2[b]), 3)] for b in best]
            row["largest charged-neutral mass entry (must be 0)"] = float(cross)
            res[f"law {law} draw {seed}"] = row
            print(law, seed, json.dumps(row), flush=True)
    print({k: v for k, v in res.items() if not k.startswith("law")})
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    a = sys.argv[1:]
    {"point": point, "neutral": neutral}[a[0]](*a[1:])
