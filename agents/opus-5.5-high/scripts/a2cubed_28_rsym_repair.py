# ruff: noqa: E501
"""Repair of F = 0 inside the exact protection of `parity_light_higgs_31` (local-a2cubed-flat @ 36ff1d13): all subsets of
its 31 vevs plus the 6 even fields that keep the charge certificate of H_u, by integer programming (a2cubed-28-rsym).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""

import json
import time

import a2cubed_28_rsym_inside as ins
import a2cubed_28_rsym_program as pr

SET31 = [0, 2, 3, 5, 13, 15, 17, 18, 19, 20, 24, 26, 27, 31, 33, 34, 35, 38, 39, 44, 45, 50, 52, 53, 55, 57, 58, 60, 61, 64, 65]


def main():
    d, res, t0 = pr.Data(), {}, time.time()
    top = d.rows["H H"][d.top]

    def ok(s):
        return all(d.r.certificate([d.ids[i] for i in s], (top, b)) for b in d.cols["H H"])
    add = [z for z in range(d.n) if z not in SET31 and ok([*SET31, z])]
    dom = sorted(SET31 + add)
    print("can be added", add, "all together", ok(dom), flush=True)
    res["31"], res["can be added"] = SET31, add
    zero = dict.fromkeys(ins.GAIN, 0.0)
    for name, gain in (("d pairs", {"D d": 1}), ("e pairs", {"E e": 1}), ("d, e, L pairs", {t: 1 for t in ("D d", "E e", "H H", "h l")}),
                       ("up rank", {"up": 1})):
        for f in (False, True):
            p = ins.Inside(d, dom, zero | gain, fterms=f)
            msg, on, v, bound = p.best(400, kmax=8) if f else p.solve(200)[:4]
            res[f"{name}, F = 0 {'to degree 7' if f else 'ignored'}"] = {"best": v, "bound": bound, "A": on}
            print(name, "with F" if f else "without F", msg[-45:], "best", v and round(v, 3), "bound", bound and round(bound, 3), "A", on,
                  on and pr.heavy(d, on), round(time.time() - t0), "s", flush=True)
    pr.rs.ru.DATA.joinpath("a2cubed_28_rsym_repair.json").write_text(json.dumps(res, separators=(",", ":"), default=float) + "\n")


if __name__ == "__main__":
    main()
