# ruff: noqa: E501
"""Directed test of relations5.py and relations5_joint.py (seconds). Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE"""

import itertools
import json
import random
from collections import Counter
from fractions import Fraction as Fr

import relations5 as r5
import relations5_joint as rj

rng = random.Random(1)


def q():
    return Fr(rng.randint(-30, 30), rng.randint(1, 9))


def test_identities():
    """Exact, for random charges, contents and hypercharge levels, without imposing any anomaly condition."""
    for _ in range(300):
        c = {t: [q() for _ in range(3)] for t in "QudLe"} | {"h": q()}
        assert r5.identity(c, [(rng.choice(list(r5.KL)), q()) for _ in range(7)], q()) == (0, 0)


def test_one_sign():
    ask, give = r5.one_sign()["kappa: forces, one sign"]["5/3"]
    assert ask > 200 and abs(give) < 5


def test_parity():
    """With one vev the sum of k n and the orders of the down and lepton determinants have the same parity as the signed charges."""
    for _ in range(300):
        p = [(rng.choice(list(r5.KL)), rng.randint(-9, 9)) for _ in range(6)]
        assert (sum(r5.KL[t][0] * v for t, v in p) - sum(r5.KL[t][0] * abs(v) for t, v in p)) % 2 == 0
    assert r5.signs(Counter("QQQdO")) and not r5.signs(Counter("QQQuO")) and not r5.signs(Counter("QTTOO"))


def test_arc():
    """The bound N >= 2 n + spread is what `extra` finds."""
    for N, n, s in itertools.product(range(3, 14), range(1, 6), range(3)):
        if n <= N // 2 and s <= N // 2:
            assert bool(list(rj.extra(N, (0, s), [n]))) == (N >= 2 * n + s), (N, n, s)


def test_solutions():
    """Stored joint solutions: orders, forces, first identity and arcs again."""
    n = 0
    for run in json.loads(rj.DATA.read_text())["runs"]:
        N = run["N"]
        for c, z in run["solutions"].items():
            f = rj.full(N, z["q"], z["u"], z["d"], *(z["extra (b, a)"][t] for t in "Qdu"))
            assert [list(v) for v in f] == [z["masses up"], z["down"]]
            assert r5.slack_miss(list(zip(c, z["orders"], strict=True)), z["ln(1/x)"], run["factor"])[0] <= 0.401
            K = sum(r5.KL[t][0] * p for t, p in z["signed charges of the extra masses"])
            assert (K - sum(z["signed charges of the lepton masses"]) + sum(z["q"]) + sum(z["d"])) % N == 0
            assert all(N >= 2 * abs(p) + max(z["q"]) - min(z["q"]) for t, p in z["signed charges of the extra masses"] if t == "Q")
            n += 1
    print("solutions checked", n)


if __name__ == "__main__":
    for name, f in list(globals().items()):
        if name.startswith("test_"):
            f()
            print("ok", name)
