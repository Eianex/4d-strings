# ruff: noqa: E501
"""build-nolock: the best point (first of close 10 0) with other sizes of the values and other endings for the eights of SU(8); the anomaly of the string"""
import pickle

import build_nolock as B

M = B.Mother(10)
_r, d, e, _t, lk = pickle.load(open(B.D + "good10.pkl", "rb"))[0]
s = B.NoSusy(M, d, *e).spectrum()
print("string", M.V, "row", M.row, "2 d", [(2 * x).tolist() for x in d], "signs", e, "lock", lk, "| group", [(n, w) for n, _, w in s.G], "| tachyon", s.tachyon(), "gravitini", s.gravitino(), "| fermions, scalars, vectors", [len(s.out[k][0]) for k in "fsv"], "| anomaly (violation, trace, c)", B.anomaly(s), flush=True)
old = B.strong
for nm, b8 in (("SU(8) strong as computed", 26.), ("eights heavy at the string", 1e9), ("eights light down to MR", 1e-9), ("b of SU(8) 20", 20.), ("b of SU(8) 29", 29.)):
    B.strong = lambda r, p, MR, MS, b8=b8: old(r, p, MR, MS, b8)
    print("==", nm, flush=True)
    B.close(10, 0, 0, 3, 0, 1, "0.17,0.3,0.6,1" if b8 == 26. else "0.6")
