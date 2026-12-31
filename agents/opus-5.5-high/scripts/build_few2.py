"""build-few2: how many weak-charged spares may sit at the size v of the scalars for the forces to meet; the gate on the stored contents; the best string with its symmetry vacuum.
Commands: hand (written before the gate).  Stored lists of build_deep.py in $NOSUSY13."""
import collections
import itertools
import json
import sys

import build_color as K
import build_deep as B
import build_nosusytop as N
import build_tie6 as T6
import numpy as np

C = collections.Counter
MS = 2.9e17


def off(e, n6=0, pairs=(0, 0, 0), scal=(0, 0, 0), ms=.1, light=1e9, under=0, big=1):
    """distance 1/a SU(4) - 1/a weak at the string scale.  n6 sextets under M_R (under: how many still under it), pairs: coefficient (weak, SU(4), right) of the spares at v = e Ms, scal: of the scalars at ms x Ms, (6,2,2) at e^3 Ms"""
    K.ABOVE |= {"p": np.array(pairs, float), "s": np.array(scal, float)}
    K.BELOW |= {"p": np.zeros(3), "s": np.zeros(3)}
    r = K.stair([("big", big, big, MS * e**3), ("six", n6, under, light), ("p", 1, 0, MS * e), ("s", 1, 0, MS * ms)])
    return None if r is None else (r[3] - r[2], r[0])


def hand():
    for e in (.06, .17, .3, .5):
        z = off(e)[0]
        print(f"e {e}: nothing at v, no light sextet: off {z:+.2f} | one light (6): {off(e, 1)[0] - z:+.2f} (one of them also under M_R at 1e9: {off(e, 1, under=1)[0] - z:+.2f}) | at v, per unit of coefficient: weak {off(e, 0, (1, 0, 0))[0] - z:+.2f}, SU(4) {off(e, 0, (0, 1, 0))[0] - z:+.2f}, right {off(e, 0, (0, 0, 1))[0] - z:+.2f}",
              "| scalars at 0.1 Ms per unit: weak %+.2f, SU(4) %+.2f, right %+.2f" % tuple(off(e, 0, scal=s)[0] - z for s in ((1, 0, 0), (0, 1, 0), (0, 0, 1))))
    print("largest W (weak - SU(4) coefficient of the spares at v) with |off| < 1, by the number of light (6):")
    for e in (.06, .17, .3, .5):
        print(f"  e {e}:", {n: round((1 - off(e, n)[0]) / (off(e, n, (1, 0, 0))[0] - off(e, n)[0]), 1) for n in range(0, 10)})


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
