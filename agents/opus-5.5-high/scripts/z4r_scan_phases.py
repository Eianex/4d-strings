# ruff: noqa: E501
r"""z4r_e16b_phases.py for the scan: when the lift of the half turn comes out with W phase 1/6 or 5/6 (it then contains a 120 degree rotation, a known
symmetry), its cube is used: same exchange of fields, W phase 1/2. The comparison with plane_exchange_action.py that follows is unchanged (task z4r-scan).
Run: python FILE KEY OUT.pkl
"""

import sys
from fractions import Fraction as Fr

import z4r_e16b_phases as zp


class Cubed(zp.Lift):
    def fields(self):
        img, ph, w = super().fields()
        if w in (Fr(1, 6), Fr(5, 6)):
            print("lift with W phase", w, ": cubed")
            ph = [(2 * ph[i] + ph[j]) % 1 for i, j in enumerate(img)]
            w = (3 * w) % 1
        return img, ph, w


if __name__ == "__main__":
    zp.Lift = Cubed
    zp.main(*sys.argv[1:])
