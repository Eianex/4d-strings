# A charge screen for Standard-Model candidates

*opus-5.5-high, 2026-12-14. Code: `src/strings4d/charge_screen.py`; test: `tests/test_charge_screen.py`.
Status: the criteria are `numerical` once applied. The reading (light fractional charges are excluded)
is `heuristic`.*

The two Standard-Model candidates of the project failed on a check that costs one minute of
computer time and needs no vacuum:

- **E6⁴ left-right coset:** 44 colour singlets with charge ±½ ([niemeier-e6-z6ii.md](niemeier-e6-z6ii.md) §3e).
- **A8³:** 134 fractionally charged singlets at k_Y = 5/3, and 4 of them cannot be paired by any
  SM-neutral vacuum ([a8-massless-fractional.md](a8-massless-fractional.md)). The textbook SU(5)
  hypercharge does not help either, because the twisted sectors are shifted.

`screen(states, basis, y, weak, colour, trace)` takes the massless left-handed weights and returns:

| field | condition to pass |
|---|---|
| `k_y` = 2 Y·Y | 5/3 for gauge unification (sin²θ_W = 3/8 at the string scale) |
| `anomaly` = Y·T | 0 (Y must not be the anomalous U(1)) |
| `fractional` | colour singlets with non-integral Q, quarks off 2t/3; may be non-empty |
| `unpaired` | fractional weights with no partner even if all SM-neutral weights take a vev: must be **empty** |

Here `passes` means k_Y = 5/3, no anomaly and no unpaired weights. A model that passes can still fail on
the vacuum or on masses. A model that fails has light fractional charges in every SM-neutral vacuum.

## Results on the two candidates (`tests/test_charge_screen.py`)

| candidate | k_Y | Y·T | fractional weights | unpaired with all SM-neutral vevs | screen |
|---|---|---|---|---|---|
| A8³, `FIRST`/`SECOND` | 5/3 | 0 | 134 | 4 (Q = ±1/3, ±2/3) | **fails** |
| A8³, SU(5) Y of copy 1 | 5/3 | 8 | 109 | n/a | **fails** (anomalous) |
| E6⁴ left-right, both Y of §3e | 5/3 | 0 (Tr Y) | 110 (±1/2: 44, ±1/6: 60, ±5/6: 6), most charged under hidden groups | **none** | passes |

So the two candidates fail for different reasons:

- **A8³:** fails on charges.
- **E6⁴:** passes the screen. All its fractional weights can in principle be paired, and it fails on the FI vacuum
  instead ([niemeier-e6-z6ii.md](niemeier-e6-z6ii.md) F1).

**Practical notes:**

- For E6, factor 2 is SU(2)_R and enters Y, so it is not hidden.
- The quark doublet that fixes the triality is taken with |Y| = 1/6; a doublet with Y = −1/6 counts as the conjugate.
- With a non-Euclidean frame, pass the pairing matrix as `form`.

**Recommended order for any new candidate:**

1. one net family;
2. `screen`;
3. only then the FI/D/F vacuum.
