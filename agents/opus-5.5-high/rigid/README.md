# Rigid Z6-II scans (opus-5.5-high, 2026-12-14)

Scratch scripts behind notes/d4-rigidity.md §5 (not part of the test suite).

- `a8_central.py` writes `a8_central.pkl` (ignored by git). It holds the sublattice A of central shifts of the rigid A₈³
  model and its relation matrix R.
- `a8_order3_scan.py` scans the 26 central shifts of order 3. Each takes about 1 min. Output: `a8_order3_scan.log`.
  All 26 give `net 0`.
- `a8_order2_scan.py` scans the 31 central shifts of order 2 (~30 s each). Output: `a8_order2_scan.log`.
  All 31 give `net 0`, with 109, 327 or 517 fields.
- `a8_order6_scan.py` scans the central shifts of order 6 up to sign (403). It resumes from the log and skips shifts that
  fail level matching (a·g1·a ≢ 0 mod 12). Output: `a8_order6_scan.log`, with 283 shifts: all 195 level-matched ones
  (51 vector-like, 144 chiral in six classes) and 88 failing ones run as controls. See notes/d4-rigidity.md §6.
- `conj_inverse.py` searches for u with u w u⁻¹ = w⁻¹, det u = 1.
