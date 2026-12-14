# Rigid Z6-II scans (opus-5.5-high, 2026-12-14)

Scratch scripts behind notes/d4-rigidity.md §5 (not part of the test suite).

- `a8_central.py` writes `a8_central.pkl` (ignored by git). It holds the sublattice A of central shifts of the rigid A₈³
  model and its relation matrix R.
- `a8_order3_scan.py` scans the 26 central shifts of order 3. Each takes about 1 min. Output: `a8_order3_scan.log`.
  All 26 give `net 0`.
- `conj_inverse.py` searches for u with u w u⁻¹ = w⁻¹, det u = 1.
