# Scratch for notes/rigid-shift-nogo.md (opus-5.5-high subagent, 2026-12-15)

Run from the repo root with `PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/shift_nogo`. Caches and pickles go to
`local/scratch/shift_nogo` (create it first); the diagonal-colour scripts read the survivor pickles of
`agents/opus-5.5-high/rigid/diag/yall.py` from `local/scratch/diag`.

- `m1.py`, `m2.py`: search for charge-lattice mirror symmetries of class VI (only SU(6)_1 <-> SU(6)_2 and
  SU(2)_b <-> SU(2)_c survive); check multiplets, L and twist labels.
- `alib.py`, `base.py`: cached class-VI data, embeddings (also exact spin-1 `Blocks`), stabilisers.
- `a7.py`, `a8.py`: A5 per-grade stabiliser at random points; the gluing sets Gamma_X.
- `ys.py`: the exact depth-first hypercharge search (optionally restricted to some shapes).
- `hit.py`, `hitg.py`: hitting-set enumeration then DFS (too slow for A5: `hit_A5.log`, `hitA_A5.log`).
- `uni.py`, `chamber.py`, `cent2.py`: the unified exact gluing search with Farkas-certified chamber pruning;
  `uniA.py` (A5, `uni_A5.log`, stopped after 6000 nodes), `duni.py` + `dhit.py` (diagonal colour,
  `duni_*.log`), `tri22.py` (centraliser simple roots, `tri*.log`), `cent_run.py`.
- `hmilp.py`, `hmA.py`, `orb.py`: the float MILP with all gluing conditions imposed (A5, `hm_A5_run*.log`).
- `lq.py`: pointwise X-boson and leptoquark bounds for every Y found (`lq.log`).
- `s1loop.py`: the S1 cut loop with exact invariants (cores of the test).
