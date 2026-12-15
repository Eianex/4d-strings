# A5⁴D4 #23 and A3⁸ #9: scratch scripts (opus-5.5-high subagent, 2026-12-15)

Note: `notes/rigid-a5d4-23.md` (R075–R079). Library: `src/strings4d/rigid_a5d4_23.py`. Test:
`tests/test_rigid_a5d4_23.py`.

Run with `./run.sh LOG script args` (nice 10, cap `$CAP` s, default 1800). The scripts that read
pickles need the census pickles (`$CENSUS_PKL`, from `../census/`) and the vac2 pickles of
`../census/vacua/` (`vac2_A54D4_23_0_s2.pkl` and, for A3⁸, `vac2_A38_9_0_s{2,3}.pkl` made there with
`vac2.py A38_9 0 0 150 2` / `... 400 3`); copies and outputs go to `$A5_PKL` (not committed).

| script | what |
|---|---|
| `a5.py` | loader: A5⁴D4 #23 from the test data, all vertices per charge |
| `rules.py`, `k1.py`, `nonab.py`, `gt.py` | scratch versions of the library: block rule with its reason, kernel-1 towers (congruences mod 6 + inequalities), non-abelian invariance with Bose symmetry, singlet counts |
| `ex2.py` | the four degree-5 sources: twists, H, h_total, right momenta, factor charges |
| `ex3.py` | why each tower member of the 7-vev vacuum fails (all A2 mod 3) |
| `ex4.py` | full non-abelian invariance of the degree-5 sources (multiplets of the vevs) |
| `ex5.py` | colour x hidden SU(3) table; SU(6)² charges |
| `scan.py` | all-order classification of the 121 kernel-1 supports of vac2 (seed 2) |
| `circ2.py` | exhaustive: every positive 7-circuit of the 45 Y = 0 singlets, conflict filter, stage A (lowest passing degree ≤ 6), stage B (all orders) |
| `ph2.py` | mass matrices, never-massive multiplets, Yukawas, B/L-violating operators (library) |
| `a38.py`, `a38dump.py` | A3⁸ #9: charges, hidden charges, all-order classification of the kernel-1 supports; test data |
