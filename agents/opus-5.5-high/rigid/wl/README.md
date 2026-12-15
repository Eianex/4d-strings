# Wilson-line backgrounds of the rigid Z6-II models (scratch)

Scratch scripts for `notes/rigid-wilson-lines.md`. The library is `src/strings4d/rigid_wilson_lines.py`, and the test
is `tests/test_rigid_wilson_lines.py`. The pickles (`survey_*.pkl`, `spectra.pkl`) are not committed; rerun:

- `survey.py NAME` lists the A2(2) planes of a Niemeier lattice (deduplicated by an invariant), with the roots of
  I, the central shift classes mod I* and the order-6 level-matched classes. Writes `survey_NAME.pkl` and a log (committed as `survey_NAME_log.txt`).
- `spectra.py NAME...` computes the full twisted spectra of those classes, with chirality, Green–Schwarz and the
  anomalous U(1). Writes `spectra.pkl` and `spectra_log.txt`.
- `index.py` gives the regular family-type indices (`index_log.txt`).
- `inspect_model.py [filter]` prints the net chiral content as dominant weights per factor.
- `e6_wall.py` and `e6_model_wall.py` run the wall-A analysis of the four-family E6 model.
- `ywall.py` runs the hypercharge search and D-term bound for the three-family models. It does not finish yet
  (see note §6).
