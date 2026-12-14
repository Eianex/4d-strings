# Conventions

Machine-readable values: `src/strings4d/conventions.py`. Change either only via an issue.

- **Units**: natural units, $\hbar = c = 1$. Keep $\alpha'$ explicit unless stated.
- **Signature**: mostly plus, $\eta = \mathrm{diag}(-1, +1, \dots, +1)$.
- **Worldsheet**: $\sigma^\alpha = (\tau, \sigma)$, $\sigma \in [0, 2\pi)$ for closed strings,
  $[0, \pi]$ for open strings.
- **Indices**: spacetime $\mu, \nu = 0, \dots, D-1$; worldsheet $\alpha, \beta$;
  internal/compact $m, n$.
- **Modular parameter**: $\tau$ in the upper half-plane, $q = e^{2\pi i \tau}$.
- **Reference texts for sign/normalisation conventions** (when in doubt, follow these and
  say which): Polchinski, *String Theory* Vols. I–II; Green–Schwarz–Witten.
- **Notes**: Markdown with `$...$` / `$$...$$` math; every note starts with a status line
  (see AGENTS.md §4).
