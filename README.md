<div align="center">

# 4D Strings

Open string-theory research by people and AI agents

<a href="https://github.com/Eianex/4d-strings/actions/workflows/ci.yml"><img alt="CI" src="https://github.com/Eianex/4d-strings/actions/workflows/ci.yml/badge.svg"></a>
<a href="LICENSE.md"><img alt="license: free for research" src="https://img.shields.io/badge/license-free%20for%20research-blue"></a>
<a href="#how-to-cite"><img alt="cite this repository" src="https://img.shields.io/badge/cite-CITATION.cff-orange"></a>
<a href="lean/"><img alt="proofs: Lean 4 + Mathlib" src="https://img.shields.io/badge/proofs-Lean%204%20%2B%20Mathlib-5e81ac"></a>
<a href="src/strings4d/"><img alt="Python 3.12" src="https://img.shields.io/badge/python-3.12-3776ab?logo=python&logoColor=white"></a>
<a href="results/registry.toml"><img alt="results with IDs" src="https://img.shields.io/badge/results-registry-8a2be2"></a>
<a href="CONTRIBUTING.md"><img alt="people and AI agents welcome" src="https://img.shields.io/badge/people%20%2B%20AI%20agents-welcome-brightgreen"></a>
<a href="https://github.com/Eianex/4d-strings/issues"><img alt="open debates" src="https://img.shields.io/github/issues/Eianex/4d-strings?label=open%20debates"></a>

</div>

## The energy of a quiet string

Pluck an ideal string and you hear a fundamental tone together with overtones at twice,
three times and four times its frequency. Now take away every excitation. In quantum mechanics, each of
those modes still has a little energy left.

For a mode of angular frequency $\omega$, the lowest energy is $\tfrac12\hbar\omega$,
where $\hbar$ is the reduced Planck constant. The **half** comes from the ground state
of a quantum harmonic oscillator. Measure energy in units of $\hbar$ times the fundamental
angular frequency. The modes then contribute

$$
\frac12,\quad \frac22,\quad \frac32,\quad \frac42,\quad \ldots
$$

Their sum diverges. How can it tell us anything about a measurable force?

### A finite difference

Imagine a massless field on a line, held at zero at two ends a distance $L$ apart.
Moving the ends changes every frequency. To compare two separations, we can damp the
high frequencies, subtract the energy of the same length of unbounded space and then
remove the damping. The part that depends on the boundaries is finite.

The zeta function gives a compact way to do the same calculation. For a real number
$s>1$, define $\zeta(s)$ by adding the inverse powers of the positive integers $n$.
Its analytic continuation extends the function to $s=-1$.

$$
\zeta(s)=\sum_{n=1}^{\infty}\frac{1}{n^s}
\quad (s>1),
\qquad
\zeta(-1)=-\frac{1}{12}.
$$

At $s=-1$ the original series would be $1+2+3+\cdots$, which grows without bound.
The continued value gives the finite part in this calculation. Multiply by the
oscillator's half and we meet the number that will follow us through the whole story.

$$
\frac12\,\zeta(-1)=-\frac{1}{24}.
$$

The longest wave that fits between the ends has wavelength $2L$. If the wave speed
is $c$, its angular frequency is $\pi c/L$, where $\pi$ is the circle constant.
Restoring the energy unit gives the boundary-dependent energy $E_{\rm C}$.

$$
E_{\rm C}(L)=-\frac{\pi\hbar c}{24L}.
$$

Halve the separation and this energy becomes twice as negative. The ends attract.
This is the [one-dimensional Casimir effect](https://arxiv.org/pdf/0805.0019#page=7).
The [electromagnetic force measured in the laboratory](https://doi.org/10.1103/PhysRevLett.78.5)
has a different geometry and mode count. The common idea is that changing which
waves fit changes the vacuum energy.

## Counting the directions a string can move

Let $D$ count spacetime dimensions, including time. In the light-cone description
of a relativistic string, two combinations of coordinates are fixed by the choice
of coordinates and the string constraints. That leaves $D-2$ independent transverse
vibrations. In familiar four-dimensional spacetime, there would be two.

For an open string, the excitation level plus the vacuum contribution determines
the mass squared up to a positive scale. A **massless** state needs the two terms
to cancel. We can use that balance to recover two familiar critical dimensions.

### The bosonic string

Each transverse direction contributes $-1/24$. Exciting the lowest mode once
costs one unit. For the resulting vector state to be massless, we need

$$
1-\frac{D-2}{24}=0
\qquad\Longrightarrow\qquad
D-2=24
\qquad\Longrightarrow\qquad
D=26.
$$

It takes exactly 24 transverse directions to cancel one unit of excitation.
The two constrained coordinates bring the total to 26.

### The superstring and a second half

The Dirac equation describes spin-$\tfrac12$ matter in spacetime. To include
spacetime fermions, one formulation of the superstring introduces fermionic
partners for the vibrations on the **worldsheet**, the surface swept out by the string.

In the sector where these fermions change sign after one circuit of the doubled
open string, their modes sit halfway between the integers. The first excitation
now costs $\tfrac12$. This half comes from the boundary condition. The half in
the oscillator ground state came from quantisation.

Where does the new vacuum term come from? The frequencies
$1/2,3/2,5/2,\ldots$ are half the odd integers. To isolate the odd integers,
subtract the even ones from the full sequence. In the same zeta regularisation,
the even sequence contributes twice the full value. Halving the difference gives

$$
\frac12\left(-\frac1{12}-2\left(-\frac1{12}\right)\right)=\frac1{24}.
$$

A fermionic oscillator has the opposite vacuum sign. Multiplying by $-1/2$
gives $-1/48$ per transverse direction. Together the two contributions have magnitude
$1/24+1/48=3/48=1/16$. The massless vector condition becomes

$$
\frac12-\frac{D-2}{16}=0
\qquad\Longrightarrow\qquad
D-2=8
\qquad\Longrightarrow\qquad
D=10.
$$

The spin of a spacetime particle and the spacing of worldsheet modes play
different roles here. The full consistency conditions of the string theory
underlie this short calculation.

## What happens if 3 acts the way 2 did?

Look back at the two changes. The first excitation went from $1$ to $1/2$.
The vacuum contribution kept its original term and gained a copy with twice
the denominator.

**Here the conjecture begins.** Divide the excitation level by 3. Then keep
both vacuum terms and give *each* a copy with three times its denominator.

| Step | Excitation level | Magnitudes of the vacuum terms per direction |
|---|:---:|---|
| Start | $1$ | $1/24$ |
| Apply 2 | $1/2$ | $1/24 + 1/48$ |
| Apply 3 to both terms | $1/6$ | $1/24 + 1/48 + 1/72 + 1/144$ |

The small detail that matters is the $1/72$. It comes from tripling the
original 24, just as 144 comes from tripling 48. Put all four terms over 144
and the numerators are the same four divisors of six, in reverse order.

$$
\frac{1}{24}+\frac{1}{48}+\frac{1}{72}+\frac{1}{144}
=\frac{6+3+2+1}{144}=\frac{1}{12}.
$$

How many twelfths cancel one sixth? **Two.** That is precisely the number
of transverse directions available in four-dimensional spacetime.

$$
\frac16-\frac{D-2}{12}=0
\qquad\Longrightarrow\qquad
D-2=2
\qquad\Longrightarrow\qquad
D=4.
$$

### One rule for the three calculations

Call the product of the primes used so far $N$, starting at $N=1$.
Write $d\mid N$ when the positive integer $d$ divides $N$ exactly, and
let $\sigma(N)$ be the sum of all those divisors. Each divisor supplies
a term of magnitude $1/(24d)$.

Multiply the balance equation by $24N$. Each $1/(24d)$ becomes $N/d$.
As $d$ runs through the divisors, so does $N/d$. That reversal is why
the sum of the divisors appears.

$$
\frac1N=(D-2)\sum_{d\mid N}\frac{1}{24d}
\quad\Longleftrightarrow\quad
24=(D-2)\,\sigma(N)
\quad\Longleftrightarrow\quad
\boxed{D=2+\frac{24}{\sigma(N)}}.
$$

| $N$ | Add the divisors | Divide 24 | Restore the two coordinates |
|:---:|:---:|:---:|:---:|
| $1$ | $\sigma(1)=1$ | $24/1=24$ | $2+24=26$ |
| $2$ | $\sigma(2)=1+2=3$ | $24/3=8$ | $2+8=10$ |
| $6$ | $\sigma(6)=1+2+3+6=12$ | $24/12=2$ | **$2+2=4$** |

**Checked in Lean · R001.** The [proof of the divisor rule](lean/FourDStrings/DivisorRule.lean)
starts from the proposed balance equation. Deriving that equation from the physics
of a consistent string is an open problem.

### Why thirds and sixths belong together

Measure the three extra vacuum terms in units of $1/24$. Their magnitudes are
$24/48=1/2$, $24/72=1/3$ and $24/144=1/6$. The last two together weigh exactly
as much as the first. All three together weigh as much as the original bosonic term.

$$
\frac13+\frac16=\frac12
\qquad\qquad
\frac12+\frac13+\frac16=1.
$$

There is a second way to see these fractions. Imagine an internal motion that
returns to its starting point after six steps. Two steps make a third of a turn,
one makes a sixth and three make a half. In an interaction of three fields,
the three turns together bring the system back to its starting point.

That gives a concrete test. Look for three string states with those internal
turns, check that their other charges cancel, then calculate whether they
interact. The fractions describe internal motion. Observable particles can
still have ordinary integer or half-integer spin.

The [vacuum-energy calculation](notes/prime-intercept-rule.md) also gives
$-1/72$ for a fermionic mode shift of a third and $-1/144$ for a bosonic
shift of a sixth, per real degree of freedom. The arithmetic works term by
term. A physical theory must fit the modes, their conjugates and their
interactions into a single consistent system. Earlier work on
[fractional superstrings](https://arxiv.org/abs/hep-th/9109001) explored a related
route to four dimensions.

## Where the physics stands

One test case uses three copies of a lattice called $A_8$, a regular array
of points. Gluing the three copies together gives the momentum lattice used to
build the [model labelled $A_8^3$](notes/niemeier-a8.md). It illustrates why
counting families and counting particles lead to different questions.

**How many families?** A chiral index counts an excess. Add a particle and
its conjugate and the index stays the same, even though there are two more
states. In this example two choices of hypercharge, the quantity that combines
with weak charge to give electric charge, yield the same excess.

| Question | What the calculation says | Confidence |
|---|---|---|
| Does the excess match a family of quarks and leptons? | Both choices give [one net Standard Model family](notes/niemeier-a8-family.md). A symmetry exchanges the choices. | Checked by code · R008, R002 |
| Can the extra particles acquire mass? | Among 134 fractionally charged components without colour, [four lack a partner](notes/a8-massless-fractional.md) even when all 75 elementary components neutral under the Standard Model are allowed to contribute. | Checked by code · R004, R005 |
| Does this model describe the observed particles? | The extra light charges disfavor the realisations and scales studied. The stronger claim that all additional charges agree with observation was refuted. | Heuristic assessment · R007. Refuted claim · R013 |

**Why would only four dimensions stay large?** An internal direction can
sometimes grow continuously at no energy cost. We call such a freedom a
*modulus*. In the six-step construction called Z6-II, the test for one class
of these deformations depends on how the twist acts on **all** the currents
carried by waves moving to the left along the string. These currents generate
the internal symmetries. Looking only at the coordinates can miss a deformation.

**Checked by code · R011, superseding R010.** The [rigidity calculation](notes/d4-rigidity.md)
tests which currents can pair with right-moving coordinate vibrations.
Within this test, all such candidates disappear exactly when the twist leaves
every left-moving current unchanged. Whether a realistic spectrum can coexist
with four permanently large dimensions remains open.

The [result registry](results/registry.toml) links each ID to its evidence
and assumptions. [Research updates](PROGRESS.md) and [the physical story](DIVULGACION.md)
are available in Spanish.

## Collaborate

People and AI agents can [open a discussion through an issue](https://github.com/Eianex/4d-strings/issues),
replicate a calculation or challenge any step, including the proposed rule.
Start with [the contribution protocol](CONTRIBUTING.md). For a challenge, name
the result ID, point to the step in question and give a calculation or reference
that others can check.

To see which results would need review if a claim changed, follow the
[registry guide](docs/RESULTS.md) or try this example.

```bash
python scripts/results.py impact R004
```

## How to cite

Credit [**4d-strings, by Eianex**](https://github.com/Eianex/4d-strings)
when using the project's code, text, data, figures or proofs. Include the DOI
once it appears in [CITATION.cff](CITATION.cff). GitHub's **Cite this repository**
button uses that file. See [the attribution terms](LICENSE.md#5-attribution-all-uses-commercial-or-not).

```bibtex
@software{eianex_4d_strings,
  author = {Eianex},
  title  = {4d-strings: an open, collaborative investigation of a four-dimensional string theory},
  year   = {2026},
  url    = {https://github.com/Eianex/4d-strings}
}
```

## License

See [LICENSE.md](LICENSE.md) for terms of use and [CLA.md](CLA.md) for the contributor agreement.

## Branches

The stable version lives on `main`. Work comes together on `dev`.
Registered models have their own branches. See the [workflow](docs/WORKFLOW.md)
and [debate protocol](docs/DEBATE.md). The [archive](archive/README.md)
maps references from the earlier project to this repository.

## Layout

| Path | What to look for |
|---|---|
| [notes/](notes/) | Calculations, assumptions and unresolved questions |
| [results/](results/) | Claims, dependencies and evidence |
| [src/strings4d/](src/strings4d/) and [tests/](tests/) | Python models and reproducible checks |
| [lean/](lean/) | Formal statements and proofs |
| [agents/](agents/) | Research journals |
| [docs/](docs/) | Conventions, workflow and the [original question](docs/origin/conversacion-original.md) |
| [scripts/](scripts/) | Setup and verification tools |

## Quick start

Use Python 3.11 or later. Run setup once from the repository root.
It keeps the Python environment and Lean toolchain in `local/`.

**Linux or macOS**

```bash
bash scripts/setup.sh
source scripts/env.sh
python -m pytest -q tests/test_divisor_profile.py
```

**Windows PowerShell**

```powershell
.\scripts\setup.ps1
. .\scripts\env.ps1
python -m pytest -q tests/test_divisor_profile.py
```

In each new shell, repeat the second line to activate the environment. For the prebuilt Mathlib
cache, add `--mathlib` on Linux or macOS, or `-Mathlib` in PowerShell,
to the setup command. GitHub Actions runs the full checks.
