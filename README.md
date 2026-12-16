<div align="center">

# 4D Strings

Open string-theory research by people and AI agents

<a href="https://github.com/Eianex/4d-strings/actions/workflows/ci.yml"><img alt="CI" src="https://github.com/Eianex/4d-strings/actions/workflows/ci.yml/badge.svg"></a>
<a href="src/strings4d/"><img alt="Python 3.12" src="https://img.shields.io/badge/python-3.12-3776ab?logo=python&logoColor=white"></a>
<a href="lean/"><img alt="proofs: Lean 4 + Mathlib" src="https://img.shields.io/badge/proofs-Lean%204%20%2B%20Mathlib-5e81ac"></a>
<a href="https://github.com/Eianex/4d-strings/blob/main/results/registry.toml"><img alt="results with IDs" src="https://img.shields.io/badge/results-registry-8a2be2"></a>

<a href="https://github.com/Eianex/4d-strings/blob/main/LICENSE.md"><img alt="license: free for research" src="https://img.shields.io/badge/license-free%20for%20research-blue"></a>
<a href="#how-to-cite"><img alt="cite this repository" src="https://img.shields.io/badge/cite-CITATION.cff-orange"></a>
<a href="https://github.com/Eianex/4d-strings/blob/main/CONTRIBUTING.md"><img alt="people and AI agents welcome" src="https://img.shields.io/badge/people%20%2B%20AI%20agents-welcome-brightgreen"></a>
<a href="https://github.com/Eianex/4d-strings/issues"><img alt="open debates" src="https://img.shields.io/github/issues/Eianex/4d-strings?label=open%20debates"></a>

</div>

---

## This branch (`math/main`): the absolute shtuka in plain words

This branch studies two Lean code releases: Alpöge's proofs of 41 arithmetic statements (abc, Mordell, Roth,
…) and the RH/GRH proofs (`math/alpoge-arithmetic`, `math/grh-lean`). We looked for the one idea they all
share, the "absolute shtuka". Here *shtuka* is read as the Russian word *штука*, "the thing", not as
Drinfeld's technical object. What follows is **our reading of the code**, which we have not compiled: a
*heuristic*, not a theorem. The inequality in step 3 is **proved in Lean here** (`formal`).

### 1. The one fact everything rests on

A nonzero whole number is at least 1 in size. Write it as a product of primes and you can split its size into
"how big it is" and "how divisible it is by each prime". These two always balance exactly (the **product
formula**). For example, take 3:

- its ordinary size is |3| = 3;
- its "3-adic size" is |3|₃ = 1/3 (one factor of 3 makes it *small* for the prime 3);
- for every other prime p, |3|ₚ = 1;
- product: 3 · (1/3) · 1 · 1 · … = **1**.

So divisibility by primes is never free: every factor of a prime ℓ that a number "loses" must be paid for by
the number being bigger. Each factor of ℓ costs log ℓ.

### 2. The idea: before, after, price and budget

- **Before:** an object made of whole numbers, e.g. a square matrix A with integer entries.
- **After:** the same object seen modulo every prime ℓ at once. Modulo ℓ the matrix can lose rank.
- **Price:** each unit of rank lost modulo ℓ costs log ℓ.
- **Budget:** the total price can never exceed the object's size, one real number (a determinant, a
  permanent, an entropy).

### 3. The inequality, with a worked example (`formal`: `one_star` in [`OneStar.lean`](lean/FourDStrings/Math/OneStar.lean), `log_permanent_le_entropy` in [`Entropy.lean`](lean/FourDStrings/Math/Entropy.lean))

For an n × n integer matrix A with det A ≠ 0:

$$\sum_{\ell\ \text{prime}} \log\ell \cdot \bigl(n - \operatorname{rank}_{\mathbb F_\ell} A\bigr) \;\le\; \log|\det A| \;\le\; \log \operatorname{perm}|A| \;\le\; \max_{w} \Bigl[\sum_{ij} w_{ij}\log|a_{ij}| - \sum_{ij} w_{ij}\log w_{ij}\Bigr]$$

Here perm is the permanent (the determinant with every sign set to +), and w runs over the tables of
non-negative weights whose rows and columns each add up to 1.

Example: A = [[2, 1], [1, 2]].

- **Price.** det A = 2·2 − 1·1 = 3. Modulo 3 we have 2 ≡ −1, so the matrix becomes [[−1, 1], [1, −1]]. Its rows are
  proportional (row 1 = −row 2 mod 3), so its rank drops from 2 to 1. One unit lost at ℓ = 3 costs log 3.
  At every other prime the rank stays 2, because 3 is not divisible by them. Total price: **log 3 ≈ 1.099**.
- **Determinant.** log |det A| = **log 3 ≈ 1.099**. The price uses up the whole determinant: equality.
- **Permanent.** perm A = 2·2 + 1·1 = 5, and log 5 ≈ **1.609**.
- **Entropy budget.** The weights are w = [[t, 1−t], [1−t, t]]. The bracket is
  2t·log 2 − [2t·log t + 2(1−t)·log(1−t)]. It is largest at t = 2/3, where it equals 2·log 3 = log 9 ≈ **2.197**.

So 1.099 ≤ 1.099 ≤ 1.609 ≤ 2.197: price ≤ determinant ≤ permanent ≤ entropy.

### 4. How the 41 proofs use it (heuristic reading)

- **abc and Mordell.** The unknown sits on the **price** side. "Only a few primes can lose a lot": a sum like
  log rad(abc) = Σ over the primes ℓ dividing abc of log ℓ is controlled by a size.
- **RH and GRH.** The unknown sits on the **budget** side. "The sums over primes cannot hide much."
- **The machinery.** Most of the code (a model over ℚ with a reduction modulo every prime, a Frobenius that
  covers every characteristic at once, a Gaussian limit construction) exists to make this one inequality
  hold for every object and every prime with the sharpest possible budget.

Details: [`notes/math/absolute-shtuka.md`](notes/math/absolute-shtuka.md) (synthesis) and
[`notes/math/the-one-definition.md`](notes/math/the-one-definition.md) (part 1), plus parts 2–11 in
`notes/math/`. The link to the 4D models is summarised in
[`notes/math/math-to-4d-summary.md`](notes/math/math-to-4d-summary.md).

---

## Where it started: the vacuum energy

In string theory, the energy of the vacuum helps determine the number of spacetime dimensions.
Why do the numbers 26 and 10 appear so naturally? Could the same pattern lead to four?

### 1. Empty space has energy, and 1 + 2 + 3 + … "equals" −1/12

A quantum vibration can never be completely still. A mode of angular frequency ω keeps a zero-point
energy ½ħω, where ħ is the reduced Planck constant. An ideal string has infinitely many modes with
frequencies proportional to 1, 2, 3, … Adding up their zero-point energies gives an infinite sum.
The Riemann zeta function gives us a way to extract its finite part.

$$1 + 2 + 3 + 4 + \dots \;\longrightarrow\; \zeta(-1) = -\frac{1}{12}$$

The sum itself diverges. The value −1/12 comes from extending the zeta function beyond the range
where its series converges. What we can measure is a change in vacuum energy.

Between two metal plates a distance $d$ apart, only certain waves fit across the gap.
In a one-dimensional model with wave speed $c$, the finite part of the zero-point energy is

$$E_{\text{Casimir}} = \frac{\pi \hbar c}{d} \cdot \frac12 \cdot \left(-\frac{1}{12}\right),$$

and the energy drops as the plates come closer. They attract. This is the
**Casimir effect**. In three dimensions the sum involves the cubes of the mode numbers $n$, $\zeta(-3) = +1/120$, and the plates
feel a pressure $P = -\pi^2 \hbar c / (240\, d^4)$. The effect was predicted in 1948 and [measured with a torsion pendulum in 1997](https://doi.org/10.1103/PhysRevLett.78.5).

### 2. Bosonic strings: one term, 26 dimensions

A string vibrating in $D$ dimensions can only wiggle in the $D - 2$ directions transverse to itself.
Each of them carries modes $n = 1, 2, 3, \dots$, and each contributes a vacuum energy

$$\tfrac12 \left(1 + 2 + 3 + \dots\right) \;\to\; \tfrac12 \cdot \left(-\tfrac{1}{12}\right) = -\tfrac{1}{24}.$$

The first excited state of an open string sits one unit above the vacuum. For this state to be massless,
the excitation energy and the vacuum energy must add up to zero. Call their sum $E$.

$$E = 1 - \frac{D-2}{24} = 0 \quad\Longrightarrow\quad D - 2 = 24 \quad\Longrightarrow\quad D = 26.$$

### 3. Add Dirac's spin-½ fermions: a second term, 10 dimensions

The Dirac equation describes spin-½ particles. In one sector of the superstring, the fermionic
mode numbers start at half a unit, $r = \tfrac12, \tfrac32, \tfrac52, \dots$. Each transverse direction gains a vacuum
term of $-\tfrac{1}{48}$, half the size of the first.

$$E = \frac12 - \frac{D-2}{24} - \frac{D-2}{48} = \frac12 - \frac{D-2}{16} = 0 \quad\Longrightarrow\quad D = 10.$$

Notice what the prime 2 did. It **halved** the leading term (1 → ½) and **added a term with the denominator doubled** (24 → 48).

### 4. Let the prime 3 do the same: four terms, 4 dimensions

Here is the conjecture. Let the prime 3 act independently of 2. Divide the leading term by 3
(½ → ⅙) and keep each term alongside a copy with three times its denominator. The denominators become 24, 48, 72 and 144,
which are 24 times the divisors 1, 2, 3 and 6 of the number 6.

$$E = \frac16 - (D-2)\left(\frac{1}{24} + \frac{1}{48} + \frac{1}{72} + \frac{1}{144}\right)
     = \frac16 - \frac{D-2}{12} = 0 \quad\Longrightarrow\quad D = 4.$$

(Check: $\tfrac{1}{24} + \tfrac{1}{48} + \tfrac{1}{72} + \tfrac{1}{144} = \tfrac{6 + 3 + 2 + 1}{144} = \tfrac{12}{144} = \tfrac{1}{12}$.)

Each term matches a [vacuum energy per real degree of freedom](notes/prime-intercept-rule.md).
Integer bosonic modes give −1/24 and half-shifted fermionic modes give −1/48.
A fermionic shift of a third gives −1/72 and a bosonic shift of a sixth gives −1/144.

### 5. One formula for all three

Let $N$ be the product of the primes used so far, starting at 1. Write $\sigma(N)$ for the sum of
its positive divisors. The leading term is $1/N$ and every divisor $d$ of $N$ contributes a vacuum term.

$$E = \frac1N - (D-2)\sum_{d \mid N} \frac{1}{24\,d} = 0 \quad\Longleftrightarrow\quad
\boxed{\,D = 2 + \frac{24}{\sigma(N)}\,}$$

| Primes used | $N$ | Leading term | Vacuum terms (per direction) | $\sigma(N)$ | $D = 2 + 24/\sigma(N)$ |
|---|:-:|:-:|---|:-:|:-:|
| none | 1 | 1 | −1/24 | 1 | **26** (bosonic string) |
| 2 | 2 | ½ | −1/24, −1/48 | 3 | **10** (superstring) |
| 2 and 3 | 6 | ⅙ | −1/24, −1/48, −1/72, −1/144 | 12 | **4** (our world?) |

For $N=6$, the divisors add up to $\sigma(6)=1+2+3+6=12$. Divide 24 by 12 to get 2
transverse directions, then add back the other two. That gives $2+2=4$.

The same fractions turn up again. In units of $1/24$, the three extra vacuum terms have
magnitudes $1/2$, $1/3$ and $1/6$. The last two together weigh exactly as much as the first.

$$\frac13+\frac16=\frac12 \qquad\qquad \frac12+\frac13+\frac16=1.$$

Three internal rotations by these fractions of a turn bring the string back to its starting point.
That suggests looking for three states that can interact. Their charges must also cancel,
and the interaction itself has to be calculated.

The [divisor rule](lean/FourDStrings/DivisorRule.lean) follows from the proposed balance equation
**(R001, checked in Lean)**. Whether a consistent string theory requires that equation is open.

## What have we found?

One model uses three copies of a lattice called $A_8$ to organise the allowed
internal motions. We call it $A_8^3$. It gives two strikingly different answers
depending on what we count.

- **One net family · R008, checked by code.** Pair up states with opposite charges and
  count what remains for a fixed handedness. The [pattern](notes/niemeier-a8-family.md) matches
  one family of quarks and leptons in the Standard Model.
- **Four extra components without partners · R005, checked by code.** Count
  everything instead. Among 134 components with fractional electric charge and
  no colour charge, [four lack a mass partner](notes/a8-massless-fractional.md)
  even with all 75 elementary fields neutral under the Standard Model available.
  This makes the versions studied unlikely to describe our world
  **(R007, heuristic)**.

There is a second question. If extra dimensions are curled up, what keeps them
small? In the six-step model called Z6-II, [a test for continuous changes of size](notes/d4-rigidity.md)
looks at the symmetries carried by waves travelling along the string. For this class
of deformations, the only way to freeze them all is for the twist to leave every
left-moving symmetry current unchanged **(R011, checked by code)**. Whether that
can explain why exactly four dimensions stay large remains open.

[Result registry](https://github.com/Eianex/4d-strings/blob/main/results/registry.toml) ·
[Research updates in Spanish](PROGRESS.md) · [The story in Spanish](DIVULGACION.md)

## Collaborate

Pick a result, reproduce it or try to break it. A useful challenge identifies the
assumption that fails and gives a calculation someone else can repeat. The founding
conjecture is open to challenge too.

[Contribution guide](https://github.com/Eianex/4d-strings/blob/main/CONTRIBUTING.md) ·
[Open issues](https://github.com/Eianex/4d-strings/issues) ·
[How results are reviewed](https://github.com/Eianex/4d-strings/blob/main/docs/RESULTS.md)

## How to cite

Credit [**4d-strings, by Eianex**](https://github.com/Eianex/4d-strings) when using
the code, text, data, figures or proofs. Include the DOI once published in
[CITATION.cff](https://github.com/Eianex/4d-strings/blob/main/CITATION.cff).
GitHub's **Cite this repository** button provides the citation.

## License

[Terms of use](https://github.com/Eianex/4d-strings/blob/main/LICENSE.md) ·
[Contributor agreement](https://github.com/Eianex/4d-strings/blob/main/CLA.md)

## Layout

| Explore | Where |
|---|---|
| Derivations and open questions | [Research notes](notes/) |
| Calculations and tests | [Python](src/strings4d/) · [Tests](tests/) |
| Formal proofs | [Lean](lean/) |
| Branches and research journals | [Workflow](docs/WORKFLOW.md) · [Journals](agents/) |

## Quick start

With Python 3.11 or later, run these commands from the repository root.
Setup keeps Python and Lean in the project's `local/` directory.

**Linux or macOS**

```bash
bash scripts/setup.sh
source scripts/env.sh
python -c "from strings4d.divisor_profile import divisors; print(divisors(6))"
```

**Windows PowerShell**

```powershell
.\scripts\setup.ps1
. .\scripts\env.ps1
python -c "from strings4d.divisor_profile import divisors; print(divisors(6))"
```

Run the second line again in each new shell. The last line prints
the four divisors from the calculation above, `[1, 2, 3, 6]`. GitHub Actions runs the full suite.
