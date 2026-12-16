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

## This branch: the "one thing" behind the new proofs, explained simply

In December 2026, Levent Alpöge released computer-checked proofs (in the Lean language) of 41 hard
statements about whole numbers, among them the abc conjecture and Mordell's conjecture. Lean proofs of the
Riemann hypothesis built on the same work followed. Alpöge said everything came from getting **one
definition** right, which he called the "absolute shtuka". *Shtuka* is Russian for "thing". The definition
itself was not explained.

We read the released code to find that one thing. Below is what we found, in plain words. It is **our
reading** of the code, not an official explanation.

### 1. Every number can be seen through many clocks

Take a clock with 3 hours instead of 12. Counting on it goes 0, 1, 2, 0, 1, 2, … So the number 9 lands on
0, and the number 8 lands on 2.

There is one such clock for every prime number: a 2-hour clock, a 3-hour clock, a 5-hour clock, a 7-hour clock,
and so on. Each clock is a different **view** of the same number. Take 12:

| clock | 12 lands on | why |
|---|---|---|
| 2 hours | 0 | 12 = 2 × 6 |
| 3 hours | 0 | 12 = 3 × 4 |
| 5 hours | 2 | 12 = 5 × 2 + 2 |
| 7 hours | 5 | 12 = 7 × 1 + 5 |

A number **lands on 0** on a clock exactly when that prime divides it. On those clocks it looks like
nothing at all.

### 2. The one rule: looking like zero is never free

A whole number that is not 0 cannot look like 0 on many clocks unless it is big.

To land on 0 on the clocks of 2, 3, 5 and 7 all at once, a number must be divisible by 2 × 3 × 5 × 7 = 210.
So it is at least 210. Each clock where it vanishes is a **price**: you pay that prime. The number's
ordinary size is the **budget**. The rule:

> **the prices multiplied together can never be more than the budget.**

This sounds almost too simple, and for a single number it is. The power comes from applying the same
rule to bigger objects.

### 3. The same rule for tables of numbers

Take a small table of whole numbers:

    2  1
    1  2

Its two rows point in different directions. Its "size" (its determinant) is 2 × 2 − 1 × 1 = 3.

Now look at it on the 3-hour clock. There, 2 is the same as −1 (because 2 + 1 = 3, which lands on 0), so the
table becomes

    −1   1
     1  −1

The second row is just the first one flipped. The two directions have **collapsed into one**. On the
3-hour clock the table lost one direction, and that costs 3. On every other clock nothing collapses.

- price: 3
- budget: 3

The price exactly uses up the budget, and it can never exceed it. That is the whole idea: an object made of
whole numbers can only collapse on a few clocks, and every collapse must be paid for by its size. We proved
this rule, and two stronger versions of it, with a computer proof checker (Lean). Those proofs are in
this repository.

### 4. Why it needs a new kind of object

To use the rule on a hard problem, you need one object that you can look at on **every clock at once**,
plus the ordinary ruler, and keep track of all the views together. Most of the released code builds
exactly that: one structure that lives on the ordinary number line and on every prime clock at the same
time, with a single "size" that every view must respect.

There is also a twist. On each prime clock there is a natural shuffle of the hours (raising to the power of
the prime). On the ordinary number line it does nothing. A real *shtuka*, the object Drinfeld invented in the
1970s, is a pattern that still fits together after such a twist. In the code, this "survives the twist"
property turned out to come for free once everything is built clock by clock.

### 5. How the rule attacks the famous problems

- **abc.** Look at 1 + 8 = 9. Here 8 = 2 × 2 × 2 and 9 = 3 × 3: the same few primes repeat a lot. The abc
  conjecture says this is rare: in a sum a + b = c, repeated primes cannot pile up much compared with the
  size of c. In clock language, the numbers vanish heavily on a few clocks (the price), and the budget is
  the size of c. The rule says the price cannot get out of hand.
- **Riemann hypothesis.** Here it runs the other way round. The unknown is on the budget side: sums over all
  the primes cannot hide too much.

### 6. What is solid and what is not

- **Checked by computer here:** the price-and-budget rule for tables of numbers (sections 2 and 3).
- **Our reading:** that this rule is the "one thing" behind all the released proofs. We read the code, but
  we have not compiled it, because it needs hours on a large machine.
- **Unknown:** whether the author's real definition is this object, something underneath it, or something
  else. The paper with the definition has not been published.

Longer notes: [`notes/math/absolute-shtuka.md`](notes/math/absolute-shtuka.md).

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
