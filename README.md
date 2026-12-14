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

Stretch a guitar string from left to right. Pluck it upwards. Now pluck it towards you.

Those are the two independent ways the string can vibrate sideways. Pluck it diagonally
and you get a mixture of the two. A third independent way would need another dimension of space.

**What if we could run that argument backwards?** Could the vibrations of a fundamental
string tell us how many dimensions there are?

## The quietest note

Even when a quantum oscillator has lost its last excitation, it still carries half a unit
of energy. For a vibration of angular frequency $\omega$, that energy is $\tfrac12\hbar\omega$,
where $\hbar$ is the reduced Planck constant.

An ideal string has a whole ladder of frequencies. The second is twice the first, the
third is three times the first, and so on. In units of the lowest excitation energy,
the vacuum contributes

$$
\frac12\bigl(1+2+3+\cdots\bigr).
$$

The sum diverges. But change the distance between two fixed ends and you can measure
a *difference* in vacuum energy. For a massless field fixed at both ends, the energy falls as the ends come closer.
They attract. This is a simple example of
the [Casimir effect](https://arxiv.org/pdf/0805.0019#page=7).

One way to extract the finite part uses the zeta function $\zeta$. It starts by adding
inverse powers of the positive integers. Extending the function beyond the range where
that sum converges gives $\zeta(-1)=-1/12$. The ordinary sum still diverges. For each
independent vibration, the finite vacuum term is

$$
\frac12\,\zeta(-1)=\frac12\left(-\frac1{12}\right)=-\frac1{24}.
$$

## How many vibrations make a massless particle?

Let $D$ count spacetime dimensions. In a simple picture, set aside time and the direction along the string.
That leaves $D-2$ independent sideways vibrations. In string theory, each way of
exciting the string can appear as a different particle.

**The bosonic string.** The first excitation of an open string costs one unit.
For the resulting particle to be massless, the vacuum terms must cancel that unit.

$$
1-\frac{D-2}{24}=0
\quad\Longrightarrow\quad D-2=24
\quad\Longrightarrow\quad D=26.
$$

**The superstring.** The Dirac equation describes particles with spin $1/2$.
To include such particles, the superstring introduces fermionic vibrations on the
surface traced out by the moving string.

Imagine following a wave to one end of the string and back. In one sector, the
fermionic wave changes sign on this round trip.
It takes two trips to get back to the starting sign. The allowed frequencies fall
halfway between the integers, at $1/2,\ 3/2,\ 5/2,\ldots$

The first excitation now costs half a unit. The [fermionic vacuum term](notes/prime-intercept-rule.md)
is $-1/48$ per direction. Together the two terms give $-1/24-1/48=-1/16$.

$$
\frac12-\frac{D-2}{16}=0
\quad\Longrightarrow\quad D-2=8
\quad\Longrightarrow\quad D=10.
$$

These short calculations recover two familiar critical dimensions. The next step
is the conjecture we are testing.

## What if 3 acts the way 2 did?

Look at what changed. The 2 halved the excitation energy and gave the vacuum term
a partner with twice the denominator. Now divide the excitation energy by 3 and
give **both** existing terms a partner with three times the denominator.

| Step | First excitation | Vacuum energy per direction |
|---|:---:|:---:|
| Start | $1$ | $-1/24$ |
| Apply 2 | $1/2$ | $-1/24-1/48$ |
| Apply 3 | $1/6$ | $-1/24-1/48-1/72-1/144$ |

Put the four fractions over a common denominator. Their magnitudes add up to

$$
\frac{6+3+2+1}{144}=\frac{12}{144}=\frac1{12}.
$$

How many twelfths cancel one sixth? **Two.** Picture the string again, moving
upwards and towards you. Two sideways directions, one along the string and one
of time give four spacetime dimensions.

$$
\frac16-\frac{D-2}{12}=0\quad\Longrightarrow\quad D=4.
$$

### The divisors hiding in the sum

The numbers $6,3,2,1$ are all the divisors of six, in reverse order.
Let $N$ be the product of the primes used so far, starting at $1$.
Write $\sigma(N)$ for the sum of the positive integers that divide $N$ exactly.

Each divisor $d$ contributes $-1/(24d)$ per direction. To balance the excitation
$1/N$, multiply both sides by $24N$. The excitation becomes $24$ and each
vacuum term has magnitude $N/d$. The divisors simply trade places.

$$
24=(D-2)\,\sigma(N)
\qquad\Longrightarrow\qquad
\boxed{D=2+\frac{24}{\sigma(N)}}.
$$

| $N$ | Add the divisors | Divide 24 | Add back two directions |
|:---:|:---:|:---:|:---:|
| $1$ | $\sigma(1)=1$ | $24/1=24$ | $2+24=26$ |
| $2$ | $\sigma(2)=1+2=3$ | $24/3=8$ | $2+8=10$ |
| $6$ | $\sigma(6)=1+2+3+6=12$ | $24/12=2$ | **$2+2=4$** |

**Checked in Lean · R001.** The [proof](lean/FourDStrings/DivisorRule.lean)
starts from the proposed balance equation. Whether a consistent string theory
requires that equation is open.

### A third of a turn and a sixth

Measure the three extra vacuum terms in units of $1/24$. Their magnitudes are
$1/2$, $1/3$ and $1/6$. Now imagine a hand moving around a clock.

$$
\frac13+\frac16=\frac12
\qquad\qquad
\frac12+\frac13+\frac16=1.
$$

Four hours and two hours take the hand halfway round. Another six bring it home.
An internal motion of a string can also come back to its starting point when
three turns combine. That suggests looking for **three states that can interact**.
The fractions describe internal motion. The particles we observe can still have
ordinary integer or half-integer spin.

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
