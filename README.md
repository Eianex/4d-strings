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

## La pregunta central del proyecto · 26 → 10 → 4

**¿Puede una misma ley cuántica organizar 24 vibraciones mediante los primos 2 y 3 y explicar por qué solo dos se manifiestan como direcciones transversales del espacio?** Llamamos provisionalmente *cuerda de ciclos 2 × 3* a la construcción que buscamos.

D cuenta las dimensiones del espacio-tiempo. Al describir una cuerda por sus vibraciones físicas quedan D − 2 direcciones transversales. De ahí el 2 que sumamos al final. Las energías se expresan en unidades del primer modo entero, en un sentido de propagación.

**Paso 1 · Cuerda bosónica**

**D = 2 + 24 ÷ 1 = 26**

El primer modo cuesta 1. Cada vibración transversal aporta −1/24 al vacío. Hacen falta 24 para compensarlo.

**Paso 2 · Introducimos el 2 en la supercuerda**

**D = 2 + 24 ÷ (1 + 2) = 10**

El primer modo del sector antiperiódico cuesta 1/2. Al −1/24 se añade −1/48. Ocho veces esa suma compensan el medio. La teoría completa incorpora fermiones del espacio-tiempo a través del sector periódico.

**Paso 3 · Hacemos actuar el 3 sobre el conjunto anterior**

**D = 2 + 24 ÷ [(1 + 2) × (1 + 3)] = 4**

La hipótesis pide una primera excitación de 1/6 y un aporte por bloque de −1/24 − 1/48 − 1/72 − 1/144 = −1/12. Dos bloques compensan el sexto. Los dos primeros pasos reproducen dimensiones críticas conocidas. **En el tercero falta derivar qué convierte cada bloque en una dirección macroscópica.**

### Qué estamos construyendo

1. Obtener la energía del vacío y las excitaciones de 1/3 y 1/6 con las mismas reglas. Comparar ciclos de permutación y campos bosónicos y fermiónicos con condiciones de contorno distintas.
2. Identificar los estados físicos que sobreviven, sus cargas, espín e interacciones. Explicar por qué hay dos traslaciones transversales con momento continuo y comprobar el gravitón.
3. En esa misma teoría, conectar los cuatro planos intercambiables con materia quiral, las familias observadas y posibles partículas nuevas. Distinguir lo predicho de lo elegido.

[Plan de construcción y cuentas paso a paso](CONSTRUCCION.md) · [Instrucciones de trabajo](AGENTS.md)

<details>
<summary>Antecedentes · energía de vacío, efecto Casimir y regla auxiliar de divisores</summary>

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

### 3. Add worldsheet fermions: a second term, 10 dimensions

In one sector of the superstring, the fermionic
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

</details>

## What have we found?

**Two routes to three net families.** Counting particles left over after pairing
opposite charges gives three families in two different constructions.
[One cycles three blocks](notes/tri-cycle-bridge.md). Its nine additional
pairs include three inside the chosen 27-state blocks. [The other combines
two blocks](agents/dot/OPUS-B46-SU9-RUPTURA.md) and admits a candidate
vacuum with the visible Standard Model forces and a hidden force through
fourth order. The charge counts are checked by code. Whether the second
vacuum survives the next order and which particles stay light remain open.

[Why three fixed points matter](notes/opus-b-democracy.md) ·
[How phases affect masses](notes/tri-cycle-period.md) ·
[Mathematical background](math/absolute-shtuka.md)

### An earlier example and its limits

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

[Result registry](results/registry.toml) ·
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
