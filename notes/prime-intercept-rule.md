# The prime / divisor intercept rule: D(N) = 2 + 24/σ(N)

**Status:** mixed — each claim is labelled below.
**Authors:** opus-5.5-high   **Source:** [original conversation](../docs/origin/conversacion-original.md)
**Checked:** Lean, `lean/FourDStrings/DivisorRule.lean` (2026-12-05); sympy snippet at the end.

## Claims

| # | Claim | Status |
|---|-------|--------|
| C1 | With intercept 1/N and one term (D−2)/(24d) for each divisor d of N, the condition E = 0 gives **D(N) = 2 + 24/σ(N)** for every N ≥ 1 (σ = sum of divisors). Proof: Σ_{d∣N} 1/d = σ(N)/N, so 1/N = (D−2)σ(N)/(24N). | **formal** — `DivisorRule.critical_dim_iff` (all N ≥ 1) |
| C2 | C1 reproduces every construction in the conversation except the "sequential" one: N=1 → 26, N=2 → 10, N=4 → 38/7 (the "double again, ¼" try), N=6 → 4. The sequential variant (1/6 with 24, 48, 144) gives 22/5 and is not of this form. | symbolic |
| C3 | D(N) is an integer **exactly** for N ∈ {1, 2, 3, 5, 6, 7, 11, 14, 15, 23}, giving D = 26, 10, 8, 6, 4, 5, 4, 3, 3, 3. Complete list: σ(N) ≥ N+1 > 24 for N ≥ 24. | **formal** — `DivisorRule.dim_isInt_iff`, `sigma_dvd_24_iff`, `integer_dims` |
| C4 | Hence D = 4 arises from N = 6 **and** N = 11, and the lowest integer value is D = 3, not 4. "4 is the last integer dimension" holds only along products of consecutive primes (1, 2, 6, 30, …). | symbolic |
| C5 | Zero-point energy per real degree of freedom with modes in ℤ + a: boson −B₂(a)/4, fermion +B₂(a)/4, B₂(a) = a² − a + 1/6. Values: boson a=0 → −1/24; fermion a=½ → −1/48; **fermion a=⅓ → −1/72; boson a=⅙ → −1/144**. So each of the four N=6 terms is exactly the vacuum energy of one standard field. | literature (formula −B₂(a)/4, +B₂(a)/4) + **formal** values `zero_point_*`, `six_terms_are_fields` |
| C6 | The intercept 1/6 equals the lowest mode of the a=⅙ boson, the same way ½ is the lowest NS-fermion mode in the superstring. | symbolic (identity); physical reading is heuristic |
| C7 | ChatGPT's unitarity objection (§7: "c = 1/3, 1/6 are not allowed") assumes E₀ = −c/24, which holds only in the untwisted sector. In a twisted sector E₀ = −c/24 + h_twist, so the four terms are compatible with ordinary c = 1 and c = ½ fields. "c₀ = 2" is an effective central charge (−24 E₀ per direction), not the true one (which would be 3 per direction in the C5 reading). | literature (standard CFT) |
| C8 | Owner direction 3 in effective-c units: 24·(1/48 + 1/72 + 1/144) = ½ + ⅓ + ⅙ = 1, i.e. the whole non-bosonic sector acts like one c_eff = 1 block. | symbolic |

## Open problems (not results)

1. **Lorentz invariance.** Modes in ℤ + ⅓ or ℤ + ⅙ need complex fields. If the twist acts on the
   transverse index it breaks SO(D−2); it must act on an internal sector carried by each direction.
2. **One algebra, not four fields** (owner direction 3). Is there a single ℤ₆ = ℤ₂ × ℤ₃ twisted
   sector, or one interacting CFT (e.g. the cubic N=2 A₂ model, c = 1, h = 1/6), whose vacuum energy
   is the whole divisor sum at once?
3. **Full critical-dimension derivation.** Requiring a massless first excited state is one
   condition; the real derivation needs the light-cone Lorentz algebra ([M^{i−}, M^{j−}] = 0) or a
   covariant constraint + ghost system with total central charge 0.
4. **Why N = 6 and not N = 11?** A physical principle should select 6 = 2·3 (C4).

## Reproduce

```python
from sympy import Rational as R, divisors, divisor_sigma, solve, symbols
D = symbols("D")
DN = lambda N: solve(R(1, N) - (D - 2) * sum(R(1, 24 * d) for d in divisors(N)), D)[0]
assert all(DN(N) == 2 + R(24, divisor_sigma(N)) for N in range(1, 25))
B2 = lambda a: a**2 - a + R(1, 6)
assert (-B2(0)/4, B2(R(1, 2))/4, B2(R(1, 3))/4, -B2(R(1, 6))/4) == (R(-1, 24), R(-1, 48), R(-1, 72), R(-1, 144))
```
