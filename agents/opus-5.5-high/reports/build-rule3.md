# build-rule3: one rule of order three for the light Higgs, the new quarks and the masses

> **Corrected by [build-unit](build-unit.md), 31 December 2026.** The extra unit of colour (step 4, second column of section 1, section 5, R18184, R18185) was a counting error: those strings have a whole SO(10) and its other gauginos were left out. With them all forces have the same anomaly, and b2 − b3 = 2 holds everywhere. The contents and misses of section 6 also count as light three pairs that SO(10) swallows (2 Q and 1 d). Use the numbers of build-unit.

- **Built**: the arithmetic that ties an order-three rule to the new pairs at m, and its test on the two E6 mothers (5,1) and (5,2) (four places). No string passes everything: no label, M75 stays free.
- **What it changes**: with one anomaly for all forces the rule fixes b2 − b3 = 2 modulo three and the forces ask 3, so rule and forces exclude each other. In the four E6 places looked at, colour has exactly one unit more of anomaly, and there b2 − b3 = 3 is allowed. The 94 strings of build-noexo cannot have the rule.
- **New / check**: new are the sum rule, the colour shift of the E6 mothers and the list it opens. The miss 0.3 of build-light25 and the universality of all U(1) are checks. **The hand part pushed first in this pass took equal anomalies as given; that is corrected here.**

## Para el propietario

**Paso 1. Qué es la regla.** El giro de la cuerda deja una cuenta de tres en tres: cada partícula lleva un número 0, 1 o 2, y una masa solo existe si los números suman lo que la regla pide. Puede hacer dos cosas buenas a la vez: prohibir la masa grande del Higgs y dejar ligeras unas parejas nuevas de quarks a la escala m, unos 10¹¹ GeV, que ayudan a unir las fuerzas.

**Paso 2. Qué exige.** Una regla así solo sobrevive a los efectos cuánticos si cada fuerza la rompe en la misma cantidad. Eso obliga a contar las partículas ligeras. Llamo b₂ − b₃ a la diferencia entre lo que la materia ligera frena a la fuerza débil y a la de color. Con las nueve masas permitidas y el Higgs protegido sale

- b₂ − b₃ = 2, 5, 8… (de tres en tres).

**Paso 3. Qué piden las fuerzas.** Para que las tres se unan hace falta b₂ − b₃ = 3. El 2 y el 5 no sirven. La regla y las fuerzas miran el mismo número y piden valores distintos. De 2520 contenidos probados, ninguno cumple las dos cosas.

**Paso 4. Dónde se abre la puerta.** En las cuerdas que nacen de E6 medí esa cantidad fuerza por fuerza. La débil y las dos ocultas coinciden. El color tiene siempre una unidad más. Con ese paso de uno, la lista pasa de 2, 5, 8 a

- b₂ − b₃ = 0, 3, 6…

y el 3 ya está dentro. El contenido más sencillo es: 4 parejas de quarks de carga 1/3, 2 parejas de dobletes de quarks y 1 pareja de dobletes sin color.

**Paso 5. Qué pasa en las cuerdas reales.** La mejor tiene 5, 2 y 2 parejas, es decir b₂ − b₃ = 3, como dice la regla, con el Higgs protegido. Las fuerzas quedan a 1,5 unidades (queremos menos de 1) y faltan masas de quarks de tipo down. Solo un caso reúne las nueve masas y el Higgs protegido, y sus fuerzas fallan por 11 unidades.

**Paso 6. Qué queda abierto.** Hay que saber por qué el color va una unidad por delante. Si a la cuenta le falta una pareja de quarks, la puerta se cierra. Si la diferencia es real, los efectos cuánticos del color rompen la regla y hay que ver cuánto pesa entonces el Higgs.

## 1. The sum rule [symbolic; `build_rule3.py sum`, `gap`]

W has number r (1 or 2). A pair that only the superpartners weigh has numbers that sum to 0. d, u: triplet pairs; Q: quark doublet pairs; D: doublet pairs beyond the Higgs. Nine masses allowed in W, Higgs pair protected; units of r, modulo three.

| | same anomaly for all forces | colour with one W more |
|---|---|---|
| colour | d + u + 2Q = −A | d + u + 2Q = −A − 1 |
| weak, equal lepton numbers | D = 1 − A | D = 1 − A |
| b2 − b3 of the light matter | **2** | **0** |

A = 0 for a hidden SO(8), SU(3), E6 or E7 whose matter weighs in W, 1 for SU(4), 2 for SU(5) and SO(10); light hidden matter changes A but not the last line. If the three lepton doublets carry different numbers, D is −A or 2 − A and b2 − b3 moves by ∓1; large mixing of three neutrinos asks equal numbers. The plain content has b2 − b3 = 4. The result holds for every order that is a multiple of three.

## 2. The forces [numerical, one loop; `shop`, `gap`, `tilt`]

- b2 − b3 = 3 meets within 0.5. The best miss is 1.0 to 1.6 for 2, 0.7 to 1.1 for 4, about 1.9 for 5.
- Same anomaly: 0 of 2520 contents in nine settings. A content with b2 − b3 = 2 joins only if the heavy doublets wait longer than the heavy triplets by a sum of ln(M/mass) of 20 to 30.
- Colour with one W more, A = 0 (`shop 1`): between 0 and 19 contents below 0.5 in each setting; the largest is 19 where chance gives 4.7. All nine settings are in the data file. Simplest without an octet: **4 d, 2 Q, 1 D** (miss 0.18 to 0.38 with SU(4) × SU(2) × SU(2) above 0.2 M). It is the content that build-six closes by hand; here it needs no bridge.

This excess over chance is not evidence: it says only that 3 is in the allowed class.

## 3. Proton, parity and bridge [symbolic; `decay`, `bridge`]

- Equal families, Hu and Hd of number 0: the rule forbids u d d, Q L d, L L e, L Hu, Q Q Q L and u u d e. With Hu of number r it allows u d d and Q Q Q L; with 2r, u u d e. With unequal families this is lost and a matter parity is needed (order six).
- The parity adds no condition to the sum rule: three families have 12 odd triplets and 12 odd doublets, and new pairs come in twos.
- An even triplet at m that allows Q Q D also allows Q L D′ when Hu has number 0. The new triplets must be odd.
- A field that takes its mass through a new pair at m and a neutral of number b shifts by r − b. With equal anomalies, 4 d, 2 Q, 1 D needs one quark singlet bridged by a neutral of number 2r.

## 4. Which turns have the rule [symbolic; `turns`]

The number of W is minus the determinant of the turn, block by block.

| turn | order of the number of W |
|---|---|
| (1,2,3)/6 on D4 + A2 | 3 |
| (1,1,2)/6 on E6 | none: the 94 strings of build-noexo |
| (1,1,2)/6 with the third plane apart | 3 |
| (1,1,2)/4 with the third plane apart | 2, no order three |

So the 94 strings were not run: their W carries no number of this kind.

## 5. The anomaly, measured [numerical, whole numbers; `build_rule3_strings.py anomaly`]

| string | colour minus weak, SO(8) and SU(8) minus weak (units of W, modulo 3) |
|---|---|
| (5,1) 8,5,5,0,3 | 1; 0, 0 |
| (5,1) 3,5,5,0,0 | 1; 0, 0 |
| (5,1) 3,5,5,1,0 | 1; 0, 0 |
| (5,2) 2,5,4,1,3 (same spectrum as the first) | 1; 0, 0 |
| (9,1) 8,5,4,0,9 | 0; 0, 0 (a hidden SU(3) also 0) |
| (9,1) 13,5,5,1,9 | 0; 0, 0 (a hidden SU(4) also 0) |

The height in D4 and the height in A2 give the same table. All U(1) are equal for every force in the six strings, which checks the charged spectrum. In the first four, colour and weak force have the same sum of numbers over the matter; the difference is the gaugino term, C × W with C = 3 against 2.

**Not explained.** Two readings: (i) the count misses a colour pair whose numbers sum to 0 and whose charges are opposite; the U(1) check cannot see it, but it would spoil the equality of colour and weak force in the matter; (ii) the difference is real, and colour alone breaks the rule. A rule that is an exact gauge symmetry needs equal anomalies, up to the shift of one axion, so with (ii) the rule is only approximate. The list of section 2 for E6 depends on this.

## 6. The strings [numerical; `build_light25.py seek, mass, live`]

4374 rules in each place; D = 0 solved by linear programming; F = 0 not looked at.

| place | different results | D = 0 and all U(1) broken | best miss with a doublet pair left light by the rule | what it lacks |
|---|---|---|---|---|
| (5,1) 8,5,5,0,3 | 374 | 104 | 1.48 (5 d, 2 Q, 2 D, b2 − b3 = 3); 1.45 to 1.82 with real powers | 22.5 orders in the down masses; no parity |
| (5,1) 3,5,5,0,0 | 523 | 188 | 2.53 (6 d, 2 Q, 2 D) | 15 orders in the down masses, and its light pair is not the one that gives the masses |
| (5,1) 3,5,5,1,0 | 379 | 34 | 1.34 (2 d, 1 Q, 1 D, eights at m) | 7.5 orders in the up masses at least, same defect in the pair; no parity |

**Nine masses and a protected Higgs** [numerical, `mass`]. One set does both: 3,5,5,0,0 with 2 d at m, no parity, and its miss is **11.46**. In ten more sets the nine masses are allowed but the rule leaves no light doublet pair at all, so the Higgs would have to be light by hand (misses 6.6 to 14.3). Others keep a light doublet pair, but not the pair that gives the masses (miss 3.36 at best).

No set has the simplest content 4 d, 2 Q, 1 D. Tried in all: 3 places, 1276 different results, 326 of them with D = 0.

## Limits

- One loop; thresholds as in build-light25. F = 0 not checked, no top mass or proton rate for these sets.
- Not run: (5,2) 2,5,4,0,3 and 9,5,7,0,0, (5,1) 3,5,1,1; matter that only powers higher than those of `mass` weigh.
- The bridge through a neutral at m is in the hand rule, not in the string search.
- The colour shift was seen in four places, two of them with the same spectrum. It is a pattern, not a theorem about E6 mothers.

## Proposed registry titles

- R18181 [symbolic] With equal anomalies, nine masses and a protected Higgs pair, a rule of order 3k gives b2 − b3 = 2 modulo three.
- R18182 [numerical] No content of 2520 satisfies that and joins the forces within 0.5 (one loop).
- R18183 [symbolic] The number of W is minus the determinant of the turn on each block; (1,1,2)/6 on E6 has none.
- R18184 [numerical] In four places of the E6 mothers (5,1) and (5,2) colour has one W more of order-three anomaly than the weak force, SO(8) and SU(8); in (8,5,4) and (13,5,5) all are equal.
- R18185 [symbolic, conditional on R18184] There b2 − b3 = 0 modulo three, and 4 d, 2 Q, 1 D needs no bridge.
- R18186 [numerical] In three places of the E6 mother (5,1) one set of values has nine masses with a protected Higgs, and it misses the forces by 11.5.
- R18187 [symbolic] Even triplets at m: Q Q D and Q L D′ come together when Hu has number 0.

## Exact next step

Decide between the two readings of section 5 in one string, (5,1) 8,5,5,0,3: count its massless colour triplets by a second method (the partition function sector by sector, before the line and after it), and compare the number and the rule of each. If one pair is missing, the sum rule 2 holds everywhere and the direct door closes. If none is missing, look for 4 d, 2 Q, 1 D in the places not run.
