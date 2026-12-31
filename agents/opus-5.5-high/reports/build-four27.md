# build-four27: SU(3) × SU(3) × SU(3) broken by 27 and opposite

1. Built: the breaking of three equal forces by pairs 27 + opposite, by hand, and the count of matter for every line that keeps SU(3)³ on nine E6 mothers. No string with three net 27 and an opposite came out. No label; M75 stays free.
2. What it changes: one opposite is not enough. It leaves SU(2) right whole down to the superpartner mass m. Two opposites are needed to reach our forces at M3. With one opposite the hidden force must have size 12 (E6), with two size 6 is enough for a miss of 0.7 to 1.
3. New here: the count of opposites, the two scales with their discrete orders, and the absence of opposites in these strings. Check of known things: the one-loop meeting of the usual superpartner content at 1e16 GeV.

## Para el propietario, por pasos

**Paso 1. El problema.** En la cuerda anterior las tres fuerzas iguales solo podían romperse a la masa m de los supercompañeros. Faltaban partículas de carga opuesta que permitieran encender los campos neutros sin gastar energía. Ahora añado esas opuestas.

**Paso 2. Una opuesta: se rompe a medias.** Hay dos campos neutros que encender, S y ν^c. Para la fuerza derecha son como dos flechas en direcciones distintas. Una sola opuesta fija una sola flecha. Con una flecha queda entera una fuerza débil derecha, SU(2), gemela de la débil que conocemos. (Argumento a mano, comprobado por código.)

**Paso 3. Dos opuestas: se rompe del todo.** Con dos flechas independientes quedan justo nuestras fuerzas. La regla es una flecha por campo neutro. (Argumento a mano, comprobado por código.)

**Paso 4. Qué energías piden.**

- Una opuesta: las tres fuerzas se encuentran con una sola pareja de Higgs si M3 = 6 × 10¹⁶ GeV y m = 3,5 × 10¹¹ GeV. Aparecería entonces una fuerza débil derecha cerca de m. Esa m pide una fuerza oculta de tamaño 12, como E6. La nuestra, SO(8), tiene tamaño 6.
- Dos opuestas: con SO(8) sale m ≈ 2 × 10⁸ GeV y M3 ≈ 2 × 10¹⁵ GeV. El fallo es de 1,0 unidades de 1/α con una pareja de Higgs y de 0,7 con dos.

(Contado por código, a un lazo. En la primera opción ajusté las dos energías; al fijarlas con la regla del orden, el fallo sigue siendo pequeño, 0,05.)

**Paso 5. La búsqueda.** He contado la materia de todas las líneas que dejan enteras las tres fuerzas en nueve madres E6. En la madre de siempre hay 30 cuerdas con tres familias limpias, y ninguna tiene opuestas. En las otras ocho las opuestas existen, de una a tres, pero solo mientras E6 está entera. En cuanto una línea rompe E6 en tres SU(3), quedan partículas sueltas sin pareja. (Contado por código.)

**Paso 6. Qué aprendemos.** Con las líneas de orden tres miradas aquí, tener tres fuerzas iguales y tener opuestas se excluyen. La salida más corta es que la cuerda dé directamente color × débil izquierda × débil derecha, sin pasar por las tres iguales.

## Calculation

**One opposite, two opposites [by hand; checked numerically, `flat`].** S and ν^c are L₃₃ and L₃₂: same place under SU(3) left, two places under SU(3) right. D = 0 asks Σ L†L = the same sum for the opposites, in the space (ν^c, S). With one opposite this matrix has rank 1, so every 27 is parallel to it and a turn of SU(3) right takes it to S. Bosons of left and right without mass: 7 of 16 with one opposite, 4 with two; ours are 4.

**Meeting [numerical, one loop, `hand`].**

| | light pairs above m | best miss, m and M3 free | m with miss below 0.5 |
|---|---|---|---|
| one opposite | 1 | 0.01 at m 3.5e11, M3 6.3e16 | 7e10 to 2e12 |
| | 2 | 0.01 at 1.6e12, 7.6e15 | 4e11 to 6e12 |
| | 3 | 0.03 at 3.5e12, 2.4e15 | 1e12 to 1e13 |
| two opposites | 1 | 0.20 at 1e3, 1.4e16 | 1e3 (edge of the range) to 1e5 |
| | 2 | 0.01 at 1.3e8, 8.7e14 | 3e6 to 6e9 |
| | 3 | 0.01 at 1.1e10, 3.2e14 | 9e8 to 2e11 |

With m and M3 both free the two gaps between the forces are fitted by two numbers, so the 0.01 is not a prediction. The test is the next table.

**Discrete sizes [numerical for the solution, heuristic for the rule].** The term (27 · opposite)^k / M^(2k−3) against the soft masses gives M3 = M (m/M)^(1/(2k−2)); m comes from the hidden force within a factor 5. Tried: k = 2 to 8, hidden sizes 6, 8, 12, 18, and 0, 8 or 14 loose sets light above M3, for 8 contents: 672 combinations. m is still chosen inside its factor 5.

| | hidden size | loose sets light | order k | m, M3 (GeV) | miss |
|---|---|---|---|---|---|
| one opposite, one pair | 12 | 8 | 5 | 4e11, 6e16 | 0.05 |
| one opposite, one pair | 6 | any | | | above 1.5 |
| two opposites, one pair | 6 | 0 | 3 | 3e8, 2e15 | 0.99 |
| two opposites, two pairs | 6 | 0 | 3 | 2e8, 2e15 | 0.66 |
| two opposites, three pairs | 6 | 8 | 2 | 4e11, 4e14 | 0.82 |

Coupling at the string: 1/α = 35 in the first row, 22 to 23 in the two next ones, 14 in the last. The forces stay weak.

**Split inside a 27 [by hand].** D takes its mass from Q Q^c L with L = S; the Higgs pair takes it from L L L. SU(3)³ does not relate the two couplings, while E6 does. A string with the first and without the second leaves D heavy and the Higgs pairs light. It was not tested in a string, because none passed.

**Count [numerical, `count` and `read`].** Every line of order three that leaves SU(3)³ in the E6, all three relative phases.

| mother | strings | three net 27, nothing else net | opposites |
|---|---|---|---|
| 6,14,0,5 (nine families) | 729 | 30: 12 with 17 loose pairs, 6 with 14, 12 with 12 and hidden SU(7) | 0 |
| 4,14,0,3; 5,13,0,3; 5,15,0,5; 5,16,0,3; 6,23,0,3 | 729, 486, 945, 216, 729 | 1 each, with E6 whole | 2 |
| 4,23,0,5; 5,11,0,5 | 729, 729 | 1 each, with E6 whole | 3 |
| 5,9,0,3 | 1053 | 1, with E6 whole | 1 |

In the eight strings with E6 whole the roots that the line removes come back in its own sectors. They have no loose charges under the E6. Two opposites there break E6 to SU(5), not to ours: S and ν^c are both neutral under the same SU(5), and there is no adjoint to go on [by hand].

**Why it stops.** Condition (f) of the hand part: no string with SU(3)³ whole and an opposite. Top, masses, brake and proton of a best string were not computed.

## Limits
- One loop, no thresholds. F = 0 only by the order of the term; the coefficients were not computed.
- Mothers: right turn (1,2,3)/6 alone, left lattice E8 + E8 + D4 + A2. For each pair of E8 shifts with three net families one choice of the D4 and A2 shifts was taken; the others have the same net families by sector and were not counted.
- Not looked at: strings with SU(3)³ and extra net matter that could get mass at M3, two lines, lines of order two.
- The hand part was pushed before the search (commit before this one).

## Proposed registry titles
- R18146 [symbolic by hand, checked numerically] With 27 fields on S and ν^c, D = 0 needs two opposites to break SU(3)³ to the Standard Model; one leaves SU(2)R × U(1).
- R18147 [numerical] One opposite and one Higgs pair meet at M3 = 6e16, m = 3.5e11 GeV, one loop; a hidden force of size 12 gives it, size 6 does not.
- R18148 [numerical] Two opposites with hidden size 6 and M3 = M (m/M)^(1/4) miss by 0.99 (one pair) and 0.66 (two pairs).
- R18149 [numerical] In 729 lines of the mother 6,14,0,5 that keep SU(3)³, 30 strings have three clean net 27 and none has an opposite.
- R18180 [numerical] On the eight E6 mothers with three net families, the lines that keep only SU(3)³ always leave extra net matter.

R18079 and R18181-R18189 are not used.

## Exact next step
Ask the string directly for colour × SU(2) left × SU(2) right × U(1), three families and one Higgs pair, with SU(2) right broken at m by the one-handed ν^c. The table asks m near 4e11 GeV and a hidden force of size 12. The first thing to count is which mothers have a hidden E6 without matter; if there is none, this door closes too.
