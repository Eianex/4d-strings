**Decisión en 4D que cambia: ninguna cuerda cambia de puesto. M1 sigue primera, con algo más de margen que antes, y ya se puede decidir con números corregidos.**

- **Eslabón de la ley:** ninguno directo. Comprueba las herramientas con que se elige el laboratorio del paso 3.
- **Impuesto:** los mismos puntos, masas e hipótesis que ya estaban guardados.
- **Deducido:** los números nuevos de D = 0 y de las fuerzas.
- **Qué lo cierra:** ningún veredicto con el corte 0,5 cambia. No hace falta volver aquí salvo por los tres puntos de la sección 5.

# core-recheck: dos programas nuestros fallaban; esto es lo que cambia

## Una página para el propietario

**1. Qué fallaba.**
- *El de los empujones* (D = 0: que las fuerzas no empujen a los campos encendidos). Decía «se puede» o «no se puede» sin mirar el error de su cuenta. Se equivocaba **en los dos sentidos**.
- *El de las tres fuerzas* (cuánto les falta para juntarse; pasa si es menos de 0,5). Probaba la intensidad común a saltos y daba faltas **demasiado grandes**.

**2. Cómo lo he arreglado.** El primero, con fracciones exactas: cada respuesta trae su prueba. El segundo, sin saltos.

**3. Empujones.**

| | Antes | Ahora |
|---|---|---|
| M56, sus 28 valores | se puede | **se puede** ✓, resuelto con el grupo entero |
| M58 | se puede; 512 de 576 paridades | **igual** ✓ |
| M60, reglas que protegen el protón de tres en tres | 83 de 500 | **100 de 500** |
| M60, reglas de dos en dos | 302 de 1440 | **130 de 1440** |
| Las 560 lecturas guardadas | – | cambian 17, ninguna de una cuerda con nombre |

**4. Fuerzas** (masas de las supercompañeras a 10⁸ GeV; cada masa, libre por un factor 3).

| | Antes | Ahora | ¿Pasa? |
|---|---|---|---|
| M1, punto P1 | 0,09 a 0,35 | **0,06 a 0,15** | sí |
| M1, punto P2 | 0 a 0,04 | **0** | sí |
| M61, 40 valores | 0,07 a 0,88 | 0,07 a 0,88 | 7 de 8, *pero no es un equilibrio* |
| M62, punto reparado | 0,90 a 2,02 | **0,53 a 1,62** | no, por poco |
| M56, 28 valores | 4,29 | **4,23** | no |
| M60 | 8,22 | **8,00** | no |

**5. Orden de trabajo:** M1, M56, M62, M61. Sin cambios. M56 va antes que M62 por su equilibrio, no por sus fuerzas.

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13920 a R13927, solo propuestas. Un autor, sin revisar. Programa: [core_recheck.py](../scripts/core_recheck.py). Salidas: [core_recheck.txt](../data/core_recheck.txt), [core_recheck.json](../data/core_recheck.json). Ningún punto nuevo, ninguna cuerda nueva, ningún ajuste.

## 1. Impuesto, deducido, contraejemplo

| Enunciado | Tipo |
|---|---|
| Puntos y masas guardados; un lazo; gluinos y compañeros de los Higgs a 3 TeV; niveles (10/3, 2, 2) en M1, M61 y M62, (5/3, 1, 1) en M56 y M60; corte 0,5 | **IMPUESTO** |
| D = 0 por cargas en M56, M58 y las 14 cuerdas de orden 3 | **DEDUCIDO**, *exacto* |
| Las faltas nuevas, para cualquier intensidad común | **DEDUCIDO**, *numérico* |
| «`core_direct.level` solo falla diciendo que sí» | **CONTRAEJEMPLO**: 15 paridades y 19 trialidades de M60, y dos lecturas guardadas, donde dice que no y es que sí |

## 2. D = 0 (R13920 a R13924)

**Tres respuestas, cada vez.** `level`, el programa que fallaba; `flat`, el de `core_e6asks`, con el error medido; y uno mío, con fracciones exactas. El mío no falló en 1 500 problemas pequeños al azar contra otro programa. **`flat` y el exacto coinciden siempre.** `level` no.

**1. Las 560 lecturas de `core_direct.json`.** Cambian 17:

| Qué cambia | Lecturas | Cuerdas |
|---|---|---|
| decía que sí y es que no | 7 | A7²D5² (120, 506, 24, 8); A9²D6 (21, 38, 333); E6⁴ (1, 5, 11, 3, 6), tres; A11D7E6 (5, 3, 1, 1), dos |
| decía que no y es que sí | 2 | A7²D5² (101, 113, 14, 52); D8³ (3, 4, 3) |
| es que sí, pero queda una fuerza extra sobre la materia | 8 | A9²D6 (132, 7, 169) y (155, 7, 159); A9²D6 (86, 250, 21); A11D7E6 (17, 9, 539); D8³ (0, 5, 3) y (4, 5, 2), tres lecturas |

Solo una cuerda con un up pesado pierde D = 0 en todas sus lecturas: A11D7E6 (5, 3, 1, 1), con k_Y de 3,4 y cargas fraccionarias sueltas; no tenía puesto. Las dos cuerdas de D8³ que cita `core-direct` siguen teniendo D = 0. En (4, 5, 2) hay que mirar la lectura: en tres de ellas queda una fuerza extra. Ninguna de las 70 cuerdas de un peldaño con k_Y = 5/3 y un up pesado cambia.

**2. M56.** Sus 139 campos neutros pueden estar encendidos a la vez, según los tres programas (error 4 · 10⁻¹⁵). Con el grupo entero, la violación es 10⁻³¹. El punto guardado de 28 valores, vuelto a medir con otro programa, da 3 · 10⁻¹⁴ como mayor componente. **Los puntos ya resueltos de M56 lo zanjan.** También R11951 (el campo 25) se mantiene.

**3. M58.** Los 159 neutros a la vez (error 2 · 10⁻¹⁵; grupo entero, 2 · 10⁻³³). Las paridades con D = 0 son 512 de 576, como decía R11671. Ese número venía de otro programa, que no falla.

**4. Las 14 cuerdas de orden 3.** D = 0 en cinco, como dicen R12048 y R13827 corregidos. `level` daba dos de más.

**5. M60.** Aquí es donde más fallaba:

| | Clases | `level` | Verdad | Bien por `level`, con los mismos campos |
|---|---|---|---|---|
| Paridades de materia | 1440 | 302 | **130** | 63 |
| Trialidades bariónicas | 500 | 83 | **100** | 47 |

Repetida la prueba de masas con las listas buenas:
- *Trialidades.* En las 100 quedan parejas de carga ±1/2 sin masa hasta nueve valores: 2,5 clases como mínimo. **R12126 se mantiene**, ahora sobre la lista completa.
- *Paridades.* De las 130 solo **ocho** dejan tres familias; antes parecían 22. Las ocho son del tipo en que strange y bottom pesan lo mismo a primer orden. El otro tipo, el de la pareja de d sin masa, no tiene D = 0 en ninguno de sus 40 casos. En las ocho queda además alguna media carga sin masa. **R12125 se mantiene y se simplifica.**

## 3. Fuerzas (R13925, R13926)

**Control:** con saltos salen los números guardados. Sin saltos la falta solo puede bajar.

| Punto, m_S = 10⁸ GeV | Masas tal cual | Factor 3 | Pasan con factor 3 | Factor común mínimo |
|---|---|---|---|---|
| M1, P1 | 1,32–1,82 → **1,19–1,31** | 0,09–0,35 → **0,06–0,15** | 8 de 8 | 2,1–2,4 → **1,8–2,1** |
| M1, P2 | 0,79–1,14 → **0,77–1,10** | 0–0,04 → **0** | 8 de 8 | 1,3–1,7 → **1,25–1,5** |
| M1, 35 valores | 2,98–3,49 → **2,66–2,95** | 1,94–2,23 → **1,89–2,22** | 0 de 8 | 64–125 |
| M1, 37 valores de `core-fair1` | 2,85–3,57 → **2,75–3,11** | 2,0–2,3 | 0 de 8 | 72–135 → **70–131** |
| M56, 28 valores | 5,48 → **5,37** | 4,29 → **4,23** | 0 de 1 | 3 000 |
| M61, 40 valores | 2,21–3,19 → **1,90–2,88** | 0,07–0,88 | 7 de 8 | 2,3–4,2 → **2,3–3,9** |
| M62, puntos viejos | 0,89–1,73 → **0,59–1,13** | 0–0,18 → **0** | 8 de 8 | 1,2–1,8 → **1,1–1,6** |
| M62, reparado | 2,25–3,89 → **1,89–2,93** | 0,90–2,02 → **0,53–1,62** | 0 de 16 | **3,1–10,5** |
| M60, Azc (3 arriba, 10 abajo) | 10,86 → **10,67** | 8,22 → **8,00** | 0 de 1 | – |

- **M1 a otras m_S**, de 10⁷ a 10¹⁰ GeV: P1 hasta 0,18 y P2 siempre 0, con factor 3.
- **M1 con el campo 104, sin margen**, a 1,5 · 10⁸ GeV: P2 con 104 = 0,2 y 56 = 0,01 pasa en 7 de 8 sorteos, no en 3. Coincide con `core-review104`, hecho con otro programa.
- **M56** de 10⁷ a 10⁹ GeV: 4,28, 4,23 y 4,19. **M60** de 10⁸ a 10¹² GeV: 8,0 a 6,1.
- **M62 reparado** es el único cerca del corte. A 10⁹ GeV pasan 2 sorteos de 16. No cuenta: su ventana del protón y el Higgs va de 4 · 10⁷ a 1,5 · 10⁸ GeV, y ahí no pasa ninguno.

**¿Cambia algún veredicto con el corte 0,5? No.** **¿Cambia el orden? No.** El punto de 40 valores de M61 no es un equilibrio (R13362), ni lo eran los viejos de M62 (R13442). Por eso sus buenas fuerzas no los adelantan.

## 4. Registro: qué corregir

| ID | Texto nuevo propuesto |
|---|---|
| R13662 | …miss by **0.06 to 0.18 (P1) and 0 (P2)** within a factor 3, and by **1.2 to 1.3 and 0.8 to 1.2** without margin; least margin **1.8 to 2.1 and 1.25 to 1.5** |
| R13267 | …miss **0 to 0.2**… and miss **0.8 to 1.3** without that margin (checked from 1e7 to 1e10 GeV) |
| R13400 | …**2.3 to 3.9** in M61, **1.1 to 1.6** in M62, **70 to 131** in M1 at the point of core-fair1 and **1.25 to 2.1** at its points P1 and P2 |
| R13326 | …within factor 3 and need a factor **2.3 to 3.9**; M1 needs **70 to 131** |
| R13346 | …the factor needed for 0.5 is **1.1 to 1.6**; añadir: *the 11 of 15 is a lower bound (coarse grid), not redone* |
| R13445 | …the forces miss by **0.4 to 1.8** with masses free by a factor 3 (**0.5 to 1.6** at 1e8 GeV, none of 16 draws under 0.5; two of 16 at 1e9 GeV) |
| R12407 | …miss by **4.2 to 4.3**… |
| R12829 | añadir: *without the grid 4.3, 4.2, 4.2* |
| R12586 | …miss by **6.1 to 8.0** with its own masses (3 above, 10 below)… |
| R12825 | añadir: *upper bounds, coarse grid; at the 35 values 1.89 to 2.22 within a factor 3 at 1e8 GeV* |
| R12125 | Of the 1440 matter parities of M60, 130 have D = 0 and eight of these leave three families; all eight leave strange equal to bottom at leading order and some half-charged pair without mass up to 9 values |
| R12126 | All **100** (of 500) baryon trialities of M60 with D = 0 leave half-charged pairs without mass up to 9 values |
| R13626, R13743, R13809, R12582, R12887, R13287, R13663, R12862 | añadir: *upper bounds, coarse grid, not redone* |

Se quedan como están: R11671, R11951, R12048, R12123, R12910, R12945, R13827. En los informes: `core-third` 5.1, donde dice «83 tienen D = 0» debe decir **100**.

## 5. Quién más usa los dos programas

- **`level`:** `core_direct`, `core_second2`, `core_third`, `core_two_one`. Rehecho todo lo que apoya un registro. Los que leen `core_direct.json` (`core_filter70`, `core_rung`, `core_fourth`, `core_honest`, `core_family`, `core_charm59`) solo toman las etiquetas o repiten D = 0 con otro programa.
- **Saltos en la intensidad:** `core_m1both`, `core_m1sheet`, `core_dpair`, `core_rulepoint`, `core_small60`, `core_m62`, `core_m61`, `core_m1ten`, `core_octet`, `core_m1scale`, `core_fair1`, `core_check70`, `core_forces56`, `core_honest`. `core_dpair` ya lo corrigió `core-review104`.
- **No rehechos, porque no guardaron sus masas.** El salto de 0,5 infla como mucho 0,83 con k_Y = 10/3, y 0,42 con 5/3. Con esa cota, las únicas conclusiones que se podrían mover son:
  1. `core-m1ten` (R13626): 0,49 a 1,09. Puede que pasen más sorteos.
  2. `core-small60` y `core-rulepoint` (R13743, R13809): 1,1 a 1,9. El mejor sorteo podría rozar el corte.
  3. El recuento «11 de 15» de M62 (R13346).
  En los tres el cambio sería a favor, y no tocaría el orden.

## 6. Límites

- D = 0 por cargas es una condición necesaria. Con el grupo entero solo la he resuelto en M56 y M58. F = 0 no se mira aquí.
- Fuerzas a un lazo, sin umbrales de la cuerda. El corte 0,5 es nuestro.
- «Sin masa hasta nueve valores» es la misma prueba por reglas de `core-third`; solo cambia la lista de campos encendidos.

## 7. Títulos propuestos

| ID | Título | Estado |
|---|---|---|
| R13920 | An exact-fraction solver for D = 0 by charges agrees with core_e6asks.flat in every case tried; core_direct.level errs both ways | numerical |
| R13921 | Of the 560 stored readings of core_direct 17 change (7 lose D = 0, 2 gain it, 8 keep an extra force on matter); no named string is among them | numerical |
| R13922 | M56 and M58 have D = 0 with all neutral fields on, whole group included; 512 of 576 parities of M58 confirmed | numerical |
| R13923 | M60: 130 of 1440 matter parities and 100 of 500 baryon trialities have D = 0 (302 and 83 with the faulty tool) | numerical |
| R13924 | With the corrected lists every baryon triality and every three-family matter parity of M60 still leaves half-charged pairs without mass up to 9 values | numerical |
| R13925 | Misses of the three forces of M1, M56, M60, M61 and M62 without a grid in the common strength (table) | numerical |
| R13926 | No verdict with the cut 0.5 and no place in the order M1, M56, M62, M61 changes | numerical |
| R13927 | A step of 0.5 in the common strength inflates a miss by at most a quarter of k_Y; three stored results without saved masses could still move, all towards passing | symbolic |

**Mapa.** M1: candidato, sin cambio. M56: candidato, fuerzas fuera por 4,2. M58: abierto, sin cambio. M60: apartado, reglas del protón recontadas. M61: abierto, sin equilibrio. M62: abierto, fuerzas fuera por poco.

**Siguiente paso:** ninguno propio. Quien vuelva a `core-m1ten` debe usar la función sin saltos (`free` en `core_recheck.py`) y guardar las masas.
