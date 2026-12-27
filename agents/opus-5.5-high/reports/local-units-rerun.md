# Contenido 28 y rivales: ¿cambia algo si los vevs se miden en 1/√α′?

`opus-5.5-high`, tarea units-rerun, 2026-12-24. Los R-ID son propuestas. No se ha tocado ninguna rama ajena.

Palabras: «vev» es el valor de un campo en el vacío. «Orden k» es una masa hecha con k vevs. «Fallo» es lo que les falta a las tres fuerzas para unirse, en 1/α; el límite es 0,5.
ε es un tamaño común para todos los vevs. m_S es la masa de las supercompañeras.

## Resultado

**La afirmación es cierta: los vevs se miden en 1/√α′ y no en la escala de unificación.** El factor es **2,31, y es el mismo para todo α_st**, porque las dos escalas llevan g_st.
En GeV es 1/√α′ = 1,22·10¹⁸ · g_st, que da 1,36·10¹⁸ con 1/α_st = 10 y 1,83·10¹⁸ con g_st = 1,5.

**Qué cambia:**

1. **El contenido 28 admite supercompañeras pesadas con vevs moderados.** Antes no había encaje con vevs ≤ 0,3 para ninguna m_S ≥ 10⁹ GeV. Ahora lo hay hasta m_S = 10¹¹.
2. **El 28 deja de ser el que menos masas pide.** El 66 encaja con una (fallo 0,37) y el 28 necesita dos. El margen es corto: si se pide fallo 0,3, el 66 vuelve a dos.
3. **El 5 iguala al 28 en masas, y esto no es por la unidad.** El informe miró 24 de sus 142 conjuntos y dio tres masas. Al mirarlos todos salen **dos, ya con la unidad vieja**, con 18 pares extra frente a 26.
   Con la unidad nueva hay un conjunto con una sola masa, pero roza el límite (0,497 de 0,5).

**Qué no cambia:**

4. **Las fuerzas del 28 no salen solas.** El fallo natural baja de 3,4 a 3,0 y sigue muy lejos de 0,5. Hay que ajustar las mismas dos masas: el sextete y el triplete débil.
5. **El 28 es el único que pasa las cinco pruebas** de `a2cubed-rank`. El 5 y el 66 fallan la primera, la de contenido. El 29, el único otro candidato dudoso, pide siete masas o más.

## Tabla: antes y ahora

| cantidad | antes | ahora | ¿cambia la conclusión? |
|---|---|---|---|
| unidad de los vevs / escala de unificación | 1 | **2,31** | |
| **28, `parity_light_higgs_31`:** fallo con un solo ε | 3,45 (ε 0,70) | 3,13 (ε 0,42) | no |
| fallo con ε = 0,1 / 0,2 / 0,3 | 6,3 / 5,1 / 4,4 | 5,6 / 4,4 / 3,6 | no |
| fallo con vevs del FI: menor / mediana de 100 | 5,0 / 6,0 | 4,3 / 5,3 | no |
| masas que hay que ajustar | 2: sextete y triplete débil | 2, las mismas | no |
| décadas movidas a mano | 16,9 | 14,7 | no |
| par d más ligero, mediana (GeV) | 5·10¹¹ | 1,1·10¹² | no |
| triplete débil, mediana (GeV) | 3,5·10¹¹ | 8·10¹¹ | no |
| sextete, mediana (GeV) | 1,1·10¹⁴ | 2,6·10¹⁴ | no |
| **28, `light_higgs_46`:** fallo con un ε; mediana con FI | 3,42; 5,3 | 2,99; 4,6 | no |
| **28, conjunto de 27:** fallo con un ε; mediana con FI | 3,56; 6,1 | 3,16; 5,3 | no |
| **Masas elegidas + ligeras:** 28 | 1 + 1 | 1 + 1 | |
| 66 | 1 + 1 o 2 + 0 | **1 + 0** (1 conjunto de 37) | **sí**, pide menos que el 28 |
| 5 | 3 publicado; **2** con los 142 conjuntos | 2 (1 rozando el límite) | **sí**, empata con el 28; no por la unidad |
| 63 / 44 / 75 | 4 / 5 / 6 | 4 / 4 / 5 | no |
| 53 / 56 / 8 | 6 / 6 / 7 | 6 / 5 / 6 | no |
| 27 / 48 | 9 / 9 | 7 / 7 | no |
| **Menor v con encaje:** m_S = 10⁹ | 0,32 | **0,21** | **sí** |
| m_S = 3·10⁹ | 0,33 | 0,22 | **sí** |
| m_S = 10¹⁰ | 0,35 | **0,24** | **sí** |
| m_S = 3·10¹⁰ | 0,38 | 0,25 | **sí** |
| m_S = 10¹¹ | 0,45 | **0,29** | **sí**, justo |
| m_S = 3·10¹¹ | 0,53 | 0,35 | no |
| m_S = 10¹² | 0,62 | 0,41 | no |

«Antes» está recalculado con el mismo programa y la unidad vieja; coincide con lo publicado salvo donde se dice en «Controles».

## 1. La unidad, comprobada

*Symbolic, a mano, más un control exacto con el espectro.*

* Las fuerzas: g_st² = 4κ²/α′ con κ = 1/M_P y generadores de traza 1/2. Así 1/√α′ = g_st M_P/2 = 1,218·10¹⁸ GeV · g_st.
* La escala de unificación de la fórmula de Kaplunovsky (escrita de memoria, sin abrir el artículo) es 0,432/√α′ = 5,265·10¹⁷ GeV · g_st. Sale el 5,27 conocido sin haberlo metido: las dos escalas están bien identificadas.
* **El término de Fayet–Iliopoulos (FI).** Al cancelar la anomalía queda D = Σ Q|φ|² + g_st² M_P² Tr Q/(192π²) = Σ Q|φ|² + Tr Q/(48π² α′). El 1/(48π²) de los programas está, por tanto, en unidades de 1/√α′ y **sin g**.
* **Control.** La anomalía tiene que ser la misma para color y fuerza débil: 24 Σ Q T/Tr Q = 2, el nivel, en las 15 direcciones de carga del 28. Sale 2 exacto en todas.
* **¿Se mueven los vevs?** En unidades de 1/√α′, no: |φ|²α′ = n/(48π²), igual que en los programas. En GeV suben los mismos 2,31.
* El informe `top-s5c` ya lo decía: «no son la misma escala: difieren en 2,3».
* **Las cifras 2,4–2,7 de los avisos** comparan con un M_s fijo de 5·10¹⁷ GeV. `a2cubed-28` usó ese número y su factor es 2,7. Los tres informes locales usaron 5,27·10¹⁷ · g_st y su factor es 2,31.

**Los acoplos.** Una masa con k vevs es (1/√α′)(c g_st √α′ v)ᵏ, con c de orden uno. Los programas ponen un número al azar entre 1/3 y 3 por término, y no un factor por vev.
Eso no se ha corregido, porque c no se conoce a orden alto. Como sensibilidad en `parity_light_higgs_31`, el fallo mediano pasa de 5,3 a 5,1 con c = 1 y a 4,6 con c = 1,3; el triplete débil sube a 2·10¹² y 2·10¹³ GeV. La conclusión no cambia.

## 2. Fuerzas del 28 con masas naturales

* Una masa no puede pasar de M_s en la cuenta de fuerzas. Con la unidad nueva, las masas de un solo vev llegan a M_s cuando ε ≥ 0,43.
* Sextete y triplete ajustados: 1,3·10¹² y 5·10⁴ GeV en `parity_light_higgs_31` (antes 4·10¹¹ y 7·10³); 3·10¹¹ y 2·10⁴ en `light_higgs_46` (antes 1,7·10¹¹ y 4·10³).
* **Los vevs pueden ser más pequeños.** Con esas dos masas libres y ε = 0,3, `parity_light_higgs_31` ya encaja (0,06; antes 0,85). Con ε = 0,2, solo `light_higgs_46` (0,27; antes 1,06).
* Con una sola masa ajustada no se baja de 2,7.
* El μ del conjunto de 27 campos pasa de unos 10¹² GeV a entre 7·10¹¹ y 8·10¹² GeV.

## 3. Los diez rivales

| contenido | suelo d, u: antes → ahora | todo el color ≥ 10¹⁶: antes → ahora |
|---|---|---|
| 28 | 1 + 1 → 1 + 1 | 11 + 1 → 9 + 1 |
| 66 | 1 + 1 → **1 + 0** | 13 → 7 + 1 u 8 + 0 |
| 5, mismos 24 conjuntos | 3 → 3 | 3 → 3 |
| 5, los 142 | **2** → 1 | no hecho |
| 63 | 4 → 4 | 9 → 7 |
| 44, 75, 8 | 5, 6, 7 → 4, 5, 6 | no casa → no casa |
| 53 | 6 → 6 | no casa → no casa |
| 56 | 6 → 5 | 14 → 7 |
| 27 | 9 → 7 | no casa → no casa |
| 48 | 9 → 7 | 22 → 14 + 1 o 15 + 0 |

* **El 66.** La única masa elegida es un par Q en 1,3·10¹¹ GeV, con ε = 0,28 y 1/α_st = 7,85. Una segunda cuenta, sumando a mano sobre una rejilla, da fallo 0,41 ahora y 0,81 antes.
* **Qué no quiere decir.** El 66 no gana al 28 según el criterio de `a2cubed-rank`: tiene 35 pares extra frente a 26 y falla la prueba 1. Además, sus órdenes de masa son cotas, porque los coeficientes no respetan su simetría mayor.
  Sí quiere decir que «ninguno pide menos masas que el 28» ya no es cierto.
* **El 5.** Con dos pares d en 10¹⁶ GeV el fallo es 0,35 (unidad vieja) y 0,28 (nueva); la cuenta a mano, sobre una rejilla más gruesa, da 0,40 y 0,31. Tres conjuntos de 142 lo hacen con la vieja y seis bajan de tres masas con la nueva.
  El de una sola masa (un par Q en 2·10¹⁶ GeV) da 0,497; a mano, 0,54. **No conviene apoyarse en él.**
  `a2cubed-rank` decía que, sin la cláusula de los vectores extra, el 5 pasaría las cinco pruebas pero no ganaría al 28 en masas. Ahora empataría en masas con ocho pares menos, y por su propia regla ganaría.
  Su punto débil sigue: ninguno de los conjuntos vistos protege el H_u del top más allá de cuatro vevs.
* **Los 89 conjuntos del 28** dan dos o más, con cualquiera de las dos unidades: una elegida y al menos el triplete débil ligero, que no recibe masa hasta cuatro vevs.
* **El 63**, con todos sus conjuntos, sigue en cuatro. **El 29** tiene 177 conjuntos y pasa de quince masas o más a siete o más: sigue fallando la prueba 5, que admite cuatro.

## 4. Supercompañeras pesadas

* Regla: toda masa en U v^k o por debajo, con U = 1/√α′. Suelos y límites, los de `a2cubed-two-loops` (d ≥ 10¹⁶ GeV, g_st ≤ 1,5).
* Con **v = 0,3** hay encaje exacto de 10⁹ a 10¹¹ GeV; en 3·10¹¹ falla por 0,25 y en 10¹² por 0,53. Con **v = 0,25**, hasta 3·10¹⁰. Con **v = 0,2**, ninguno exacto: 0,15 en 10⁹ y 0,43 en 10¹⁰.
* Suelo de los d en 10¹⁵ en vez de 10¹⁶: los mismos v, salvo 0,406 en vez de 0,408 en 10¹².
* **Es «se permite», no «sale».** En el borde el sextete, el triplete y los L pesan mucho menos que U v^k. En m_S = 10¹⁰: sextete 1,6·10⁴, triplete 1,2·10³ y L 5·10¹² GeV. Hay que apagar esas masas por otra razón.
* Con las masas **iguales** a c U ε^k, c entre 1/3 y 3, el fallo sigue en 4,3 (m_S = 10⁹) a 5,3 (10¹²); antes, 4,3 a 5,4.
* **La tensión con el protón se afloja.** `a2cubed-28-qqql` pide m_S ≥ 2·10¹⁰ GeV de mediana en su vacío. Las fuerzas lo permiten ahora con v ≈ 0,25. Ese vacío cae por otra razón (dimensión 6), que esto no toca.
* Los encajes con masas libres en GeV (ventanas, «dos copias», m_S de m_t y m_h) no usan vevs y no cambian.

## 5. Qué propuestas necesitan números nuevos

| R-ID | ¿cambia? |
|---|---|
| R6690, R6691, R6692, R6693 | no |
| R6694, R6695 | **sí** |
| R6800, R6801, R6802 | no |
| R6803 | **sí**, por mirar todos los conjuntos |
| R6804, R6805 | **sí** |
| R6810 a R6817 | no: sus masas son libres y están en GeV |

Texto exacto que sustituye al anterior:

* **R6694** (`numerical`) In the 27-field set of a2cubed-28 that H_u gets a mass at k = 7, about 1e-6/sqrt(alpha'), that is 7e11 to 8e12 GeV.
* **R6695** (`numerical`, one loop) With vevs in units of 1/sqrt(alpha') and masses min(M_s, eps^k/sqrt(alpha')), the three D-flat sets studied miss the forces by 2.99 or more; at least two single masses must be tuned, the colour sextet and the weak triplet.
* **R6803** (`numerical`, generic coefficients) Content 5 breaks to the Standard Model with 18 extra pairs and fits the forces with two chosen masses (two d pairs near 1e16 GeV, miss 0.35, or 0.28 with vevs in units of 1/sqrt(alpha')) in the best of 142 vev sets.
* **R6804** (`numerical`, generic coefficients) With vevs in units of 1/sqrt(alpha'), content 66 fits the forces with one chosen mass (a Q pair near 1e11 GeV, miss 0.37) in one of 37 vev sets, where content 28 needs two; it has nine more extra pairs, and the tie returns if the miss must be below 0.3.
* **R6805** (`numerical`; vev sets sampled) Content 28 is the only tested a2cubed model that passes the five fixed tests, but it no longer needs the fewest chosen masses: content 66 needs one and content 5 two, with 18 extra pairs instead of 26; both fail only the first test, because of vectors beyond the Standard Model that the vacuum removes and, for content 66, 35 extra pairs.

Frases de los informes, sin R-ID:

* `local-a2cubed-two-loops`, sección 4: «Con masas ≤ v^k/√α′, el menor v es 0,21 (10⁹), 0,24 (10¹⁰), 0,29 (10¹¹) y 0,41 (10¹²). Con v = 0,3 encaja hasta 10¹¹ GeV.» La misma corrección vale para su «Respuesta adelantada».
* `local-a2cubed-flat`: «el par d más ligero queda en 8·10⁻⁷/√α′, unos 10¹² GeV, y el triplete débil igual».
* Fuera de este encargo: la tabla de órdenes de `a2cubed-28-challenge` (tope de m_S con v = 0,3) usa la misma unidad vieja y no está rehecha.

## Controles

* Con la unidad vieja salen los números publicados: fallos con ε a 0,01, copias ajustadas y sus masas, medianas con otra ronda de sorteos a 0,1, menor v en los siete m_S a 0,001.
* `a2cubed-rank`: recuentos idénticos en 9 de los 11 contenidos. **En el 63 y el 56 la búsqueda al azar no reproduce los conjuntos publicados** y no he averiguado por qué. En esos dos, la tabla usa el mejor conjunto publicado, y con la unidad vieja da el número publicado.
* La unidad vieja y la nueva usan siempre los mismos conjuntos. El único cambio es `SHIFT` en `a2cubed_units.py`.
* Un solo autor. Solo el 1/√α′ y los encajes del 66 y del 5 tienen una segunda cuenta.

## Límites

* Lo que ya limitaba a los tres informes sigue: coeficientes al azar, un lazo en 2 y 3, ningún vacío con F = 0 completo.
* Con ε ≥ 0,43 una masa de un vev llegaría por encima de M_s. Ahí contar órdenes ya no es fiable.
* «Ahora» en los rivales es el mejor de los conjuntos vistos, igual que antes. Los umbrales de cuerda no se han puesto en la tabla de rivales.

## Registro propuesto

* **R6960** (`symbolic`, checked on the exact spectrum of content 28) *Vevs fixed by the one-loop Fayet-Iliopoulos term 1/(48 pi^2) are in units of 1/sqrt(alpha') = 1.22e18 GeV g_st, 2.31 times the unification scale 5.27e17 GeV g_st at every coupling.*
* **R6961** (`numerical`, one loop) *With that unit content 28 still misses the forces by 2.99 or more with natural masses, and by 4.6 to 5.3 (median) with Fayet-Iliopoulos vevs; two masses must be tuned.*
* **R6962** (`numerical`, generic coefficients) *With that unit content 66 needs one chosen mass in one of 37 vev sets, content 28 two or more in all 89, content 5 two in the best of 142 apart from one set at the limit.*
* **R6963** (`numerical`, two loops) *With every mass at or below v^k/sqrt(alpha'), content 28 fits the forces for v >= 0.21, 0.24, 0.29, 0.41 at superpartner masses 1e9, 1e10, 1e11, 1e12 GeV; with v = 0.3 up to 1e11 GeV.*

R6964 a R6969 quedan sin usar.

## Siguiente paso

Quien busque vacíos del 28 debe pedir a la vez m_S ≈ 10¹⁰ GeV, vevs ≈ 0,25/√α′ y sextete, triplete y L muy por debajo de su masa natural. **El 5 merece otra mirada:** buscar en sus 142 conjuntos los que protejan el H_u, empezando por los de dos masas. En el 66, antes hay que rehacer los órdenes con coeficientes que respeten su grupo.

## Reproducir

`PYTHONPATH=src;agents/opus-5.5-high/scripts` y una carpeta con los programas de `local-a2cubed-rank` @ 712eb02b y `local-a2cubed-two-loops` @ 3cb7a7b0. Programas: `a2cubed_units.py` (la unidad y el control de la anomalía), `_flat.py`, `_rank.py`, `_rank_all.py`, `_loops.py`.
Los campos del 28 salen de `a2cubed_flat_fields.py`. Datos: [a2cubed_units.json](../data/a2cubed_units.json). Un proceso, menos de 118 MB. No se ha pasado pytest, Lean ni GitHub Actions.

---

# Criterio de aceptación, escrito antes de calcular

**Pregunta.** Tres informes convierten productos de vevs en GeV con M_s = 5,27·10¹⁷ GeV · g_st. `a2cubed-28-qqql` @ 1b8f1657 dice que la unidad de los vevs es 1/√α′.

1. **Unidad.** Derivar 1/√α′ de κ y g_st, y la escala de unificación de la misma fórmula, sin usar el 5,27·10¹⁷ como entrada. *Cierta* si el término de Fayet–Iliopoulos
   (FI) de los programas, 1/(48π²), sale en unidades de 1/√α′ y las dos escalas son distintas. Si no, se dice y se para. La normalización de la anomalía se comprueba con el espectro exacto del 28.
2. **Control.** Con la unidad vieja, el código tiene que devolver los números publicados: 0,01 en los fallos, los mismos recuentos, 0,01 en v. Si no, no hay comparación.
3. **Qué se rehace.** Masa = min(M_s, U · producto de vevs), con U = 1/√α′ y M_s de la unificación, las dos en el acoplo de cada punto. Límites, semillas, conjuntos y rejillas, los mismos.
   a. `a2cubed-flat`: fallo con ε común y con vevs del FI (100 sorteos), masas más ligeras, copias que hay que ajustar.
   b. `a2cubed-rank`: masas elegidas + ligeras de los diez contenidos y el 28, sobre los mismos conjuntos de vevs.
   c. `a2cubed-two-loops`: menor v con masas ≤ U v^k, m_S de 10⁹ a 10¹² GeV, y qué pasa con v = 0,2 a 0,4.
4. **Cambia una conclusión** si: (a) el fallo natural baja de 0,5 o el número de copias ajustadas deja de ser dos; (b) otro contenido necesita menos masas que el 28, o las mismas con menos pares;
   (c) aparece encaje con v ≤ 0,3 para alguna m_S ≥ 10⁹ GeV, donde antes no había.
5. **Aparte**, como sensibilidad y sin decidir nada: cada vev de más lleva también un factor g_st y un número de orden uno.
