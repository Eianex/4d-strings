# M1 = 551D40AD725A: el mejor conjunto de vevs y qué queda sin saber

> **Nota (integración 51, 29 de diciembre de 2026).** M1 pasa de candidato a **en reserva** (R10164 a R10166, [m1-joint.md](m1-joint.md)). La simetría del conjunto de 35 campos deja dos neutrinos sin masa en W y prohíbe mezclar quarks a cualquier orden. El fallo de las fuerzas, de 3,1 a 3,5, era el de un punto y no el mínimo del conjunto (R10161).

Tarea `m1-exact`, `opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs propuestos R8170 a R8179. Sin PR.

## Resultado

1. **Mejor conjunto: una parte de 35 vevs del conjunto viejo de 37.** Tiene μ en K, todas las parejas extra pesadas (la última a 5 vevs; octete y triplete débil a 9) y ceros de F controlados que **no dependen de los sorteos**. El conjunto de 37 entero no admite ceros con vevs pequeños; hay que apagar dos campos. *(numerical)*
2. **Ningún conjunto visto de M1 con μ en K da masa a las tres familias en W.** El máximo es (up, down, leptones) = (2, 2, 3); el elegido da (2, 2, 1). *(symbolic, en la lista recorrida)*
3. **Hay un choque.** Con el top cúbico, alguna pareja extra queda casi sin masa. Con todas las parejas pesadas, el top sale de tres vevs o más. El conjunto controlado de 37 de m4-exact cae en lo primero: una pareja de tripletes de color de **0,3 a 8 GeV**, ya excluida. *(numerical)*
4. **En el punto elegido:** y_t = 0,43–1,9 y y_b = 0,16–0,95 según el sorteo de los acoplos con carga. No se cumplen las fuerzas (fallan 3,1–3,5 en 1/α sin ajustar masas), ni los neutrinos (≤ 1e-11 eV), ni el protón con esa misma escala de supersimetría.

M1 sigue vivo como modelo, pero no es un vacío de nuestro universo.

## 1. Qué conjunto

De la lista, 7905 conjuntos tienen un solo par de Higgs y ninguna otra pareja sin masa; 3123 tienen además μ de clase 0 (masa en K) y top permitido. Recorrí con todas sus partes los primeros 1925: incluyen todos los que podrían dar masa a dos o más quarks up. Del resto (1198) solo miré los de top cúbico con la última masa a 9 vevs o menos: son 22, y **ninguna** parte llega a tener dos incógnitas de sobra. Quedan 80 partes que pasan los filtros a todo grado.

«Margen» = direcciones planas de D menos ecuaciones F independientes de **cualquier** grado. «Tardías» = ecuaciones que solo aparecen por encima de grado 8; no se veían antes y las sumé con sus primeros términos.

| conjunto | rangos (u, d, l) | top desde | última masa | margen | ecuaciones (tardías) | ceros / arranques | términos altos / exactos |
|---|---|---|---|---|---|---|---|
| **35 vevs, elegido** | 2, 2, 1 | 3 vevs | 5 (octete y triplete 9) | 2 | 20 (2) | 56/64 | **0,007–0,014** |
| 35 vevs, segundo | 2, 2, 1 | 3 | 5 | 2 | 20 (2) | 28/32 | 0,07–0,12 |
| 35 vevs, tercero | 2, 2, 1 | 3 | 5 | 2 | 20 (3) | 29/32 | 0,3–1,1 |
| 35 vevs, cuarto | 2, 2, 1 | 3 | 9 | 2 | 19 (2) | 32/32 | 0,8–1,2 |
| 35 vevs (2, 1, 2) | 2, 1, 2 | 3 | 12 | 4 | 15 (3) | 16/32 | 0,03–0,06 |
| 32 vevs (2, 2, 3) | 2, 2, 3 | 3 | 15 | 1 | 18 (6) | 8/12 (una ecuación dependiente fuera) | 2,4–3,7 |
| 23 y 26 vevs, top cúbico | 2, 1, 1 | cúbico | 7 | 0 | 10 y 13 | 0/12 y sin vevs pequeños | – |
| 30 vevs, top cúbico | 2, 1, 1 | cúbico | 11 | 2 | 9 (4) | 0/80 | – |
| 37 vevs de m4-exact | 1, 1, 3 | cúbico | 16 (sale a 19) | 6 | 15 (2) | 25/32 | 0,007–0,02 |

* **37, 31 y las 44 de reserva.** El 37 viejo queda descartado como punto: sus ecuaciones no se compensan con vevs pequeños. Las 44 de reserva están dentro de la lista filtrada; las de 36, 32 y 31 vevs tienen el top del Higgs de verdad ligero a 8–17 vevs, así que no sirven.
* **uude está permitido por clases en los 80.** En el elegido, `QdL`, `LLe`, `udd` y `L H_u` están prohibidos a todo grado; quedan `uude` (desde 2 vevs) y `QQQL` (desde 4).
* **Un conjunto que «no tiene ecuaciones hasta grado 8» sí las tiene después**, a menudo con un solo término. Contarlo así daba por buenos conjuntos sin cero.

## 2. Las ecuaciones y lo que no se sabe

Son 20 ecuaciones: 17 empiezan en grado 3 o 4 con término exacto, la de 27.0 en grado 6, y las de 59.1 y 116.0 en grado 10. La lista completa, con los términos por grado, está en `data/m1_exact_tables.json` («independence»). Las que más cuentan:

| F de | términos exactos (cúbicos con 1,000; cuárticos con 1,252 a 2,810) | primer término no exacto |
|---|---|---|
| 10.0 | 0.3·4.1 y 92.2·111.1·121.0 | grado 6 |
| 26.0 | 68·124, 69.2·121.0 y 1.0·(57·94.1 …) | grado 5 |
| 56.0 | 44·89 y 68·86 | grado 5 |
| 67.0 | 0.3·115.1 y 35.1·84 | grado 5 |
| 23.1, 23.2, 24.0, 25.0 | {0.4, 0.3, 3.0, 2.0} × la misma suma (57·94.1 + 59·92.2 + 64·89 …) | grado 6–7 |
| 27.0 | ninguno | grado 6 |
| 59.1, 116.0 | ninguno | grado 10 |

* **Una relación exacta.** 59.1·(59.0) + 4.2·(4.1) + 115.2·(115.1) + 121.1·(121.0) = 0, por un generador oculto roto. Quedan **19 condiciones independientes para 35 vevs**, y 4 direcciones reales planas una vez quitadas las de gauge.
* **Números que faltan.** Hasta grado 8: 245 términos, 42 conocidos y 203 sorteados. Cambiar la escala de los vevs y de las ecuaciones absorbe solo **14** números. Los vevs no absorben el resto.
* **Aun así, que haya cero no depende de ellos.** Con cinco sorteos hay 9–12 ceros de 12 arranques, y lo mismo multiplicando todo lo sorteado por 0,1, 0,3, 3 y 10. Al añadir los 443 términos de grado 9 y 10 se siguen **39 de 39** ceros. Lo que cambia con el sorteo es dónde cae el cero.

## 3. El cero

* **Punto controlado:** los términos de grado 5 o más suman 0,6–1,4 % de los cúbicos y cuárticos en los cinco sorteos hasta grado 8; hasta grado 10, 0,6–1 % en tres de cuatro sorteos y 38 % en el cuarto. Mayor vev 0,38–0,55.
* **Solo con cúbicos y cuárticos no basta:** 27.0, 59.1 y 116.0 no tienen términos exactos. Ningún punto queda fijado solo por lo calculado.
* **Punto guardado** (`data/m1_exact_vacuum.json`, 70 cifras): top subido por las direcciones planas; V = 3e-140; mayor vev 0,58; W = 0 a todo grado por la simetría R. Suma de |términos| de F por grado: 0,20 · 1,08 · 0,006 · 0,020 · 0,006 · 0,032 · 0,006 · 0,039 · 0,010 · 0 · 0,013 (grados 3 a 13). Es decir, el 10 % es alto y **no baja de grado 8 a 10**: aquí la serie está en el límite.
* **Comprobación con otro programa** (`m1_exact_check.py`, desde las listas crudas de 272 estados): D ≤ 1e-51, parte cúbica y cuártica igual en 5e-18, W = 0. El único estado fuera de las 19 ecuaciones es 4.2: truncado en grado 10 su F vale 0,0051403668, justo lo que la relación da con los términos de grado 11–13 de 59.1 (0,0051403668), así que se anula al incluirlos.
* **Ceros de M1 de m4-exact, comprobados igual:** los dos pasan (|D| ≤ 6e-52, |F| ≤ 4e-18). **Aviso:** el fichero de 32 vevs declara un desajuste de 0,589 entre algunos coeficientes calculados de grado 6–7 y la invariancia oculta; el de 37 no (7e-16). Esos términos son pequeños en su cero, pero hay que revisarlos.

## 4. Física en el punto guardado

Ocho sorteos de los acoplos con carga no calculados. Masas y Yukawas a la escala de cuerdas.

| cosa | sale | estado |
|---|---|---|
| tres familias, un par de Higgs, sin carga fraccionaria | sí | reproducido |
| μ | solo desde K, del orden de m_S | reproducido |
| parejas extra | todas entre 2e14 y 2,5e18 GeV | reproducido |
| protón, dimensión 4 | prohibido a todo grado | reproducido |
| y_t | 0,43–1,92 | elegido (subido por las planas) |
| y_c / y_t | 0,02–0,27 (real a esa escala ~0,003) | no |
| y_u, y_d, y_e, y_μ | 0 en W | no; de K salen ≤ 1e-14 |
| y_b | 0,16–0,95 | exige tan β ~ 30–150 (m_b ~ 1 GeV a esa escala) |
| y_s / y_b | 0,003–0,02 (real ~0,02) | algo bajo |
| y_τ / y_b | 0,05–0,34 (real a esa escala, del orden de 1–2) | bajo |
| fuerzas, sin ajustar ninguna masa | fallo 3,1–3,5 en 1/α, con m_S de 2,5 a 6 TeV | no (sin parejas extra: 3,9) |
| protón, dimensión 5 | mayor κ de 23 a 730 /M_s por tripletes pesados; exige m_S ≥ 5e11 a 1e13 GeV | choca con las fuerzas (fallo ~10 con m_S ≥ 1,5e11) |
| neutrinos | dos sin masa en W; el tercero ≤ 1e-11 eV | no |

* **Protón.** uude directo es 0 a 3 vevs; todo viene de cambiar tripletes. La cota usada es κ/(M_s m_S)·2,7e-3 ≤ 1e-31 GeV⁻² (`reports/local-wide2-chosen.md`) y tomo el mayor κ entre campos ligeros. Es pesimista: dos quarks up y dos leptones siguen sin masa y su base no está definida. QQQL sin el top es 0.
* **Neutrinos.** L H_u N existe con acoplos de orden 1, pero los N forman parejas entre ellos (2e14–1,4e18 GeV) y no violan número leptónico: la masa ligera se cancela. El tercer neutrino tenía un N sin masa hasta 5 vevs; a 8 vevs lo gana.
* **El otro punto (hasta grado 8)** da y_t = 0,2–0,75, y_c/y_t ≈ 0,02, y_s/y_b ≈ 3e-4 y κ = 4–8 (m_S ≥ 1e11): mejor protón, peor s/b.

**Elegido:** el conjunto; el punto en 4 direcciones planas reales (una usada para el top); m_S y la escala x en las fuerzas; tan β. **Sorteado:** todo coeficiente de grado 6 o más y casi todos los de grado 5. **Reproducido sin elegir:** grupo y tres familias, cargas, un Higgs ligero con μ en K, extras pesados, protón de dimensión 4 y 6. **No reproducido:** fuerzas (dos relaciones), charm y familias ligeras, neutrinos, protón de dimensión 5 junto con las fuerzas.

## 5. Límites

* La lista es la de M1 ya guardada; 8 ramas del árbol se cortaron por tiempo. De los 1198 conjuntos con un solo up solo miré los de top cúbico y última masa ≤ 9.
* Una masa «a n vevs» es una cota inferior por programación lineal; en el elegido el octete sale a 9, no a 6,4.
* Las ecuaciones tardías entran con sus 10–14 primeros términos. Eso puede romper una relación exacta y pedir una condición de más; lo comprobé quitando ecuaciones una a una en ocho conjuntos y solo cambió el de 32 vevs (2, 2, 3).
* «0 ceros de 12» es una búsqueda corta, no una prueba.
* Con g_st·Λ·v ≈ 1 para los vevs mayores (0,4), las masas a 9 vevs (octete, triplete) pueden cambiar mucho con grados más altos.
* **Un W truncado con coeficientes sorteados no es un vacío del modelo.** Lo que no depende de los sorteos: los filtros por clases, el recuento a todo grado y, visto en números, que hay ceros. Lo que sí: el punto, y_t, y_b, κ y las masas.

## 6. Registro propuesto

* R8170 (symbolic) M1: of the 3123 listed sets with mu in K, the parts of the first 1925 leave 80 with every extra pair massive and F solvable by counting at every degree; none gives three massive families in W, the best ranks are (2,2,3).
* R8171 (symbolic) M1: uude is allowed by classes in all 80 parts; in the chosen 35-vev set QdL, LLe, udd and L H_u are forbidden to every degree.
* R8172 (numerical) M1: sets without F equations to degree 8 get them at degree 9 and above; with these equations the cubic-top sets with the last mass at 11 vevs or before show no zero.
* R8173 (numerical) M1: the 35-vev part of the old 37-vev set has zeros of F and D for every draw, for drawn coefficients times 0.1 to 10, and followed to degree 10 (39 of 39); high terms down to one per cent of the exact ones.
* R8174 (symbolic) M1, 35-vev set: 20 equations, one exact relation from a broken hidden generator, 19 conditions; 203 of 245 terms to degree 8 not calculated, 14 absorbed by rescalings.
* R8175 (numerical) M1: independent evaluation from the raw lists of the 35-vev zero and of the two controlled zeros of m4-exact.
* R8176 (numerical) M1: the controlled 37-vev set of m4-exact keeps a colour triplet pair at 0.3 to 8 GeV, its last mass needing 19 vevs.
* R8177 (numerical) M1, 35-vev zero: extra pairs from 2e14 GeV, top Yukawa 0.4 to 1.9, bottom 0.16 to 0.95, massless up, down, electron and muon in W.
* R8178 (numerical) M1, 35-vev zero: gauge couplings missed by 3.1 to 3.5 in 1/alpha with no mass fitted; dimension 5 proton decay by heavy triplets asks for m_S above 5e11 GeV, where they are missed by about 10.
* R8179 (numerical) M1, 35-vev zero: two neutrinos massless in W and the third below 1e-11 eV.

## 7. Siguiente paso exacto

Calcular los coeficientes que deciden el punto elegido: el de grado 6 de 27.0 (0.3·0.4·3.0·65·100) y los de grado 5 de 26.0, 56.0, 67.0, 87.0, 109.0 y 113.0, con `m4_exact_coefficients.py`. Después, los tres del top, 15,69 × (44·89·124, 68·86·124, 69.2·86·121): son el mismo invariante de seis campos y fijan y_t sin sorteo. No hace falta más búsqueda de conjuntos.

## Reproducir

`PYTHONPATH=src:agents/opus-5.5-high/scripts` más los programas `m4_exact_*.py` y sus datos (rama `opus-5.5-high/m4-exact`), y los ficheros de etiquetas y campos de `generic_count_labels.py`: `m1_exact_parts.py` (partes), `m1_exact_cubic.py` (resto con top cúbico), `m1_exact_high.py` (ecuaciones tardías), `m1_exact_full.py` (ceros y subida del top), `m1_exact_relations.py`, `m1_exact_robust.py` (sorteos), `m1_exact_ten.py` (grado 10), `m1_exact_physics.py`, `m1_exact_store.py`, `m1_exact_check.py`. Prueba dirigida, sin ficheros externos y en un segundo: `python agents/opus-5.5-high/scripts/m1_exact_test.py` (cuatro comprobaciones, pasan).

## Criterios, escritos antes de calcular

1. **Conjunto.** Se filtra solo por simetría, a todo grado: ninguna pareja extra sin masa, exactamente un par de Higgs ligero, μ de clase 0 (masa en K), top permitido, ningún U(1) de más sobre la materia. Las masas tienen que poder salir con potencias positivas de los vevs. Entran las 10 173 filas de la lista de M1 y también sus partes: apagar un vev nunca devuelve algo perdido, así que el árbol se corta en el primer fallo.
2. **Cero de F.** Se pide que las ecuaciones admitan vevs pequeños (que los términos más bajos de cada ecuación se compensen, con el término de Fayet-Iliopoulos puesto). Un conjunto sin ninguna ecuación a ningún grado gana a todos: su existencia no depende de coeficientes.
3. **Desempate:** rangos de los Yukawas por clases, vevs que pide la última masa, uude/QdL/LLe/udd.
4. **Vacío** = V < 1e-50 en precisión extendida, D = 0 con todos los generadores ocultos, rangos contados en el punto, estable al sumar dos grados, y términos de W de grado alto menores que los bajos.
5. Lo que use coeficientes sorteados se dice. Elegido contra reproducido al final.
