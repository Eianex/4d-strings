# M4 con coeficientes exactos: qué conjuntos de vevs tienen un vacío de verdad

> **Nota (integración 32).** El desajuste de 0,589 que se avisa debajo es el error de tres integrales de grado 7, no un conflicto (R8765, [degree6-audit.md](degree6-audit.md)). El aviso queda retirado.
>
> **Nota de la integración 25 (27 de diciembre de 2026).** El fichero del conjunto de M1 con 32 vevs declara un desajuste de 0,589 entre sus coeficientes calculados de grado 6 y 7 y la simetría oculta: hay que revisarlos antes de usarlos. El conjunto de M1 con 37 vevs conserva una pareja de tripletes de color de 0,3 a 8 GeV y queda apartado (`m1-exact.md`, R8176). Registrado como R8140 a R8147.

Tarea `m4-exact`, `opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs propuestos R8140 a R8149 (solo propuestas). Sin PR.
M4 = C14C91A0588D, M1 = 551D40AD725A. «Vev» = campo neutro encendido, en unidades de cuerda. «Pareja extra» = pareja de más, fuera de las tres familias. g_st = 1,12.
«Peso alto» = suma de los módulos de los términos de F de grado 5 en adelante, dividida por la de los de grado 3 y 4.

## Resultado

**Ningún conjunto de M4 da todavía nuestro universo.** Lo malo primero:

1. **El conjunto de 32 vevs queda apartado.** Una de sus ecuaciones obliga a que los términos de grado 7 sean tan grandes como el cúbico. Eso es así con cualquier valor de los coeficientes. Además μ es de clase 2w, como decía `k-masses`.
2. **De los 33 conjuntos de M4 con μ permitido en K, ninguno sirve.** Solo 4 admiten vevs pequeños, y los 4 tienen QdL sin ningún vev y también LLe.
3. **Con partes de esos conjuntos sí salen vacíos.** Hay dos que merecen nombre, y a los dos les falta materia o fuerzas:

| | M4, 32 vevs | **M4, 25 vevs** | M4, 35 vevs | M1, 32 vevs |
|---|---|---|---|---|
| ¿cero con la serie controlada? | **no, imposible** | en parte (§3) | **sí** | **sí** |
| vev mayor | 0,57 | 0,42 | **0,23** | **0,18** |
| peso alto | 4,4 | 0,24 (0,01 sin el grado 5, que es exacto) | **0,02** | **0,04** |
| sorteos con cero | 4 de 4 | 8 de 8 | 12 de 12 | 6 de 6 |
| seguido hasta grado | 8 | 13 | 12 | 10 |
| ecuaciones F que ya actúan / que pueden actuar a algún grado | 14 / no contadas | 10 / 12 | **11 / 11** | 7 / 8 |
| direcciones planas complejas que quedan | 3 | 4 | 9 | 9 |
| clase de μ | 2w | **K** | K, pero con un Higgs sin top (§4) | **K** |
| parejas extra sin masa | 1 d (hasta 6 vevs) | **ninguna** | 1 L, 2 d, 2 e (hasta 9 vevs) | 2 d (hasta 9 vevs) |
| fallo de fuerzas en 1/α (límite 0,5) | 4,4 a 4,6 | 8,2 a 8,5 | 18 | 6,5 |
| QdL / LLe / udd | nunca / nunca / nunca | **0 vevs** / nunca / nunca | 0 / 2 / nunca | nunca / nunca / nunca |

4. **Lo bueno es nuevo en M4 y M1:** hay ceros donde mandan los términos cúbicos y cuárticos, que son exactos. Existen con todos los sorteos probados y también multiplicando lo no calculado por 0,1, 0,3, 3 y 10. En M4 con 35 vevs, además, ya han aparecido todas las ecuaciones que la simetría permite a cualquier grado.

Un W truncado con números sorteados **no** es un vacío del modelo. Lo que afirmo es más débil: que el cero no depende de esos números en lo que he probado.

## 1. El conjunto de 32 vevs: las ecuaciones y los números que importan

Son 17 ecuaciones por componentes y 14 independientes: 31.1, 31.2 y 92.2 son un mismo invariante del SU(3) oculto, y 80.0 y 80.1 un doblete. Hasta grado 8 hay 191 términos después de quitar los ceros exactos, con 130 números libres.

**¿Se pueden absorber en los vevs? No.** (*symbolic*) La ecuación del campo 91.1 es, a cualquier grado,

F(91.1) = 58.2 · 82.0 · (1 + J).

- **Por qué.** Hay una carga oculta con +1 en 58.2, −1 en 41.1, 41.2 y 81.1, y 0 en los demás. Todo término de esta ecuación debe sumar +1, así que siempre lleva 58.2. Otra carga hace lo mismo con 82.0.
- **Qué implica.** Para F = 0 con los dos campos encendidos hace falta J = −1. Pero J empieza a grado 7: dos órdenes más de lo que debería ser pequeño.
- **Cuánto.** El primer término es J = 2,15 ± 0,03 × (17.1 · 52 · 72 · 88.1), *numerical*. El segundo, (51 · 52)², tiene cuatro campos de torsión y no lo he podido calcular. Si su r va de 0 a 1,12, los vevs de J tienen que valer entre 0,83 y 0,53.
- Apagar 58.2 u 82.0 tampoco vale: ninguna parte del conjunto conserva las masas con vevs pequeños (árbol completo, 5 nodos).

**El cero con los coeficientes nuevos.** Existe en el W truncado a grado 8 (61 de 100 arranques, 4 sorteos, V entre 10⁻¹¹⁶ y 10⁻¹⁴²), pero es peor que antes: vev mayor 0,57 en vez de 0,50. Por grados, 0,46 / 0,05 / 0,49 / 0,05 / 1,08 / 0,62. No lo he seguido a grados 9 y 10: el argumento anterior ya lo descarta.

## 2. Coeficientes calculados

W lleva (g_st Λ)^(k−3) · r · campos, con Λ = 2,235. Están en `data/m4_exact_coefficients.json` (M4) y `data/m4_exact_coefficients_M1.json` (M1), y sirven para cualquier conjunto.

| grado | cómo | valores de r |
|---|---|---|
| 5, hasta dos campos de torsión | fórmula de una variable, 40 cifras (*numerical*) | ±1, ±3/4, ±1/2, ±1/4, 2^(−1/2), 2^(−4/3), 2^(−11/6), 2^(1/6), 0,2884, 0,4820 |
| 6 | regla de los coeficientes, valor cerrado | 0, ±1/12, ±1/6, ±1/4, ±3/8, ±1/2, 2^(−1/2), ±3/4, ±1 |
| 6 y 7, sin valor cerrado | integral por Monte Carlo, con error | de 0,005 a 0,78; error típico 1 %, mayor en los pequeños |
| cuatro campos de torsión, y algunos más | no calculados | siguen sorteados |

- **Razones exactas.** Reutilizo los programas de `m12-higher`: si dos integrandos simetrizados son proporcionales, sus integrales también. Así una integral fija varios términos.
- **Comprobación.** Un valor de grado 6 que la regla da como 1 sale 0,998 ± 0,004 por integral. Dos de grado 5 (0,2884 y 0,4820) salen 0,2906 ± 0,0019 y 0,4810 ± 0,0023. Los conocidos encajan en los invariantes ocultos con desajuste menor que 5·10⁻⁹.
- Los pocos valores con error comparable al propio número no distinguen cero de no cero. Están marcados con su error.

## 3. Los conjuntos con μ en K

**El argumento de la clase, comprobado (32 vevs).** H_u es 68.0/99.0 y H_d es 19.0/78.0. He sumado sus cargas y las he reducido por la red de los 32 vevs. El resultado es 2w, con 3w = 0. W exige clase w y K exige clase 0, así que μ no sale de ninguno de los dos a ningún grado. Coincido con `k-masses` (*symbolic* la clase; *heuristic* que eso deje un chargino demasiado ligero, porque supone que no hay otra fuente).

**Los 33 de la lista.**
- 29 de los 33 no admiten vevs pequeños hasta grado 8. En 19 de ellos se ve ya en una sola ecuación, del tipo X₀(1 + J).
- Los 4 que sí tienen QdL cúbico y LLe. Uno, el de 35 vevs con Z₂ 102, da el cero controlado de la tabla.
- Los que no tienen QdL, LLe ni udd son dos (36 y 32 vevs, Z₂ 54). No admiten vevs pequeños y no les veo masa de quarks down hasta 3 vevs.

**Partes de conjuntos.** W = 0 se conserva al apagar campos y no aparecen ecuaciones nuevas. Con las partes de los 543 conjuntos listados busqué ceros en 225 candidatos de M4 con μ en K:

| peso alto a grado 8 | candidatos |
|---|---:|
| menor que 0,2 | 38 |
| de 0,2 a 1 | 22 |
| mayor que 1 | 30 |
| sin ecuación hasta grado 8 | 29 |
| sin cero en 12 arranques | 106 |

**Una advertencia que tumba a casi todos.** Entre grado 9 y 11 aparecen ecuaciones nuevas. Repetí la búsqueda a grado 11 en los 89 con peso menor que 1 o sin ecuación: **68 se quedan sin cero**. Quedan 21, y a muchos les faltan más ecuaciones por aparecer que direcciones libres tienen.
Con peso alto menor que 0,35 y sin más ecuaciones pendientes que planas quedan **tres: 35, 29 y 25 vevs**. Un cero a grado 8 con ecuaciones pendientes no vale: hay que contar los campos que pueden tener ecuación algún día.

**M4, 35 vevs** (*numerical*): 11 campos pueden tener ecuación a algún grado y los 11 la tienen ya a grado 11. El cero sigue ahí, a grados 11 y 12, con 9 planas complejas de sobra. Es el resultado de existencia más firme de esta tarea. Que la serie completa converja no está probado.

**M4, 25 vevs** (*numerical*): cinco ecuaciones las fijan términos calculados (31.2, 44, 50, 51 y 57). Las otras cinco (4.2, 14, 42, 53 y 90) solo tienen términos de grado 6 a 10 sin calcular. El cero existe en todos los sorteos, pero esa mitad **depende de ellos**. Al pasar de grado 10 a 11 no lo sigue el método de Newton; reaparece desde arranques al azar (26 a 28 de 30) a grados 11, 12 y 13.

**M4, 29 vevs, candidato sin certificar** (*numerical*): las 14 ecuaciones posibles ya están, vev mayor 0,34, peso alto 0,12 en el mejor sorteo y hasta 3 en el peor. Aparece en los 8 sorteos y se sigue hasta grado 13.
Pero V se para en 10⁻⁴² y **no cumple la regla de 10⁻⁵⁰**. Parece el redondeo a 16 cifras de los coeficientes sorteados, porque las ecuaciones no son todas independientes; no lo he demostrado. Materia: todas las parejas de color y e pesan más de 3·10¹¹ GeV y hay un top cúbico, pero quedan tres pares de dobletes de más hasta 10 vevs. Fallo de fuerzas 6,4.

## 4. Materia, fuerzas y protón en el mejor: M4 con 25 vevs

Es el mejor de M4 con μ en K porque es el único en el que queda ligero **solo un par de Higgs y las tres familias**.

- **Parejas extra** (*numerical*, 3 sorteos). Todas pesan: L desde 5·10¹² GeV, d desde 5·10¹⁰ GeV, e desde 5·10¹² GeV, y Q 4·10¹⁷ GeV. Las más ligeras salen de 8 a 10 vevs y dependen del sorteo.
- **Yukawas.** Top 0,59 con dos vevs. Con el H_d que tiene μ en K (78.0): un quark down con 10⁻⁵ (8 vevs), muy por debajo del bottom, y ningún lepton cargado. **Por clases W no da más que un up y un down, a ningún grado:** todo lo demás necesita otra fuente.
  El programa muestra además un Yukawa de lepton de 1,0. Es de una compañera de los bosones de gauge rotos, no de un lepton ligero, y no cuenta.
- **Fuerzas**, sin ajustar nada: fallo de 8,2 a 8,5 en 1/α con los compañeros a 2,5 TeV. No unifica.
- **Protón.** udd y LLe, nunca. QdL sí, sin vevs por clases; en el cero, las parejas ligeras con carga de QdL lo tienen desde 6 vevs, hasta 0,07. Viola el número leptónico: solo no desintegra el protón, pero da masa a los neutrinos y no he mirado si es demasiada.
  uude aparece desde 4 vevs y QQQL desde 6. **No he calculado la vida media.**
- **Neutrinos.** LH_uLH_u está permitido desde 3 o 4 vevs. No he calculado la masa.

**M4 con 35 vevs no es nuestro universo.** El H_u con top cúbico (68.0/99.0) tiene masa permitida en W a grado alto. El H_u que queda ligero, 73.2, no tiene Yukawa de quarks up hasta 7 vevs. Fuerzas: fallo 18.

**El lepton sin masa del conjunto de 32 vevs.** Es cero en W a todo grado, por clases. En K sí está permitido, para L = 67.0 con los e de la clase de 6.0. Pero K lo da multiplicado por m₃/₂/M: para la masa del electrón haría falta m₃/₂ de 10¹² a 10¹³ GeV (*heuristic*). Con compañeros a escala TeV, en la práctica es cero.

## 5. M1, solo lo que dejo hecho

M1 lo lleva ahora `m1-exact`. Lo que sigue es de esta rama:

- **35 vevs, el más completo de lo visto:** peso alto 0,08, vev mayor 0,16, 17 ecuaciones, μ en K, ninguna pareja extra sin masa hasta 7 vevs, top con 2 vevs, bottom cúbico, ningún lepton hasta 4 vevs, sin QdL, LLe ni udd. Dos sorteos, grado 8. En `data/m4_exact_scan_M1.json`.
- **32 vevs:** la tabla de arriba. Top y bottom cúbicos. Por clases, ningún lepton cargado tiene masa de W.
- **37 vevs:** peso alto 0,045, vev mayor 0,25, seguido a grado 10; 13 ecuaciones de 17 posibles. Top cúbico, bottom con 2 vevs, un lepton con 3; uude sin vevs. Dos parejas d sin masa hasta 6 vevs y con unos GeV hasta 9.
- **36 vevs (Z₂ 115):** el cero no aparece (0 de 24) con los valores exactos de grado 5 y 6.
- Quedan 266 partes sin probar, listadas en el mismo fichero.

## 6. Elegido y reproducido

**Elegido:** el modelo, el conjunto de campos encendidos (uno entre cientos), el punto de la variedad plana (el de vev mayor más pequeño), el sorteo de lo no calculado y la escala de los compañeros en las fuerzas. Ningún número ajustado a un dato.

**Reproducido en M4 (25):** grupo del Modelo Estándar, tres familias, ningún extra ligero, un par de Higgs con μ posible en K, un top pesado, sin udd ni LLe.
**No reproducido:** la unificación de fuerzas, la masa de dos familias de quarks y de los tres leptones cargados, el valor del bottom y la ausencia de QdL.
**No calculado:** vida del protón, neutrinos, mezclas, ruptura de supersimetría, módulos y constante cosmológica.

## 7. Qué depende de sorteos y dónde puede fallar

- Los términos con cuatro campos de torsión no están calculados en ningún conjunto, y casi todo desde grado 8 está sorteado, con módulos de orden 1. Si alguno fuera cero exacto, M4 (25) podría perder el cero; M4 (35) solo por la ecuación 53 o la 90.
- La búsqueda usa dos sorteos y pocos arranques: «sin cero» no es una prueba de que no lo haya.
- La lista de partes se hizo con al menos un top por clases y como mucho una pareja extra. No cubre conjuntos nuevos.
- «Seguido a más grados» no mide la convergencia de la serie completa.

## 8. Propuestas para el registro

- **R8140** (*symbolic*): On the 32-vev set of C14C91A0588D the F equation of field 91.1 is X0 (1 + J) at every degree with X0 = 58.2 82.0 cubic, so no zero with all fields on has a controlled series, whatever the coefficients.
- **R8141** (*numerical*): Coefficients of degree 5 to 7 entering F on the listed vev sets of C14C91A0588D and 551D40AD725A: closed values up to degree 6, Monte Carlo values with errors, and exact ratios; terms with four twist fields are left out.
- **R8142** (*symbolic*): On the 32-vev set of C14C91A0588D the mu term has class 2w, allowed neither in W nor in K at any degree.
- **R8143** (*numerical*): Of the 33 listed sets of C14C91A0588D with mu allowed in K, 29 admit no zero with small vevs to degree 8 and the other four allow QdL and LLe.
- **R8144** (*numerical*): C14C91A0588D has a 35-vev set with a zero of F and D (V below 1e-110, largest vev 0.23) set by the exact cubic and quartic terms, present in 12 of 12 draws and at degree 12, where all 11 F equations allowed by the charges are present; its matter is not realistic.
- **R8145** (*numerical*): C14C91A0588D has a 25-vev set, mu allowed in K, with a zero to degree 13 in all draws at which only the three families and one Higgs pair are light; five of its ten F equations rest on uncalculated coefficients, W gives mass to one up and one down quark only, and 1/alpha misses by 8.
- **R8146** (*numerical*): 551D40AD725A has 32- and 37-vev sets, mu allowed in K and no QdL, LLe or udd, with zeros set by exact cubic and quartic terms (largest vev 0.18 and 0.25) that persist to degree 10.
- **R8147** (*numerical*): Of 89 parts and sets of C14C91A0588D with mu allowed in K that pass at degree 8, 68 show no zero at degree 11 in twelve starts, because new F equations appear; three (35, 29 and 25 vevs) keep one with small high-degree terms and no more pending equations than flat directions.

R8148 y R8149 quedan libres.

## 9. Siguiente paso exacto

1. **M4 (25):** calcular los términos de grado 6 con cuatro campos de torsión de las ecuaciones 14 y 53, y los de grado 9 de 4.2 y 90. Son los que deciden si el cero es del modelo.
2. **M4 (29):** guardar los coeficientes sorteados con más cifras y ver si V baja de 10⁻⁵⁰; después, mirar a qué orden pesan los tres dobletes de más.
3. **M1 (35):** seguirlo a grado 12 y calcular sus coeficientes de grado 5 y 6. Es de `m1-exact`.

**Reproducir** (en `scripts/`): `m4_exact_scale.py` (¿caben vevs pequeños?), `m4_exact_subsets.py` y `m4_exact_flat.py` (partes), `m4_exact_coefficients.py` (coeficientes; necesita dos ficheros de `m12-higher`, dice cuáles), `m4_exact_zero.py` (32 vevs), `m4_exact_scan.py` (barridos a grado 8 y 11), `m4_exact_controlled.py` (sorteos y grados), `m4_exact_point.py` (materia y fuerzas), `m4_exact_matter.py` (rangos de las partes).
Prueba dirigida: `scripts/m4_exact_test.py`, pasa. Repite en 80 cifras cinco ceros guardados (V < 10⁻⁵⁰), comprueba las cargas del argumento del §1 y un par de valores iguales por simetría.
Datos: `data/m4_exact_*.json`.
