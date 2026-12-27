# M4 y M1: listas completas y el mejor conjunto de cada uno

> **Nota del 27 de diciembre de 2026 (integración 25).** El conjunto de M4 con 32 vevs no puede tener un cero con la serie bajo control (R8140). El de M1 con 37 no admite vevs pequeños entero, pero sí una parte de 35 (R8173). Ver `m4-exact.md` y `m1-exact.md`.

Tarea `m1-m4-lists`, `opus-5.5-high` (Opus 5.6), 26 y 27 de diciembre de 2026. IDs propuestos R8090 a R8099 (solo propuestas). Sin PR.
M1 = 551D40AD725A, M4 = C14C91A0588D. «Vev» = campo neutro encendido. «Pareja extra» = pareja de más, fuera de las tres familias. Vevs y masas en unidades de cuerda.

## Resultado

**Sí en los dos modelos: hay conjuntos con F = 0 a grado más bajo, parejas extra con masa, Higgs protegido y top. En M1, además, uude prohibido a todo grado, pero no todo a la vez en el mismo conjunto.**

| | M4, 32 vevs | M1, 37 vevs | M1, 35 vevs |
|---|---|---|---|
| F = 0 desde grado | 8 | **7** (antes 13 con Higgs protegido, 9 sin él) | 9 |
| V del cero, en 70 cifras | 8·10⁻¹³⁹ | 3·10⁻¹¹⁶ | 5·10⁻¹¹⁸ |
| planas reales | 6 | 8 | 10 |
| vev mayor | 0,50 | 0,58 | 0,41 |
| ¿sigue el cero dos grados más arriba? | sí | sí | sí |
| grupo oculto que queda | ninguno | ninguno | ninguno |
| parejas extra de color, e, triplete, octeto | todas con masa | todas con masa | todas con masa |
| pares de Higgs sin masa | **1, protegido** | **1, protegido** | 1 protegido + 1 que pesa desde 10 vevs |
| rango up / down / leptones | 3 / 3 / 2 | 1 / 1 / 1 | 1 / 1 / ver §3 |
| QdL, LLe, udd, LH_u | nunca | nunca | nunca |
| uude | desde 3 vevs | desde 2 vevs | **nunca** |
| QQQL | desde 5 vevs | desde 4 vevs | desde 7 vevs |
| serie de W bajo control | **no** | **no** | mejor, sin garantía |

En los tres, una simetría R hace W = 0 a todo grado sobre el conjunto y el Higgs sale ligero sin ajustar nada.

**El precio, y va por delante:**

1. **La serie no está controlada en los dos conjuntos más completos.** Sumo los módulos de los términos de F por grado. En M4 (32) crecen: 0,34 a grado 3 y 1,96 a grado 9. En M1 (37), con los ceros exactos: 0,26 a grado 3
   y 0,20 a grado 9, sin bajar. Son ceros del W truncado, no vacíos establecidos de la cuerda. En M1 (35) bajan de 0,17 a 0,008 a grado 11.
2. **Solo los grados 3 y 4 llevan coeficientes exactos.** Desde el 5 entran los ceros exactos que da la regla; el resto es un sorteo, un número por invariante oculto.
3. **Los tamaños de los Yukawas no salen.** M4 (32) da up 1,96 / 0,13 / 0,09 y deja un leptón sin masa. En M1 (37) el bottom (2,6 a 2,9) sale mayor que el top (0,07 a 0,11).
4. No he calculado K, los módulos, la escala de ruptura de SUSY ni los neutrinos.

## 1. Las listas

Lista = conjuntos con simetría R, dentro de cada Z₂ que protege al protón, salvo simetría de Weyl oculta (*numerical*).

| | M4 | M1 |
|---|---|---|
| simetrías Z₂ recorridas | **132 de 132** | **273 de 273** |
| parejas extra sin masa admitidas | hasta 1 | 0 |
| conjuntos guardados (exceso ≥ −8) | 57 087 | 10 173 |
| pasan a la prueba de rango | 543 | 1 318 (todos los de exceso ≥ 0 que cumplen el protón) |
| con solución desde grado 5 / 6 / 7 / 8, y D = 0 oculto | 1 / 2 / 27 / 41 | 0 / 20 / 29 / 58 |
| sin solución hasta grado 8 | 472 | 1 175 |

- En M4 el corte de exceso se rehízo contando que las potencias son positivas. **En M1 no**: los 8 848 conjuntos de exceso negativo quedan sin recontar.
- **M4:** 9 de los 71 resolubles no tienen pareja extra sin masa, tienen exactamente un par de Higgs protegido y un top cúbico (masas hasta 6 vevs). El de 32 vevs tiene una pareja d que solo pesa con 10 vevs (2·10⁻⁴),
  pero es el único grupo con up y down de rango 3.
- **M1, uude:** de los 1 325 conjuntos de exceso ≥ 0, **solo 23 lo prohíben por clases**; 18 tienen D = 0 oculto; uno tiene solución desde grado 9 y cinco desde 10. En los seis, QdL, LLe, udd y LH_u tampoco salen nunca.
  Ninguno de los 1 325 prohíbe a la vez uude y QQQL.
- **M1, resto:** miré masas y Yukawas de los 49 resolubles a grado 6 o 7. El de 37 vevs es el único de ellos completo (cero parejas extra, un par de Higgs, top). Los 58 de grado 8 quedan sin mirar.

**Aviso del signo (`sym-coefficients`).** Los programas de `generic-count` sí lo tenían: afecta al multiplete 39 de M1 y a los 67 y 73 de M4. Está corregido aquí.

## 2. Los ceros

Todos con los cúbicos y cuárticos exactos (desajuste ≤ 9·10⁻¹⁶) y D = 0 con todos los generadores ocultos (*numerical*). `m1_m4_test.py` los repite en 80 cifras solo con los números guardados: pasa en los tres.

| conjunto | ceros exactos puestos | aciertos | otros sorteos | grados añadidos |
|---|---|---|---|---|
| M4, 32 | hasta 8 | 5 de 8 | 3 de 3 | 9 y 10, vevs ≤ 0,55 |
| M1, 37 | hasta 7 | 4 de 8 | 3 de 3 | 8 y 9, vevs ≤ 0,55 en el guardado |
| M1, 35 | hasta 8 | 8 de 8 | 3 de 3 | 10 y 11, vevs ≤ 0,43 |

- «Sigue» no quiere decir «no se mueve»: al subir de grado algún vev cambia por un factor 2 a 5, y hasta 54 en un sorteo de M1 (37).
- **Los ceros exactos importan.** En M1 (37) quitan 13 de 22 términos de grado 5 y 42 de 81 de grado 6. El cero sigue, pero el vev mayor pasa de 0,33 a 0,58 y se pierde el control que parecía haber.

## 3. Yukawas, y qué confirman o tumban los coeficientes exactos

- **M4 (32).** Up y down de rango 3 con términos cúbicos y de 1 vev. Leptones de rango 2. El tercero no tiene masa de W **a ningún grado**, por clases: ningún coeficiente lo arregla.
- **M1 (37).** Top con 3 vevs, bottom cúbico, un leptón cargado con 1 vev. Rango 1 hasta 5 vevs; más allá no lo he mirado.
- **M1 (35).** Top con 1 vev y bottom con 4. Por clases, **up y down no pasan de rango 1 a ningún grado**: dos familias de quarks quedan sin masa de W. El leptón con masa (3 vevs) usa el segundo par de dobletes; cuando ese par pesa (10 vevs), los leptones cargados
  quedan sin masa de W a todo grado.

Lo que los exactos **confirman**: los cúbicos y cuárticos verdaderos no quitan la solución en estos tres, y los ceros exactos comprobados tampoco. Lo que **tumban**:

- M4, 38 y 33 vevs: con los ceros sobra una condición a grado 7.
- M4, 34 vevs (Z₂ 103): con los ceros, 0 de 8 a grado 8. A grado 9 el cálculo se cortó por tiempo.
- M1, 33 vevs de `generic-count`: con los ceros sobra una condición a grado 9.

Pueden cambiarlo todavía los valores de grado 5 en adelante: una relación entre ellos puede quitar la solución. Los de grado 5 de M1 no los he usado.

**Vevs paralelos.** Los rangos se leen en el propio cero, con los vevs ocultos ya girados: no aparece ningún cero de más respecto a la cuenta general en M4 (32), M1 (37) ni M1 (35).

## 4. Elegido y reproducido

**Elegido:** el modelo, el conjunto de vevs, el sorteo de coeficientes desde grado 5 y el punto de la variedad plana (el de vev mayor más pequeño). Ningún número ajustado a un dato.

**Reproducido** en M4 (32) y M1 (37): grupo del Modelo Estándar sin grupo oculto, tres familias, sin parejas extra ligeras, un par de Higgs, un top y protón protegido a dimensión 4.
**No reproducido:** jerarquía de masas, los fermiones ligeros que faltan y el protón a dimensión 5 (permitido, sin calcular la vida media).
**No calculado:** mezclas, neutrinos, fuerzas, módulos y constante cosmológica.

## 5. Dónde puede fallar

- Vevs de 0,4 a 0,6 con términos hasta grado 11. Es la objeción principal.
- «Nunca» es por clases y vale a todo grado perturbativo. «Desde n vevs» es una cota inferior: puede tardar más.
- La regla de ceros se corta a 5 segundos por búsqueda y no cubre cuatro o más campos de torsión: puede haber más ceros.
- Solo miré protectores Z₂ y simetrías R de orden 3.
- En M4 hay dos conjuntos con la serie controlada (cociente menor que 0,2), de 41 y 39 vevs, pero sin top. El viejo de 49 vevs también, con top de rango 3 y una pareja e sin masa.

## 6. Propuestas para el registro

- **R8090** (*numerical*): Complete list for C14C91A0588D of R-symmetric vev sets inside its 132 proton-protecting Z2 with at most one extra pair forbidden: 543 pass every hidden D-term, 71 have F = 0 solvable for generic coefficients by degree 8, the lowest at degree 5.
- **R8091** (*numerical*): C14C91A0588D has a 32-vev set with W = 0 to every degree, a zero of F and D (V below 1e-130) with exact cubic and quartic terms and exact zeros to degree 8, one protected Higgs pair, all extra pairs massive and up and down rank three; the series of W is not under control there.
- **R8092** (*symbolic*): On the 32-vev set of C14C91A0588D one charged lepton gets no mass from W at any degree.
- **R8093** (*numerical*): List for 551D40AD725A of R-symmetric sets inside its 273 proton-protecting Z2 with no extra pair forbidden and non-negative excess: 107 have F = 0 solvable by degree 8 with every hidden D-term zero, the lowest at degree 6.
- **R8094** (*numerical*): 551D40AD725A has a 37-vev set with a zero of F and D (V below 1e-110) from degree 7, one protected Higgs pair, all extra pairs massive, and top, bottom and one charged lepton coupled; QdL, LLe and udd never appear, uude does.
- **R8095** (*numerical*): Of the 1325 listed sets of 551D40AD725A with non-negative excess 23 forbid uude to every degree and none forbids uude and QQQL together.
- **R8096** (*numerical*): 551D40AD725A has a 35-vev set that forbids QdL, LLe, udd, LHu and uude to every degree, with a zero of F and D from degree 9, but its up and down Yukawas have rank at most one at any degree.
- **R8097** (*numerical*): Exact zeros of the coefficients remove the generic solution at its first degree on the 33 and 38-vev sets of C14C91A0588D, and raise the largest vev on the 37-vev set of 551D40AD725A from 0.33 to 0.58.

R8098 y R8099 quedan libres.

## 7. Siguiente paso exacto

1. **M1, 37 vevs:** poner los valores exactos de grado 5 (9 términos) y buscar, en las 8 planas, un punto con vevs menores de 0,3.
2. **M1:** mirar los 58 conjuntos de grado 8 y recontar los de exceso negativo.
3. **M4, 34 vevs (Z₂ 103):** terminar los ceros de grado 9; es de los pocos completos con la serie decreciente (0,018 a 0,004).

**Reproducir** (en `scripts/`): `m1_m4_lists.py` (lista), `m1_m4_score.py` (rango), `m1_m4_detail.py` (masas y Yukawas), `m1_m4_vacuum.py` (cero), `m1_m4_physics.py` (masas en el cero), `m1_m4_control.py` (serie), `m1_m4_test.py` (prueba).
Datos: `data/m1_m4_lists_M1.json`, `data/m1_m4_lists_M4.json`, `data/m1_m4_vacuum_*.json`. La serie guardada en las listas va sin los ceros exactos.
