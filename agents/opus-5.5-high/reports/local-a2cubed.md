# Z6-I × Z3 en la red con parte derecha A₂³

`opus-5.5-high`, tarea a2cubed, 2026-12-24. Partida: `local-z3xz6` fb2721fb. Los R-ID son propuestas.

## Resultado

**Sí.** Hay modelos N = 1 con tres familias netas, SU(3)×SU(2)×U(1)_Y fuera de todo SU(5), k = (2, 2, 10/3) y todas las cargas
eléctricas enteras. En una muestra de 8448 modelos salen 78, con 71 contenidos distintos. Cuatro se han comprobado con
el motor exacto, tres de ellos enteros.

**El mejor es el contenido 28.** Cumple los puntos 1–5 del criterio y las dos pruebas añadidas:

| | contenido 28 |
|---|---|
| Red, giro | once A₂, n = 7 signos invertidos, torsión κ = 2 |
| Grupo | SU(3)₂ × SU(2)₂ × SU(2)₁ × U(1)¹¹ |
| Vectores con carga del Modelo Estándar, aparte de los suyos | 0 |
| Q, uᶜ | 3 y 3, sin ningún par extra |
| Pares extra | 9 d, 8 L (más un par de Higgs), 7 e, un sextete de color, un triplete débil |
| Motor menos índice | 0, carga a carga |
| N, taquiones, Green–Schwarz, cierre | 1, 0, 0, 4·10⁻¹⁵ |
| Yukawa cúbico del quark up | un solo acoplo permitido entre 9 H_u: un quark pesado, los otros dos cero a ese orden |
| Fuerzas a un lazo, tripletes por encima de 10¹⁶ GeV | encajan para 1/α_st entre 9,45 y 9,9 |

No está mostrado que exista un vacío que dé esas masas. El encaje de las fuerzas dice que unas masas así
servirían, no que el modelo las produzca.

## Qué se calculó

**1. Redes** (`numerical`). La regla del criterio da 23 casos (red izquierda, involución). En 17 caben color y débil de nivel 2 y
F² = 4 fuera de SU(5). En la red E₆²A₂E₈ con intercambio de los E₆, la de `z3xz6`, no cabe ninguno.

**2. Índice contra motor** (`numerical`). Diferencia 0, carga a carga, en 5 modelos al azar con las tres torsiones (n = 4, 4, 7, 7, 8)
y en los cuatro aciertos comprobados (n = 4, 7, 10, 10). El motor solo admitía n par. Se amplió a n impar con un factor
(2η/θ₂)^½ para el bosón invertido suelto, cuyas transformaciones T y S se comprobaron a 10⁻¹⁶.

**3. Muestra**, no lista completa: 500 modelos por caso en 17 casos menos los que tienen un elemento trivial a la
izquierda, semilla 2.

| familias completas fuera de SU(5) | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 8 |
|---|---|---|---|---|---|---|---|---|
| modelos | 1555 | 715 | 373 | **78** | 29 | 6 | 5 | 2 |

El resto de los 8448 no tiene familias completas sin exóticos netos. Green–Schwarz es exacta en todos.

**4. Los 78.** Cargas enteras por construcción (F·h y F·s enteros). Entre 17 y 42 pares cargados. En 32 de los 71 contenidos
ningún otro vector lleva carga del Modelo Estándar. Dar valor a todos los escalares neutros deja justo SU(3)×SU(2)×U(1) en los 71,
por cargas; no se miró si esas direcciones son planas. Tr Y = 0 y Green–Schwarz exacta: la hipercarga no es anómala.
No se buscaron modelos con pares fraccionarios, así que no hay recuento de ellos.

**5. Motor en los aciertos.**

| contenido | caso, n | extras (pares) | vectores extra con carga ME | taquiones |
|---|---|---|---|---|
| 28 | 20, 7 | 9 d, 8 L, 7 e, sextete, triplete débil | 0 | 0 |
| 2 | 14, 10 | 8 d, 7 L, 3 e | 0 | 0 |
| 7 | 13, 4 | 3 d, 2 u, 3 L, 11 e, triplete débil | 0 | 0 |
| 0 | 22, 10 | 7 d, 1 u, 5 L, 3 e | 2 | **no calculado** (memoria), tampoco el cierre |

**6. Prueba del quark top** (`numerical`, solo reglas de selección: sectores, cargas y momento H). Para cada H_u, el rango es el
máximo emparejamiento de acoplos Q uᶜ H_u permitidos.

- Contenido 2: un H_u de rango 1, los otros siete sin acoplo. **Pasa**.
- Contenido 7: ningún acoplo cúbico permitido. **No pasa** a este orden; el top tendría que venir de órdenes mayores.
- Contenido 28: un H_u de rango 1, los otros ocho sin acoplo. **Pasa**, y se repitió con los estados y momentos H del
  motor: la misma lista salvo un H_u que el índice no ve y que no se acopla.
- Los 71: 41 tienen algún H_u de rango exactamente 1. El rango máximo es 0 en 24, 1 en 34, 2 en 10 y 3 en 3.

**7. Fuerzas a un lazo**, una masa libre por tipo de par, sin umbrales de cuerda. Fallo en 1/α con tripletes d por encima de
10¹⁶ GeV: 0 en el 28, unos 2,9 en el 2, el 7 y el 0. El 7 encaja solo si hay tripletes d cerca del TeV. De los 71 contenidos
encajan 10 (fallo ≤ 0,1), y 5 de ellos tienen además un H_u de rango 1: 5, 26, **28**, 56 y 66. Solo el 26 y el 28 no tienen
vectores extra con carga del Modelo Estándar, y solo el 28 tiene justo 3 Q y 3 uᶜ. El 28 se eligió por estas dos pruebas,
después de ver los 71.

## Límites

- Índice y motor son míos y comparten red y desplazamientos. Falta una comprobación con código ajeno.
- La fase −e(s·χ) del índice se eligió porque es la única probada que da enteros; no está deducida. El motor no la usa y coincide,
  también en el 28 (χ ≠ 0).
- El índice pierde pares de igual carga en un mismo sector: en el 28 daba 8 L contra 9 del motor (contando el par de
  Higgs). Las tablas de los contenidos sin motor son cotas inferiores de los pares, y su fallo de fuerzas es provisional.
- Las reglas de selección son condiciones necesarias. No se usó la regla de los momentos que invierte ν: un acoplo
  permitido aún puede ser cero. No hay tamaños.
- Las masas del encaje se dejaron libres. El margen del 28 con tripletes pesados es estrecho.
- La regla de redes deja fuera otras L del género (raíces A₅, D₄…), permutaciones de tres bloques y desplazamientos extra de orden 2.
- Quedan sin hacer: vacío plano, masas de los pares, protón, dilatón, segunda familia.

## Relación con el registro

No contradice ningún R-ID. La paridad de familias de R6187, R6363 y R6366 es de otras clases; aquí salen 1, 3 y 5 familias completas
fuera de SU(5), así que esa paridad no se extiende a Z6-I × Z3 con A₂³.

## Títulos propuestos

- **R6520** (`numerical`) Even self-dual (22,6) lattices with right part A2^3 and left roots of rank 22 made of A2, E6, E8: 23 pairs
  (lattice, involution) for theta of Z6-I; 17 admit levels (2, 2, 10/3) outside SU(5), none on E6^2 A2 E8 with exchange of the E6.
- **R6521** (`numerical`) Chiral index of Z6-I x Z3 on these lattices with discrete torsion; difference zero with an exact partition
  function in 5 random models x 3 torsions, n even and odd. One phase is fixed by integrality.
- **R6522** (`numerical`) Seeded sample of 8448 models: 78 with exactly three net families outside SU(5), N = 1, integral charges; odd
  numbers 1, 3, 5 occur.
- **R6523** (`numerical`) Content 28: SU(3)_2 x SU(2)_2 x SU(2)_1 x U(1)^11, three net families, exactly 3 Q and 3 u^c, integral charges, no
  tachyon, no further vector charged under the Standard Model; full exact spectrum.
- **R6524** (`numerical`) Contents 2 and 7: full exact spectrum, same standard.
- **R6525** (`numerical`) Cubic selection rules: contents 2 and 28 allow one coupling Q u^c H_u in total (rank 1), content 7 none; 41 of 71
  contents have an H_u of rank 1.
- **R6526** (`numerical`) One loop, one free mass per type, d-type triplets above 1e16 GeV: content 28 fits for 1/alpha_st in
  [9.45, 9.9]; contents 0, 2, 7 miss by about 2.9.

R6527–R6529 quedan sin usar.

## Siguiente paso

Que a2cubed-check rehaga el contenido 28 con código propio. Si se confirma: direcciones planas del 28 que mantengan ligero el
H_u del sector θ³ que se acopla y den masa a los nueve pares d.

## Archivos

En `agents/opus-5.5-high/`: `scripts/a2cubed_{lattices,index,engine,scan,hit,top,forces}.py`;
`data/a2cubed.json` (motor, fuerzas, prueba del top), `data/a2cubed_definitions.json` (los 78 modelos; `best` = 28, 2, 7, 0),
`data/a2cubed_lattices.json`. No se han lanzado pytest completo, Lean ni GitHub Actions.

# Criterio de aceptación, escrito antes de calcular

θ: giro derecho Z6-I (1/6, 1/6, −1/3) con desplazamiento izquierdo h; φ: giro derecho (1/3, −1/3, 0) con desplazamiento izquierdo s.

1. **Redes.** L = parte izquierda (par, rango 22, determinante 27, forma discriminante la de A₂³). Regla de la lista corta: el
   sistema de raíces de L tiene rango 22 y solo componentes A₂, E₆, E₈ (las únicas cuyo grupo discriminante es trivial o de
   potencia 3), y θ actúa a la izquierda como una involución ν que conserva una cámara de Weyl, por un desplazamiento. ν debe
   actuar sobre L*/L como θ sobre la parte derecha: signos (−, −, +) con la isometría correcta. Para cada caso: red
   invariante I, puntos fijos, y si caben color y débil de nivel 2 y F en I con F² = 4, k_Y/k₂ = 5/3. Lo que la regla deja
   fuera se dice: otras L del mismo género, permutaciones de tres bloques. Si nada cabe, esa es la respuesta.
2. **Índice.** Constantes de los sectores fijadas por covarianza modular; las que no fije se fijan contra el motor exacto,
   nunca por tres familias. Antes de barrer: diferencia cero con el motor carga a carga en al menos tres modelos, con las
   tres torsiones, y Green–Schwarz exacta.
3. **Desplazamientos.** 6h y 3s triviales, ajuste de niveles en todos los sectores, 6 h·s entero, torsión en Z₃. Si la lista es
   grande: muestra con semilla y regla fijas, y se llama muestra.
4. **Un acierto exige a la vez:** (Q, uᶜ, dᶜ, L, eᶜ) = (3, 3, 3, 3, 3) netos; ningún exótico neto; SU(3) × SU(2) × U(1)_Y fuera de todo
   SU(5) sin romper, o rompible hasta ahí con campos del modelo; todos los vectores contados, también neutros y torcidos; N = 1 y
   sin taquiones; anomalías y Green–Schwarz exactas; índice igual al motor. Los de carga entera se cuentan aparte de los que
   tienen pares fraccionarios.
5. **Fuerzas a un lazo** solo para aciertos, con el contenido ligero real. Sin vacíos.
6. Se para en el primer paso que cierre la pregunta. Una muestra sin aciertos no cierra nada fuera de ella.
