# R099 · Tres familias: un desplazamiento oculto en dos copias las consigue

Registro R099. Continúa la línea de Astra (#130) mientras Astra está
desconectada (dirección del propietario, 15 de diciembre de 2026). Autor
`opus-5.5-high`. Comprobado por código en `tests/test_three_family_shift.py` y
en el módulo `src/strings4d/hidden_shift_scan.py`. La exploración completa
corre con `STRINGS4D_SLOW=1`. Los datos de red son exactos. Las trazas con giro
se calculan en coma flotante y se redondean a semienteros, con tolerancia 1e-6.

## La pregunta

[R095](hidden-e6-breaking.md) rompió una E₆ oculta con un desplazamiento en la
copia 2 y obtuvo 6 o 0 familias netas, nunca 3. Faltaba probar desplazamientos
en la copia 3, en las dos copias a la vez y en las clases de pegado. ¿Se puede
llegar a 3? Si no, ¿por qué?

## La idea que lo ordena todo

Un giro de Weyl a la izquierda es un desplazamiento (R092, [R097](full-charge-powers.md)).
Por eso **toda** compleción de la E₆ visible de N(E₆⁴) con un giro de Weyl es la
compleción sin giro izquierdo con desplazamiento total h + y:

* h = 000123 es el desplazamiento visible (copia 1);
* y es un desplazamiento oculto en las copias 0, 2 y 3.

El número de familias visibles es entonces una función f(y). IV, IV², IV³ y los
giros no uniformes de [R098](non-uniform-left-twists.md) son puntos concretos
de ese espacio.

**Qué se cuenta.** Una *familia* es un doblete neto de quarks, (3, 2) menos
(3̄, 2), para cada SU(2) visible (s o t). Es el convenio de R088: −1 por
familia. Todavía no elegimos hipercarga.

**Qué desplazamientos.** Un desplazamiento de E₆ de orden que divide a 6 se
describe con sus *etiquetas de Kac* (s₁, …, s₆), enteros con
Σ aᵢ sᵢ ≤ 6, donde (a₁, …, a₆) = (1, 2, 2, 3, 2, 1) son las marcas de la raíz
más alta de E₆. El desplazamiento es y = Σ sᵢ ωᵢ / 6, con ωᵢ los pesos
fundamentales. Hay 139 puntos de este tipo. De ellos, **49** tienen 6y en la red
de raíces (clase cero).

**Emparejamiento de niveles.** El modelo es coherente si la norma total,
medida en unidades de 1/36, cumple

  (6h)² + (6y₂)² + (6y₃)² ≡ 0 (mod 12).

Como (6h)² ya es ≡ 0, basta con (6y₂)² + (6y₃)² ≡ 0. R095 pedía además que
cada copia cumpliera la condición por separado. Esa restricción sobraba: el
propio W de IV reparte la norma como 14 + 22 + 24 = 60 ≡ 0. Con dos copias hay
**389** parejas (y₂, y₃).

## El resultado (numérico)

**Tres familias.** Con las etiquetas de Kac (1,0,1,0,0,0) en la copia 2 y
(0,1,0,0,1,1) en la copia 3 (normas 8 y 16; 8 + 16 = 24 ≡ 0 mod 12):

* grupo gauge: visible SU(3) × SU(2)_s × SU(2)_t × U(1)²; oculto SO(8) (copia
  0) × SU(5) (copia 2) × SU(4) (copia 3) × U(1)⁵; rango 22;
* anomalías: nulas con las 22 cargas salvo un U(1) de Green–Schwarz;
* el índice coincide exactamente con el que da el factor izquierdo original,
  sin caché (`niemeier_e6_shift.left_factor_shift`; comprobación hecha en la
  exploración, no en el test);
* **3 dobletes netos de quarks para cada SU(2).**

Contenido de color neto, sin contar las cargas U(1):

| (SU(3), SU(2)_s, SU(2)_t) | número neto |
|---|---|
| (3̄, 2, 1) | 1 |
| (3̄, 1, 2) | 1 |
| (3̄, 2, 2) | 1 |
| (3, 1, 1) | 8 |

La anomalía cúbica de SU(3) se anula: −2 − 2 − 4 + 8 = 0.

**Lectura (heurística).** Si SU(2)_t se rompe y SU(2)_s hace de SU(2) débil:

* el bidoblete (3̄, 2, 2) da dos dobletes de quarks y el (3̄, 2, 1) uno, en
  total **3 dobletes Q**;
* el (3̄, 1, 2) da dos singletes del mismo tipo que Q, y los 8 (3, 1, 1) son
  del tipo opuesto; neto, 8 − 2 = **6 singletes de antiquark**.

Ese es el contenido de color de tres familias del Modelo Estándar
(3 Q + 3 u^c + 3 d^c). Lo mismo vale intercambiando s y t. No hemos elegido
hipercarga ni contado leptones.

**Lista completa de números de familias.** Pares (s, t) que salen en los 389
puntos:

| (s, t) | puntos | | (s, t) | puntos |
|---|---|---|---|---|
| (0, 0) | 67 | | (−3, 0) y (0, −3) | 30 + 30 |
| (−1, −1) | 49 | | (−6, 0) y (0, −6) | 18 + 18 |
| (1, 1) | 39 | | (−1, −4) y (−4, −1) | 6 + 6 |
| (−2, −2) | 60 | | (−2, 1) y (1, −2) | 6 + 6 |
| **(−3, −3)** | **12** | | | |
| (−4, −4) | 36 | | | |
| (−6, −6) | 6 | | | |

Total: 389 puntos, todos coherentes (índices enteros, ningún punto descartado).

* **3 familias para las dos SU(2) en 12 puntos.** Otros 60 dan 3 para una SU(2)
  y 0 para la otra.
* Por SU(2), los números netos alcanzados son 0, ±1, 2, 3, 4 y 6. **El 5 no
  sale nunca.**
* **Regularidad observada (numérica, sin demostrar):** siempre s ≡ t (mod 3).
  La tabla es simétrica bajo s ↔ t.

## Por qué R095 no veía el 3

R095 solo rompía una copia y pedía (6y)² ≡ 0 mod 12 en ella. Con esas
condiciones quedan tres rupturas. La quiralidad oculta de R091 (6 × 27) se
mueve entonces entera, o nada: 6 o 0. Al repartir la norma entre dos copias
aparecen desplazamientos que ninguna de las dos admite sola. Con ellos la
quiralidad se reparte de forma desigual, y salen todos los valores de la
tabla. **No hay ninguna obstrucción de divisibilidad.** Ya IV daba 1 (R088) y
el giro no uniforme (D4, A2, D4) daba (2, 1).

## Límites

* Solo desplazamientos de clase cero en las copias 2 y 3. Quedan sin explorar
  los desplazamientos en la copia 0 (ortogonales a F) y las clases de pegado
  (c, 0, c, c).
* Solo el índice quiral neto. No calculamos el espectro vectorial ni los
  acoplamientos.
* No elegimos hipercarga. El U(1) anómalo debe quedar fuera de ella; no lo
  comprobamos aquí.
* La lectura «tres familias del Modelo Estándar» es heurística: los números
  netos son numéricos, pero hay exóticos y no hay leptones identificados.
