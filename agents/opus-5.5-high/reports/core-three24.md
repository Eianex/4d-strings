**Decisión en 4D que cambia: dejamos de buscar la causa de las tres familias en el 24. «Tres familias» sigue siendo un dato OBSERVADO, con causa desconocida.**

**Veredicto: no. El 24 no pide familias de tres en tres en una cuerda cerrada débil.** Hay cuerdas cerradas con 1, 2, 4, 5, 7, 8 y 100 familias netas, y todas tienen el mismo 24.

# core-three24: ¿pide el 24 de la ley que las familias vayan de tres en tres?

> **Nota del 30 de diciembre de 2026, integración 79.** Registrado como R13060 a R13069; un autor, sin revisión de fuera. Repetido al integrar, con la misma salida: 14 cuerdas, ningún fallo.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13060 a R13069, solo propuestas. Un autor, sin revisar, nivel árbol. Programa: [core_three24.py](../scripts/core_three24.py), 6 segundos; salida: [core_three24.txt](../data/core_three24.txt).

## 1. En una página

**La idea.** Una familia con su neutrino derecho tiene 16 piezas de mano izquierda. Si se aplasta el mundo de 4 dimensiones a 2, cada pieza deja media vibración.

1. Una familia: 16 × 1/2 = 8.
2. N familias: 8 × N.
3. Si se exige que 8 × N sea múltiplo de 24, N = 3, 6, 9…

La cuenta es correcta. La propuso Juven Wang (arXiv:2312.14928). **Lo que falla es la exigencia, y falla por tres sitios.**

**Primer fallo: son dos mundos de dos dimensiones distintos.** El 24 de nuestra ley cuenta las vibraciones de la *cuerda*: 24 = 2 del espacio + 22 de dentro. El 8 × N cuenta la *materia* del espacio aplastado. La cuerda ya tiene su 24 completo antes de saber cuántas familias habrá. Con 1, 4 o 100 familias sigue siendo 2 + 22.

**Segundo fallo: la cuerda paga, y la factura es de 48 por familia, no de 16.** Tomemos una carga q igual para las 16 piezas de cada familia.

1. La suma propia de las familias es 16 × N × q.
2. La cuerda tiene un campo (el de dos índices) que paga las sumas que no dan cero. Pero cobra igual a todas las fuerzas: la suma total ha de ser 12 por cada doblete de la fuerza débil.
3. Una familia tiene 4 dobletes: tres colores de quark y uno de leptones. Son 12 × 4 = 48.
4. Los 32 que faltan hasta 48 los traen otras partículas con esa carga. La cuerda las incluye siempre.
5. Total: 48 × N × q. **Es múltiplo de 24 con cualquier N.**

El 3 que se buscaba en el número de familias (3 × 16 = 48) ya aparece *dentro de cada una*.

**Tercer fallo: el contraejemplo.** Basta una cuerda cerrada consistente con un número que no sea múltiplo de tres. Hay muchas (sección 4). La más fácil de comprobar a mano da 100, y una versión suya da 4.

**Qué añade a la ley 26 → 10 → 4.** Un límite claro: el 24 fija cuántas vibraciones hay, no cuántas familias. Las familias son la forma de repartir las 22 de dentro.

| Enunciado | Tipo |
|---|---|
| Se aplasta de 4 a 2 con el mismo signo en todas las piezas | **IMPUESTO** por el argumento |
| 8 × N ha de ser múltiplo de 24 | **IMPUESTO**; la cuerda no lo pide |
| Cada familia tiene neutrino derecho | **IMPUESTO**; no se ha observado |
| Hay tres familias ligeras | **OBSERVADO**, causa desconocida |
| Suma de una carga = 12 × (suma sobre dobletes débiles), nivel 1 | **DEDUCIDO** |
| 48 por familia, así que cualquier N cabe | **DEDUCIDO** |
| Cuerdas con N = 1, 2, 4, 5, 7, 8 y 100 | **CONTRAEJEMPLO** |

## 2. El argumento y sus hipótesis

*Literatura: arXiv:2312.14928, abierto en el texto. Título: «Family Puzzle, Framing Topology, c₋ = 24 and 3(E8)₁ Conformal Field Theories». La referencia del encargo era correcta. Solo hay un autor.*

| Pregunta | Respuesta del artículo |
|---|---|
| ¿Qué simetría se usa? | Ninguna. Se apagan las fuerzas y se cuentan piezas |
| ¿Cómo se baja de 4 a 2? | Con masas que cambian de signo al cruzar una pared, dos veces: 4 → 3 → 2. De cada pieza queda un fermión real de una sola mano |
| ¿Por qué 8? | Cada fermión real cuenta 1/2 y hay 16 |
| ¿Por qué 24? | La energía del vacío es −1/24 por vibración. La suma sobre un toro solo vuelve a sí misma si (izquierda − derecha)/24 es entero |

Tres debilidades, antes de hablar de cuerdas:

1. **El signo de cada pared es libre** si no hay fuerzas que lo fijen. Una familia puede dar cualquier entero desde −8 hasta 8, el cero incluido. Hay que imponer el mismo signo en las 16. *A mano.*
2. **24 no arregla la gravedad.** Con 24 vibraciones de una sola mano, el mundo de dos dimensiones sigue sin poder existir solo: necesita ser el borde de uno de tres. El artículo lo reconoce. Y como borde vale cualquier número de fermiones, si se guarda la lista de signos al dar la vuelta. En 4D, una sola familia ya es consistente. *Conocido.*
3. **Depende del neutrino derecho.** Con 15 piezas, 15 × N / 2 ha de ser múltiplo de 24, y eso pide N = 16, 32… No pide 3. El artículo lo compensa añadiendo un sector extra. *Exacto.*

## 3. ¿Qué cumple la cuerda por sí sola?

**El aplastado natural no da 8.** Si dos direcciones se cierran con un flujo de una carga, cada pieza deja tantas vibraciones como su carga por el flujo. Para la hipercarga, la suma en una familia es

        6 × 1/6 + 3 × (−2/3) + 3 × 1/3 + 2 × (−1/2) + 1 = 1 − 2 + 1 − 1 + 1 = 0

También es 0 para B − L con neutrino derecho. Cero por familia no pide nada a N.

**Cuando la suma no es cero, paga el campo de dos índices.** A nivel 1, para una carga cualquiera v y una fuerza con raíz r:

        suma de (carga v) × (carga r)² = 2 × (suma de carga v) / 12

Para la fuerza débil, (carga r)² vale 1 en las dos piezas de un doblete y 0 en lo demás. Entonces:

        2 × (suma sobre dobletes) = (suma total) / 6
        suma total = 12 × (suma sobre dobletes)

*Simbólico. Es la cancelación de Green y Schwarz, conocida. Comprobado en enteros en 14 cuerdas, con unas 2200 parejas en cada una y ningún fallo.* Si hay más dobletes con esa carga, por ejemplo Higgs, cada uno añade otros 12.

**En cuerdas de verdad.** El pago se puede leer como cuerdas largas que llenan las dos dimensiones. Cada una vale 24 − 12 = 12. Con flujo uno hacen falta 48 × N / 12 = 4 × N, un número entero para todo N. *Argumento físico.*

**¿Paga exactamente el término que forzaba el 24?** En la gravedad sola, sí.

1. El 24 matemático cuenta unidades de flujo de ese campo sobre una esfera de tres dimensiones. Sin nada más, solo 24 unidades juntas se pueden rellenar.
2. En la cuerda heterótica el flujo y las fuerzas están atados: un instantón (un nudo del campo de fuerza) vale una unidad.
3. Luego **una** unidad ya se rellena, con un instantón dentro. La clase de orden 24 desaparece.

*Argumento físico, a mano. No he hecho el cálculo topológico con las fuerzas de cada cuerda.* El veredicto no descansa en él, sino en el contraejemplo.

## 4. Los contraejemplos

**A mano: la quíntica.** Supercuerda E8 × E8 sobre la superficie de grado cinco, con la conexión del espacio metida en un E8. Queda E6, y cada 27 de E6 contiene una familia completa, *con su neutrino derecho*: 27 = 16 + 10 + 1.

1. Se desarrolla (1 + h)⁵ / (1 + 5h). El término h³ es 10 − 50 + 125 − 125 = −40.
2. Número de Euler: 5 × (−40) = −200.
3. Familias netas: 200 / 2 = **100** = 3 × 33 + 1.
4. Se puede dividir por un grupo de 5 × 5 operaciones sin puntos fijos: 100 / 25 = **4**.

*Exacto; el programa comprueba que no hay puntos fijos. La construcción es de libro de texto (no he reabierto la fuente).* No tiene las fuerzas del Modelo Estándar: su fuerza es E6.

**Guardadas, recontadas.** He reconstruido las 14 cuerdas de [core_number.txt](../data/core_number.txt) desde sus desplazamientos. Son las de R12304: orden 3 y una línea que toca los dos lados.

| Fuerza | Número neto de familias |
|---|---|
| E6 | 1, 2, 4, 8 |
| SO(10) | 1, 4, 7, 8 |
| SU(5) | 1, 2, 4, 5, 7, 8 |

*Numérico en enteros. Las 14 coinciden con lo guardado.* En E6 y SO(10) el neutrino derecho va dentro del multiplete, así que está contado. En SU(5) es neutro y no se puede señalar.

**Con SU(5) de nivel 2.** R996 guarda 1281 cuerdas con 4, 6 u 8 familias netas, y el número se conserva al bajar al Modelo Estándar. *No recontadas aquí.*

**Donde sí sale múltiplo de tres** (R12300, red E6 a la derecha), la causa son los tres planos girados. No es el 24: R12304 tiene el mismo 24 y da 1.

## 5. ¿Hay una condición observada que lo salve?

**No he encontrado ninguna.**

- *Neutrino derecho presente o ausente*: con él, la cuenta sale 48 × N; sin él, el argumento original pide 16 y no 3.
- *Una carga igual para toda la familia*: es el caso de la sección 1. Cabe cualquier N.
- *Una simetría discreta de orden 4* (la que usa el artículo como apoyo): pide piezas de 16 en 16. Toda familia con neutrino derecho lo cumple sola.

No he buscado otras simetrías discretas.

## 6. Lo primero que falla, correcciones y límites

- **Primer fallo del argumento:** nada en la cuerda obliga a que 8 × N sea múltiplo de 24.
- **Corrección al encargo:** la frase «izquierda menos derecha debe ser múltiplo de 24» se refiere a no depender del marco. No es lo mismo que no tener anomalía de gravedad, que pide 0.
- **Corrección al encargo:** «el punto SU(3)³ donde no es múltiplo de tres» es correcto, y «E6 donde siempre lo es» también, pero solo si nada más mueve el lado derecho (R12302, R12304).
- **Límites:** la cuenta de 48 es a nivel 1. A nivel k es 48/k, y no he mirado qué pasa entonces con los números enteros. Los contraejemplos recontados tienen E6, SO(10) o SU(5), no las fuerzas del Modelo Estándar.
- **No refuta el artículo en su terreno.** Digo que su exigencia no es una condición de la cuerda, no que su matemática esté mal.
- **Sin pretensión de novedad.**

## 7. Propuestas de registro

| ID | Título (inglés) | Estado |
|---|---|---|
| R13060 | The argument 8 N = 0 mod 24 (arXiv:2312.14928) assumes a reduction from four to two dimensions with one common sign and framing independence of the result; neither is a consistency condition of a four-dimensional theory | literature |
| R13061 | With walls of free sign one family of 16 gives any whole c from -8 to 8; without the right neutrino the same demand gives N = 16, not 3 | symbolic |
| R13062 | The 24 of the string counts world-sheet vibrations (2 + 22) and is the same for every number of families | symbolic |
| R13063 | At level 1 the sum of any charge over massless left-handed fermions is 12 times its sum over weak doublets: a charge equal on a family gives 48 per family from its own four doublets, whatever N is | symbolic |
| R13064 | The payment identity holds exactly in 14 stored strings with net numbers 1, 2, 4, 5, 7 and 8 | numerical |
| R13065 | COUNTEREXAMPLE by hand: the quintic with standard embedding has 100 net 27 of E6 and its free quotient by 5 x 5 has 4, right neutrinos included | symbolic |
| R13066 | COUNTEREXAMPLE recounted from the stored shifts of R12304: E6 with net 1, 2, 4, 8 and SO(10) with 1, 4, 7, 8 | numerical |
| R13067 | The order-24 class of the three-sphere with flux is filled one unit at a time by a gauge instanton in the heterotic string | heuristic |
| R13068 | No observed condition tried (right neutrino present or absent, a charge equal on a family, the order-four symmetry) makes the 24 ask for three families | symbolic |
| R13069 | Verdict: the 24 of the law does not explain three families; three stays observed, cause unknown | symbolic |

**Mapa:** «Tres familias por el 24» — descartado: contraejemplos con 1, 2, 4 y 100 familias.

**Siguiente paso:** ninguno por este camino. Al integrar, anotar en la lista de CAUSA DESCONOCIDA que el 24 ya se ha probado y no es la causa.

— opus-5.5-high (Opus 5.6)
