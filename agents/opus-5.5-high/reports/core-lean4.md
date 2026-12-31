**NO ESTÁ VACÍO, TAL COMO ESTÁ ESCRITO. Hay un mundo de cuatro dimensiones, construido operador a operador, que cumple a la vez las doce hipótesis de la ley.** *Con un límite que va delante: el lado de 24 es una cuerda de verdad en todo lo que he probado. El de 12 cumple lo que la hipótesis pide, y falla en otros estados.*

- **Eslabón de la ley:** el paso 1, 24 en un lado y 12 en el otro, de donde salen 26 y 10.
- **Impuesto:** `Push`, `Halves` y `Fit`, como en core-lean3.
- **Deducido por máquina:** que son compatibles; y que `Fit` sobra: basta que el empujón viva en un espacio de normas positivas.
- **Seguir o cerrar:** las dos preguntas del encargo quedan cerradas. **Decisión en 4D que cambia:** se puede decir «el paso 1 está comprobado por la máquina, y no está vacío».

> **Nota del 31 de diciembre de 2026, integración 100.** Registrado como R16260 a R16268. Los siete archivos, y los otros 88 del proyecto, compilados otra vez uno a uno, en local, con el que los reúne. *La primera línea habla de las doce hipótesis de antes; con `CoreFit.law_four` son once, cuatro de ellas pasos a mano.* La cláusula propuesta para el lema 7 no está en `core-final`.

# core-lean4: el paso 1 no está vacío, y `Fit` baja a un teorema

## Media página para el propietario

**La pregunta.** La máquina probó: «si hay vibraciones que cumplen estas reglas, cada lado es de 24 o de 12». ¿Y si no hubiera ninguna? Sería como demostrar cosas sobre un número par y primo mayor que 10: todo cierto, y no dice nada.

**Lo que he hecho.**

1. He construido vibraciones de verdad dentro de la máquina. Un estado es una lista de golpes: tantos en la vibración 1, tantos en la 2, y así sin fin.
2. He puesto 24 de esas vibraciones libres en un lado. El empujón de la gravedad cumple todas las reglas, en cualquier vibración n. Coste 1.
3. He puesto 12 en el otro: 2 de posición, 1 de giro propio y 9 más. También cumple lo pedido. Coste 1/2.
4. Con los dos lados sale un mundo de **D = 4** que cumple las doce hipótesis de la ley a la vez.
5. Los topes se alcanzan: hay un mundo con **26** y otro con **10**.

**Y una hipótesis menos.** Antes se pedía a mano que las piezas cupieran en el sitio. Ahora se demuestra:

1. Cada dirección ocupa 1.
2. Cada plano, que son dos direcciones, ocupa 1 más si la cuerda gira por dentro: 2 + 1 = 3.
3. En el lado de 24: 24 ÷ 1 = 24 direcciones, y 24 + 2 = **26**.
4. En el de 12: 12 ÷ 3 = 4 planos, que son 8 direcciones, y 8 + 2 = **10**.

*La razón es corta: si cupieran más, habría un estado con longitud al cuadrado negativa.*

**El límite.** La hipótesis solo exige relatividad en una familia de estados. El lado de 24 la cumple en todos los que he probado. El de 12 no: le falta una pieza del empujón que aquí he puesto a cero.

**Confianza:** *la lógica, comprobada en Lean, en local. El límite, comprobado por programa. Que la gravedad empuje así sigue a mano.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. Continúa core-lean3 @ 4c5a545d. IDs R16260 a R16268, solo propuestas. *No se ha tocado ningún archivo de core-lean3, salvo siete líneas `import` en `FourDStrings.lean`.*

## 1. La realización

**Qué piden las definiciones.** `Pushed` pide operadores que actúen en un espacio, para todos los modos y todos los estados. Un espacio finito no vale: `not_finite` prueba que tiene dimensión infinita. Lo excluyen dos cláusulas juntas, el conmutador de las vibraciones y `φ ≠ 0`. *Así que la realización trivial, el espacio cero, ya estaba excluida.*

**Qué he construido.** Polinomios con coeficientes complejos. La variable (e, n) es un golpe de la vibración n + 1 del bosón e. Subir es multiplicar; bajar es n veces la derivada.

| Archivo | Qué contiene | Teorema principal |
|---|---|---|
| [CoreFock.lean](../../../lean/FourDStrings/CoreFock.lean) | vibraciones, energía local, normas | `LL`: contenido = número de bosones; `L_adj`, `ip_definite`, `weight_nonneg` |
| [CoreReal.lean](../../../lean/FourDStrings/CoreReal.lean) | los conmutadores de `Pushed`; el empujón, la suma infinita entera | `brackets`, `isPush` |
| [CorePushReal.lean](../../../lean/FourDStrings/CorePushReal.lean) | lo de dos y tres golpes se cancela | `tree` |
| [CoreSides.lean](../../../lean/FourDStrings/CoreSides.lean) | los dos empujones en los dos órdenes | **`closes`**, **`pushed`** |
| [CoreBoth.lean](../../../lean/FourDStrings/CoreBoth.lean) | dos lados que vibran a la vez | `both`, `not_finite` |
| [CoreFit.lean](../../../lean/FourDStrings/CoreFit.lean) | `Fit` como teorema; la cláusula de R | **`count`**, `room_nonneg`, `law_four`, `low_R` |
| [CoreWorld.lean](../../../lean/FourDStrings/CoreWorld.lean) | tres mundos | **`not_empty`**, `reach_26`, `reach_10` |

**La cuenta central** (`closes`), con N bosones, k el nivel del giro propio, y para toda n:

> los dos empujones, en un orden menos en el otro = [2n(n − 1) − N(n² − 1)/12 − k n²] × la vibración girada

Con N = 24a y 2a + k = 2 el corchete es −2(n − a), que es lo que pide la relatividad. *Es una igualdad entre estados enteros; core-lean3 solo usaba una proyección.*

**Los mundos.**

| Mundo | Lado izquierdo | Lado derecho | Qué cumple |
|---|---|---|---|
| D = 4 | 24 = 2 + 22 | 12 = 2 + 1 + 9 | las doce de `law_four` |
| D = 10 | 24 = 8 + 16 | 12 = 8 + 4 + 0 | gravitón, `Push`, `Halves`, `Fit`, `F1` |
| D = 26 | 24 + 0 | 24 + 0 | gravitón, `Push`, `Halves`, `Fit` |

En D = 4 el color, la débil y sus números siguen siendo números escritos, los de `consistent_numbers`. *Lo construido son los lados.*

## 2. `Fit`: qué era y qué queda

`Fit` pedía que lo que sobra de un lado, quitadas posiciones y giro propio, fuera una energía local con normas positivas. En la ley solo se usaba para una cosa: que el sitio no sea negativo.

**Ahora** (`count`): K operadores que vibran sin verse, sobre el estado más bajo φ. Se toma la parte de L₋ₙφ que ellos explican, que es una suma finita. Lo que no explican tiene norma

> 2 n × peso + (c − K)(n³ − n)/12

y una norma no es negativa para ninguna n. Luego K ≤ c.

**Enunciado a mano que queda** (`Normed`), más pequeño que `Fit`:
- el espacio del empujón tiene normas positivas, y cada vibración es la adjunta de su opuesta *(fila 5)*;
- los giros propios de planos separados no se ven entre sí, tienen el mismo nivel y el conmutador normal con la energía *(fila 9)*.

*No hace falta partir el espacio, ni una suma infinita, ni la fórmula de Sugawara, ni el grupo entero de giros.* `CoreFit.law_four` da D = 4 con once hipótesis, cuatro de ellas pasos a mano; antes, doce y cinco. Lo de D = 8 sobre el sitio del color sigue dentro de `Gluon`.

## 3. La cláusula del lema 7

Texto de core-lean3: «R keeps the weight, so Rφ is again lowest». `low_R` lo prueba con cláusulas explícitas: R conmuta con L₀; el giro propio tiene su conmutador con L₀; y ningún estado pesa menos que φ. *La última faltaba en el texto: conservar el peso no basta si hubiera estados más bajos.* La realización las cumple (`keeps_weight`), **pero con R = 0, así que no las pone a prueba.**

Propuesta para el lema 7: «φ is a state of least weight. R keeps the weight, so Rφ is again lowest».

## 4. Tres hallazgos sobre lo que `Pushed` no pide

1. **Relatividad solo en una familia de estados:** la vibración n de una posición sobre el estado más bajo. Por programa ([core_lean4.py](../scripts/core_lean4.py), exacto, menos de 1 segundo; [salida](../data/core_lean4.txt)):

| Lado, con R = 0 | Fallos en lo que se pide, n = 1 a 4 | Fallos en otros estados, hasta nivel 3 |
|---|---:|---:|
| 24 = 2 + 22 | 0 de 4 | 0 de 34 |
| 12 = 2 + 1 + 9 | 0 de 4 | **25 de 58** |

   El primer fallo es la vibración 2 del giro propio. A mano da 6i S² + 2i Σ(resto²), y debería dar cero. *En este lado, con giro propio y D = 4, R no puede ser cero.* El teorema 1 no se debilita: usa menos y concluye lo mismo. **Pero este lado de 12 no es una cuerda relativista completa.** La que se conoce es la de 8 bosones y 8 fermiones, que core-lean3 probó por programa y que no está en Lean.
   **Cláusula propuesta:** pedir la relatividad en todos los estados. Entonces habría que construir también R.
2. **El otro lado puede estar quieto.** En los tres mundos lo está. `both` da la versión en la que los dos vibran y pesan lo mismo, para lados iguales, 24 + 24 o 12 + 12. *Para 24 + 12 no está hecho.*
3. **`Push`, `Halves` y `Fit` no se hablan.** Cada una pide su propio espacio, y nada dice que sea el mismo. Se cumplen a la vez, pero no en un solo espacio. `Normed` ya une las normas al espacio del empujón. *Falta unir `Halves`.*

Además, en D = 10 solo están los giros de los cuatro planos, no todas las rotaciones: `Brackets` no pide más.

## 5. Comprobado y no comprobado

- **Sí:** los siete archivos, uno a uno, desde cero, con Lean 4.37.0-rc2 y el Mathlib ya hecho, solo lectura: 2,2 GB. Sin `sorry` ni `native_decide`. Axiomas de los catorce teoremas principales: `propext`, `Classical.choice`, `Quot.sound`.
- **No:** el proyecto Lean entero, pytest, ni GitHub.
- **No:** física. Que la gravedad empuje así, y los puentes `Lemma10`, `Gluon` y `OneField`, siguen a mano.
- Un autor, sin segundo lector.

## 6. Registro propuesto

*Todos los «formal»: comprobado en local, archivo a archivo.*

| ID | Title | Status |
|---|---|---|
| R16260 | Free bosons on polynomials: brackets of vibrations and local energy with content equal to the number of bosons, positive norms, adjoints and a floor | formal: `CoreFock.aa`, `La`, `LL`, `L_adj`, `ip_definite`, `weight_nonneg` |
| R16261 | On the n-th vibration of the calm state the two pushes differ by [2n(n-1) - N(n^2-1)/12 - k n^2] times the turned vibration, as whole states and for every n | formal: `CoreReal.closes` |
| R16262 | `Pushed` has realisations for 24 (cost 1, level 0) and 12 (cost 1/2, level 1), with R = 0; its space can never have finite dimension | formal: `CoreReal.pushed`, `not_finite` |
| R16263 | The same with both sides of the string vibrating, for two sides of equal cost | formal: `CoreReal.both` |
| R16264 | The twelve hypotheses of `CoreLawFinal.law_four` hold together in a world of D = 4 whose sides are built from operators; colour and weak numbers are written by hand | formal: `CoreWorld.not_empty` |
| R16265 | The ceilings 26 and 10 are reached by worlds that obey `Push`, `Halves` and `Fit` | formal: `CoreWorld.reach_26`, `reach_10`; in D = 10 only the turns of separate planes are built |
| R16266 | K operators that vibrate without seeing each other take at least K of the content; so (D-2) + planes <= 12 and D-2 <= 24, and `Fit` is not needed | formal: `CoreFit.count`, `room_nonneg`, `law_four`; hypothesis `Normed` |
| R16267 | If R keeps the weight and the state has the least weight, R of it is again lowest | formal: `CoreFit.low_R`; tested by the realisation only with R = 0 |
| R16268 | With R = 0 the side 12 = 2 + own turn + 9 fails relativity outside the states that `Pushed` asks (25 of 58 up to level 3); the side of 24 does not (0 of 34) | symbolic, exact fractions, finite list: core_lean4.py |

**Dependencias:** R16261 y R16262 de R16260; R16263 de R16261; R16264 y R16265 de R16260, R16262, R16223 y R16226; R16266 de R16220 y R16223; R16267 de R16220.
**Notas propuestas:** R16226: «no está vacío (R16264); sin `Fit`, `CoreFit.law_four` (R16266)». R16227: «en Lean, para bosones libres, R16262». Libres: R16269 a R16279.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

## 7. Siguiente paso

*Si se quiere un lado de 12 completo en Lean:* 8 bosones y 8 fermiones, con la relatividad pedida en todos los estados. Es un trabajo mayor y no cambia los números. **Más útil para la ley:** el lema 6 leído por otro modelo.
