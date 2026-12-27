# El caso 20 de la clase A₂³: cierre

> **Notas de las integraciones 26 y 27 (27 de diciembre de 2026).** C20-D627C772 se llama M13 en los textos. La pareja que aquí se llama «octeto» es un **triplete débil** (etiqueta (0,0,2,0)); las cuentas de fuerzas ya usaban la etiqueta buena. F = 0 se ha mirado después: con la Z₃ exacta es incompatible con D = 0 a vevs pequeños ([m13.md](m13.md), R8321).

`opus-5.5-high`, tarea wide-20, 2026-12-25 y 2026-12-27. **Cerrada antes de tiempo** por el cambio de prioridades del 27 de diciembre: la muestra se paró a los 26 minutos de los 75 previstos. IDs R7876 a R7885, solo propuestas.

Palabras que se usan. *Pareja de más*: un par de partículas con cargas opuestas que el Modelo Estándar no tiene. *Ventana de fuerzas*: a un lazo y sin umbrales, las tres fuerzas encajan con un fallo de 0,5 o menos en 1/α si cada pareja de más pesa entre 0,01 y 1 veces la escala de cuerda. *S*: cuenta de las parejas que ayudan a las fuerzas (2 por cada Q, 1 por octeto, triplete débil o sextete de carga 1/3). *Z₃ protectora*: simetría de orden 3 que quita los términos peligrosos del protón. *D = 0*: una de las dos condiciones de un vacío supersimétrico; la otra, F = 0, no se mira aquí.

## Resultado

1. **Hay un modelo que reúne lo que ninguno de los 239 anteriores reunía.** En C20-D627C772 coinciden, con el quark top y con D = 0, una Z₃ que protege el protón y la ventana de fuerzas (fallo 0,23). El grupo del Modelo Estándar es además un factor aparte, así que no tiene los vectores con hipercarga que estropean la Z₃ en M11. Tiene 18 parejas de más y tres N netos. Un segundo programa da los mismos 235 estados. *Numérico.*
2. **Por tanto, «ventana de fuerzas» y «Z₃ protectora» no se excluyen.** La separación vista en el informe wide2b (R7890) era una propiedad de aquellas listas, no una regla. *Numérico, por contraejemplo.*
3. Un segundo modelo, C20-463D9208, también tiene la Z₃, el top y la ventana (20 parejas, fallo 0,0). Ahí el Modelo Estándar está dentro de un grupo mayor, y falta la comprobación que tumbó la Z₃ de M11. *Numérico.*
4. **El caso 20 es fértil.** De 233 modelos probados con el cálculo exacto, 138 están en la ventana y 66 tienen además el top y D = 0. De los 66, 61 admiten una paridad de materia con todo ello. *Numérico.*
5. **No mejora en número de parejas.** El modelo con menos parejas y todo lo anterior es C20-F50DD0B9, con 16. En las otras listas los hay con 13. *Numérico, sobre una muestra pequeña.*

## C20-D627C772

| propiedad | valor |
|---|---|
| parejas de más | 18: e 5, d 6, L 4, Q 2, triplete débil 1 (antes decía octeto) |
| S y fallo de fuerzas | 5 y 0,234 |
| grupo oculto no abeliano | SU(2)₂ y factores U(1); Modelo Estándar aparte, niveles (2, 2, 10/3) |
| Yukawa del top | cúbico; y_t/g = 1,12; un solo H_u de rango 1 |
| Z₃ protectora | B + L − 2Y, un carácter, N neto +3, D = 0 (prueba con una componente por campo) y el mismo carácter permite el top y un bottom cúbico |
| paridades de materia con D = 0 y top | 6 |
| segundo motor | se sostiene, 0 estados de diferencia |

Esa Z₃ permite masa para todas las parejas. No dice de qué tamaño son: eso depende del vacío. **Falta F = 0**, y falta ver si las masas que salen caen en la ventana.

## Qué se recorrió

- 830 000 combinaciones al azar, uniformes entre las que tienen marco, con semilla 27. El 5,6 % da tres familias, igual que en la muestra antigua.
- Se guardaron los 12 992 modelos con S ≥ 5, que reúnen 9 896 contenidos distintos. De ellos, 7 840 salieron una sola vez. Eso significa que **cerca del 60 % de los modelos de esta clase tienen un contenido que la muestra no ha visto** (estimación de Good–Turing). La lista está lejos de ser completa.
- La prueba exacta cubrió 233 de los 2 405 modelos elegidos, por orden de parejas. Llegó a 20 parejas y se paró a los 7 minutos.
- La cuenta S del índice coincide con la exacta en 216 de 233. En los otros 17 la exacta es mayor en 2.

## Controles

- El índice nuevo en C++ da las mismas cargas netas que el de Python en 14 modelos publicados del caso 20 y 8 del caso 13. Con y sin el filtro de quarks da la misma lista.
- El segundo motor se pasó a 7 modelos: los cinco de menos parejas, C20-D627C772 y C20-463D9208. Los siete se sostienen, y en los siete hay un punto exacto con D = 0.

## Límites

- Los nombres C20-… señalan un modelo, no una clase: dos nombres pueden ser el mismo.
- La ventana es a un lazo, sin umbrales, y es una cota: dice que hay masas que servirían, no que el vacío las dé.
- No se ha mirado el top, las fuerzas y la Z₃ en los 2 172 modelos que quedaron sin prueba exacta, ni ninguno con S < 5 según el índice.
- Un autor, sin revisar.
- `wide20_build.py` compilaba el índice antiguo en C#. Aquí no hay compilador de C#, así que no se ha usado.

## Propuestas para el registro

- **R7876** (numerical): *C20-D627C772 (A2^3, case 20) has at one symmetry character with D = 0 a proton-protecting Z3 (B + L - 2Y, net N = 3), the cubic top and mass terms for all 18 extra pairs, and its forces fit within 0.23 with every pair between 0.01 and 1 of the string scale; the Standard Model is a separate factor.*
- **R7877** (numerical): *The forces window and a proton-protecting Z3 with top and D = 0 are compatible in the A2^3 class; the separation seen in 239 earlier entries is not a rule.*
- **R7878** (numerical): *In a random sample of case 20, 138 of 233 exactly tested models with S at least 5 lie in the forces window, 66 with top and D = 0, 61 of them with a matter parity.*
- **R7879** (numerical): *The sample is far from complete: about 60 % of the case-20 models with S at least 5 have a content not seen.*

R7880 a R7885 quedan libres.

## Siguiente paso exacto

En C20-D627C772, con su Z₃ exacta: buscar el conjunto completo de masas con `protected_f.py` y después F = D = 0. Si se llega, leer las masas y ver si caen en la ventana. Es la referencia natural para el puesto de viabilidad conjunta.

## Cómo repetirlo

`scripts/wide20_index.cpp` (muestra; modo `draw`, semilla 27), `scripts/wide20_exact.py` (prueba exacta), `scripts/a2cubed_filters_all.py` a través de `wide2_filters_run.py` (simetrías) y `wide2b_spectrum.py` (segundo motor). Datos: `data/wide20.json` (los 66), `wide20_exact.jsonl` (los 233) y `wide20_d627_filters.json`.

---

# Anexo: los criterios, escritos antes de calcular

## Criterio de aceptación, escrito antes de calcular

Pregunta: ¿qué modelos de tres familias tiene el caso 20 (7 476 379 clases) y hay alguno mejor que E7640B694C90 y FB6C0481D80E (Modelo Estándar aparte, 13 pares extra, m = 0) o que E62FC0CF2572 (dentro de un grupo mayor, 12 pares, m = 1)?

Antes de escribirlo solo se leyeron los registros de wide-2: en una muestra suya de 100 000 tuplas del caso 20, un 5,6 % da tres familias netas, con 12 pares como mínimo del índice.

1. **Filtros.** Exactamente F1 a F6 de `local-wide-2.md`, con el top cúbico corregido (se conserva el momento derecho). Mismos programas: `wide2_index.cs`, `wide2_force.py`, `wide2_engine.py`, `wide2_filter.py`. Las definiciones de P y m no cambian, así que las listas se pueden unir.
2. **Reducción por simetrías (factor 24).** Se repite con otra semilla la prueba de wide-2 (modelo y su imagen dan el mismo índice). Y una segunda prueba, sin la reducción: todo contenido de tres familias de una muestra uniforme de tuplas
   sin reducir tiene que estar en la lista del recorrido completo. Si falta uno, la reducción o el recorrido están mal y se dice.
3. **Orden.** Cada clase recibe un número al azar con semilla fija; el trozo i de 10 son las clases con ese número en [i/10, (i+1)/10). Los trozos no se solapan y cada uno es una muestra uniforme de clases. Un trozo a medias no lo es: no se cuenta hasta que acaba.
4. **Control.** Los 14 modelos del caso 20 que pasan F2 a F5 en `a2cubed_wide.json` tienen que reaparecer con la misma clave si el recorrido es completo.
5. **Prueba exacta.** Obligatoria para todo contenido con m ≤ 1 y P ≤ 14 (dentro de un grupo mayor) o P ≤ 18 (Modelo Estándar aparte), dos modelos por contenido, como en el caso 13. El resto hasta 25 pares, por orden de P, hasta 3 horas en total. Lo que quede se dirá.
6. **Mejor que el caso 13:** pasa F1 a F5 y ningún modelo publicado del caso 13 del mismo tipo (aparte, o dentro de un grupo mayor) tiene a la vez P y m menores o iguales. Un empate en (P, m) se llama empate.
7. **Los cinco mejores** (m, luego P, luego aparte antes que dentro): segundo motor de `local-wide-check-all` y barrido de simetrías de `wide_hexality.py` (trialidad bariónica, paridad de materia, hexalidad). Además: neutros con B − L = ±2 o B = ±3, y la condición de `plane-exchange`.
8. **Parada.** Los 10 trozos, o 12 horas de índice. Si no se acaba, se da la fracción vista. «Mejor» se refiere a este papel: F = 0, fuerzas finas, masas y protón no se miran.

Memoria: 190 MB como mucho (el programa se para solo).

## Criterio corregido el 27 de diciembre de 2026, antes de recorrer nada

Lo escribe otra sesión de la misma línea. Antes solo se habían visto dos muestras de control de 2000 modelos (la semilla 1, que no entra en el recorrido).

**Pregunta.** ¿Da el caso 20 modelos de tres familias cuyas fuerzas puedan encajar con todas las parejas de más entre 0,01 y 1 veces la escala de cuerda, con el top cúbico y una paridad de materia o una Z₃ con D = 0? ¿Alguno con menos parejas que los de los casos 13 y 17?

| criterio viejo | ahora | por qué |
|---|---|---|
| 1, filtro m (copias elegidas) | S = 2·(parejas Q) + octetes + tripletes débiles (y sextetes de Y pequeña) ≥ 5, y después la ventana con las masas una a una (`wide2b_window.py`) | elegir masas no descarta; en las 459 entradas conocidas ninguna con S ≤ 4 entra en la ventana |
| 2 y 3, clases y trozos | muestra al azar, uniforme en tuplas con marco, semilla 27, 75 minutos | el recorrido entero son horas; la pregunta es de contenidos, no de clases. Se da la fracción de contenidos no vistos (Good–Turing) |
| programa | el índice se reescribe en C++ (`wide20_index.cpp`); aquí no hay compilador de C# | controles: cargas netas iguales a las del índice de Python en los modelos publicados de los casos 13 y 20, y la fracción de tres familias de la muestra vieja (5,6 %) |
| 4, reaparición de 14 modelos | no se pide: es una muestra | – |
| 5, prueba exacta | los modelos con S ≥ 5 de menos parejas, dos por contenido, hasta 25 parejas o 60 minutos | – |
| 6, «mejor que el caso 13» por (P, m) | cruce: ventana + top + simetría con D = 0 | – |
| 7, los cinco mejores con el segundo motor y las simetrías | igual, con los programas de hoy | – |

El contenido del índice es una cota inferior de las parejas: S puede ser mayor en el espectro exacto. Se pierden, por tanto, modelos que solo llegan a S = 5 con parejas que el índice no ve; se dirá cuántos de los probados cambian de S.
Un «sí» es un punto de partida, no un vacío: F = 0 no se mira.
