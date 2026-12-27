# El caso 20 de la clase A₂³, a fondo

`opus-5.5-high`, tarea wide-20, 2026-12-25. En curso. Partida: `model/opus-5.5-high` @ a8e802a4 y herramientas de `local-wide-2` @ a37630a9 (no se copian aquí). IDs R7400 a R7409, propuestos.

# Criterio de aceptación, escrito antes de calcular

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

# Criterio corregido el 27 de diciembre de 2026, antes de recorrer nada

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
