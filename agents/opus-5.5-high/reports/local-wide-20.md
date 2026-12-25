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
