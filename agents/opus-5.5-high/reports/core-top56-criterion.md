# core-top56: criterio, escrito antes de calcular el acoplo

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. M56, punto guardado de 28 valores. IDs R16590 a R16609.

**Lo que ya sabía al escribirlo.** Las dos integrales que pide `core-best2` son:
- **a**, cuatro campos: Q 220 · u 140 · H 100 · **110** (y su copia 221 · 141). *Ya está guardada y es exacta*: 1,99139 (`core_charm56.txt`). Sola da unos 0,37 g, menos que 0,4.
- **b**, seis campos: Q · u · H 100 · **(164, 165) · (267, 268) · 297**. Nunca calculada. Con tamaño 1 sorteado daba 0,3 a 0,78 g en total.

No conozco b, ni su signo respecto a a.

**Qué número decide.** El mayor valor singular del bloque (220, 221) × (140, 141), con H_u = 100 entero, los productos a y b, los valores y fases guardados en `core_point56.json` y la fuerza guardada del punto (1/α = 19,5). En unidades de g.

**Error que decide:** el del muestreo y el del reparto de los campos (dispersión entre órdenes distintos), sumados en cuadratura.

- **LARGE:** el acoplo supera 0,4 g en tres errores.
- **SMALL:** queda por debajo de 0,2 g en tres errores.
- **NOT DECIDED:** lo demás.

**Lo que se da aparte, y puede rebajar el veredicto a «frágil»:** peso del 100 de 0,79 a 1; productos más largos, con tamaño 1; 1/α de 18 a 24; normalización de los campos. Si con esos efectos, uno a uno, el veredicto cambia, se dice en la primera línea. La corrección de normalización no se conoce: solo se estima.

**Controles, antes de mirar b:** 1,58057 y 1,99139 (cuatro campos); 3,9486 y 0 (seis campos, `core-ratio56`), con el mismo programa. El signo: el resultado no puede depender del orden de los campos.

**La masa,** con el programa de `core-topmass` y los pares de este punto. Por encima de 0,5 g la masa casi no depende del acoplo: acertar 172,6 sería una prueba débil.

**No se toca:** punto, valores, tolerancias. El punto ya falla en las fuerzas (4,2 a 4,3 frente a 0,5) y su equilibrio llega solo a cuatro campos.
