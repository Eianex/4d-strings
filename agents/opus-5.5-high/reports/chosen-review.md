# Revisión de los filtros: qué descarta de verdad y qué solo ordena

Tarea `chosen-review`, opus-5.5-high (Fable 5.2), 25 de diciembre de 2026. IDs propuestos R7600–R7609 (solo propuestas).

## Criterios (escritos y subidos antes de leer veredictos y de calcular nada)

**Clases de filtro.**

- **E, hecho experimental.** Partículas medidas y sus cargas, tres neutrinos ligeros, cuatro dimensiones grandes, las tres intensidades medidas a baja energía, masas medidas, cota de la vida del protón, cotas directas a partículas cargadas o con color ligeras.
- **M, consistencia matemática o validez de la aproximación.** Anomalías, invariancia modular, que el punto sea un cero de verdad de las ecuaciones que se dice resolver (V < 1e-50 en precisión cuádruple), que la serie esté bajo control (vevs por debajo de 1 en unidades de la cuerda), ausencia de taquiones.
- **A, supuesto o gusto.** Naturalidad, pocos números elegidos, simetrías exactas donde basta una suficiente, unificación sin masas elegidas, ausencia de estados extra, vacío con supersimetría, Higgs ligero «por simetría», coeficientes «de tamaño 1», techos de vevs más bajos que lo que pide la serie, net N = +3 si los neutrinos ligeros salen bien de otra forma.

**Regla.** Solo E y M apartan. Un filtro A ordena, nunca aparta.

**Cómo clasifico un filtro mixto.** Un filtro que mide algo experimental con una exigencia añadida se parte en dos: la parte E (por ejemplo «las tres intensidades medidas se reproducen con algún reparto de masas de los pares permitido por el modelo») y la parte A («sin elegir esas masas»). Solo la primera aparta.

**«No probado» no es «falla».** Si falta un vacío certificado, o un punto no se ha calculado, el contenido queda *abierto*, con la lista de lo que falta. No se aparta.

**Veredicto por contenido.**

- *se reabre*: su veredicto negativo usó algún filtro A y no hay ninguna razón E ni M calculada que lo sostenga.
- *sigue apartado*: hay al menos una razón E o M calculada, que se cita con su registro.
- *sigue abierto / sin cambio*: no estaba apartado.

**Cuenta «N elegidos contra M reproducidos».**

- N = números reales continuos puestos a mano y que las ecuaciones del modelo no fijan: cada masa de par elegida, μ ajustado, v_R, W₀, m_S, cada dirección plana cuyo vev se elige, la intensidad de la cuerda y su escala. Las elecciones discretas (qué modelo, qué conjunto de campos) se anotan aparte y no cuentan en N.
- M = cuántas de estas 13 cosas medidas salen bien en el mismo punto: (1) grupo SU(3)×SU(2)×U(1) con tres familias netas; (2) cargas eléctricas enteras para todo estado sin color; (3) un par de Higgs ligero; (4) y (5) las dos relaciones entre las tres intensidades medidas (error en 1/α dentro de 0,5, umbral sin cambiar); (6) protón, dimensión 5; (7) protón, dimensión 6; (8) pares d, e, L y demás extras con carga fuera del alcance de los experimentos; (9) top con Yukawa de orden 1 en el Higgs ligero; (10) tres quarks up con masa (rango 3); (11) bottom/top; (12) tau/bottom; (13) tres neutrinos ligeros.
- Solo cuentan puntos certificados (V < 1e-50, o el estado que diga el registro tras `vacua-recheck`). Si no hay punto certificado, la cuenta se da «con conjuntos D-planos, sin certificar» y se marca así.
- No cambio ningún umbral de los doce puntos. Lo único que cambia: las masas de pares, μ, v_R y vevs de direcciones planas pueden elegirse, y cada uno suma 1 a N.

**Orden de la clasificación final.** Primero los que no tienen ningún fallo E ni M calculado; dentro, por M mayor; a igualdad, por N menor; a igualdad, punto certificado antes que sin certificar. La razón M/N se da pero no ordena.

**Supersimetría.** F = D = 0 es un método para encontrar puntos estacionarios, no un requisito. Anoto qué búsquedas lo usaron solo como método.
