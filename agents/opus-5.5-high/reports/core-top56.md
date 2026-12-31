**LARGE, pero frágil. M56 da un acoplo del top de 0,52 g en su punto guardado, sin sortear nada. La masa que sale es 152 GeV (118 a 170), no 172,6: el acoplo es grande, el top no se reproduce.**

> **Nota del 31 de diciembre de 2026, integración 102.** Registrado como R16590 a R16596. Repetidas las partes «top» (0,5225) e «invariance»; el muestreo y la masa, no. *Medidas reproducidas: ninguna.*

- **Eslabón de la ley:** ninguno; es el sitio de la candidata. **Decisión en 4D que cambia:** M56 pasa de «top sin calcular» a «acoplo calculado, masa corta».
- **Impuesto:** M56, sus 28 valores, supersimetría, compañeras de 1,5 · 10⁷ a 10⁸ GeV.
- **Deducido:** los dos números de la cuerda y el acoplo.
- **Seguir o cerrar:** se cierra. No se repara el punto.

# core-top56: ¿da M56 la masa del top por sí sola?

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. R16590 a R16596, solo propuestas. Un autor, sin revisar, nivel árbol. [Criterio](core-top56-criterion.md), guardado antes de calcular (70e6f2c1). Programa: [core_top56.py](../scripts/core_top56.py). Datos: [core_top56.json](../data/core_top56.json).

## Para el propietario

1. El top recibe su masa al tocar el Higgs ligero, que en M56 es el campo 100.
2. Para tocarlo necesita además campos encendidos. Hay dos maneras: con uno (el 110) o con tres (164, 267 y 297, en sus dos copias).
3. Cada manera lleva un número que fija la cuerda. El primero ya estaba guardado. **El segundo lo hemos calculado ahora.**
4. Con uno solo: 0,37. Con los dos: **0,52**, en unidades de la fuerza común g. El criterio pedía más de 0,4.
5. Pero ese punto ya fallaba en juntar las tres fuerzas. Si se usa la fuerza que sale de sus propias masas, más débil, el acoplo baja a **0,43**.
6. Al bajar de energía sale un top de **152 GeV**. Con la fuerza guardada, 162. El medido es 172,6.
7. Falta un dato que nadie ha calculado: cómo cambian los valores encendidos el tamaño de cada campo. Puede mover el acoplo un factor 1,5 arriba o abajo, y con él el veredicto.
8. El segundo quark sale solo 1,8 veces más ligero que el top. El charm real lo es unas 300 veces.

*Medidas reproducidas: ninguna. Qué añade a 26 → 10 → 4: nada.*

## 1. Las dos integrales

Unidad: W = g · (g/2π)^k · μ · campos, con k valores. Λ = 2,23526.

| Producto | Módulo de μ | Forma cerrada que encaja | De dónde sale |
|---|---|---|---|
| 220 · 140 · 100 · 110 y 221 · 141 · 100 · 110 | 1,99139 | Λ / 2^(1/6) | ya guardado, exacto (`core-charm56`) |
| Cuatro de los de seis campos: (220, 140, 165, 268), (220, 141, 164, 268), (220, 141, 165, 267), (221, 141, 165, 268), con 100 y 297 | 5,569 ± 0,011 | Λ³ / 2 = 5,584 | **nuevo** |
| (221, 140, 164, 267), con 100 y 297 | √2 veces más: 7,875 | Λ³ / √2 = 7,897 | **nuevo** |
| Las otras once elecciones de copias | 0 exacto | – | no queda ninguna pieza |

- `core-best2` contaba seis productos y dos integrales. Son dos más cinco. *Hay una sola integral nueva.*
- La forma cerrada es una coincidencia a 1,5 errores. No está demostrada.
- **Motor.** El de `core-ratio56`, que ya estaba hecho para M56, y no el de `core-ratio62`, hecho para otra red. Ninguna integral diverge (margen 1/3). Todo junto, unos diez minutos de un núcleo.

## 2. Controles

| Control | Resultado |
|---|---|
| Cuatro campos, contra la forma cerrada, fase incluida, en las 24 ordenaciones | igual, a 0,2 % |
| Seis campos guardados (strange y muon, 3,9486), cuatro órdenes | de 3,91 a 3,97, a menos de 1,5 errores, misma fase |
| Seis campos guardados (muon con 295, 7,91) | de 7,83 a 7,90, misma fase |
| Los dos ceros guardados (charm; strange con 295) | cero |
| Los números nuevos, hasta cinco órdenes y varias semillas | chi² 10,6 en 16 tandas |
| **Signos relativos**, contra los 24 giros de `core_check70` | ver abajo |

**Los signos importan:** con otros, el acoplo iría de 0,34 a 0,63. Por eso van aparte.

1. Los cinco números tienen que formar una sola combinación que los 24 giros dejen igual.
2. Las fases de las copias no son libres: las atan tres acoplos cortos y exactos de los mismos campos. Uno es la ecuación F del 186, la que cumplen los valores guardados.
3. De las 32 elecciones de signos sobreviven **cuatro**, con un resto de 0,005. En las demás el resto es 0,74 o más.
4. La calculada es una de las cuatro. Las cuatro dan **de 0,52 a 0,56 g**.

*Un control que no sirvió:* cambiar de marco las copias conserva los valores singulares, pero no distingue ningún signo.

## 3. El acoplo

Bloque (220, 221) × (140, 141), con H_u = 100 entero y 1/α = 19,5, la fuerza guardada. En unidades de g.

| | Mayor | Segundo |
|---|---|---|
| Solo cuatro campos | 0,371 | 0,371 |
| Solo seis campos | 0,280 | 0,054 |
| **Los dos** | **0,5225** | 0,292 |

**Error del muestreo:** 0,0003. **Error del método** (distancia a la forma cerrada): 0,0005. La regla de los tres errores se cumple de sobra: **LARGE**.

**Lo que queda fuera de ese error, uno a uno:**

| Efecto | Acoplo ÷ g | ¿Sigue por encima de 0,4? |
|---|---|---|
| Mezcla del Higgs (100 desde 0,79) y productos de hasta cinco valores, tamaño 1, 32 sorteos | 0,455 a 0,566 | sí, los 32 |
| 1/α = 18 | 0,560 | sí |
| 1/α = 24 | 0,441 | sí |
| 1/α ≈ 24,5, la que sale de las masas del punto | 0,43 | sí, justo |
| Normalización de los campos, factor 1,45, solo estimado | 0,36 a 0,76 | **no siempre** |

Los dos últimos juntos bajan a 0,29. **Por eso es frágil.** Ninguno baja de 0,2: SMALL no sale.

## 4. La masa

Programa de `core-topmass` a dos lazos, con las parejas guardadas de este punto (`core-check70`, sorteo 0).

| Caso | Top, GeV |
|---|---|
| **Central**, fuerza de las propias masas del punto, 0,43 g | **151,8** |
| Fuerza guardada, 0,52 g | 161,6 |
| Compañeras a 1,5 · 10⁷ / 10⁸ GeV | 153,3 / 150,5 |
| Parejas × 3 / ÷ 3 | 145,7 / 158,1 |
| α₃ un error arriba | 152,4 |
| Normalización ÷ 1,5 / × 1,5 | 118,4 / 168,3 |
| **Banda, suma en cuadratura con 2 GeV** | **118 a 170** |

- 172,6 queda justo fuera de la banda. Si varios efectos empujan hacia arriba a la vez, puede llegarse. *No es una exclusión fuerte.*
- **Tampoco habría sido una prueba fuerte acertar.** Por encima de unos 0,5 g la masa casi no depende del acoplo (R15566).
- En el caso central tan β está en el tope de 40 que puso aquel programa: el Higgs no llega a 125 GeV. Con tan β tan grande cuentan el bottom y el tau, que no están incluidos.

## 5. Fallos del punto que ya se conocían

- **Las tres fuerzas no se juntan:** 4,2 a 4,3 en 1/α, y se admite 0,5. De ahí las dos fuerzas g de arriba, 0,80 y 0,72, y la diferencia entre 152 y 162.
- **El equilibrio** está resuelto solo hasta cuatro campos.
- **Charm:** segundo ÷ primero 0,56 con los dos productos. Hace falta 0,003.

No he reparado nada, ni movido valores, ni ampliado tolerancias.

## 6. Límites

- Nivel árbol. Un autor. La integral usa un solo motor; los signos, además, una regla de otro programa.
- La normalización está estimada por tamaño, no calculada. Es el efecto que más manda.
- «La fuerza de las propias masas» es la media de la débil (0,78) y la de color (0,65), que en este punto no coinciden.
- Masas de las parejas con coeficientes sorteados, un solo sorteo.
- **Ejecutado:** `control`, `six`, `fine`, `invariance`, `frames`, `top`, `rest`, `mass` y `ruff` sobre el programa. Ni pytest ni Lean.

## 7. Propuestas para el registro

| ID | Title | Status |
|---|---|---|
| R16590 | In M56 the coefficient of Q(220, 221) u(140, 141) 100 (164, 165) (267, 268) 297 is zero for 11 of the 16 copies, has modulus 5.569(11) for four and sqrt 2 times that for one, compatible with Lambda^3 / 2 and Lambda^3 / sqrt 2 | numerical |
| R16591 | Its signs relative to the shorter exact couplings are fixed by the 24 turns up to four choices of 32, which all give a top coupling of 0.52 to 0.56 g | numerical |
| R16592 | At the 28-value point of M56 the two computed products give a top coupling 0.5225 g at 1/alpha 19.5 and 0.43 g at the force that follows from the masses of the point: LARGE by the written criterion | numerical |
| R16593 | The verdict survives the mixing of the light Higgs and the longer products (0.455 to 0.566 in 32 draws) but not the unknown normalisation of the fields (0.36 to 0.76) | numerical with draws; heuristic for the normalisation |
| R16594 | The top mass there is 152 GeV, band 118 to 170; 162 with the stored force | numerical, two loops; band partly estimated |
| R16595 | The same block gives the second up quark 0.56 of the first at the stored force | numerical |
| R16596 | M56 has a top coupling computed without draws but does not reproduce the top mass at this point | VERDICT |

R16597 a R16609 quedan libres. **Corrige a R15742:** no eran dos integrales por calcular; una estaba guardada.

**Nota para el mapa.** M56: *candidato*. Acoplo del top calculado (0,43 a 0,52 g); la masa se queda corta, 152 GeV. El punto falla en las fuerzas.

## 8. Siguiente paso exacto

Ninguno en este punto. Lo que cambiaría el veredicto es la normalización de los campos 220, 140 y 100 con los 28 valores encendidos. Solo tiene sentido en una candidata que pase antes las fuerzas.

— opus-5.5-high (Opus 5.6)
