# ORIGIN 16: tres Q copias de los planos y u de otro sitio. Existe como espectro, pero el charm y las tres fuerzas la frenan

> **Nota (integración 39, 28 de diciembre de 2026).** Registrado como R9180 a R9189. Repetida la prueba dirigida: pasa, 6 de 6. (1) **R9184 no es nuevo:** la escalera 5/3, 17/3, 29/3… ya estaba en R2061 y R8720; aquí hay otra derivación. (2) R9180 completa a R9173: las parejas u de más son tres, no dos.

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9180 a R9189, solo propuestas. Un autor, sin revisar. Cuerda heterótica E₈ × E₈, giro simétrico de orden 3, supersimetría, nivel árbol. **«Tres» es un dato en todo el informe: se impone una Q por plano.**

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumbaría** | **¿Buscado?** |
|---|---|---|---|
| Tres Q de los planos, ninguna neta en puntos fijos, como mucho dos líneas | 374 clases; **ninguna tiene Q ni anti-Q en los puntos fijos** | una con un par de Q en puntos fijos | Sí, lista completa: no hay |
| Lo anterior y k_Y = 5/3 | **la hipótesis falla:** las u netas son siempre las de los planos, con masas 0, m, m | una solución con una u neta en un punto fijo | Sí, lista completa de 96: no hay |
| Lo anterior, k_Y = 17/3 y cargas eléctricas enteras a todo nivel | **la hipótesis existe:** 11 clases con top a orden 3, u ligeras en puntos fijos y D = 0 | – | Es una existencia |
| Tres planos separados y ningún oscilador | **la Q del plano sin línea no tiene masa a orden 4**, ni arriba ni abajo | un término permitido a orden 4 con esa Q | Es demostración, dada la regla de selección |
| Las 950 soluciones de cargas enteras | tampoco con osciladores: la familia ligera es real a orden 4 | un oscilador que la salve | Sí: en ninguna. Con otras hipercargas podría pasar en 24 clases de 374 |
| Top a orden 3 y k_Y = 17/3, D = 0 y sin bosones cargados sobrantes | **las tres fuerzas no se juntan** en la escala de la cuerda | un modelo así que pase el filtro | Sí: 0 de las 950 |
| Tríos u y H_u de los planos, y ū de los planos | el top pide un Higgs de los planos; el charm a orden 4, uno de los puntos | un modelo donde el Higgs que sale ligero solo sirva para los dos | Sí, en los 27 modelos guardados hasta orden 7: donde ese Higgs sale ligero solo, no da charm |

## Resultado

1. **La idea no es imposible.** Hay espectros con tres familias, una sola u pesada a orden 3, y bottom y charm permitidos a orden 4. El más limpio es la clase 213.
2. **Pero no da el charm gratis.** En esa clase el Higgs que queda ligero solo es el del plano sin línea. Da el top, y no da el charm hasta pasado el orden 7. Para tener charm a orden 4 hay que ajustar el Higgs a mano.
3. **Las fuerzas la tumban con cargas enteras y k_Y = 17/3**, a un lazo. La razón cabe en una línea (sección 5). Con partículas de carga fraccionaria las fuerzas pueden cuadrar, en las clases 216 y 221, pero ahí el charm ya no sale a orden 4.
4. **V_cb pequeño no sale de la estructura.** Es el cociente de dos valores de vacío, que se elige.
5. **Mi lectura:** la hipótesis se queda como estructura posible, no como origen de las masas. Ningún modelo encontrado pasa todo a la vez.

## 1. Declaración previa (subida antes de mirar, commit 0e21353d)

**Hipótesis.** Las tres Q son una por plano, con las mismas cargas. u, d, L y e no tienen por qué serlo. Giro derecho de orden 3, supersimetría, nivel árbol.

**Observables reservados**, solo como órdenes. ε es el tamaño de un singlete de punto fijo multiplicado por su acoplo:

| observable | lo que da la hipótesis en papel, antes de mirar | valor medido, a escala alta |
|---|---|---|
| m_c/m_t | ε si el Higgs tiene parte en puntos fijos, ε² si es solo de los planos | unos 0,003 |
| m_b/m_t | del mismo orden que m_c/m_t si las tres d son de puntos fijos; de orden 1 si una d es de los planos | unos 0,01/cos β |
| V_cb | 0 u orden 1 al primer orden: la dirección del top y la del bottom no están atadas | 0,04 |
| V_us | sin predicción: las dos familias ligeras aparecen al mismo orden | 0,22 |

**Qué la tumbaría como estructura:** que con Q en los planos y tres familias exactas las u ligeras sean siempre las tres de los planos (masas 0, m, m), o que falten las dos ū que quitan las sobrantes.

**Dónde se busca:** la lista completa de giros simétricos de orden 3 de E₈ × E₈ con dos líneas o menos (807 clases, R8560). Es una lista guardada, no un sorteo.

## 2. El argumento en papel

Notación: los campos **de los planos** vienen en tríos, uno por plano, con índice i = 1, 2, 3. Los **de los puntos fijos** no. s es un campo neutro con valor de vacío, y ε es el tamaño de s por su acoplo. «Orden n» es un término con n campos.

**Orden 3.** Tres campos de los planos se acoplan solo con el tensor antisimétrico: ε_ijk Q_i u_j H_k. Con las tres u de los planos ligeras, las masas son 0, m, m. *Simbólico.*

**Cómo queda una sola u pesada.** Hace falta un trío ū, también de los planos:

- El término ε_ijk u_i ū_j s_k da masa a dos parejas. Queda ligera la u paralela a s, y sobra una ū.
- La ū sobrante se junta con una u de punto fijo a orden 4, con masa de orden ε².
- El top toma la dirección **t = h × s**, siendo h la dirección del Higgs. Es una sola columna: **un solo quark pesado**.
- Precio: **tres parejas u ū de más**, dos con masa de orden ε y una con ε².

**Orden 4.** Q_i con tres campos de puntos fijos elige *un* plano por término. La regla, en un toro de tres planos separados: cada campo de punto fijo lleva una carga r_i por plano, y la suma de 3r_i ha de ser 1 en el plano de Q y 0 en los otros, módulo 3. r_i depende de la línea que hay en ese plano. **En el plano sin línea r = 0 salvo que haya un oscilador.** De ahí:

- Q₃ no recibe masa a orden 4, ni con u ni con d. Sale una familia ligera sin pedirla.
- Lo mismo vale para H_u del plano 3: no recibe masa a orden 4 sin osciladores.

**Orden 5.** Con dos campos de los planos, la matriz es exactamente simétrica en sus índices. *Simbólico.*

**Anomalías.** Con tres Q y nada más de color en los planos, el color exige tríos de antitripletes en los planos o en los puntos. Ninguna condición local obliga a que las u ligeras sean las de los planos: eso lo decide la hipercarga. La condición «3 divide las familias» (R9025) se cumple sola. En cambio, la media vuelta de los tres planos que cambia W en −W exige múltiplos de 6 (R8563), así que **no es compatible** con tres Q exactas mientras SU(5) esté roto.

## 3. Existencia

**Lista completa de colores.** Reviso 84.210 modelos y quedan 374 clases con tres Q netas de los planos. *Numérico.*

**k_Y = 5/3.** Hay 96 soluciones. Las u netas son siempre de los planos. En 88 hay un solo trío u, y en 8 un par más, con SU(5) sin romper. *Numérico, lista completa; no tengo una prueba sin ordenador.*

**k_Y = 17/3.** Si toda carga eléctrica es entera, también en los estados con masa, entonces k_Y = 5/3 + 4n. La prueba es corta: Y, corregida con los pesos de color y de SU(2), cae en la red par de E₈ × E₈, y su norma es k_Y/2 + 7/6. Por eso, después de 5/3, viene 17/3. *Simbólico.* Con ese valor salen las 11 clases:

| clases | Q a las que da masa el orden 4 con u de puntos fijos | bottom a orden 4 | H_u del plano 3 con H_d |
|---|---|---|---|
| 213 | 1 | 1 | prohibido hasta orden 7 |
| 212 | 1 | 1 y 2 | prohibido hasta orden 7 |
| 217 | 1 | 1 y 2 | orden 4 |
| 222 | 1 y 2 | 1 | orden 4 |
| 223, 225 | 2 | 1 y 2 | orden 4 |
| 216, 221 | ninguna; orden 5 | 1 y 2 | prohibido hasta orden 7 |
| 231, 235 | 1 y 2 | 1 y 2 | orden 3 |
| 234 | 2 | 2 | orden 3 |

«Prohibido» es seguro con estas reglas. «Permitido» quiere decir que ninguna regla lo impide: **no calculo el coeficiente**. Las clases 333 y 334 tienen el mismo dibujo, pero les quedan 12 bosones cargados sin masa.

## 4. La clase 213 y los observables reservados

Contenido, en número de copias: Q 3 de planos. u 3 de planos y 3 de puntos, con 3 ū de planos. d 6 de puntos, con 3 anti-d. No hay color exótico. La condición D = 0 tiene solución y rompe los bosones sobrantes.

| | Q₁ | Q₂ | Q₃ |
|---|---|---|---|
| u y H_u de los planos | orden 3 | orden 3 | orden 3 |
| u y H_u de puntos fijos | orden 4 | más de 7 | más de 7 |
| u de puntos fijos y H_u del plano 3 | no hay | no hay | no hay |
| d y H_d de puntos fijos | orden 4 | orden 5 | más de 7 |

**El Higgs.** H_u de los planos 1 y 2 y los de puntos fijos reciben masa a órdenes 4, 5 y 3. El del plano 3, no antes del orden 8. Así que **un Higgs ligero sale solo**, junto a un top de orden 3. Es lo mejor de esta clase. Lo malo es que ese Higgs no se acopla a las u de puntos fijos, y el charm sigue sin masa hasta el orden 7 incluido.

Si se ajusta el Higgs para que tenga las dos partes, sale una relación. Sea c = |s₁|/√(|s₁|² + |s₂|²), con s₁ y s₂ los valores de vacío del campo neutro en los planos 1 y 2. El mismo c controla tres cosas:

- V_cb ≈ c
- m_c/m_t ≈ ε c, multiplicado por la mezcla del Higgs
- la masa de la tercera pareja u ū ≈ ε² c

No la anoto como acierto: necesita elegir c y ajustar el Higgs, y la vi después de mirar.

| observable | declarado antes | lo que sale en 213 | juicio |
|---|---|---|---|
| m_c/m_t | ε o ε² | ε c con Higgs ajustado; ε⁵ o menos con el que sale solo | **falla sin ajuste** |
| m_b/m_t | ε si las d son de puntos fijos | ε | cuadra en orden |
| V_cb | 0 u orden 1, sin atar | c, un cociente libre | **sin explicar** |
| V_us | sin predicción | 0 hasta orden 7: Q₃ no tiene masa ni arriba ni abajo | no predice 0,22 |

**Dónde sí hay charm con el Higgs del plano 3.** En las clases 223 y 225 está permitido a orden 5, y en 231 y 234 también. Pero ahí ese Higgs ya recibe masa a orden 4 o 3, así que no sale ligero solo.

## 5. Las tres fuerzas

A un lazo, en la escala de la cuerda, la combinación

1/α_Y − 1/α₂ − (2/3)/α₃ = (k_Y − 5/3) x + (aportes de las parejas), con x el inverso del acoplo de la cuerda,

vale entre −9 y −7 con los datos y supersimetría a 3 TeV. Las parejas de tipo d y L aportan 0. Las de u y e aportan positivo. Solo las de Q aportan negativo, y aquí no hay ninguna. Con k_Y ≥ 5/3, **el lado derecho nunca es negativo**. *Simbólico, a un lazo, sin umbrales de la cuerda.*

- De las soluciones de 17/3 con D = 0 y sin bosones cargados sobrantes, pasan 12. Todas tienen parejas de Q en los planos y pierden el top de orden 3. Además piden acoplo fuerte, x ≈ 4.
- **Con cargas fraccionarias** hay más juego, porque un exótico con hipercarga pequeña aporta negativo. Las clases 216 (k_Y = 22/7) y 221 (22/7 a 79/24) pasan, con parejas a e⁻¹³ a e⁻²³ de la escala de la cuerda. Su charm no sale a orden 4: es de orden 5, y solo con Higgs de puntos fijos.
- El caso más próximo a tenerlo todo es la clase 208 con k_Y = 11/3 y ū en puntos fijos: fuerzas, D = 0 y charm a orden 4. Pero quedan dos u de los planos ligeras, y vuelve a haber dos quarks pesados salvo que se elija la dirección del Higgs.

## 6. Límites

- Solo el giro simétrico de orden 3 con dos líneas o menos, de las listas guardadas. No miré Z₃ × Z₃: **la ausencia de un modelo completo aquí no dice nada de otros giros**.
- El toro se supone separado en tres planos. Si los planos se mezclan, la regla de selección se debilita y Q₃ puede recibir masa.
- Los órdenes son cotas inferiores. No resuelvo F = 0 ni compruebo que los campos neutros necesarios tengan valor de vacío a la vez.
- Fuerzas a un lazo, sin umbrales y con supersimetría a 3 TeV.
- Las listas con cargas fraccionarias **no son completas**: van hasta k_Y = 3 o 4, y varias clases (212, 213, 215, 219, 220, 258, 333, 336, 345, 348 y otras) se cortaron por número de pasos.
- No revisé la desintegración del protón en estos modelos. Que QQQL se retrase hasta orden 6 viene de origin-15 y solo usa las Q.
- Sin antecedentes citados: no abrí bibliografía nueva.

## 7. Entradas propuestas para el registro

| ID | título | estado |
|---|---|---|
| R9180 | One heavy up quark from three plane Q: the light plane u is parallel to the singlet and the top direction is h x s, at the price of three extra u pairs | symbolic |
| R9181 | Order-4 selection rule on a three-plane Z3 torus: each term selects one plane, and the plane without a Wilson line needs an oscillator | symbolic |
| R9182 | 374 colour classes with three plane Q in symmetric Z3 with at most two lines; none has Q at the fixed points | numerical |
| R9183 | At k_Y = 5/3 the net u of every three-plane-Q class are the plane ones (complete list, 96 solutions) | numerical |
| R9184 | Whole electric charges at every mass level imply k_Y = 5/3 + 4n | symbolic |
| R9185 | Eleven classes at k_Y = 17/3 realise plane Q with light u at fixed points, cubic top and D = 0 | numerical |
| R9186 | In class 213 the H_u of the plane without a line stays massless through order 7 but gives no charm mass at those orders | numerical |
| R9187 | One-loop obstruction: with k_Y >= 5/3 and only u, d, L, e pairs the three forces do not meet at the string scale | symbolic |
| R9188 | V_cb in class 213 is a free ratio of two singlet values, not a structural prediction | symbolic |
| R9189 | Fractional-charge classes 216 and 221 allow the three forces but delay charm to order 5 | numerical |

R9190 a R9199 quedan libres.

## 8. Siguiente paso

Una sola pregunta, en papel: **¿puede el mismo Higgs que sale ligero solo dar masa al charm?** En el giro de orden 3 hace falta un oscilador en el plano sin línea, o una tercera línea. Con tres líneas ya no hay plano libre, y se puede escribir la regla antes de buscar nada. Si sale que no, la hipótesis se cierra para el giro simétrico de orden 3.

## 9. Cómo repetirlo

Desde `agents/opus-5.5-high`, con `PYTHONPATH=../../src:scripts`:

```
python -m pytest -q -o addopts= scripts/origin16_test.py      # 6 pruebas, 3 s
```

Orden de cálculo: `origin16_census.py`, `origin16_classes.py`, `origin16_whole.py` o `origin16_hyper.py`, `origin16_masses.py`, `origin16_forces.py`, `origin16_table.py`. Los datos finales están en `data/origin16.json`: las 374 clases y los 27 modelos con su hipercarga.

Ejecutado hoy: esas 6 pruebas y `ruff check` de la carpeta, todo en verde. No ejecuté la batería completa ni Lean.

**Para el mapa:** «Z₃ con tres Q de los planos y u de puntos fijos (clase 213)»: abierta con reservas; espectro y D = 0 bien, charm ajustado a mano, fuerzas no. «Clases 216 y 221»: abiertas con reservas; fuerzas bien, cargas fraccionarias, charm a orden 5. «k_Y = 5/3»: cerrada para esta hipótesis; las u son siempre las de los planos.
