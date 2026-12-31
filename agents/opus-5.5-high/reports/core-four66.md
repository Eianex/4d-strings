**Decisión en 4D que cambia: el 6 + 6, la escapatoria más cercana al 24 y al 12, cae sin usar «las cuerdas se unen en un punto». Esa frase (P3) sigue impuesta, pero 6 + 6 ya no cuenta como cuerda que solo ella eche.**

- **Eslabón de la ley:** la premisa P3 del paso 1 (condición 9 de core-lasttwo, 12 de core-law4).
- **Impuesto:** choques relativistas a orden árbol, probabilidades positivas, la gravedad tira de todo según su energía, y el espectro del 6 + 6. *P3 no se usa.*
- **Deducido:** en la cuerda más ligera que da vueltas por un círculo falta una partícula de giro 1. *Ningún número libre lo arregla.*
- **Seguir o cerrar:** cerrado. El choque de cuatro gravitones, solo, *no* lo tumba.

# core-four66: ¿aguantan los choques del 6 + 6?

> **Nota del 31 de diciembre de 2026, integración 95.** Registrado como R15360 a R15366. Programa repetido, misma salida. *R15363 entra como heurístico:* descansa en R15362, la extensión a cuerdas pesadas, que es a mano. **Correcciones de su segundo lector, [core-review21](core-review21.md), que lo da por bueno con hipótesis:**
>
> 1. *3.1, punto 2:* la fórmula vale solo si la cuerda pesada no gira. En general es a/(s − M²) − b/(u − M²), con a + b = 1. No cambia nada.
> 2. *3.1, punto 3, y 3.2:* donde dice «probabilidad», léase «fuerza con que la partícula blanda actúa».
> 3. *3.1, punto 4, y límite 1:* el caso pesado **está publicado** (arXiv:2608.04080, R15440), y no hace falta R15241.
> 4. **R15364 decía demasiado:** vale para tamaños genéricos de los círculos (R15443). Con el giro propio de R15005, la prueba vale para cualquier tamaño.
> 5. *Sección 5:* el texto para la condición 12 se cambia por el de core-review21, 4. **18 + 6 no cae por este camino (R15444).**
>
> La unión en un punto sigue impuesta.

## Una página para el propietario

**La pregunta.** Había una cuerda sobre el papel con sitio 6 en cada lado. Sus vibraciones cuadraban, pero nadie había mirado sus choques. ¿Es una teoría honesta fuera de la ley?

**Respuesta.** *No. Se contradice a sí misma.*

**Paso 1. Cuatro gravitones.** Este choque sale bien. Sirve el mismo choque de la cuerda de 12 + 12: probabilidades positivas, y el 6 + 6 tiene todas las vibraciones que hacen falta en los 8 primeros niveles.

**Paso 2. Hay otra partícula sin masa.** El 6 + 6 trae dos de giro **3/2**. Una así no es libre de hacer lo que quiera. Como la gravedad tira de ella, *tiene que emparejar cada partícula con otra que gire media unidad más o menos, y de la misma masa.*

**Paso 3. Busco las parejas.** Tomo la cuerda más ligera con masa: la que da vueltas por uno de los círculos pequeños. Son 16 estados:

| Giro | Hay | Hace falta |
|---:|---:|---:|
| 2 | 1 | 1 |
| 3/2 | 2 | 2 |
| 1 | **0** | **1** |
| 0 | 3 | 0 |

**Paso 4. El choque.** La partícula de giro 3/2 choca con la cuerda pesada de giro 3/2. La relatividad reparte el resultado sin dejar elegir:

> 1/4 a giro 2, más 3/4 a giro 1

*Pero no hay ninguna de giro 1.* Tres cuartos de la probabilidad no tienen adónde ir.

**¿Falla también una cuerda buena?** No. Las de 24 + 12 y 12 + 12 pasan la misma prueba en todos los niveles que he mirado. En la de 24 + 24 no hay giro 3/2: no se aplica.

**Qué cambia en la ley.** La frase «las cuerdas se unen en un punto» *sigue puesta a mano*. Lo que cambia: el ejemplo que decíamos que solo ella echaba, cae solo. **No demuestra que la frase sobre.** De los ejemplos sobre el papel queda 18 + 6, que cayó *usándola*.

**Confianza.** *Las cuentas, por código exacto. Que el giro 3/2 obliga a emparejar es conocido para partículas sin masa; lo llevo a mano a las pesadas. Un autor, sin revisar.* No explica el 4 ni el 1/6.

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15360 a R15366, propuestas. Programa: [core_four66.py](../scripts/core_four66.py), un segundo, exacto; salida: [core_four66.txt](../data/core_four66.txt). Leídos sin fusionar: core-review18, core-lasttwo, core-law4 y core-attack2.

**Notación.** Un lado del 6 + 6 (core-loop12, sección 2): X¹, X², p₁, p₂ y dos círculos libres; giro propio √2 p₁ + p₂/√2. N = nivel de cada lado. M² = 4(N + p²/2)/α′, con p el momento en los círculos libres. s, t, u en unidades en que los polos son enteros, s + t + u = 0. λ = partícula sin masa de giro 3/2.

## 1. Datos exactos (R15360)

| Nivel, p = 0 | Estados | Giros (cuántos) |
|---|---:|---|
| 0, sin masa | 16 | 2; 3/2 (2); 1; 1/2 (2); 0 (4 helicidades) |
| 1 | 1024 | 0 (19), 1/2 (24), 1 (35), 3/2 (40), 2 (32), 5/2 (28), 3 (22), 7/2 (12), 4 (7), 9/2 (4), 5 (1) |
| 2 | 25600 | hasta 7; en la salida |

*Detalle:* el giro más alto es 2N + 3 desde N = 1, uno más que en la supercuerda. Que esté en el espectro no obliga a que dos gravitones lo produzcan.

Con p ≠ 0 el nivel 0 tiene masa: 16 estados, **giro 2 (1), 3/2 (2), 0 (3)**.

## 2. Cuatro gravitones: pasa (R15361)

**Forma general.** M(−−++) = ⟨12⟩⁴[34]⁴ f(s; t, u), simétrica en t y u. Sin ⟨⟩ ni [], f tiene polos solo en las masas del espectro. *Cota a alta energía que impongo:* con t < 0 fijo, crece menos que s².

El espectro no fija f. **Basta exhibir una que pase:**

    f = Γ(−s) Γ(−t) Γ(−u) / [Γ(1+s) Γ(1+t) Γ(1+u)],   M(++++) = M(−+++) = 0

En s = N deja [(t+1)…(t+N−1)]²/(N!)². Normas por giro:

| Nivel | Dos gravitones de igual mano, (+2)(+2) | De mano opuesta, (+2)(−2) |
|---|---|---|
| 1 | giro 0: 1 | giro 4: 1 |
| 2 | 0: 4/3; 2: 8/3 | 4: 148/55; 5: 16/15; 6: 8/33 |

El 6 + 6 tiene en el nivel 1 siete de giro 4 y diecinueve de giro 0. *Pido hasta tres estados por giro,* para que (++), (−−) y (+−) no se mezclen. Hay de sobra del nivel 1 al 8, con normas positivas. No he probado todos los niveles.

**Consecuencia.** Con gravitones solos, el 6 + 6 no cae, y no hace falta contar los números libres de f. *Esto no contradice R15185:* allí se pedía un empujón repartido punto a punto, que es P3.

## 3. El choque que lo tumba (R15362 a R15364)

### 3.1 Qué obliga a hacer una λ

1. La gravedad tira de λ y de cualquier cuerda pesada H (condición 7 de core-lasttwo). El choque λ H → λ H tiene, pues, un polo en t = 0 con fuerza universal.
2. Con λ de helicidades opuestas, la amplitud lleva ⟨1|P|2]³. Aquí P es el momento de H. En t = 0 el tamaño de ese factor es (s − M²)³. El tirón universal es κ²(s − M²)²/t. Luego, en t = 0, la amplitud es

       κ² ⟨1|P|2]³ / [t (s − M²)]

3. *El residuo de un polo contiene otro.* En s = M² la probabilidad no es cero: **λ + H produce una cuerda de la misma masa M**, con media unidad de giro de diferencia.
4. Con λ blanda y H de cualquier giro, sea Q lo que λ hace en el nivel de masa M. Los polos en s y en u, juntos, tienen que dar el de t:

       {Q_a, Q_b†} = 2M δ_ab   en reposo,   {Q_a, Q_b} = 0

   *La segunda:* la parte antisimétrica es cero con una sola λ. La simétrica sería un tensor antisimétrico conservado, cero por R15241.

Para partículas sin masa es un resultado conocido (Grisaru y Pendleton; McGady y Rodina). **La extensión a H pesada la hago a mano.** *Uso una sola de las dos λ:* así no hay carga central, y no existe la salida de «cuerdas con carga igual a su masa».

### 3.2 La contradicción más pequeña

H = la cuerda (0, 0) con el momento más corto en los círculos.

1. *Nada más tiene su masa, sea cual sea el tamaño de los círculos.* Los momentos forman una red unimodular de dimensión 4. Minkowski da un vector con p_izq² + p_der² ≤ √32/π = 1,80. La diferencia p_izq² − p_der² es par, luego es 0, y p²/2 ≤ 0,45 < 1. Solo cabe N = 0 en los dos lados. Si hay d momentos iguales, hay d copias de los mismos 16 estados.
2. Parto de |2, 2⟩. No hay giro 5/2, luego Q₁ y Q₂† lo matan. A = Q₁†|2, 2⟩ tiene norma 2M, giro 3/2 y está en el espectro.
3. Choco λ con A. Q₂†A = −Q₁†Q₂†|2, 2⟩ = 0. *Toda la fuerza, 2M, va a v = Q₂A,* un bosón con proyección 1.
4. Parte de giro 2: J₊v da |2, 2⟩ con peso 1, y J₋|2, 2⟩ tiene norma 2² = 4. Sale **1/4**. El resto, **3/4, es giro 1**.
5. No hay giro 1 con esa masa. **Contradicción.** ∎

*Por recuento sale lo mismo:* los 16 estados pedirían multipletes construidos sobre giros 3/2 (1), 0 (2) y 1/2 (**−1**). Un número negativo no existe.

**No depende de ningún número libre:** ni del acoplo, ni de los círculos, ni de cómo se unen tres cuerdas.

### 3.3 Más fallos, y una salida cerrada

| Nivel | Una λ | Las dos λ, sin carga central |
|---|---|---|
| (0, 0) con momento | **falla** | falla |
| (1, 0) con momento | **falla** | falla |
| (1, 1) sin momento | pasa | **falla:** −1 sobre giro 2, −4 sobre giro 1/2 |
| (2, 2) y (3, 3) sin momento | pasa | pasa |

*El fallo de (1, 1) tendría salida* si algunas cuerdas llevaran carga igual a su masa. Por eso no lo uso.

**¿Y con otro giro propio?** (R15364)

- El segundo círculo podría dar b/√2 en vez de 1/√2. Con b = 0 hay fermiones sin masa de helicidad 1; con b = 2, de helicidad 2; con b = 3, giro 3 sin masa. Solo queda b = 1.
- El momento en los círculos podría añadir helicidad +δ y −δ. Las cuatro de helicidad 0 pasan a ±δ, y quedan más con |m| = δ que con |m| = δ − 1: 5 contra 2 si δ = 1. *No es un grupo de giro.*

## 4. Controles (R15365)

El factor de un lado de 24, 1 − tu/(1 + s), lo saco de la integral de la cuerda abierta con momentos racionales, en tres puntos exactos.

| Pareja, D = 4 | Cuatro gravitones, nivel 1: igual mano; opuesta | Niveles 1 a 4 | Prueba de λ |
|---|---|---|---|
| 24 + 24 | 0: 101/120, 2: 13/84, 4: 1/280; 4: 4 | pasa | no hay λ |
| 24 + 12 | 0: 11/12, 2: 1/12; 4: 2 | pasa | pasa, todos los pares hasta 3 |
| 12 + 12 | 0: 1; 4: 1 | pasa | pasa, todos los pares hasta 3 |
| **6 + 6** | 0: 1; 4: 1 | pasa (hasta 8) | **falla en (0, 0) y (1, 0)** |

En 24 + 24 el polo de s = −1 es el taquión conocido; (++++) y (−+++) no son cero ahí y no los he mirado.

## 5. Qué le hace a P3 (R15366)

**Veredicto: 6 + 6 cae sin P3.** Los tres veredictos posibles y su efecto:

| Si 6 + 6… | P3 en la ley |
|---|---|
| **cae sin P3** (*lo que sale*) | sigue *impuesta:* la prueba de 24 y 12 se apoya en ella. Pierde su ejemplo más cercano, y no se conoce ninguna teoría *completa* en D = 4 que solo ella eche |
| sobreviviera | P3 haría trabajo real y 6 + 6 sería un contraejemplo a la ley sin ella |
| quedara sin decidir | como antes de este informe |

**Lo que no se puede escribir:** «P3 sobra». *Aquí cae un espectro, no todos los que tengan sitio 6 + 6.* Uno sin giro 3/2 no lo toca este argumento; no conozco ninguno sin taquión ni lo he buscado. **Y queda 18 + 6:** core-onecharge lo quita usando la unión en un punto. Si cae sin ella, no lo he mirado, por encargo.

**Texto para core-law4, condición 12.** Donde dice «6 + 6 lo cumple y no se une así»:

> 6 + 6 lo cumple a tres cuerdas y no se une así. *Sus choques de cuatro lo echan sin esta condición* (R15363): no es una teoría honesta fuera de la ley. La condición sigue impuesta porque la prueba del 24 y el 12 la usa.

**Correcciones propuestas**

- **core-lasttwo, sección 4:** «sin la 9 pasa 6 + 6» → «sin la 9, la prueba no excluye 6 + 6; lo excluye su propio giro 3/2».
- **R15243:** sigue como contraejemplo *a tres cuerdas*. Añadir «cae a cuatro, R15363».
- **R15286 y la tabla de core-attack2:** quitar 6 + 6 de lo más cercano sin P3. Queda el espectro 18 + 6.
- **R15185:** «sin P3, 6 + 6 sigue vivo» → «vive a tres cuerdas».
- **R15005:** el espectro es correcto. Añadir «sin supersimetría en los niveles con masa, y por eso sin choques consistentes».

## 6. Impuesto, observado, deducido

- **Impuesto:** orden árbol, espacio plano, normas positivas, finitas cuerdas por masa, el espectro R15005.
- **Observado en 4D y extrapolado:** relatividad de los choques; la gravedad tira de todo igual.
- **Deducido:** λ empareja cada nivel; falta el giro 1; 6 + 6 cae.
- **No sale:** D = 4, 1/6, los primos 2 y 3.

## 7. Fuentes abiertas

| Fuente | Leído | Uso |
|---|---|---|
| McGady y Rodina, [1311.2938](https://arxiv.org/abs/1311.2938) | resumen, introducción y principio de la sección 6 | en 4D, sin masa: giro 3/2 obliga a gravedad y supersimetría, por los polos de cuatro partículas |
| Benincasa y Cachazo, [0705.4305](https://arxiv.org/abs/0705.4305) | resumen | unicidad de giro 2 con giro 3/2 |
| [1602.01674](https://arxiv.org/abs/1602.01674) | la página de la ecuación 8 a la 12 | el polo (1 − s₁₂) de la cuerda bosónica abierta |
| Grisaru y Pendleton, [ficha](https://inspirehep.net/literature/118771) | *solo el título y la ficha* | el resultado original |

La forma de f para 12 + 12 y las cotas de Minkowski son de libro; las uso de memoria. No he encontrado escrito el caso de H pesada, ni sé si la contradicción es conocida. No reclamo novedad.

## 8. Límites

1. Un autor. **Lo que hay que atacar: 3.1, puntos 2 y 4,** la extensión a cuerdas pesadas con giro. El programa comprueba recuentos y residuos, no 3.1.
2. Dos círculos libres. Otro interior de contenido 2 + 2 que vaya aparte daría lo mismo si tiene un estado neutro con peso menor que 1 por lado; no lo demuestro.
3. En la sección 2, cuatro gravitones, niveles 1 a 8. No digo que exista un conjunto entero de choques: la sección 3 dice que no.
4. No he hecho gravitón + W ni choques de cinco cuerdas: con la contradicción de 3.2 sobran.
5. Ejecutado: `core_four66.py` y `ruff` sobre él. Ni pytest ni Lean.

## 9. Registro propuesto

- **R15360** (symbolic): In the 6 + 6 spectrum of R15005 the lightest strings with momentum on a free circle are, for every size of the circles, copies of 16 states with spins 2, 3/2 twice and 0 three times, with no spin 1
- **R15361** (symbolic; exact to level 8): Four gravitons alone do not exclude 6 + 6: the tree collision of 12 + 12 has positive norms and uses only spins present in the 6 + 6 spectrum with enough copies, levels 1 to 8
- **R15362** (heuristic): Universal pull of gravity on a massless spin 3/2 particle and on a heavy string forces that particle to pair every mass level with half a unit of spin, {Q, Q+} = 2M; known for massless particles, extended by hand to heavy ones
- **R15363** (symbolic, given R15362 and R15241): 6 + 6 falls without a pointlike joining: the collision of its spin 3/2 particle with its lightest circling string asks 3/4 of the probability in spin 1, which is absent; no free number enters
- **R15364** (symbolic): No other assignment of own spin on the second circle, nor a helicity carried by circle momentum, repairs R15363
- **R15365** (symbolic; exact to the levels stated): Controls in D = 4: 24 + 24, 24 + 12 and 12 + 12 pass the four graviton test at levels 1 to 4, and the last two pass the spin 3/2 test at all pairs of levels up to 3
- **R15366** (heuristic): VERDICT: pointlike joining stays imposed, but 6 + 6 is no longer an example that it alone excludes; the 18 + 6 spectrum, removed so far with that premise, and other 6 + 6 spectra without spin 3/2 are not covered

Dependencias: R15360 y R15361 de R15005; R15362 de R15241; R15363 de R15360 y R15362; R15364 de R15363; R15366 de R15243 y R15363. Libres: R15367 a R15379.

## 10. Siguiente paso

Que el próximo lector del paso 1 ataque 3.1, punto 4: *¿puede el polo de la gravedad en λ + H cerrarse sin una cuerda de la misma masa?* Si aguanta, la misma cuenta de 3.2 se puede hacer en el espectro 18 + 6, en minutos. No la he hecho.

**Mapa:** ninguna cuerda cambia de estado. 6 + 6 no era candidata.
