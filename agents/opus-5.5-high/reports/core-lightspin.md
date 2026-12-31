**Decisión en 4D que cambia: el paso 1 por choques no se cierra con la luz. Un segundo campo de giro 1 puede llevarla con coste 1/4. Lo que quita 6 + 6 es el color; queda 18 + 6, que ya mira core-onecharge.**

- **Eslabón de la ley:** la raíz del paso 1, los sitios 24 y 12.
- **Impuesto:** cuerda cerrada y débil, unión en un punto que no sabe las longitudes, contenido = 24 × coste.
- **Deducido, con hipótesis:** la gravedad lee el giro de un lado como 2 × coste × (parte de la carga del gravitón). Es un *valor*, no solo un número entero.
- **Seguir o cerrar:** la vía de la luz se cierra como argumento general. La premisa 3 de core-law se queda.

# core-lightspin: ¿basta la luz para fijar 24 y 12?

> **Nota del 31 de diciembre de 2026, integración 93.** Registrado como R15020 a R15027. Programa repetido, misma salida. R14943, R14944, R14945 y R14947 llevan la corrección en el título; R14949 queda sustituida por R15027.

## Una página para el propietario

**La pregunta.** core-joining decía: al unirse dos cuerdas, la luz deja una longitud elevada a −2 × coste. La relatividad pide un número entero, y entonces el coste es 1/2. *¿Es así?*

**Paso 1. El factor está bien; la condición es más fuerte.** La relatividad no pide «un entero». Pide *el giro exacto* de la partícula:

> giro que ve la gravedad = 2 × coste

La luz gira 1. Si la unión es sencilla, 2 × coste = 1 y el coste es 1/2. Con 1/4 saldría media vuelta. Hasta aquí, core-joining acierta.

**Paso 2. Pero eso supone que la luz y el gravitón giran con el mismo campo.** Probé lo contrario: un segundo campo, independiente.

| Costes | ¿Puede la luz girar en un campo aparte? |
|---|---|
| suman 1, como 1/2 + 1/2 | **no**, si es del todo aparte: la gravedad no vería su giro |
| 3/4 + 1/4 | **sí, en el lado de 3/4**, si comparte 2/3 de la carga del gravitón |
| 1/4 + 1/4 | **sí:** la unión tiene sitio para una pieza más que lo ve |

**Paso 3. El caso de prueba.** core-loop12 construyó una cuerda 6 + 6 en 4 dimensiones. He buscado su regla de unión. *Existe una que tira bien de sus 16 parejas sin masa.* No prueba que la cuerda funcione: solo que tres cuerdas no la tumban.

**Paso 4. Un error encontrado.** core-joining olvidó una constante al multiplicar dos campos en el mismo punto. Al ponerla, hay uniones con coste 1/4 que tiran igual de partículas sin giro *y* del gravitón. Él decía que no había ninguna.

**Qué queda en pie.**

1. Con un lado de 24, el otro es de 24 o de 12.
2. Con dos lados pequeños: 12 + 12, 18 + 6 y 6 + 6.
3. *El 6 + 6 lo quita el color,* que no cabe (core-loop12). No lo quita la luz.
4. *El 18 + 6 sigue vivo.*

**Qué premisa lo cerraría.** «El giro 2 de la gravedad es 1 en cada lado, y en la unión no hay nada más que su pareja.» Entonces 2 × coste = 1 sin usar la luz. *Es más débil que «la misma superficie para todos», pero sigue siendo una premisa.*

**Lo que no digo.** Nada de esto explica el 4 ni el 1/6.

**Confianza:** *a mano con hipótesis; las identidades, comprobadas con fracciones exactas. Mismo modelo que core-joining: no es revisión externa.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15020 a R15029, solo propuestas. Lee, sin fusionar, core-joining (3d1f7bef), core-law (7634aa0c) y core-loop12 (49b085df). Mi deducción se escribió y se guardó antes de leer la prueba de core-joining: commit 25fbbf0f. Programa: [core_lightspin.py](../scripts/core_lightspin.py), un segundo, exacto; salida: [core_lightspin.txt](../data/core_lightspin.txt).

**Notación.** a = coste, A = a_izq + a_der. β_r = longitudes; x, 1 − x y 1; y = x(1 − x). U = exp(iκH) es la parte del gravitón en un lado. η = carga H de un estado en unidades de la de U. h_izq, h_der = lo que cada lado aporta al giro que lee la gravedad. V1, V2 = primer y segundo coeficiente del mapa en el punto de unión, como en core-joining.

## 1. El factor (R15020, R15021)

1. Con ρ = Σ α_r ln(z − z_r) y S = Σ α_r z_r: |ρ″(z₀)| = S⁴/(Πα V²) y |z_r − z₀| = |α_r z_rs z_rt/S|. Comprobado en cinco puntos al azar.
2. Un lado con unión ∂X·Ū da P (Πα)^(−1/2) Π α_r^(−2aη_r). S se cancela.
3. La fuente abierta (ecuación del vértice cúbico, arXiv:1609.04655) da P^(Σλ) Π β_r^(−λ_r). No es «una potencia entera». Es λ_r.
4. Luego **λ = 2 a_izq η_izq + 2 a_der η_der** para cada partícula sin masa.

**¿Entero o valor?**

| Unión | Condición |
|---|---|
| sin niveles extra, A = 1 | el **valor**: 2aη suma λ |
| dos niveles extra, A = 1/2 | esos niveles añaden funciones racionales, que cambian el exponente en −1, 0 o +1. Solo queda «λ − 2aη entero» |

*«Entero» es la condición necesaria general, y la única que da core-joining; el valor es más fuerte cuando no hay niveles.* Prueba con la luz en el campo del gravitón y en un solo lado: a = 1/2 da 1; 1/3 da 2/3; 1/4 da 1/2; 1/6 da 1/3. Con a = 1 el giro lo da la vibración ∂X, sin nada en la unión, y el exponente es 1.

**U pura deja de ser hipótesis, si cada lado tiene una corriente de giro.** Para el gravitón, κ²_izq + κ²_der ≤ 2A. Con A = 1 hace falta 2; con A = 1/2 hace falta 2 − 1 = 1. En los dos casos se llega al tope, y el resto de U pesa 0.

**Hay que mirar cómo cae la luz, no cómo se emite.** Al emitir un fotón, el otro lado puede traer su pareja sin giro, de coste a_der. Da −2a_izq − 2a_der, y el momento interior suma 1: total −1 para *todo* A = 1. Es el fotón de Kaluza y Klein. *La emisión no elige el coste; la caída sí.*

**Qué costes admite el gravitón.** En el límite blando debe quedar ∂X en cada lado, sin mezcla de dos ∂X en el mismo: si quedaran, giraría cuerdas pesadas. Esto incluye las mezclas que core-joining dejó abiertas, porque lo que queda se suma en un solo operador (*argumento físico*). Con m niveles extra, A = 1 − m/4. Con m impar el tirón se anula en mitades iguales. Quedan **A = 1 y A = 1/2**.

## 2. El segundo campo (R15022 a R15025)

### 2.1 Costes que suman 1

- *Independiente del todo:* carga H cero, luego λ = 0. La gravedad lo vería sin giro. **Fuera, con cualquier coste.**
- *Con parte de la carga H, en un solo lado:* 2aη = 1, y su peso η²a no pasa de a. Luego η ≤ 1 y **a ≥ 1/2** en ese lado.
- En 12 + 12, η = 1: es el campo del gravitón. En 18 + 6 cabe en el lado de 18: η = 2/3, peso 1/3 de los 3/4 disponibles. **R14945 no cubre este caso.**

*Regla de intercambio, sin lazo (R15026):* cambiar el orden de dos uniones pide que (a + 3b)_izq − (a + 3b)_der sea par. Da 0, −4 y 0 en las tres cuerdas conocidas. Con b = 1 + a en los dos lados deja solo 1/2 + 1/2 y 3/4 + 1/4. Coincide con core-loop12 por otro camino.

### 2.2 Costes 1/4 + 1/4: el error y lo que cambia

**La constante olvidada.** J₋₁² en el punto de unión trae V2 × (nivel de J). *Control:* T = J²/2 sobre exp(ipH) debe dar (4h + 1/2)V2 + 3hV1²; sin la constante, no sale. El programa de core-joining eleva J₋₁ al cuadrado sin ella. Consecuencias:

| Afirmación de core-joining | Con la constante |
|---|---|
| V = 2J₋₂/q − J₋₁²/q² tira igual de toda partícula sin giro | falso: da 1 − 2V2. Sirve otro, (15/7) J₋₂/q con −(2/7) de ∂³X |
| con niveles en un solo lado no hay unión para escalares y gravitón (g = 0) | sigue siendo cierto; la pieza interior que falta es 2, no 1 |
| «ningún operador de dos niveles» | **falso** si los niveles se reparten: hay solución con el término J_izq J_der |

La identidad de Astra, −4V2 − 3V1² = 1, y sus dos operadores con L₋₁² no usan J₋₁² y no cambian.

**Lo que aún se pide.** Si existe el compañero sin giro del gravitón, (+, −), hace falta una constante extra de 3/2 en V2.

**Con luz en un segundo campo K,** corriente de giro propia, a la izquierda, a la derecha o en ambos lados: hay solución. K₋₁² entra con −1/2 por lado. Eso resta su nivel, y el resto del interior debe poner 3/2 + (k_izq + k_der)/2.

**¿Puede ponerlo?** Pensé que no: una pieza interior se notaría en cuerdas con distinto peso interior. *No es así.* ∂X⁺∂X⁻∂X⁺ más la energía de los dos círculos libres da 3V2 constante, también con momento en los círculos: el término m²/y se cancela con PP̄ = −m². Es invisible para todas las partículas sin giro que sé probar.

### 2.3 El 6 + 6 de core-loop12

Sus partes sin masa, por lado: H = ±1 o K = ±1/2, en 4 × 4 = 16 parejas. *Su luz gira 1/2 + 1/2 en K, con carga H cero.*

- Las 16 condiciones, más una partícula sin giro ni carga, tienen solución exacta. Falta una constante 2, que da la pieza invisible de 2.2.
- **Es el contraejemplo a «la luz quita el coste 1/4»,** al nivel de tres cuerdas.
- *No probado:* que una regla así cierre con cuatro cuerdas, ni con cuerdas pesadas que giran.
- Lo quita R15007: el color pide 25/3 de contenido en un lado.

## 3. Reparto (petición 3, retirada por el coordinador)

Dos notas para core-onecharge, ya calculadas:

1. **No basta mirar (1/2, 1/2).** En 18 + 6, con h en giro leído por la gravedad, pasan las fuerzas con (h_izq, h_der) = (1/2, 1/2), (3/4, 1/4), **(1, 0)**, (5/4, −1/4) y (3/2, −1/2). La condición es 2(h_izq − h_der) entero. (0, 1) no cabe: el lado de 6 llega a 1/2. *Una fuerza que gira solo en el lado de 18 no queda excluida por los choques de tres.*
2. Si *toda* partícula repartiera en la proporción del gravitón, 3 a 1, el quark de giro 1/2 cae: absorber gravitones lo llevaría a un estado que no cuadra entre lados. La tabla de core-loop12 deja pasar (1/4, 1/4) en unidades de U porque solo mira una potencia.

## 4. El paso 1 en su forma nueva (R15027)

1. *Se ve:* la gravedad gira 2, tira igual de todo, y los choques no dependen de la velocidad.
2. *Se supone:* cuerda cerrada; energía suma de trozos iguales, luego contenido = 24 × coste; unión en un punto que no sabe las longitudes.
3. *Sale:* los pesos de la unión suman 6 − 3 × (los dos costes).
4. Un lado que da el giro con sus posiciones cuesta 1: contenido 24. Junto a él, el otro cuesta 1 o 1/2: **24 o 12**.
5. Si ningún lado cuesta 1, hay que *añadir*: «giro 2 = 1 + 1, y en la unión solo está la pareja del gravitón». Entonces 2 × coste = 1: **12 + 12**.
6. Sin esa frase quedan 18 + 6 y 6 + 6. El color quita el segundo.

**Comparación con la premisa 3 de core-law** («la misma superficie para todos, y cada trozo puede girar»; giro propio local en cada lado, también en 0i).

| Premisa de los choques | Frente a la premisa 3 |
|---|---|
| la energía se suma en trozos iguales de p⁺ | más débil: no pide simetría local |
| unión en un punto que no sabe las longitudes | **otra cosa,** no contenida en la 3 |
| relatividad de los choques, tirón universal | un *hecho* medido en 4D, extrapolado |
| giro 2 = 1 + 1, unión sin niveles extra | más débil que «giro local en cada lado»: solo habla del gravitón |
| energías separadas, un vacío, normas positivas | iguales |

- *Más débil en conjunto,* pero son cuatro frases en vez de una, y una es técnica.
- **D = 8 pierde.** Su prueba usa representantes locales, G y el giro propio de cada lado. Nada de aquí los da. Cambiar la premisa 3 obligaría a rehacer esa parte. **Recomiendo no cambiar core-law.**

## 5. Impuesto, observado, deducido, contraejemplo

- **Impuesto:** lo de la sección 4, línea 2; corriente de giro en cada lado; orden más bajo.
- **Observado:** luz de giro 1 que cae con su giro; gravitón de giro 2.
- **Deducido:** λ = 2aη; A = 1 o 1/2; un segundo campo independiente no sirve si A = 1.
- **Contraejemplo a R14945 como argumento general:** la unión de tres cuerdas del 6 + 6.

## 6. Fuentes abiertas

| Fuente | Qué uso |
|---|---|
| [arXiv:1609.04655](https://arxiv.org/abs/1609.04655), sección del vértice cúbico | P^(Σλ)/Π β_r^(λ_r), atribuido allí a Metsaev y a Bengtsson y otros |
| [arXiv:0909.4675](https://arxiv.org/abs/0909.4675), introducción y fórmula del peso | exponente (d − 2)/24 del factor de vacío |
| [arXiv:1406.6987](https://arxiv.org/abs/1406.6987), introducción | tirón blando universal, atribuido a Weinberg |

## 7. Límites

1. Tres cuerdas, orden más bajo. Una solución aquí no es una cuerda que funcione.
2. En 2.2 he probado partículas sin masa, y partículas sin giro con momento en los círculos. Cuerdas pesadas con giro, no.
3. El descarte de dos ∂X en un lado usa el tirón blando sobre cuerdas pesadas: argumento físico.
4. Que cada lado tenga corriente de giro lo sugiere el segundo orden blando; no lo demuestro.
5. La regla de intercambio supone que dos uniones se juntan en el vacío en los dos lados.
6. No he revisado la quita del color (R15007).
7. Ejecutado: `core_lightspin.py` y `ruff` sobre él. Ni pytest ni Lean.

## 8. Registro propuesto

- **R15020** (symbolic, with hypotheses): In a joining dX.Ubar gravity reads the helicity of a massless string as 2 a_L eta_L + 2 a_R eta_R; Lorentz covariance fixes this value, not only that it is whole
- **R15021** (heuristic): Universal soft pull leaves a_L + a_R = 1 (no extra level) or 1/2 (two extra levels); both saturate the graviton's helicity, so its partner is a pure phase
- **R15022** (symbolic, with hypotheses): With a_L + a_R = 1 a spin 1 field neutral under the graviton's phase falls as a spinless particle; light on one side needs cost at least 1/2 there, and in 3/4 + 1/4 it can use 2/3 of the charge on the large side
- **R15023** (symbolic): J_-1 squared at the joining point brings its level times V2; without it the stress tensor test fails, and R14943 (second half) and the general form of R14944 fall as written
- **R15024** (symbolic, three strings only): At cost 1/4 + 1/4 there are level-two joinings that pull equally on spinless strings, on the graviton, on its spinless partner and on light carried by a second spin 1 field
- **R15025** (symbolic, three strings only): The 6 + 6 loop of R15005 admits such a joining for its 16 massless pairs; its light spins only in the second field, so light does not remove cost 1/4
- **R15026** (heuristic): Exchange of two joinings asks (a + 3b)_L - (a + 3b)_R even; with b = 1 + a on both sides only 12 + 12 and 18 + 6 remain
- **R15027** (heuristic): VERDICT: light does not close step 1; with one side of 24 the other is 24 or 12, and with two smaller sides 12 + 12, 18 + 6 and 6 + 6 pass three-string joining, the last removed by colour only

R15028 y R15029, libres. Dependencias: R15021 a R15025 de R15020; R15025 de R15005; R15027 de R14940, R14941, R15007 y R15021 a R15026.

**Correcciones a R14940-49**

- **R14943:** la primera mitad (identidad de Astra) aguanta. La segunda falla como está escrita: ese operador no tira igual. Otro sí, con ∂³X (2.2); la conclusión, que los escalares solos no quitan 1/4, sigue.
- **R14944:** vale solo con niveles en un lado, y la pieza interior tiene coeficiente 2. «No level-two operator» es falso en general.
- **R14942:** su cuenta con ∂³X usa J₋₁² sin la constante; hay que rehacerla. El argumento blando de la sección 1 llega a lo mismo sin ella.
- **R14945:** vale para luz en el campo del gravitón. Añadir: se trata de la caída, no de la emisión; con lados distintos, un campo con parte de la carga escapa.
- **R14947:** el reparto no tiene por qué ser igual; en 18 + 6 también pasa (1, 0).
- **R14949:** de «closed with hypotheses once the photon is used» a «open»: la hipótesis «mismo campo» trabaja y tiene contraejemplo a tres cuerdas.
- **R14940, R14941, R14946, R14948:** sin cambio aquí.

## 9. Siguiente paso

*Que core-onecharge pruebe también fuerzas con todo el giro en el lado de 18, (1, 0), no solo (1/2, 1/2).* Si el color no cabe tampoco ahí, 18 + 6 cae, y el paso 1 por choques queda sostenido por el color en vez de por la luz.

**Mapa:** ninguna cuerda cambia de estado.
