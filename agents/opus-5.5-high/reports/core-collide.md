**Decisión en 4D que cambia: ninguna condición de la ley se va. Los topes 26 y 10 quedan leídos por otro camino, los choques, pero solo si ya se da la fórmula de cuerda.**

- **Eslabón de la ley:** el 26 y el 10, y las condiciones 1 (cerrada), 11 (suma de trozos) y 12 (unión en un punto).
- **Impuesto:** la fórmula del choque de cuatro gravitones, con su coste por lado. *Es la premisa grande.* Más probabilidades positivas.
- **Deducido:** con coste 1 en los dos lados, D ≤ 26. Con coste 1/2 en uno o en los dos, D ≤ 10, si se incluyen los compañeros del gravitón. Con gravitones solos sale 11 en lo que he mirado.
- **Seguir o cerrar:** se cierra como sustituto de las condiciones 1, 11 y 12. Queda como control de los topes.

# core-collide: ¿puede la ley hablar de choques en vez de superficie?

> **Nota del 31 de diciembre de 2026, integración 96.** Registrado como R15540 a R15545; en la ley, un control en 1.1 y una línea en la 9. Programa repetido, misma salida.

## Una página para el propietario

**La pregunta.** La ley habla de la superficie de la cuerda, que nadie ha visto. Lo que se ve son choques. ¿Se puede escribir la ley solo con choques?

**Paso 1. Hay trabajo publicado que casi lo hace.** Parte de choques relativistas y probabilidades positivas, y añade dos frases:

- a mucha energía el choque se apaga más deprisa que cualquier potencia;
- la fórmula se anula solo donde está obligada, y en ningún sitio más.

Con eso sale *una sola* fórmula, la de la cuerda cerrada. **Pero vale para partículas sin giro.** El gravitón gira 2, y su factor de giro se pone aparte, a mano.

**Paso 2. Qué tope de D sale de cada fórmula.** Cuando dos gravitones chocan pueden formar una cuerda pesada. La fórmula dice con qué fuerza. *Una fuerza al cuadrado no puede ser negativa.* He mirado la primera cuerda pesada, con un giro y un lado cada vez:

> coste 1: fuerza² = (26 − D) × (algo positivo)
> coste 1/2: fuerza² = (10 − D) × (algo positivo)

*El 26 y el 10 aparecen solos.* Con la fórmula entera, los dos lados a la vez:

| Lados | Gravitones solos | Con sus compañeros |
|---|---:|---:|
| 1 y 1 | 26 | **26** |
| 1/2 y 1/2 | 11 | **10** |
| 1 y 1/2, *como las nuestras* | 11 | **10** |

**Paso 3. Qué significa el número que sobra.** 26 − D es 24 − (D − 2): *el sitio que queda libre* al quitar las posiciones. En nuestro mundo, con D = 4, sobran 22 en un lado, y 12 − 3 = 9 en el otro. El choque lleva escrito cuánto sitio hay dentro.

**¿Cambia la ley? No.** El 26 y el 10 no salen de las frases del paso 1. Salen del coste de cada lado, *y ese es el dato que habría que explicar.* Para cambiar tres condiciones habría que poner cuatro, y se perderían los pasos del color y del 4.

**Para qué sirve.** Es un control independiente: por la superficie y por los choques salen los mismos topes.

**Lo que no dice.** Son topes: no excluye 8, ni 6, ni 5. No explica el 4.

**Confianza:** *los topes, comprobados por código con fracciones exactas en los dos primeros niveles. Que por debajo todo vaya bien es un teorema conocido. Un autor, sin revisar.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15540 a R15546, solo propuestas. Programa: [core_collide.py](../scripts/core_collide.py), unos 40 segundos con los niveles 1 y 2; salida: [core_collide.txt](../data/core_collide.txt). *No reclamo novedad:* que la positividad conoce el 26 y el 10 está publicado.

**Leídos en la línea:** core-law4 (secciones 1 a 3), core-partner @ 2048403e (sección 1), core-lasttwo y core-measured @ 76ca07ab. Ninguno usa estos trabajos.

## 1. Las fuentes

*Leído:* [T] = texto entero o casi; [P] = los pasajes que cito; [R] = solo el resumen.

| Trabajo | Supone | Obtiene | D | ¿Gravitones? |
|---|---|---|---|---|
| Cheung, Remmen, Sciotti, Tarquini, «Strings from Almost Nothing», [2508.09246](https://arxiv.org/abs/2508.09246) [T] | orden más bajo; polos sueltos; número finito de giros por nivel; simetría entre canales; positividad; **ultrasuave**; **ceros mínimos** | masas en línea recta y la fórmula de Virasoro-Shapiro, *única*; también la abierta | no la fija | **no:** escalares idénticos sin masa. Dicen que un factor fijo de giro no estorba |
| Cheung, Hillman, Remmen, «Uniqueness Criteria for the Virasoro-Shapiro Amplitude», [2408.03362](https://arxiv.org/abs/2408.03362) [T] | se apaga a mucha energía; *truncado por niveles* de la fórmula y de su derivada; caída más rápida que toda potencia | la misma, única. Sin la última frase, una familia de dos parámetros | no la fija | visten la fórmula con R⁴, *a mano*. Es el factor de coste 1/2 + 1/2 |
| Arkani-Hamed, Eberhardt, Huang, Mizera, «On Unitarity of Tree-Level String Amplitudes», [2201.11575](https://arxiv.org/abs/2201.11575) [P] | **la fórmula de cuerda** | la abierta de coste 1 falla si D > 26 y la de cuatro gluones de coste 1/2 si D > 10. *Prueban* positividad en D ≤ 6 (coste 1/2) y D ≤ 10 (coste 1, taquiones); hasta 10 y 26, caso a caso o por el teorema de no fantasmas | sí | sí con 1/2 + 1/2. En la mixta usan *gluones*, y con 1 + 1, *taquiones* |
| Berman, Elvang, Geiser, Lin, [2412.13368](https://arxiv.org/abs/2412.13368) [P] | la fórmula desnuda de escalares | su tope es **23**, no 10 ni 26 | sí | no |
| Boels, Hansen, «String theory in target space», [1402.6356](https://arxiv.org/abs/1402.6356) [R] | desplazamientos BCFW, monodromía, KLT | choques de cuerda sin superficie; las condiciones de no fantasmas con los tres primeros polos de la abierta | sí | no visto |
| Arkani-Hamed, Cheung, Figueiredo, Remmen, [2312.07652](https://arxiv.org/abs/2312.07652) [R] | varias partículas a la vez | varias deformaciones de la cuerda caen | – | no visto |
| Caron-Huot, Komargodski, Sever, Zhiboedov, [1607.04253](https://arxiv.org/abs/1607.04253) [R] | acoplo débil, giros altos | solo la forma *asintótica*. 2508.09246 dice que una suposición suya sobre los ceros falla en general | – | no |

*Gross y Mende, sobre choques duros, no lo he abierto y no lo uso.*

**Dos huecos del trabajo principal para lo nuestro.**

1. **«Ceros mínimos» no es un principio físico.** Los autores dicen que es su condición menos conservadora, y que tener ceros de más no es inconsistente.
2. **Leída al pie de la letra, no la cumple un lado de coste 1.** Cuatro vectores con la misma polarización, fuera del plano del choque, primer nivel: la fuerza va como **t² + t + 4** (R15543). Sus ceros son complejos, y la regla pide ceros reales con t < 0. *No es una contradicción:* ellos trabajan sin giro y avisan de que se pueden añadir ceros. Pero entonces la unicidad exacta no está probada para el gravitón de *nuestras* cuerdas.

## 2. La cuenta propia (R15540, R15541, R15542)

### 2.1 Método

1. Cerca de una cuerda pesada de nivel n, la fórmula cerrada es *(residuo de un lado) × (residuo del otro)*. Los calculo con fracciones, en cualquier D.
2. Coste 1: cuatro vectores con ondas planas y ∂X. Coste 1/2: t₈F⁴ × (t + 1)…(t + n − 1)/n!.
3. Proyecto sobre giros. Con giro 2 hay varias maneras de formarlo: *sale una matriz, y se cuentan sus signos.* Mirar solo la diagonal no basta.
4. «Con compañeros»: las dos polarizaciones de cada partícula son libres. Son el gravitón, el campo B y el dilatón.

*La fórmula del choque de gravitones no depende del interior,* si las posiciones van aparte (condición 4). Por eso vale en D = 4.

### 2.2 Un lado solo

Primer nivel, estado e₁·e₂, comprobado en D = 4 a 28:

    coste 1:    (26 − D)(D − 2)² / (8(D − 1))
    coste 1/2:  4(10 − D)(D − 2)² / (D − 1)

El segundo es el 9/(D − 1) − 1 de 2201.11575 con otra normalización. *Lectura:* 26 − D = 24 − (D − 2), y 10 − D = (2/3)[12 − (3/2)(D − 2)]. Es el sitio libre de la ley, el mismo reparto de 1 y 3/2 por posición. **En D = 4: 22 y 9.** La lectura como sitio es mía, a mano.

### 2.3 La fórmula cerrada

Mayor D sin signos negativos, D = 4 a 28:

| Lados | Nivel | Gravitones, giro 0 | giro 2 | tres índices | Con compañeros, giro 0 | giro 2 |
|---|---:|---:|---:|---:|---:|---:|
| 1 + 1 | 1 | – | **26** | nulo | – | **26** |
| 1 + 1 | 2 | – | – | 26 | – | 26 |
| 1/2 + 1/2 | 1 | – | **11** | 14 | – | **10** |
| 1/2 + 1/2 | 2 | – | 12 | 15 | – | 10 |
| 1 + 1/2 | 1 | 11 | 11 | – | **10** | **10** |
| 1 + 1/2 | 2 | – | 18 | 15 | 10 | 10 |

«–» = nunca negativo hasta 28.

- **¿26 para coste 1 y 10 para coste 1/2?** *Sí, y basta un lado de coste 1/2* para bajar a 10.
- **Aviso sobre el 11.** Con cuatro gravitones puros, en estos canales, D = 11 pasa. No digo que pase en todos: faltan los giros mixtos. *El 10 lo da el dilatón o el campo B.*
- **Por qué el giro 0 no ve el 26 con 1 + 1.** Lo negativo de un lado se empareja con lo negativo del otro, y el producto es positivo.

**Controles.** (a) El 10 y el 26 de 2201.11575, en un lado. (b) El 23 de 2412.13368 en la fórmula de escalares, con el signo de su acoplo λ₄₄ en D = 4 a 40. *Ese control encontró un fallo mío* en los polinomios de giro de esa parte, ya corregido; las tablas no los usan. (c) El programa entero escrito de dos maneras, con fracciones y con enteros: misma tabla en el nivel 1. (d) Matrices simétricas, y un punto de sobra en cada interpolación.

### 2.4 El tope depende de qué choca (R15542)

| Fórmula | Tope |
|---|---:|
| escalares sin masa, Virasoro-Shapiro desnuda | 23 |
| cuatro taquiones, 1 + 1, niveles 0 a 8 | ninguno hasta 40 |
| gravitones y compañeros, 1 + 1 | 26 |
| gravitones y compañeros, con algún 1/2 | 10 |

**La única fórmula que se deduce «de casi nada» es la primera, y su tope es 23.** *Ni 26 ni 10.*

## 3. ¿Se pueden cambiar 1, 11 y 12 por una frase? (R15544)

**No.** Cada condición, una a una:

| Condición | ¿La sustituye el camino de los choques? |
|---|---|
| 1, cerrada | *Para la gravedad,* casi: la simetría entre los tres canales da la fórmula cerrada. *Para los quarks, no:* podrían ser extremos de cuerdas abiertas, y vuelve el 8 |
| 11, suma de trozos | No. Una fórmula de cuatro partículas no da campos repartidos por la cuerda |
| 12, unión en un punto | No. Haría falta la fórmula de cualquier número de partículas. 2508.09246 llega a cinco, y solo en la abierta |

**La lista nueva, si alguien la quisiera.** Salen 3 y entran 4, todas impuestas:

1. el choque se apaga más deprisa que toda potencia;
2. ceros mínimos;
3. el factor de giro de cada lado es uno de los dos conocidos: *coste 1 o coste 1/2;*
4. la misma fórmula vale para los compañeros del gravitón.

**Cuenta de impuestas: 9 − 3 + 4 = 10,** y es optimista, porque la 1 sigue haciendo falta para los quarks. *Es peor.* Y se pierde:

- la lista «24 o 12 y nada más», que aquí se pone en la frase 3;
- el paso 2, «giro 1/2 pide un lado de 12»: estos choques no llevan fermiones fuera;
- el paso 3, que necesita el sitio del color;
- el paso 4 no cambia: ya hablaba de partículas.

**Dónde se esconde «es una cuerda».** En la frase 3. Las frases 1 y 2 dan la fórmula sin giro, que no distingue 26 de 10. *Todo el 26 y todo el 10 entran con el factor de giro.*

**Los trabajos suponen tanto como nosotros en lo que nos importa.** Es la condición de cierre del encargo.

## 4. ¿Quita 18 + 6 o 6 + 6?

No: no hay fórmula de choque conocida para ellas, y sin fórmula no hay signo que mirar.

## 5. Una idea para la condición 8 (R15545)

Calisto, Cheung, Remmen, Sciotti y Tarquini, [2605.20319](https://arxiv.org/abs/2605.20319) [P: resumen, introducción y planteamiento]: con gravedad débil hasta el final, y si a mucha energía choca igual cualquier carga, una partícula cargada obliga a que existan partículas de *todas* las cargas que se forman juntando copias de ella. *No dice que sean cuerdas.* Pero toca la condición 8, «los quarks y las fuerzas son vibraciones de la misma cuerda». **Idea, no resultado:** un quark que choca con un gravitón en ese régimen necesitaría su propia escalera de estados pesados. No la sigo aquí.

## 6. Límites

- **Topes necesarios, no suficientes.** Niveles 1 y 2, giros 0 y 2, y un canal de tres índices. Por debajo del tope me apoyo en el teorema de no fantasmas, *citado a través de 2201.11575 y no abierto.*
- La fórmula de coste 1 deja un taquión en 1 + 1. No lo miro: solo cuento signos en cuerdas pesadas.
- Todo a orden más bajo.
- Estos choques están cerca de 10¹⁸ GeV si la escala es la de core-measured. *Tampoco los ha visto nadie:* hablar de choques acerca la ley a algo medible en principio, no a algo medido.
- He leído la prueba de 2508.09246, no la he rehecho. El caso cerrado lo despachan «por la misma lógica», y 2408.03362 dice que su solución es la única conectada con la conocida, y única si además se quitan los giros impares.
- **Ejecutado:** `core_collide.py` y `ruff` sobre él. Ni pytest ni Lean.

## 7. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15540 | On one chiral side at the first heavy level the scalar made by two massless vectors has squared strength (26 - D)(D - 2)^2 / (8(D - 1)) for cost 1 and 4(10 - D)(D - 2)^2 / (D - 1) for cost 1/2, up to a positive normalisation; the zeros are the known critical dimensions | symbolic by exact fractions, D = 4 to 28; ceilings literature (arXiv:2201.11575) |
| R15541 | The tree-level closed formula for four massless neutral states (graviton, B field, dilaton) has negative spin 0 or 2 strengths at the first heavy level above D = 26 for sides of cost 1 + 1 and above D = 10 for 1/2 + 1/2 and 1 + 1/2; with gravitons alone the spin 0, spin 2 and (h1 h2)n three-form channels of levels 1 and 2 allow D = 11 when a side has cost 1/2 | symbolic by exact fractions; necessary conditions only |
| R15542 | The ceiling depends on the external particle: 23 for the bare Virasoro-Shapiro formula of massless scalars (arXiv:2412.13368, reproduced) and none up to D = 40 for four closed tachyons at levels 0 to 8 | literature and symbolic by exact fractions |
| R15543 | For four equal polarisations off the scattering plane the cost 1 side at the first heavy level is proportional to t^2 + t + 4, with no real zero, so the minimal-zeros hypothesis of arXiv:2508.09246 does not cover the graviton of a cost 1 side literally | symbolic; reading of the paper by hand |
| R15544 | VERDICT: conditions 1, 11 and 12 of the draft law cannot be exchanged for a sentence on collisions with the published theorems: they fix a four-scalar formula, while 26 and 10 enter with the spin factor of each side, imposed by hand; three conditions out, four in, and the steps on colour and spin 1/2 are lost | heuristic |
| R15545 | IDEA: completeness from gravitational scattering (arXiv:2605.20319) might give a reason for condition 8, that quarks and forces are vibrations of the same string | conjecture |

**Dependencias:** R15541 de R15540; R15544 de R15541 a R15543 y R15200; las demás, de ninguna. Libres: R15546 a R15559.

**Texto propuesto para core-law4, una línea tras los topes:** *«Control independiente (R15541): en la fórmula del choque de gravitones y sus compañeros, las probabilidades dejan de ser positivas justo por encima de 26 y de 10. Supone la fórmula de cuerda.»*

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*, con un control más. Vía «choques en vez de superficie»: *cerrada*.

## 8. Siguiente paso

Ninguno en esta vía. Se reabre si alguien publica la unicidad para *gravitones con giro* sin poner a mano su factor: *esa* prueba diría de dónde salen los costes 1 y 1/2.
