# ORIGIN 10: el criterio de origin-9 no elige D = 4

> **Nota (integración 36, 28 de diciembre de 2026).** Registrado como R8960 a R8970. **Corrección:** la región lejana de la sección 2 no es «línea × esfera × fermiones libres». Los siete números cuadran, pero una corriente quedaba repartida entre los dos lados. La correcta está en [origin-11.md](origin-11.md) (R8980), y R8962 queda sustituida. La línea, los pesos y la pendiente cero no cambian. R8963 sigue como *heuristic*.

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R8960 a R8970, solo propuestas. Revisa [origin-9.md](origin-9.md) como lector ajeno. Todo es a nivel de perturbaciones y sin energía de vacío.

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumbaría** | **¿Buscado?** |
|---|---|---|---|
| Lectura física de R8913: «en D = 4 los planos pueden quedar cerrados» | **cae** (*heurístico*): la cuerda a, «cerrada», tiene un camino al final del cual se abren dos dimensiones | – | **Encontrado**, es este, salvo el paso de la fila siguiente |
| Lo anterior, paso final (el camino tiene longitud infinita) | argumento físico con siete números exactos que cuadran | que el extremo del camino sea una cuerda normal, a distancia finita | No. Es el punto débil |
| D = 8, giro de orden 3, sin taquión, viola C; lado izquierdo **cualquiera** | siempre se abre hasta D = 10 | otra teoría izquierda con tres SU(3) de nivel 1 | Sí: cuatro candidatas por recuento, ninguna en la lista publicada |
| D = 8, giro de 90°, plano cuadrado mínimo, giro de orden 8, cuatro redes de partida | ninguna sin taquión en la muestra | una sin taquión y cerrada | Sí, 6000 sorteos y una familia completa de 2056. Ninguna |

D = 4 no está en ninguna hipótesis.

## Resultado

1. **La versión física del criterio cae, con un paso que es argumento físico y no prueba** (final de la sección 2). «Ninguna clase abre un plano por sí sola» no impide que varias clases juntas lo hagan. En la cuerda a de origin-9 se abren así dos dimensiones, y la cuerda pasa a verse como una de D = 6.
2. **Tampoco salva la falta de supersimetría.** La cuerda b, sin ella, tiene un camino del mismo tipo, que abre una dimensión.
3. **Lo que queda en pie es una propiedad de la presentación.** La llamo «cerrada por clase», como propuso Astra. Sigue separando D = 4 de D = 8 entre los lados derechos de orden 3, pero no habla de dimensiones grandes.
4. **En una frase:** en D = 8 solo hay un plano derecho y todo escalar es, en otros ejes, el tamaño de ese plano; en D = 4 hay tres, y un campo puede mezclar partes de los tres. Eso **esconde** la apertura, no la impide.

Por tanto, este camino no da un principio que elija cuatro dimensiones.

## 1. Revisión: qué cae y qué aguanta

| pieza de origin-9 | veredicto |
|---|---|
| definición de «cerrada» | mira una clase cada vez. No es una condición física. Es la objeción de Astra, y es correcta |
| uso oculto de D = 4 | no lo hay |
| exclusión de D = 2, 6 y 10 | la hace solo CPT, no el cierre. El criterio solo aportaba la comparación entre 8 y 4 |
| prueba de D = 8 a orden 3 | correcta. La rehago por otra vía, más general (sección 4) |
| «no conozco un estudio previo» | hay que corregirlo: la cuerda SU(9)² × U(1)² de D = 8 está publicada en arXiv:2406.00185, sección 3, como cuerda sin taquión y con un solo escalar neutro |

Ese artículo trae también cuerdas sin taquión con un solo escalar neutro en D = 4 y D = 6. «Sin escalares neutros» se consigue, pues, en las tres dimensiones. No selecciona nada.

**Rayo de Astra** (R2411 y R2412, notes/astra-mixed-closure.md, commit b9b2ccb7). Lo he rehecho con mi propia extracción de campos: mismas clases, D = 0 exacto y nueve campos de rango 8. Es correcto. No sé a dónde lleva ese rayo concreto. Encontré otros más pequeños que sí se pueden seguir hasta el final.

## 2. Un camino que se puede seguir

**Los campos.** Cada escalar de estas cuerdas lleva tres letras de nueve. Busco cuatro campos que usen los cuatro tríos posibles de cuatro letras y cuyas cargas sumen cero. Los llamo *ciclos de cuatro*. *Numérico, recuento exacto:*

| cuerda | ciclos de cuatro | parejas de ciclos independientes |
|---|---|---|
| a (N = 1) | 14 | **1**: letras {0,1,4,5} y {2,6,7,8} |
| b (sin supersimetría) | 2 | 0 |
| c (N = 1, un doblete de quarks) | 14 | 0 |

**Por qué se pueden seguir.** Los productos de sus cargas son siempre −1/3 (cuatro veces) y −4/3 (dos veces). Son justo los de una familia de teorías que se escribe entera con cuatro variables x₁…x₄ y cuatro ecuaciones:

    x₁² + λ x₂x₃,   x₂² + λ x₃x₄,   x₃² + λ x₄x₁,   x₄² + λ x₁x₂

Es un modelo de Landau-Ginzburg (0,2). En λ = 0 son cuatro copias de la teoría más simple, una por letra. Encender los cuatro campos por igual es encender λ. Solo cuenta z = λ⁴.

Lo que ocurre en la superficie de la cuerda depende solo de esos productos. Por eso vale igual en cualquier D, con supersimetría o sin ella, y el resto de la cuerda no se entera. *Simbólico; que estos modelos son exactos para todo z es conocimiento estándar que no he contrastado con una referencia.*

**El final del camino.** Cuando z crece quedan los productos x₂x₃, x₃x₄, x₄x₁, x₁x₂. Se anulan todos si x₂ = x₄ = 0, sea cual sea el valor de x₁ y x₃. Aparece una región infinita. La comparo con «una línea recta × una esfera S³ × fermiones libres»:

| número | familia | región infinita |
|---|---|---|
| carga central derecha | 4 | 4 |
| carga central izquierda | 4 | 4 |
| nivel de la esfera (anomalía) | 1 | 1 |
| anomalía del giro que distingue (x₁,x₃) de (x₂,x₄) | −4 | −4 |
| pesos de x | (1/6, 1/6) | (1/6, 1/6) |
| carga R de x | 1/3 | 1/3 |
| peso del campo que cierra la línea a z finito | (1, 1/2) | (1, 1/2) |

Para que las cargas centrales cuadren, el acoplo tiene que ser constante a lo largo de la línea: pendiente **exactamente cero**. Eso importa. Con pendiente habría un hueco en el espectro y el punto estaría a distancia finita. Sin ella, una línea de longitud L da ondas de masa proporcional a n/L, con n entero, y L crece como el logaritmo de z.

*Las siete filas son simbólicas. Que la región infinita describa de verdad el límite es un argumento físico, no una demostración.*

**Controles del método, con casos conocidos:**

- *Tres letras.* El mismo análisis da el plano de siempre: dos direcciones nulas en la anomalía, dos dimensiones que se abren. Coincide con la prueba de origin-7.
- *Cuatro letras en z = 1.* Ahí también hay una región infinita, con cinco líneas, pero con pendiente distinta de cero (su cuadrado es 1/3). No es una apertura.

La distancia infinita no es un supuesto suelto: si el peso de algún campo tiende a cero, la distancia es infinita (arXiv:2405.00674, leído solo el resumen).

## 3. Dos dimensiones a la vez

En la cuerda a, los dos ciclos independientes no comparten letras y sus cargas son perpendiculares. Son dos teorías separadas, cada una con su z. Cada una abre una línea, L₁ y L₂. Las masas son

    m² ∝ (n₁/L₁)² + (n₂/L₂)²

El número de estados por debajo de una energía E crece como L₁L₂E². Eso es la cuenta de **dos dimensiones**. *Heurístico, hereda el paso de la sección 2.*

Cuadra otra cosa: quedan 16 corrientes que no participan y cada extremo añade 2. En total 20, justo el máximo que cabe en D = 6.

**¿Y el término FI?** La cuerda a tiene una U(1) anómala y su vacío real está desplazado. El punto base de Astra lo compensa. Le puedo sumar el ciclo de letras {3,5,6,8} (filas 45, 93, 95 y 273 de su lista) con cualquier amplitud: sigue siendo D = 0, con las raíces incluidas, y F = 0 por su regla de letras. Se abre al menos una dimensión también con FI. *Numérico el certificado; métrica canónica; heurístico el límite.* Los dos ciclos a la vez usan ocho letras y no he comprobado que sean compatibles con el FI.

## 4. D = 8: qué se sabe

**Orden 3, con cualquier lado izquierdo.** Cambio las tres piezas derechas por tres SU(3) de nivel 1. La cuerda pasa a ser una teoría sin parte derecha de carga central 24, sea o no una red. Esas teorías están clasificadas (Schellekens, arXiv:hep-th/9205072, tabla consultada).

1. En todas, el cociente entre un número propio de cada grupo y su nivel es común.
2. Sin taquión, los tres SU(3) solo pueden ser factores sueltos o llenar un SU(9). Con E₆, E₇ y E₈ no se viola C.
3. Por recuento quedan seis álgebras. En la tabla solo están dos: SU(3)¹² y SU(9)³.
4. Son las dos de origin-9, y las dos se abren.

Esto cierra el hueco de los lados izquierdos con intercambio, para D = 8 y orden 3. *Simbólico, apoyado en literatura.*

**Giro de 90°.** Con un plano girado un ángulo φ (en vueltas), un sector girado solo puede dar escalares sin masa si φ = 1/3, 1/5, 1/7… Con 1/4 y 1/2, nunca. Quedan tres clases, y las tres son fermiones libres e independientes. Entonces una dirección mezclada es siempre suma de direcciones de una clase. *Simbólico.* **Aquí «cerrada por clase» sí sería una afirmación física sobre los escalares.**

| red de partida | sorteos | sin taquión | cerradas |
|---|---|---|---|
| E₈ × E₈ y cuadrado | 1500 (396 espectros) | 0 | 0 |
| SO(32) y cuadrado | 1500 (192) | 0 | 0 |
| E₈ × SO(20) | 1500 (517) | 0 | 0 |
| SO(36) | 1500 (89) | 0 | 0 |

Además, una enumeración completa de 2056 desplazamientos de orden 8 en la primera red: ninguna sin taquión y ninguna cerrada. *Numérico.* El control es la ley de sumas de origin-3: se cumple en todas, con error menor que 10⁻¹³.

En dos de las tres clases, «abierta» significa que la suma de cargas puede dar cero. Es una condición necesaria. Alguna podría estar cerrada y contar como abierta. No afecta a la columna de taquiones.

No tengo un argumento que obligue al taquión. Faltan el giro de 60°, planos cuadrados mayores, giros de orden mayor que 8 y otras redes.

## 5. Qué apoya el experimento

| hipótesis | apoyo |
|---|---|
| la materia distingue izquierda de derecha | sí, medido |
| no hay taquión | indirecto: el vacío no se deshace |
| los planos internos están cerrados | **no medido**. Solo hay límites al tamaño de dimensiones extra y a escalares ligeros. No exige que el camino no exista, solo que no estemos lejos en él |

La tercera era la que cargaba con el argumento, y es la que menos apoyo tiene.

## Límites

- El paso «región infinita ⇒ distancia infinita» no está demostrado. Si fallara, la lectura física quedaría sin decidir, no confirmada.
- No sé si toda cuerda de D = 4 con mano tiene un camino así. Lo tienen las tres que conocemos de este tipo.
- No he mirado M1 ni SU(3)⁷. La sección 2 se aplica a los campos que no toca el intercambio, pero no he buscado ciclos allí.
- Nada de esto dice hacia dónde empuja la energía de vacío.

## Títulos propuestos

| ID | estado | título |
|---|---|---|
| R8960 | numerical | *The three D = 4 strings closed by class have four-field flat rays on four letters (14, 2, 14), products -1/3 and -4/3; the first has two on disjoint letters with orthogonal charges* |
| R8961 | symbolic | *Such a ray is the (0,2) Landau-Ginzburg family x_i^2 + l x_j x_k; it depends only on the charge products, not on D or supersymmetry* |
| R8962 | symbolic | *Central charges, anomalies and weights of its z = infinity region equal those of a flat line x SU(2) at bosonic level 1 x free fermions, with zero dilaton slope* |
| R8963 | heuristic | *The end of a four-cycle ray is at infinite distance with a tower of momenta in one dimension* |
| R8964 | heuristic | *The first closed string opens two dimensions along two independent four-cycles: closed by class does not prevent decompactification, and R8913 does not select D = 4* |
| R8965 | heuristic | *One four-cycle can be added to Astra's FI-compensated point (R2412) with D = 0 and F = 0 by letters: one dimension opens with FI on* |
| R8966 | symbolic | *D = 8, order 3, any left side: no tachyon and C violation leave only SU(3)^9 and SU(9)^2 x U(1)^2 (uses Schellekens' list)* |
| R8967 | symbolic | *One turned right plane gives massless twisted scalars only at angles 1/3, 1/5, 1/7...; for a quarter turn all scalar classes are independent free fermions* |
| R8968 | numerical | *D = 8, quarter turn at the minimal square point, order 8: no tachyon-free string in 2056 enumerated and 6000 drawn shifts on four parents* |
| R8969 | symbolic | *Flat directions that mix mutually free classes are sums of flat directions of single classes* |
| R8970 | literature | *The D = 8 string SU(9)^2 x U(1)^2 is that of arXiv:2406.00185* |

R8913 debe registrarse, si se registra, como «cerrada por clase», con R8964 al lado. R8971 a R8979 quedan sin usar.

## Siguiente paso exacto

1. **Probar o refutar R8963**: calcular el campo neutro más ligero de la familia de cuatro letras a z creciente (truncando el espectro, son cargas centrales 4 y 4) y ver si su peso baja como 1/L².
2. **La pregunta al revés, sin D:** ¿toda cuerda con mano y sin taquión tiene un camino que abre dimensiones? En D = 8 a orden 3 es un teorema. En D = 4 lo tienen las tres conocidas. Un solo modelo sin camino la tumba.
3. No seguir usando el cierre como selección de D.

## Cómo repetirlo

`scripts/origin10_test.py`: cinco pruebas, pasan en 18 s con `-o addopts=`. También `ruff`. No corrí nada más.

| programa | qué hace |
|---|---|
| `origin10_roads.py` | ciclos de cuatro, números del límite, FI |
| `origin10_anyleft.py` | recuento de álgebras en D = 8 |
| `origin10_quarter.py` | espectro con giro de 90° y ley de sumas |

**Líneas para el mapa.** Criterio «ninguna clase abre un plano» como selección de D = 4 — **descartado** en su lectura física. «Toda cuerda con mano y sin taquión tiene un camino que abre dimensiones» — **abierto**. D = 8 con giro de 90° — **abierto**, ninguna sin taquión hasta ahora.
