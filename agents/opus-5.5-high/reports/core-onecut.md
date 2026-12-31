**NO CONVIENE CAMBIAR LAS OCHO SUPOSICIONES POR UNA FRASE. Una frase corregida sí paga cuatro a la vez, (W), (S′), (J) y (O), y además cuatro trozos de las filas 11 y 12. Pero necesita cinco cláusulas, y juntas son casi la definición normal de una teoría de cuerdas.** *A mano, un autor, sin lector. Un programa pequeño.*

- **Eslabón de la ley:** los permisos de los pasos 1 y 2: el 24 y el 12, y con ellos 26 y 10. **Decisión en 4D que cambia:** cuántas premisas sueltas tiene la ley. *Las ocho con nombre no son ocho apuestas distintas: cuatro son consecuencia de una sola idea, conocida.*
- **Impuesto:** la frase corregida (cinco cláusulas), (P), (R), (U), (A0) y las filas que quedan.
- **Deducido:** (W), (S′), (J) y (O), y los trozos «sumas de partes», «superficie local», «una velocidad» y «se unen en un punto». *Con un paso sin cerrar: 3.1.*
- **Seguir o cerrar:** **se cierra.** Caen más de dos, pero entran cosas que no estaban en la lista. *core-final se queda como está, con una línea más (sección 6).*

> **Nota del 31 de diciembre de 2026, integración 100.** Registrado como R16300 a R16307. La línea se cierra: la ley sigue con ocho suposiciones, y (W), (S′), (J) y (O) se presentan como un paquete. Programa repetido, mismos números. Donde 3.5 deja suelta solo «no empieza con una derivada pura», hoy es el −2 entero lo que no se deduce (R16280, retirada).

# core-onecut: ¿una sola frase en lugar de ocho?

## Para el propietario

**La pregunta.** La prueba de 26 → 10 → 4 usa ocho suposiciones con nombre. Varias suenan parecidas. ¿Son la misma idea dicha ocho veces?

**Paso 1. La idea.** *«La historia de una cuerda se puede cortar por cualquier anillo. Lo que cruza el corte son estados de cuerda, todos y una vez. El resultado no depende de por dónde cortes.»*

**Paso 2. Así escrita, es falsa.** En el instante del corte también cruzan estados que ninguna cuerda lleva cuando vuela sola. Si los quitas, cortar por un sitio da −2514, y por otro, −1535. *Con todos, los dos cortes dan lo mismo.*

**Paso 3. Corregida, paga cuatro de las ocho:**
- cada campo pequeño tiene su propia talla;
- una cuerda larga en calma tiembla lo justo;
- un trozo no lleva una etiqueta escondida;
- una cuerda muy corta parece un punto.

**Paso 4. No paga las otras cuatro.** *Que la gravedad tire* hay que ponerlo. *Que partirse sea unirse al revés* también. Y las dos que solo sirven para quitar el 8.

**Paso 5. El precio.** La frase corregida pide que la superficie se pueda cortar también por anillos por los que no pasa ninguna cuerda, y en un tiempo imaginario. *Eso no lo ha visto nadie.*

**La parte incómoda.** Esa frase es, casi palabra por palabra, la definición que usan los libros. *Si la ponemos, el principio de nuestra prueba pasa a ser un teorema conocido.* Lo nuestro empezaría después:
1. la gravedad tira, y de ahí salen 24 o 12, sin pedir de antemano que cada vibración tenga compañera;
2. de ahí los topes, 26 y 10;
3. de nuestros quarks, el 4.

**Y al revés, una buena noticia:** quien acepte la definición normal ya acepta esas cuatro suposiciones. *No son caprichos nuestros.*

**Confianza:** *a mano, un autor. El ejemplo del paso 2, por programa.*

---

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16300 a R16307, propuestas. Leídos: core-final @ 9b4699c9 (secciones 0, 2, 4, 5 y 9) y core-review32 @ 223fc348. Programa: [core_onecut.py](../scripts/core_onecut.py), segundos. No reclamo novedad.*

## 1. La frase, en tres niveles

Astra tiene razón: un corte tiene tres niveles, y «solo estados de cuerda» falla en el primero. Es la costura usual: la identidad se resuelve sumando sobre todos los estados, y *solo al integrar el giro* aparece la condición de niveles iguales ([1408.0571](https://arxiv.org/abs/1408.0571), abierta la parte de la costura).

| Nivel | Qué cruza |
|---|---|
| 1. Corte fijo: radio y giro fijos | **todos los estados de la superficie en ese anillo**, también los que ninguna cuerda lleva |
| 2. Se suma sobre el giro | los que tienen los dos lados iguales |
| 3. Polo | partículas de la lista, en su masa. *Es lo que ya dice la fila 2* |

**La frase corregida (C).** *Cinco cláusulas; las cuento por separado.*

> 1. *La superficie existe también en tiempo imaginario.*
> 2. *Puede tener cualquier forma: curvada, y con anillos por los que no pasa ninguna cuerda.*
> 3. *Su amplitud depende, trozo a trozo, solo de la forma, y de una misma cosa fija en cada unión.*
> 4. *Se puede cortar por cualquier curva cerrada, a giro fijo: pasan todos los estados del anillo, cada uno una vez, y el resultado no depende del corte.*
> 5. *Lo que da una superficie cerrada es finito,* a momento fijo de X.

«Cada estado es un campo local» *no hace falta como sexta cláusula*, pero sale de 1, 2 y 5, no de cortar y coser a secas (3.1).

### Prueba obligatoria 1: el toro a forma fija (R16301, R16302)

*A mano, para cualquier cuerda.* Supón que solo cruzan las que vuelan. El toro valdría g(y), sin depender de x. Cortado por el otro lado valdría g(y/(x² + y²)). Si coinciden para todo x, g es constante. Pero g es una suma de exponenciales, una por masa. **Imposible, salvo que la suma sea cero.**

*Por programa,* con la cuerda SO(16) × SO(16) de D = 10, un ejemplo publicado:

| τ | Todos: un corte y el otro | Sin los 8 estados q⁻¹ *(parte real)* | Solo las que vuelan |
|---|---|---:|---:|
| 0,2 + 0,9i | iguales: −1145,565 + 1905,404i | −2222 y −1601 | −2514 y −1535 |
| 0,3 + 1,1i | iguales: −4033,786 − 2764,499i | −2339 y −4417 | −1345 y −2908 |
| 0,1 + 1,3i | iguales: 8422,279 − 4998,273i | 430 y 5759 | −725 y −3429 |

**El término q⁻¹ de core-sumrule tiene que estar, y en la frase corregida está.** Es un hermano del gravitón con los lados desiguales (−1 y 0). *Nadie lo ve volar.*

### Prueba obligatoria 2: el anillo alrededor de la pata corta (R16303)

1. *Dentro* del anillo están la cuerda corta y la unión. Al rodearlo con un viaje plano no se cierra: falta una tira de ancho ε. *Es el cambio de coordenadas 𝒢; por eso hay que separarlo antes.*
2. *En un lado de 24* el gravitón deja en el anillo un estado de peso 1. La clase es la de la calma.
3. *En un lado de 12* el gravitón pesa 1/2 y la unión lleva algo de peso 3/2 (en la supercuerda conocida, de memoria). Juntos dejan en el anillo peso 1, **en la clase de la calma, no en la del gravitón.** El estado más bajo de esa clase no es ninguna cuerda de la heterótica: está descartado.
4. *Luego la fila 4, «finitas cuerdas por debajo de cada masa», no cuenta los estados de ese anillo.* La cláusula 5 es nueva. Coincide con core-final, sección 5, y con core-review26.

## 2. La tabla (R16300)

**Sigue** = con (C) y las filas que se quedan. *Todo a mano.*

| Pieza | ¿Sale de (C)? | Nivel | Por qué |
|---|---|---:|---|
| **(P)** tira | **No** | – | la fuerza de unión es un número aparte: con cero, todos los cortes cuadran. Y un gravitón de otro mundo no tira de nosotros |
| **(W)** pesos separados | **Sigue**, con la fila 9 | 1 | 3.1 y 3.3 |
| **(S′)** temblores | **Sigue**, con la fila 9 | 1 | 3.2 |
| **(J)** sin etiqueta | **Sigue con** «nuestro mundo tiene una etiqueta fijada» (fila 4) | 1 | 3.4. *Sin eso, no:* dos mundos sumados cumplen (C) |
| **(R)** ida y vuelta | **No** | 3 | 3.6: dos contraejemplos |
| **(O)** corta = punto | **Sigue**, con las filas 3 y 9 | 1 | 3.5 |
| **Fila 2**, primer término, floja por dentro | **No** | – | los cortes valen con cualquier fuerza |
| **Fila 2**, solo polos | **Casi** | 3 | dos uniones, un cilindro largo, masas separadas. *Falta el caso en que las dos se juntan* |
| **Fila 2**, el residuo se parte entre partículas nuestras | **Sigue con** normas positivas y **(R)** | 3 | partir da F·G. Que G sea la conjugada de F es (R) |
| **Fila 3**, X libre | **No** | – | un espacio curvo, como una esfera con flujo, se corta igual de bien |
| **Fila 11**, local, sumas de partes, una velocidad | **Sigue** | 1 | la densidad es lo que cambia al cambiar la forma en un punto. Si solo cuenta la forma, el tiempo imaginario y el espacio valen lo mismo: una velocidad. *Es la cláusula 3 dicha de otro modo* |
| **Fila 12**, se unen en un punto, conmuta con lo lejano, cualquier longitud | **Sigue** | 1 | la unión queda dentro de un anillo. Que sea *la misma cosa siempre, sin marca* es la cláusula 3 |
| **(U), (A0)** | **No** | – | (C) a un lazo ayuda a la mitad de (U), «los polos se parten». No la descuento |

### Con qué lo he probado

| Ejemplo | (C) | Qué enseña |
|---|---|---|
| Cuerda libre, 10 direcciones | cumple | **no obliga al 24.** El 24 lo pone la relatividad |
| Lado bosónico | cumple | nada nuevo |
| Lado con compañeras (12) | *cumple la corregida; la original, no* | el anillo pequeño lleva estados que no vuelan |
| Posición enrollada en un círculo | cumple | todos sus campos tienen peso positivo. Con radio infinito falla la cláusula 5, y con ella (S′) |
| Campo con logaritmo | falla la 5 | dos campos con todas las masas m, de tamaños mᵃ y mᵃ·log m: positivos, locales, y al agrandar se mezclan. *(W) no sale solo de positividad y escala* |
| Dos mundos, dos etiquetas | cumple | (J) pide fijar la etiqueta |
| Yang y Lee con otra norma | cumple | (R) no sale (3.6) |

## 3. Las pruebas, cortas (R16304, R16305)

Un anillo redondo de radio r. A(r₁, r₂) lleva estados del anillo pequeño al grande.

**3.1 Una lista separada de tallas, y un campo por estado.**
1. Un empujón hacia delante multiplica todas las longitudes a la vez, también en la unión (fila 9). Luego agrandar no cambia nada, y A solo depende de r₁/r₂: A = (r₁/r₂)^D.
2. Pega A con su copia del revés. Sale un toro, que es finito (cláusulas 2 y 5). Entonces D tiene valores separados, y finitos por debajo de cada uno.
3. Cada estado de talla w se encoge multiplicado por un número conocido: en el límite es un campo en un punto. *Es la construcción de Kontsevich y Segal, sección 3.*

*Hueco:* el empujón habla de cuerdas que vuelan. Lo llevo a los anillos vacíos porque sus estados se hacen con los mismos campos aplicados a la calma. *Eso no está probado del todo.* **Si no se acepta, hay que añadir la cláusula 6: «agrandar la superficie no cambia nada».**

**3.2 (S′).**
1. *Ningún campo φ tiene talla negativa.* Si w₀ < 0 es la más baja, el temblor de φ a tiempos imaginarios muy cercanos va con t elevado a −w₀ o más: tiende a cero. Pero ese temblor es una suma de términos positivos, y al acercar los tiempos tiende a su total. Luego φ es cero en todo estado.
2. Alarga la cuerda con el trozo fijo. Es lo mismo que encoger el anillo que rodea al trozo. Solo sobrevive la talla 0.
3. Con la etiqueta fijada, la talla 0 es un número. El temblor tiende a un valor finito.
4. *No se apaga:* si el límite de O†O es cero, O sobre el anillo vacío es cero, y ese anillo es el mismo en cualquier cuerda. Luego O = 0.

*El caso de una posición sin límite (talla 0 con logaritmo):* su empuje sería continuo, contra la cláusula 5. *Solo esbozado.*

**3.3 (W): tampoco hay logaritmos.** Con 3.1 y 3.2 vale el argumento de L2, paso C, para el término con más logaritmos. Lo pone todo en los rayos de luz. Un campo de peso 2 que corre en un sentido tendría un espectro ω³·logᵐω, y su conmutador no se anularía fuera del cono. *Luego ese término es cero.* Después A es el cilindro del anillo, D es su energía, y se diagonaliza. **Sustituye a la hipótesis 5 de [1403.4742](https://arxiv.org/abs/1403.4742),** que pide tallas separadas y diagonales.

**3.4 (J).** Sea Z algo de un trozo que conmuta con todo el trozo. La simetría modular del trozo y la calma es una dilatación del trozo ([funct-an/9302008](https://arxiv.org/abs/funct-an/9302008), *abierto el resumen*). No mueve a Z. Un estado fijo por ella es fijo por todas las transformaciones conformes (*Howe y Moore, de memoria*): tiene talla 0. Con una sola etiqueta es un número.

**3.5 (O).** Es la cuenta de core-final, sección 5, que no repito. Lo que allí faltaba lo dan las cláusulas: 1, el tiempo imaginario; 5, los estados finitos en la clase de la calma; y 3.1, el campo de cada estado. *El −2 no lo da el corte:* lo dan el Lema 3 y (P). La cláusula suelta de core-final, «no empieza con una derivada pura», **sigue sin salir**. El corte tampoco la da.

**3.6 (R) no sale. Dos ejemplos (R16305).**
- *El signo.* Multiplica cada unión y cada separación por i. En un proceso con las mismas cuerdas dentro y fuera cambia el signo de g². Cortar y pegar sigue cuadrando. *Pero la gravedad repele, y la probabilidad no se conserva.*
- *La norma.* El interior de Yang y Lee tiene energías reales, y se le puede elegir una norma positiva en la que H es hermítica. Todos los cortes valen. Las uniones no son las conjugadas de las separaciones.

*(R) es una cláusula más: «vista en un espejo, la historia da el número conjugado». Es (R) con otro nombre, y no la cuento como ganada.*

## 4. El peligro: ¿es la definición de siempre? (R16306)

**Sí, casi.** Las cláusulas 1 a 5 son la definición de teoría de campos de [Kontsevich y Segal](https://arxiv.org/abs/2105.10161), sección 3, en dos dimensiones: una regla que da un espacio a cada anillo y una aplicación de traza finita a cada superficie, y que respeta el pegado. Con (R), es su «teoría unitaria». *Añado solo la cosa fija en la unión y los anillos de dos clases.*

**¿Da ya 26 y 10?** *La frase sola, no.* Cortar y pegar funciona con cualquier contenido: la cuerda libre de 10 direcciones es un ejemplo. *Con relatividad, sí en los casos de libro:* que el choque relativista pide 24 vibraciones es conocido, y 12 si se pone la regla de las compañeras. *(De memoria.)*

| Si ponemos (C) | |
|---|---|
| **Ya no aporta** | L1 y L2: que haya dos corrientes, Virasoro, pesos y campos. *Es teorema conocido,* con las hipótesis de 1403.4742 |
| **Sigue aportando** | L3 a L6: la forma del empujón sale de que la gravedad tira. L7 y L8: (1, 24) o (1/2, 12) *sin poner la regla de las compañeras*. Los topes. L10, la antipartícula. Teorema 3, el 4 |
| **Lo que se pierde** | poder decir «partimos solo de lo que ve un observador rápido» |

*No he buscado a fondo si «24 o 12 a partir del tirón» está publicado.*

## 5. ¿Se mide? (R16307)

| Cláusula | |
|---|---|
| (R), la probabilidad se conserva | **observado**, a energías muy por debajo de la cuerda |
| Nivel 3, en los polos hay partículas | **observado**, igual |
| 1 y 2: tiempo imaginario, formas curvadas, anillos vacíos | **solo impuesto.** Ningún experimento corta por ahí |
| 4 a giro fijo, con estados que no vuelan | **solo impuesto.** Se nota solo dentro de un lazo |
| 3 y 5 | **solo impuesto** |

*Lo que se observa está en el nivel 3. Lo que paga las cuatro suposiciones está en el nivel 1.*

## 6. La cuenta y la decisión

**La cuenta,** como en core-final, sección 9:

1. Hoy: 19 trozos + 9 frases = **28**. Con nombre, ocho.
2. Salen cuatro con nombre: (W), que está entre los trozos, y (S′), (J) y (O). 28 − 4 = 24.
3. Salen cuatro trozos: sumas de partes, superficie local, una velocidad (fila 11), y unirse en un punto (fila 12). 24 − 4 = 20.
4. Entran cinco cláusulas. 20 + 5 = **25**. *Con el hueco de 3.1, 26.*

**La lista nueva, si se quisiera:**

| Sitio | Queda |
|---|---|
| Filas 1, 3, 4, 7, 8, 9, 13 | iguales |
| Fila 2 | igual, con sus cuatro trozos |
| Fila 5 | normas positivas |
| Filas 11 y 12 | **(C), cinco cláusulas**, o seis |
| Con nombre | (P), (R), las dos mitades de (U), las dos de (A0) |

Trozos: fila 1, uno; 2, cuatro; 3, dos; 4, dos; 5, 7, 8, 9 y 13, uno cada una: **14**. Frases: **6**. Cláusulas: **5**. Total: 25.

**¿Merece la pena? No.**
- Bajan 28 a 25 o 26, *pero cada cláusula pide más que lo que sustituye.* (C) da las cuatro; no sé sacar (C) de las cuatro.
- Entran tiempo imaginario y anillos vacíos, que ninguna fila tenía.
- La lista de hoy es más larga y más débil. *Para una ley, más débil es mejor.*

**Lo que sí conviene:** una línea en core-final, sección 5, para su autor:

> *(W), (S′), (J) and (O) are not four independent bets. All four follow, by hand, from the usual definition of a unitary surface theory (any shape, cut along any closed curve at fixed turn, finite closed surfaces), together with rows 3, 4 and 9. We assume the four and not the definition because they ask for less.*

## 7. Límites

1. Un autor, a mano. *3.3, 3.4 y el logaritmo de talla 0 son esbozos.* El hueco de escala de 3.1 está abierto.
2. La X lleva un momento continuo: la cláusula 5 se lee a momento fijo.
3. El programa prueba una cuerda y tres formas. No prueba (C).
4. Abiertos: 2105.10161 (secciones 3 y 5, en parte), 1403.4742 (hipótesis y final), 1408.0571 (solo la costura), funct-an/9302008 (resumen). *De memoria:* el 24 de los libros, el peso 3/2 en la unión, Yang y Lee, Howe y Moore.
5. *Lean y pytest: nada.*

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R16300 | One corrected cutting sentence, in five clauses, pays for four named assumptions of the law at once, (W), (S'), (J) and (O), and for four pieces of rows 11 and 12; it does not give (P), (R), (U), (A0), weak coupling or a free X. Count 28 to 25, or 26 if scale on empty rings is counted; not adopted, since each clause asks for more than what it replaces | heuristic, by hand; one author |
| R16301 | If only level-matched strings crossed a cut at fixed relative turn, a torus with a non-zero sum could not be the same for the two cuts | symbolic, by hand, elementary |
| R16302 | In the SO(16) x SO(16) string in D = 10 the two cuts of a torus agree at fixed shape only with the eight unmatched q^-1 states included | numerical; core_onecut.py, three shapes, relative 1e-9 |
| R16303 | On a side of 12 the ring around a short graviton and its joint is in the class of the calm state, whose lowest state is no string of the heterotic list; "finitely many strings below each mass" does not count its states | heuristic, by hand; agrees with core-final section 5 |
| R16304 | Scale, any shape and finite closed surfaces give a discrete list of weights, none negative, one local field per state, calm long strings, and no logarithms in the densities | heuristic, by hand; scale on empty rings is an open step |
| R16305 | Cutting with positive norms does not give that splitting is the adjoint of joining: joinings times i, or the Yang-Lee interior with another positive norm, pass every cut | heuristic, by hand; confirms Astra's remark on (R) |
| R16306 | The corrected sentence is almost the Kontsevich-Segal definition of a field theory in two dimensions; it holds for any content, so it gives no 26 by itself; with it Lemmas 1 and 2 are known theorems, and Lemmas 3 to 10, the ceilings and the 4 remain | by reading; literature for the definition |
| R16307 | The observed part of the sentence (conserved probability, particles at poles) sits at the physical pole; the part that pays for the four assumptions sits at the fixed cut and is only imposed | by reading |

**Dependencias:** R16300 de R16180, R16181, R16187, R16188, R16199 y R16301 a R16306; R16302 de R15600; R16303 de R16301; R16304 de R16085. Libres: R16308 a R16319.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

## 9. Siguiente paso

Ninguno en esta vía. Que el autor de core-final añada, si está de acuerdo, la línea de la sección 6. *Si algún día se quiere la versión corta, la pregunta exacta es el hueco de 3.1: ¿obliga el empujón relativista a que los anillos vacíos tampoco tengan medida propia?*
