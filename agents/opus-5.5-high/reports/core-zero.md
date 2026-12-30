**Decisión en 4D que cambia: la condición «nada girado bajo cero» deja de ser solo una frase. En M50 y sus parientes de una línea equivale a que los puntos fijos no pesen a un lazo, y eso es una propiedad de la cuerda. Pero la condición sigue impuesta: nada obliga a que no pesen. Y con supersimetría no distingue nada.**

# core-zero: los sectores girados que no cuestan energía

> **Nota del 30 de diciembre de 2026, integración 89.** Cota deducida otra vez para cualquier orden (`core-review10`, R14420). Que la operación actúe a la derecha con todo su orden sobra para la cota. El orden 7 tampoco puede llenar su techo (R14422).

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11280 a R11290, solo propuestas. Rama `opus-5.5-high/core-zero`. Un autor, sin revisar, a un lazo. Programa: [core_zero.py](../scripts/core_zero.py), medio minuto; salida en [core_zero.txt](../data/core_zero.txt). Parte de `core-m50` (R11108) y `core-one`.

## 1. En una página

**La pregunta.** M50 es la cuerda SO(16) × SO(16) con los tres planos internos girados un tercio. Su energía de vacío salía como la de la cuerda sin girar dividida entre 3, y nada más. ¿Por qué los sectores girados no añaden nada?

**Respuesta: hay demostración.** Por pasos:

1. **Todo se reduce a un solo término.** Las maneras de cerrar la cuerda que incluyen un tercio de vuelta se transforman unas en otras. Basta una: signo y tercio, los dos en la dirección del tiempo.
2. **El lado derecho de ese término es siempre la misma función, G.** Tiene un único polo: donde el *signo* pasa a la dirección del espacio. Un polo es un estado que empieza bajo cero.
3. **Si nada girado baja de cero, el lado izquierdo también tiene un único polo:** el vacío sin girar, −1. Una función así solo puede ser una, F₀. Por eso todas esas cuerdas dan el mismo número.
4. **Hay un cambio de variable que intercambia los dos polos.** Pasa el signo del tiempo al espacio y cambia la escala por 2. Convierte F₀ en G y G en F₀, y el producto de los dos factores es **−1**.
5. **La energía queda igual a menos ella misma.** Luego es cero. ∎

**De dónde sale el −1.** De los dos primos a la vez:

- Al hacer el cambio dos veces, el giro de un tercio pasa a ser el de dos tercios, que es su contrario: 2 = −1 módulo 3.
- Cada uno de los tres planos girados aporta un −1. Tres es impar, así que queda −1.
- En D = 10 no hay planos girados. El factor es +1 y la energía **no** se anula.

**Qué propiedad de la cuerda es.** Con el toro grande, la energía tiene dos trozos: uno crece con el volumen y otro es una cantidad fija, repartida entre los 27 puntos fijos. Ese segundo trozo es su peso, o *tensión*. El resultado dice:

        tensión de los puntos fijos a un lazo = 0

Eso no menciona ninguna escritura. Se lee de la cuerda.

**¿Y al revés?** También, en la lista. De las 705 clases de `core-m50`, 519 tienen algún sector girado bajo cero, y en **ninguna** la tensión es cero. *Lista completa, valores numéricos.*

**Una segunda consecuencia: una cota para D.** La misma cuenta de polos funciona en cualquier dimensión. Si la operación actúa en todas las direcciones internas y ninguna de sus clases baja de cero por la izquierda:

| Paso | Operación | Maneras de cerrar | D − 2 como mucho | Cuerda que llega |
|---|---|---|---|---|
| 1 | ninguna | 1 | 24 ÷ 1 = 24 | bosónica, D = 26 |
| 2 | un signo | 1 + 2 = 3 | 24 ÷ (1 + 2) = 8 | SO(16) × SO(16), D = 10 |
| 3 | signo y tercio | (1 + 2) × (1 + 3) = 12 | 24 ÷ [(1 + 2) × (1 + 3)] = 2 | M50, D = 4 |

Aquí D es el espacio de verdad. No cuenta hebras quietas: sale de cuántas direcciones tienen movimiento libre en los dos lados. `core-one` no tenía una versión así. **Es un techo, no una igualdad**, y otros órdenes dan el mismo techo que el 2 × 3: el 8, el 9 y el 11.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha, sin supersimetría en el espacio; el signo; tercios en los tres planos | IMPUESTO | – |
| Nada girado bajo cero a la izquierda | IMPUESTO; equivale a tensión cero en las 705 clases | *directo: demostrado; recíproco: numérico* |
| Entonces los sectores girados suman cero a un lazo | **DEDUCIDO** | ***simbólico*** |
| V(M50) = V(cuerda sin girar) ÷ 3, exacto a un lazo | DEDUCIDO | *simbólico* |
| D − 2 ≤ 24 ÷ (maneras de cerrar) | DEDUCIDO de «nada bajo cero» | *simbólico* |
| Entre los primos que giran las seis direcciones internas (3 y 7), con el signo solo cabe el 3 | DEDUCIDO | *simbólico* |
| El espacio tiene tres dimensiones | OBSERVADO; no entra en la demostración | medido |
| Que la tensión *deba* ser cero | **sin razón conocida** | – |

**Lo primero que falla: el paso 2.** Ahí el signo sí añade energía. La cuerda de partida E8 × E8 tiene cero y SO(16) × SO(16) tiene +3,79 × 10⁻⁶ M_s¹⁰. «La operación no añade energía» no vale para toda la escalera. Vale solo para el 3.

## 2. La demostración

**Paso 1, reducir a un término.** Los signos (c, d) y los tercios (a, b) dicen cuánto se gira en el espacio y en el tiempo.

1. Si c = d = 0 la derecha es supersimétrica y da cero.
2. Quedan 3 signos × 8 tercios = 24 términos. Cambiar los tercios de signo no cambia nada: son 12 pares.
3. Los doce son imágenes de uno solo, (a, b) = (0, 1) y (c, d) = (0, 1). La integral de la suma es la de ese término en un dominio doce veces mayor, el de Γ₀(6).

**Paso 2, las dos funciones.** Con η_k = η(kτ):

        G  = η₁² η₆³ ÷ (η₂ η₃⁶)  = 1 + …
        F₀ = η₂² η₃³ ÷ (η₁ η₆⁶)  = 1/q + …

La energía girada es un número por ∫ F × (conjugada de G) ÷ τ₂³. Las dos funciones tienen peso −1: medio por cada dirección transversal, con signo menos. El dominio tiene cuatro puntas:

| Punta | Qué gira en el espacio | Polo de F₀ | Polo de G |
|---|---|---|---|
| ∞ | nada | **1** | 0 |
| 1/3 | solo el signo | 0 | **1** |
| 1/2 | solo el tercio | 0 | 0 |
| 0 | signo y tercio | 0 | 0 |

**Paso 3, F es única.** Una función de peso −1 en ese dominio cumple: ceros menos polos = −12/12 = −1. F₀ tiene un polo en ∞ y ningún cero. Si F tiene ahí el mismo polo y ninguno más, F ÷ F₀ no tiene polos. Es constante, y vale 1 porque el vacío es uno.

**Paso 4, el intercambio.** Sea W: τ → (2τ − 1)/(6τ − 2), de determinante 2. Intercambia las puntas ∞ y 1/3. Se comprueba:

        F₀(Wτ) × (6τ − 2) = 4 G(τ)
        G(Wτ) × (6τ − 2) = −½ F₀(τ)

1. El producto es −2, es decir −1 una vez dividido por el determinante.
2. Aplicar W dos veces es la identidad con signo menos. Un peso impar lo nota y uno par no.
3. La integral I pasa a ser menos su conjugada.
4. I es real, porque los coeficientes de F₀ y G son números reales. Entonces I = −I = 0. ∎

*Cuidado con la convergencia.* La integral se hace cortando las puntas y sumando antes sobre τ₁. W lleva un corte al otro, así que el argumento respeta esa prescripción. *Comprobado:* 10⁻⁶ en la integral, 2 × 10⁻¹⁰ M_s⁴.

**Cuál de las causas propuestas es.** El signo al intercambiar las puntas. No es una derivada total ni una factorización.

**Qué tiene de conocido.** Es una *simetría de Atkin–Lehner*, propuesta por Moore en 1987 para anular la energía de vacío sin supersimetría. No he podido abrir ese artículo. He abierto dos que lo explican:

- Gannon y Lam, [hep-th/9201028](https://arxiv.org/abs/hep-th/9201028): recuerdan que Balog y Tuite demostraron que ninguna cuerda de red con D > 2 tiene *toda* su función de partición así.
- Larotonda, Montero y Tartaglia, [arXiv:2602.07113](https://arxiv.org/abs/2602.07113): dicen lo mismo para orbifolds del toro.

No hay contradicción: aquí la simetría es de la **parte girada**, no del total. El total de M50 no es cero. No he visto escrito este uso parcial, pero no he hecho una búsqueda que permita llamarlo nuevo.

## 3. Cuando algo baja de cero

Cada polo de más suma una cantidad conocida. Las 705 clases salen de una fórmula con coeficientes enteros. La primera columna es la energía izquierda más baja de los sectores 1 (signo y tercio) y 2 (solo tercio).

| Sectores 1 y 2 | Clases | V girada / M_s⁴ |
|---|---|---|
| **0 y 0** | **186** | **0, exacto** |
| −1/6 y 0 | 121, 85, 35 | +0,0303, +0,0606, +0,1212 |
| −1/3 y 0 | 22, 45, 19 | −0,0396, −0,0093, +0,0815 |
| −1/2 y 0 | 7 | +0,1595 |
| 0 y −1/3 | 80, 3 | +0,0396, +0,1189 |
| 1/6 y −1/3 | 42 | −0,0396 |
| −1/6 y −1/3 | 45, 7 | +0,0209, +0,2027 |
| −1/3 y −1/3 | 7 | −0,0396 |
| 1/3 y −2/3 | 1 | +0,0128 |

- La tensión puede ser positiva o negativa. El signo depende de si los estados bajo cero son pares o impares.
- **Cero no es el mínimo.** «La menor energía» no elige M50.
- Una cancelación entre polos no está prohibida en general. En esta lista no ocurre.
- **Con líneas de Wilson** cada punto fijo tiene su propio desplazamiento. En las 25 + 112 cuerdas de tres familias de `core-m50` que cumplen la condición en todos, la tensión es cero, también exacta.

## 4. ¿De la cuerda o de la escritura?

| Enunciado | ¿De quién es? |
|---|---|
| «Ningún sector girado bajo cero» | de la pareja cuerda de partida y operación |
| «Energía del cociente = energía de la partida ÷ 3» | de esa misma pareja |
| **«Los puntos fijos no pesan a un lazo»** | **de la cuerda final** |

**Por qué la tensión está bien definida.** El tercio de vuelta no deja ningún plano interno quieto. No hay entonces trozos que crezcan como un área: solo el volumen de las seis direcciones y la constante. El resto decae al crecer el toro. *Argumento físico.* Comprobado que el trozo de volumen es el de D = 10: con T₂ = 4 la diferencia es del 1 %.

M50 se escribe también con el giro (1, 2, 4)/9, con energías libres distintas a la derecha. Su tensión es la misma. **Es la primera forma de la condición que no depende de cómo se escriba.** Su precio: supone que la equivalencia vista en las 705 clases vale en general.

## 5. La escalera

**La cota.** Sea g una operación de orden N que gira todas las direcciones internas de la derecha.

1. El término con g en el tiempo tiene a la izquierda una función de peso −(D − 2)/2. Las direcciones internas y las cargas aportan peso cero, se escriban como giro o como desplazamiento.
2. Polos menos ceros = (D − 2)/2 × ψ(N)/12. Aquí ψ(N) es el número de maneras de cerrar: ψ(2) = 1 + 2 y ψ(6) = (1 + 2) × (1 + 3).
3. El vacío sin girar da un polo, y solo uno. Si nada más baja de cero, polos menos ceros es como mucho 1.
4. Entonces D − 2 ≤ 24 ÷ ψ(N). ∎ *Para N compuesto o mayor que 6 se promedia sobre las potencias g^k con k sin factores comunes con N; la cuenta es la misma.*

| Orden | 1 | 2 | 3 | 4 | 5 | 2 × 3 | 7 × 2 | 8 | 9 | 11 |
|---|---|---|---|---|---|---|---|---|---|---|
| D − 2 como mucho | 24 | 8 | 6 | 4 | 4 | **2** | 1 | 2 | 2 | 2 |

**¿Se elige solo el primo?** Pido un signo y un giro de orden primo p que mueva las seis direcciones internas conservando una carga supersimétrica antes del signo.

1. Una red de seis dimensiones solo admite p = 3 y p = 7.
2. La cota pide (1 + 2) × (1 + p) ≤ 12, es decir p ≤ 3.
3. Queda el 3. Con el 7, algún sector baja de cero a la fuerza.

El 5 no mueve las seis direcciones. Si se admiten órdenes no primos y se quita el signo, el 8 y el 9 pasan la cota. *No he construido esas cuerdas ni calculado su energía.*

**«Energía ÷ p» en cada paso:**

| Paso | Partida | Energía ÷ p | Energía real | ¿Añade la operación? |
|---|---|---|---|---|
| 1 | – | – | bosónica, con taquión | no hay operación |
| 2, el signo | E8 × E8, 0 | 0 | +3,79 × 10⁻⁶ M_s¹⁰ | **sí, toda** |
| 3, el tercio | SO(16) × SO(16) en el toro | +0,116 M_s⁴ en el punto E₆ | +0,116 M_s⁴ | **no** |
| 3 con supersimetría | E8 × E8 en el toro, 0 | 0 | 0 | no, haya lo que haya bajo cero |

- **Qué parte es la del paso 2:** toda es del signo. También allí hay un polo a cada lado y un intercambio, pero el peso es −4, par, y el factor es +1.
- **El control supersimétrico enseña el límite.** M30 tiene sectores en −1/3 y energía cero, porque la derecha se anula antes. La condición solo tiene sentido energético sin supersimetría.

**Una coincidencia que apunto.** El factor es −1 cuando (D − 2)/2 es impar: D = 4, 8. Son las mismas dimensiones en que la antimateria tiene la mano contraria a la materia (`core-check`). Las dos cosas usan que un giro y su contrario se intercambian. *Idea por comprobar; no es una deducción.*

## 6. Tamaños y energía pequeña

- **Sobre el tamaño del espacio, nada.** El resultado es un número por unidad de volumen de 4D.
- **Sobre el toro, algo.** Los sectores girados no empujan. El tamaño lo fija solo la cuerda de partida: mínimo en el punto E₆, ya conocido.
- **Energía pequeña, no.** Queda +0,116 M_s⁴, enorme frente a la observada. La simetría anula la parte de los puntos fijos y no toca la del volumen.
- **El dilatón se sigue escapando.** Tampoco sé qué pasa a dos lazos.

## 7. La ley en cuatro pasos

| Paso | Impuesto | Observado | Deducido | Contraejemplo |
|---|---|---|---|---|
| 1. 24 vibraciones | cuerda cerrada bosónica | – | D − 2 ≤ 24 ÷ 1; D = 26 | – |
| 2. Un signo | supercuerda a la derecha; nada bajo cero | electrones | D − 2 ≤ 24 ÷ (1 + 2); D ≤ 10 | la energía del signo no es cero |
| 3. Signo y tercio | que todo lo interno gire; nada bajo cero | – | D − 2 ≤ 24 ÷ [(1 + 2) × (1 + 3)]; D ≤ 4; los puntos fijos no pesan | órdenes 8, 9 y 11: la misma cota |
| 4. Quedarse en D = 4 | sin supersimetría en el espacio | materia distinta de su antimateria | – | M30 y M51: D = 4 con sectores bajo cero |

**Qué gana la ley.** Una frase con contenido físico («los puntos fijos no pesan») y una cota para la D verdadera, con los factores 1 + 2 y 1 + 3 dentro. **Qué le falta.** Una razón para que no pesen, una razón para usar el signo y el tercio, y pasar del techo a la igualdad.

## 8. Correcciones, comprobaciones y límites

- **Completa R11108:** «numérico, no demostrado» pasa a simbólico en el sentido directo.
- **Corrige la tabla de `core-m50`, sección 5:** se tomaron dos clases por fila y faltaban valores: +0,0303 y +0,1212 en (−1/6, 0) y +0,1189 en (0, −1/3). El recíproco se apoyaba en esa muestra; ahora cubre las 705.
- **Matiza `core-one`, sección 9** («no conozco una versión independiente de la escritura que dé 24, 8, 2 como número de direcciones»): la hay como cota superior, dada la operación.
- La cota usa la izquierda. No dice que una cuerda con esa D exista.
- La demostración es para giros de orden 3 en los tres planos con un signo. No cubre giros de orden seis como (1, 1, 2)/6 sin supersimetría (M27), donde alguna potencia deja un plano quieto.
- Comprobado: F₀ y G contra los bloques de `core_m50_energy.py` en tres puntos; las 705 funciones F con error menor de 10⁻⁹ y coeficientes enteros; los estados de D = 10, 1984 − 4096 = −2112.
- Ejecutado: `core_zero.py all` y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11280 | In the Z3 quotients of the SO(16) x SO(16) string with thirds in three planes all turned pieces unfold to one integral over Gamma0(6) with right side G = eta1^2 eta6^3/(eta2 eta3^6), whose only pole is at the cusp of the sign | symbolic, checked numerically |
| R11281 | If no turned sector and no sign sector starts below zero on the left, the left side is F0 = eta2^2 eta3^3/(eta1 eta6^6) for every shift | symbolic |
| R11282 | The Atkin-Lehner exchange W2 swaps F0 and G with product of factors -1, so the turned sectors add exactly zero one-loop vacuum energy (proof of the direct half of R11108) | symbolic; numerical 2e-10 M_s^4 |
| R11283 | V_turned of the 705 one-line classes is a whole-number combination of the integrals of six pole functions; it is zero in the 186 classes with nothing below zero and in none of the other 519 | numerical, complete list |
| R11284 | The condition read on the final string: the fixed points have zero one-loop tension, the size-independent part of the energy for a large torus | heuristic; equivalence only on the 705 classes |
| R11285 | An operation of order N that turns every internal right direction and has no class below zero on the left requires D - 2 <= 24/psi(N), psi(N) = N prod(1 + 1/p); the bosonic string, SO(16) x SO(16) and M50 saturate it for N = 1, 2, 2 x 3 | symbolic |
| R11286 | With one sign and a turn of prime order p of all six internal directions that keeps a supercharge before the sign, only p = 3 obeys R11285 (p = 7 does not) | symbolic |
| R11287 | In step 2 the exchange factor is +1 and the sign adds all the energy: V = +3.785e-6 M_s^10 for SO(16) x SO(16); 'the operation adds no energy' is false there | symbolic for the sign; numerical value |
| R11288 | With right-side supersymmetry the energy is zero whatever lies below zero on the left (M30): the energy meaning of the condition needs a string without spacetime supersymmetry | symbolic |
| R11289 | CORRECTION to the table of R11108: values +0.0303, +0.1212 and +0.1189 M_s^4 were missing | numerical |
| R11290 | Orders 8, 9 and 11 obey the same bound D - 2 <= 2 as 2 x 3 | symbolic |

R11291 a R11299 quedan libres.

**Para el mapa.** M50: sigue de **laboratorio**. Los demás modelos no cambian de estado.

**Siguiente paso.** Una pregunta: ¿hay una razón física para que un punto fijo no pese? Un sitio concreto donde buscarla es el campo que hincha el punto fijo. Si la tensión no es cero, ¿se mueve ese campo hasta que lo sea? Basta comparar una clase con −1/6 con una de las 186: ver si al dar valor a su estado girado más ligero se llega a una cuerda con tensión cero.

## Nota al integrar (29 de diciembre, integración 63)

- El intercambio y la integral se han rehecho con otro programa en la prueba de la integración 63: cero con error menor de 10⁻⁴.
- La condición «nada bajo cero» sigue siendo de la pareja cuerda y operación (sección 4). Lo que no depende de la escritura es la D que limita la cota y la tensión.
- Hipótesis que conviene decir siempre (Astra, `notes/astra-primitive-bound.md` en su rama): los bloques se transforman entre sí salvo fases finitas. Su traza en el techo, 24, −8, +1, excluye el orden 11 y separa el 8 y el 9 (R2463, suyo).
- **Correcciones de `core-tension`:** (D − 2)/2 impar no basta para el cero (sección 5); la constante del intercambio tiene que ser real (R11321). El orden 8 pasa la cota también con el signo, si va mezclado con el giro. «Nada bajo cero equivale a tensión cero» vale para signo por tercio, no para los órdenes 4, 8 y 9 (R11329).

## Nota al integrar (29 de diciembre, integración 64)

La lectura «los puntos fijos no tienen tensión» no es algo que se mida: solo se observa la suma (R11370). El techo se escribe ahora como un balance de energía (`core-share`, R11381).

## Nota al integrar (29 de diciembre, integración 65)

«Los órdenes 8, 9 y 11 dan el mismo techo» sigue siendo cierto. Si además el signo es un paso propio, caen los tres, y el rival que queda es la media vuelta en los tres planos, de orden 4 (`core-chain`, R11480).
