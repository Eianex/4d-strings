**Decisión en 4D que cambia: la ley se puede contar con una cantidad física, la energía de vacío de cada vibración. Lo que se reparte es la profundidad −1 de la cuerda sin girar, y cada dirección del espacio gasta 1/24 en cada manera de cerrar. Pero sigue sin haber una causa que obligue a llegar justo al techo.**

# core-share: qué se reparte cuando se divide 24

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11380 a R11393, solo propuestas. Rama `opus-5.5-high/core-share`. Un autor, sin revisar. Programa: [core_share.py](../scripts/core_share.py), menos de un minuto; salida en [core_share.txt](../data/core_share.txt). Parte de `core-zero`, `core-tension`, `core-one`, `core-three` y las cotas de Astra (R2462, R2463).

## 1. En una página

**La cantidad.** Una vibración que no hace nada tiene de todos modos una energía, la de vacío. Para una vibración corriente vale −1/24. Una cuerda bosónica tiene 24 y empieza en −24/24 = −1.

**Las maneras de cerrar.** La cuerda puede cerrarse sobre sí misma tal cual, o después de aplicarle una operación. En una cuerda cerrada enrollada m veces, y que tarda n vueltas en repetirse, solo importa la pareja (m, n) sin factores comunes.

1. Sin operación hay 1 manera.
2. Con una operación de orden 2 solo importa si m y n son pares o impares. Hay 1 + 2 = 3 casos.
3. Con otra de orden 3 importan los restos entre 3. Hay 1 + 3 = 4 casos. En total, (1 + 2) × (1 + 3) = 12.

En uno solo de esos casos la cuerda se cierra sin girar.

**El balance, vibración a vibración.** Sumo la energía de vacío de *una* vibración en todas las maneras:

| La operación | Sin girar | Girada | Suma |
|---|---|---|---|
| gira la vibración media vuelta | −1/24 | 2 maneras × (+1/48) | **0** |
| gira la vibración un tercio | −1/24 | 3 maneras × (+1/72) | **0** |
| no la toca | −1/24 | las otras maneras, también −1/24 | **−(maneras)/24** |

**Una vibración girada devuelve en unas maneras lo que toma en otra. Una vibración quieta no devuelve nada.** Vale para cualquier giro. *Fracciones exactas, comprobado hasta orden 36.*

**De ahí sale la división.** Si la única energía negativa es el −1 de la cuerda sin girar, y toda clase girada empieza en cero:

        1  =  (direcciones quietas) × (maneras de cerrar) × 1/24

1. 24 × 1 × 1/24 = 1. D = 24 + 2 = 26.
2. 8 × (1 + 2) × 1/24 = 1. D = 8 + 2 = 10.
3. 2 × (1 + 2) × (1 + 3) × 1/24 = 1. D = 2 + 2 = 4.

**Se reparte el −1.** El 24 es solo cuántas veces cabe 1/24 en él.

**Por qué quedan tan pocas quietas.** Agrupo las 24 vibraciones en 12 planos. Hay que girar bastantes para subir desde −1 hasta 0.

1. Un plano de media vuelta sube 1/8. Hacen falta 8 planos. Quedan 12 − 8 = 4 quietos: ocho direcciones.
2. Un plano de un tercio sube 1/9. Hacen falta 9 planos. Quedan 12 − 9 = 3 quietos.
3. Con las dos a la vez, la clase doble también debe empezar en cero. Eso obliga a que 6 planos lleven los dos giros. Se mueven 8 + 9 − 6 = 11. **Queda 12 − 11 = 1 plano: dos direcciones.**

Dicho en fracciones: una operación de orden 2 deja 1/3 de los planos, una de orden 3 deja 1/4, y las dos juntas 1/3 × 1/4 = 1/12.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha; signo y tercio; todo lo interno gira | IMPUESTO | – |
| Toda clase girada empieza justo en cero | **IMPUESTO** | – |
| Una vibración girada suma cero; una quieta, −1/24 por manera | DEDUCIDO | *simbólico* |
| Dos direcciones quietas, con el espacio entre ellas | DEDUCIDO de lo anterior | *simbólico* |
| Llegar al techo fija el contenido sin masa de esa clase de cuerdas | DEDUCIDO | *a mano, y numérico en 186 clases* |
| Llegar al techo es quedarse con el menor número de fuerzas | visto en la lista | *numérico, sin demostración general* |
| −1/24 por dirección quieta | visto en simulaciones de la cuerda entre dos quarks | *literatura* |
| D = 4 | OBSERVADO; aquí es solo un máximo | – |

**Contraejemplo a «llegar al techo es obligatorio»:** la cuerda de exp(2πiY). Tiene D = 4 y tres clases bajo cero.

**Lo primero que falla.** La condición «justo en cero». El balance explica qué cuesta cada dirección, no por qué el gasto tiene que cuadrar.

## 2. De las tres propuestas, una

- **(b) El balance de energía: sí.** Es una igualdad exacta.
- **(a) Los estados muy pesados: no.** Solo ven la clase más profunda. Dan un máximo, nunca una igualdad.
- **(c) El gas caliente: es el mismo balance leído de otra forma.** Está en la sección 4.

**La igualdad completa.** Para cualquier cuerda con una operación cuyos bloques se transforman solo con fases (la hipótesis de Astra):

        suma de profundidades  =  (D − 2) × (maneras)/24  +  ceros

Cada profundidad cuenta tantas veces como maneras tiene su clase. Los «ceros» son formas del toro de la hoja en las que el recuento con fases se anula. Nunca son negativos, y de ahí sale el techo.

| Cuerda | Suma de profundidades | Espacio | Ceros |
|---|---|---|---|
| Bosónica, D = 26 | 1 | 24 × 1/24 = 1 | 0 |
| E8 × E8, D = 10, sin operación | 1 | 8 × 1/24 = 1/3 | 2/3 |
| SO(16) × SO(16), D = 10 | 1 | 8 × 3/24 = 1 | 0 |
| **M50, D = 4** | 1 | 2 × 12/24 = 1 | **0** |
| exp(2πiY), D = 4 | 1 + 6/6 + 3/3 + 2/2 = 4 | 1 | 3 |
| M30, D = 4 | 4 | 1 | 3 |
| M51, D = 4, clases de g | 1 + 6/2 + 3/3 + 2/2 = 6 | 1 | 5 |

*M30 y M51, a mano con las energías guardadas.* En la cuerda de exp(2πiY) he buscado los ceros. El producto de los doce recuentos es (j/1728 − 1/4)³, salvo un factor. Los tres están en la misma forma del toro, τ = exp(0,5928 π i), y allí se anulan tres de las doce maneras. *Numérico, error 10⁻¹³.*

**Qué tiene de conocido.** La identidad total ya estaba en `core-three` y `core-one`. La cota es de `core-zero`, y Astra tiene otra demostración. Lo que añado es el balance por vibración, el papel de los ceros y las secciones 3 a 6.

*Por qué suma cero.* La energía de un plano girado x es −1/12 + x(1 − x)/2. Con p primo, el promedio sobre x = 1/p, 2/p, … (p − 1)/p da +1/(12p). Hay p maneras de ese tipo: suman +1/12 y cancelan el −1/12 de la manera sin girar.

## 3. Qué son 1/72 y 1/144 en este reparto

Una dirección quieta gasta 1/24 en cada manera. Agrupo las maneras por clase y divido por el orden de la operación, que es cuántas veces hay que repetirla para volver.

**Paso 1, orden 1.**

- Sin girar: 1 manera, 1/24.
- Total 1/24. Profundidad 1. Cociente: 1 ÷ (1/24) = 24.

**Paso 2, orden 2.**

- Con el signo: 2 maneras, 2/24 ÷ 2 = 1/24.
- Sin girar: 1 manera, 1/24 ÷ 2 = 1/48.
- Profundidad 1/2. Cociente: (1/2) ÷ (1/24 + 1/48) = 8.

**Paso 3, orden 2 × 3.**

| Cuerda cerrada | Maneras | Gasto de una dirección, ÷ 6 | Qué materia trae en M50 |
|---|---|---|---|
| con signo y tercio | 6 | 6/144 = **1/24** | 108 fermiones, 4 en cada uno de los 27 puntos fijos |
| solo con tercio | 3 | 3/144 = **1/48** | 108 fermiones y 135 escalares |
| solo con signo | 2 | 2/144 = **1/72** | 340 fermiones |
| sin girar | 1 | 1/144 = **1/144** | la gravedad, las 84 fuerzas, 340 fermiones y 234 escalares (más 9 del toro) |

- Profundidad 1/6. Cociente: (1/6) ÷ (1/24 + 1/48 + 1/72 + 1/144) = 2.

**Respuesta.** Los cuatro números son la misma energía de vacío, 1/24, de una sola dirección del espacio. Se cuentan en las cuatro clases de cuerda cerrada. 1/144 es la parte de las cuerdas sin girar y 1/72 la de las que solo llevan el signo. Ninguno es una partícula nueva. El 1/6 es la profundidad 1 de la clase sin girar, vista con el mismo divisor.

**Tres avisos.**

1. El divisor 6 está arriba y abajo y se cancela. Sirve para reconocer los números de la ley; la física está en las maneras.
2. Al pasar del paso 2 al 3 los nombres se mueven. El 1/48 era la clase sin girar y ahora es la del tercio.
3. En `core-invariant` 1/72 y 1/144 eran otra cosa: vibraciones de paso 1/3 y 1/6 de la cuerda de exp(2πiY). Las sumas coinciden y las cuerdas no. Aquella no llega al techo: tiene profundidad 4.

## 4. El mismo balance a cualquier temperatura

La mitad izquierda de la cuerda es como un gas de vibraciones. Para cada manera de cerrar cuento sus estados con fases y tomo el logaritmo. Es una energía libre. En las tres cuerdas que llegan al techo:

        media sobre las maneras  =  energía libre de las D − 2 vibraciones del espacio, y nada más

*Demostrado: sin ceros ni polos, el producto es constante. Comprobado en seis formas del toro, con ocho cifras.*

| Cuerda | Constante en los seis puntos |
|---|---|
| Bosónica | 1,0000000 |
| SO(16) × SO(16) | 40,3174736 |
| M50 | 8,6723089 |
| exp(2πiY), que no llega | varía de 39 a 69 |
| E8 × E8 sin operación | varía de 0 a 266 |

**Una imagen.** En M50, a temperatura muy alta, de las doce maneras una se comporta como 24 vibraciones activas y las otras once como ninguna. La media es 24/12 = 2: las dos del espacio.

**Límite.** Es una media de logaritmos entre cuerdas cerradas de distinta manera. La energía de vacío de la cuerda *suma* maneras, no promedia logaritmos. Por eso esto no dice nada de la constante cosmológica.

**¿Se puede medir algo?** Una cuerda larga y quieta de longitud r tiene una energía −π (D − 2)/(24 r) debida a sus vibraciones transversales. Lüscher y Weisz ([hep-lat/0207003](https://arxiv.org/abs/hep-lat/0207003)) la vieron en simulaciones de la cuerda entre dos quarks, en tres y en cuatro dimensiones, con ese coeficiente. En cuatro, D − 2 = 2. Es el mismo 1/24 por dirección quieta. No prueba nuestra ley: es otra cuerda y un cálculo por ordenador.

## 5. ¿Por qué cuenta espacio y no cualquier vibración quieta?

**Qué distingue al espacio.** Se puede mover con cualquier impulso, y ese impulso es el mismo en los dos lados de la cuerda.

1. Una dirección del espacio tiene sus vibraciones, −1/24, y un impulso continuo. El impulso solo aporta un factor común, igual en todas las maneras. Nada compensa el −1/24.
2. Una dirección de carga tiene las mismas vibraciones, pero su impulso es la carga, que va a saltos y solo existe a la izquierda. La suma sobre las cargas devuelve, en total, 1/24 por manera: o sube la energía de otras clases, o hace que los recuentos se anulen en algunas formas del toro.

*Ejemplo.* En E8 × E8 sin operación hay 24 vibraciones quietas y profundidad 24/24. Las 8 del espacio gastan 1/3. Las 16 de carga dan ceros por valor de 2/3. La cuenta ve 8, no 24.

**Aviso.** «Dirección de carga quieta» depende de cómo se escriba la cuerda. El número de ceros, dado el recuento de la operación, no.

**Cuándo el techo es una igualdad.** Hacen falta dos cosas:

1. *Sin ceros.* Basta con que la operación se pueda escribir como un giro que mueva todas las cargas. En el paso 2, el signo gira media vuelta los 16 de carga. En el paso 3, cada E8 lleva el signo, y 6 de los 8 planos de carga llevan además un tercio.
2. *Toda clase girada empieza justo en cero.*

**¿Hay que imponer la segunda?** En parte se sigue de la primera. Con el signo en los dos E8, el toro a tercios y K planos de carga también a tercios, el balance obliga a

        2 × (energía de la clase doble) + (energía de la clase del tercio) = 0

El ajuste entre los dos lados solo admite tres casos:

| K | Clase doble | Clase del tercio |
|---|---|---|
| 0 | +1/3 | −2/3 |
| 3 | +1/6 | −1/3 |
| **6** | **0** | **0** |

Si ninguna baja de cero, las dos valen cero. Falta una razón para elegir la última fila. No la he encontrado.

**Por qué D = 4 es un máximo.** El plano quieto podría ser de carga y no de espacio. Que sea espacio es el dato de que hay espacio.

## 6. Algo nuevo que se puede comprobar

### 6.1. El techo fija el número de fuerzas y de partículas

**Paso 2, a mano.** En el primer nivel sin masa hay 248 + 248 estados de carga y 8 del espacio: 504. En el techo, los que cambian de signo superan en D − 2 = 8 a los que no (traza −8, Astra).

1. No cambian: (504 − 8) ÷ 2 = 248. Quito los 8 del espacio y quedan **240 fuerzas**. Es SO(16) × SO(16).
2. Cambian: **256**. Son los fermiones sin girar. En la clase del signo hay otros 256 = 2⁸.

**Paso 3, a mano.** Las trazas en el techo son 504, −8 (signo), 9 (tercio) y 1 (los dos).

1. Fuerzas: (504 − 8 + 2 × 9 + 2 × 1) ÷ 6 = 86. Menos las 2 del espacio, **84**.
2. Fermiones sin girar: los 256 se reparten en 88 + 84 + 84 entre las tres fases. En 4D son 88 + 3 × 84 = 340. Otros 340 con el signo.
3. En cada punto fijo hay 4 estados con los dos giros y 9 con el tercio solo; estos se separan en 4 fermiones y 5 escalares.
4. Total: 340 + 340 + 27 × (4 + 4) = **896 fermiones**. Escalares: 3 × 81 − 9 + 27 × 5 = **369**, y los 9 del toro.

**Coincide con lo publicado para M50**, 896 y 369 (arXiv:1407.6362, leído en `core-m50`). Y se cumple en **las 186** clases de `core-m50` con nada girado bajo cero, tengan las fuerzas que tengan. *Numérico, lista completa.*

**Alcance.** Vale para una sola operación con giro (1, 1, 1)/3, toro de tamaño genérico y sin líneas de Wilson. Fija *cuántas* fuerzas y partículas hay, no cuáles. 896 está lejos de las conocidas: con líneas de Wilson las cifras bajan.

### 6.2. Llegar al techo es quedarse con las menos fuerzas posibles

| Energía más baja (doble, tercio) | Clases | Fuerzas |
|---|---|---|
| **0, 0** | **186** | **84** |
| −1/6, 0 | 241 | 90, 96 o 108 |
| −1/3, 0 | 86 | 108, 114 o 132 |
| 0, −1/3 | 83 | 114 o 174 |
| −1/6, −1/3 | 52 | 120 o 156 |
| 1/6, −1/3 | 42 | 108 o 162 |
| −1/2, 0 | 7 | 156 |
| −1/3, −1/3 | 7 | 162 |
| 1/3, −2/3 | 1 | 240 |

**84 es el mínimo, y solo lo alcanzan las 186.** Cada estado izquierdo en −1/6 añade 6 fuerzas por encima de 84.

Lo he mirado también en las listas de `core-tension`, sin hacer ninguna nueva. En los trece giros con alguna cuerda con nada bajo cero, de órdenes 2, 3, 4, 6, 8 y 9, pasa siempre lo mismo. Tienen el mínimo de fuerzas de su lista, y las demás tienen más. *Numérico, listas completas.*

**La condición se puede decir entonces con partículas:** *la operación rompe tantas fuerzas como puede.* No menciona vacíos ni maneras.

**Lo que no hace.**

- No es una causa. La naturaleza tampoco tiene por qué romper el máximo.
- No elige el orden: el 9 deja 56 fuerzas y el 2 × 3 deja 84.
- No siempre basta. En otros once giros de las listas ninguna cuerda lo cumple: la de menos fuerzas también tiene una clase bajo cero.

## 7. La ley en tres pasos

| Paso | Impuesto | Observado | Deducido | Contraejemplo |
|---|---|---|---|---|
| 1. Una manera | cuerda bosónica | – | 24 direcciones × 1/24 = 1 | con cargas E8 × E8: 8 × 1/24 y ceros 2/3 |
| 2. 1 + 2 maneras | supercuerda; signo; clase girada en cero | electrones | 8 planos giran, 4 quedan; 240 fuerzas y 256 estados de materia | el otro signo, con E7 × SU(2): baja de cero y deja 272 fuerzas |
| 3. (1 + 2) × (1 + 3) | tercio en todo lo interno; clases giradas en cero | hay espacio | queda 1 plano; 84 fuerzas, 896 fermiones | exp(2πiY): D = 4, profundidad 4 |

**Qué gana la ley.** Una cantidad física: 1/24 de energía por dirección quieta y por manera de cerrar. Un significado para los cuatro términos en las cuerdas del techo. Una condición equivalente, en las listas miradas, que habla de fuerzas. **Qué le falta.** Una razón para que las clases giradas empiecen en cero, o para romper el máximo de fuerzas. Y las cuerdas con quarks e hipercarga buenos no llegan al techo.

## 8. Correcciones y límites

- **Al encargo:** «con la operación la misma profundidad se reparte y cada dirección lleva 3 o 12 veces más» es correcto si se suma sobre las maneras. En cada manera sigue siendo 1/24.
- **A `core-invariant`:** su lectura de 1/72 y 1/144 no se retira. Es de otra cuerda. No hay una lectura única que sirva para las dos.
- El balance usa solo el lado izquierdo, recuentos de una operación y bloques que se cierran con fases. No lo he extendido a los pares que dejan planos quietos en los dos sentidos.
- Con órdenes como 5, 7 u 8 las potencias de la operación se promedian. En orden 2 × 3 no hace falta.
- El «menor número de fuerzas» no tiene demostración general. En orden 2 y 3 seguramente sale de la cuenta de R11055, pero no lo he escrito.
- El 9 (traza del tercio) sale de que solo hay una función posible de peso 2 y nivel 3. *A mano; coincide con la lista.*
- Las trazas −8 y 1 son de Astra (R2463).
- Nada se presenta como nuevo: la suma nula de los polinomios de Bernoulli y la fórmula de ceros y polos son matemática conocida, y no he hecho una búsqueda.
- Ejecutado: `core_share.py` completo y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11380 | Summed over the ways to close, a vibration turned by the operation has total lowest energy zero and a still one -1/24 per way | symbolic; exact fractions to order 36 |
| R11381 | Balance: weighted sum of left depths = (D - 2) psi/24 + zeros of the count with phases; charges compensate their vibrations by raised classes or zeros, space cannot | symbolic, for blocks that close up to phases |
| R11382 | Twelve left planes: sign class at zero needs 8 half-turned planes, third class 9, the double class then 6 with both, so exactly one plane stays still | symbolic |
| R11383 | In the strings at the ceiling 1/24, 1/48, 1/72, 1/144 are the share of one still direction in the classes sign x third, third, sign, unturned (6, 3, 2, 1 ways, divided by 6) | symbolic; reading |
| R11384 | At the ceiling the mean over the ways of the log of the count equals that of D - 2 free vibrations at every torus shape | symbolic; numerical at six points |
| R11385 | In the exp(2 pi i Y) string the product over the twelve ways is proportional to (j/1728 - 1/4)^3: three ways vanish at one torus shape | numerical, 1e-13 |
| R11386 | Equality holds if the operation can be written as a turn that moves every charge and each turned class starts at zero | symbolic |
| R11387 | With the sign in both E8, thirds in the torus and in K charge planes, 2 E(both) + E(third) = 0; level matching leaves K = 0, 3, 6 and only K = 6 has nothing below zero | symbolic |
| R11388 | Step 2 at the ceiling: 240 forces and 256 + 256 fermion weights follow from the trace -8 | symbolic |
| R11389 | Step 3 at the ceiling with (1,1,1)/3: 84 forces, 896 Weyl fermions, 369 + 9 complex scalars, the same for all 186 stored classes | symbolic count; numerical, complete list |
| R11390 | Among the 705 classes nothing turned is below zero exactly when the forces kept are the fewest, 84 | numerical, complete list |
| R11391 | In the stored lists of orders 2, 3, 4, 6, 8, 9 every pair with nothing below zero has fewer forces than every pair with something below zero | numerical, complete lists |
| R11392 | The converse fails for whole turns: in eleven of the listed turns no pair keeps every class at zero, and the fewest-forces pair has a class below | numerical |
| R11393 | No reason found for the turned classes to start at zero; the ceiling remains imposed | verdict |

R11394 a R11399 quedan libres.

**Mapa.** M50: **laboratorio**, sin cambio de estado. M30 y M51: sin cambios; no llegan al techo.

**Siguiente paso.** Demostrar R11391, es decir, que cada estado bajo cero solo puede añadir fuerzas, y ver si se mantiene con líneas de Wilson en las 112 cuerdas de tres familias. Si se mantiene, «la operación que más fuerzas rompe» sería un filtro que se lee sin calcular vacíos.

## Nota al integrar (29 de diciembre, integración 64)

R11390 y R11391 están demostrados para órdenes 2, 3 y 2 × 3 con giro (1, 1, 1)/3 (`core-least`, R11420 a R11423). En los demás giros siguen siendo listas completas. M30, M51 y exp(2πiY) no pueden tocar el techo (R11427).

## Nota al integrar (30 de diciembre, integración 66)

- «M30, M51 y exp(2πiY) no pueden tocar el techo» debe leerse como «no lo tocan»: se ve en sus niveles, no en la cuenta de R11427 (R11609).
