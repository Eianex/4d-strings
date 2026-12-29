**Decisión en 4D que cambia: el techo 26, 10, 4 sigue apoyado en una elección. No he encontrado ninguna razón física que obligue a los puntos fijos a no pesar. Pero la elección gana contenido: dentro de la clase calculada, «los puntos fijos no pesan» deja solo el signo con el tercio, el 2 × 3.**

# core-tension: ¿por qué no iban a pesar los puntos fijos?

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11320 a R11332, solo propuestas. Rama `opus-5.5-high/core-tension`. Un autor, sin revisar, a un lazo. Programa: [core_tension.py](../scripts/core_tension.py), unos cuatro minutos; salida en [core_tension.txt](../data/core_tension.txt). Parte de `core-zero` (R11280 a R11290) y de la cota de Astra (R2462 y R2463, [PR #1092](https://github.com/Eianex/4d-strings/pull/1092)).

## 1. En una página

**La pregunta.** Al girar el espacio interno quedan puntos quietos. Cada uno puede tener una energía propia, su *peso* o tensión. En M50 ese peso es cero a un lazo. ¿Lo exige algo?

**La escalera, para no perderla de vista.** Cada operación nueva de orden primo p multiplica las maneras de cerrar la cuerda por 1 + p:

1. Nada: 24 ÷ 1 = 24 direcciones transversales como mucho.
2. Se añade el signo, p = 2: 24 ÷ (1 + 2) = 8.
3. Se añade el tercio, p = 3: 24 ÷ [(1 + 2) × (1 + 3)] = 2.

El techo vale si nada girado empieza bajo cero por la izquierda. Más dos direcciones, salen 26, 10 y 4.

**Qué he encontrado.**

1. **Las dos demostraciones de `core-zero` son correctas.** Las he rehecho desde el enunciado. Una frase suya se queda corta (sección 2).
2. **No hay razón física conocida para el peso cero.** Un peso distinto de cero no rompe la cuerda. Tampoco se corrige solo: el campo que hincha el punto fijo no recibe ningún empujón, ni hacia cero ni en contra.
3. **El 2 × 3 no está solo bajo el techo.** Hay cuerdas de órdenes 4, 8 y 9 en D = 4 con todo en cero o más y sin taquión.
4. **Pero solo el 2 × 3 pesa cero.** Las demás sin supersimetría pesan.

| Operación (giro) | ¿Llega al techo? | ¿El signo es un paso propio? | Peso total de los puntos fijos, en M_s⁴ |
|---|---|---|---|
| orden 4: signo y media vuelta, (2, 2, 2)/4 | no | sí | +0,0281 |
| **orden 2 × 3: signo y tercio, (2, 2, 2)/6: M50** | **sí** | **sí** | **0** |
| orden 6: (7, 1, 2)/6 | sí | no | +0,0132 |
| orden 6: (2, 3, 3)/6 y (8, 3, 3)/6 | sí | no | +0,0202, parte constante |
| orden 8: (9, 3, 2)/8 | sí | no | +0,0281 |
| orden 9: (10, 2, 4)/9 | sí | no hay signo | +0,0274 |

*Un 8, 9 o 10 en el primer ángulo es una vuelta entera de más: no mueve el plano, pero cambia el signo de los espinores.* Alcance de la tabla: supercuerda a la derecha, el toro girado igual en los dos lados, E8 × E8 con desplazamientos, y una sola operación que rompe la supersimetría.

**«El signo es un paso propio»** quiere decir que repetir la operación unas cuantas veces da solo el signo, sin girar nada. Es la escalera al pie de la letra: la cuerda del paso 2, SO(16) × SO(16), existe antes del paso 3.

**Lo primero que falla.** Pedir peso cero no tiene detrás ninguna ley. Y pedir poca energía elige otra cosa: las cuerdas de órdenes 8 y 9 tienen menos energía total que M50 (0,028 y 0,027 frente a 0,116).

## 2. Las demostraciones, rehechas

**El intercambio.** Coincido en todo lo necesario: los 24 términos con signo y tercio son imágenes de uno; las funciones son F₀ = η₂² η₃³ ÷ (η₁ η₆⁶) y G = η₁² η₆³ ÷ (η₂ η₃⁶); un cambio de variable de escala 2 las intercambia y la energía sale igual a menos ella misma. Repetido con otro programa: 5 × 10⁻¹¹ M_s⁴ o menos.

Hipótesis que hay que decir:

1. Supercuerda a la derecha, sin supersimetría en el espacio.
2. La operación es el signo por un giro (1, 1, 1)/3 que conservaba una supersimetría. Los pares con solo tercio dan cero por eso.
3. Orden exactamente seis y ajuste de niveles, para que los bloques se transformen solo con fases.
4. Vacío único, con coeficiente uno.
5. Ninguna clase girada, tampoco la del signo solo, empieza bajo cero por la izquierda.
6. No hay taquión, y se integra antes sobre τ₁.

El lado izquierdo no tiene que girar igual que el derecho. Eso no se usa.

**La frase que se queda corta.** `core-zero` apunta que el factor es −1 cuando (D − 2)/2 es impar. No basta. Hace falta además que al intercambiar F₀ y G el número que aparece sea **real**.

1. En el 2 × 3 con signo, el intercambio lleva F₀ a 4 G. El 4 es real, y la energía se anula.
2. En los órdenes 8 y 9 los polos también se intercambian, con τ → −1/(Nτ). El número es imaginario. Da «energía = energía», que no dice nada.
3. Y en efecto no se anula. Las tres cuerdas están en D = 4, con peso impar.

**La cota.** Mi demostración promedia sobre las potencias sin factores comunes con N. Astra tiene otra, sin promediar y con las hipótesis escritas (R2462). Coinciden.

*Su hipótesis de cierre:* que los bloques se permuten como números, salvo fases. En M50 y en las 705 clases se cumple. Los únicos bloques sin giro en el espacio son los de insertar g y su inversa, y son iguales por conjugación de carga. El lado derecho es una sola función sin ceros, así que la invariancia del total fija la del izquierdo. En los órdenes 8 y 9 el bloque calculado coincide con el candidato de Astra en tres puntos con diez decimales, y los dos lados tienen el mismo carácter.

**¿Vale el techo si algo baja de cero pero no hay taquión? No.** El techo sube. Cada clase girada a, que empieza en −E, se cuenta tantas veces como maneras tiene de cerrar:

        D − 2 ≤ (24 ÷ ψ) × (1 + suma de veces × E),    ψ = maneras de cerrar

En orden seis las veces son 6 para la clase de g, 3 para la de g² y 2 para la de g³.

| Cuerda | Suma | D − 2 como mucho | D − 2 real |
|---|---|---|---|
| M50 | 1 | 2 | 2 |
| M30, clases −1/6, −1/3, −1/2 | 1 + 1 + 1 + 1 = 4 | 8 | 2 |
| E8 × E8 sobre T⁴/Z₆ con la inclusión estándar, clases −5/6, −2/3, −1/2 | 1 + 5 + 2 + 1 = 9 | 18 | **4** |

La última es el contraejemplo: supersimétrica, sin taquión, con D = 6 y orden seis. El techo de 2 no la afecta. En M43 la clase de g empieza en −1/6, así que su techo sube al menos a 4.

## 3. ¿Qué hace un peso distinto de cero?

**Lo que hace el término de volumen.** Es una energía igual en todas partes. Empuja al dilatón y al tamaño del toro, sin preferir ningún sitio.

**Lo que añade el peso.** Es una fuente en un punto.

1. **Curva el entorno.** El dilatón y la métrica dejan de ser uniformes dentro del toro. En seis direcciones el efecto cae como 1/r⁴. *Estimación:* con 0,0022 M_s⁴ por punto fijo, la corrección es del orden de 3,5 × g² ÷ r⁴ en unidades de cuerda. Solo es grande a distancias menores que la propia cuerda. No hay inconsistencia a acoplo débil.
2. **Al tamaño del toro no lo empuja**, con el dilatón de cuatro dimensiones fijo. El de volumen sí: crece con el volumen.
3. **Al dilatón lo empuja igual que el otro.** Quitar el peso no arregla la huida del dilatón. En M50 queda la del volumen.

**¿Se relaja solo? He mirado qué campos lo pueden cambiar.**

1. **Los campos sin giro no pueden.** Son los tamaños y ángulos del toro, y las líneas de Wilson continuas que conmutan con la operación. El término con g en el tiempo no ve momentos internos, así que no nota esos cambios. El peso es constante a lo largo de todas esas direcciones. *Simbólico.*
2. **El campo que hincha el punto fijo no recibe empujón.** Ese campo cambia de fase, un tercio de vuelta, bajo una simetría de la cuerda girada (la que cuenta sectores). Un término lineal en la energía no sería invariante. **La primera derivada es cero, tanto en una clase con −1/6 como en una de las 186.** Vale a todo orden de la teoría de perturbaciones. *Simbólico, argumento conocido.*
3. **Cuando el punto está muy hinchado, no se queda en cero.** Hinchar quita volumen: 1,5 × r³ por punto fijo, con r el tamaño de la esfera que aparece. La energía por volumen de SO(16) × SO(16) es positiva, +3,79 × 10⁻⁶. Luego la energía baja como −5,7 × 10⁻⁶ × r³ y pasa de largo por el cero. *Estimación: no he calculado el término lineal en r, y supone que el campo es una dirección plana a nivel árbol.*

**Respuesta.** Una clase con −1/6 no se relaja hacia peso cero, al menos a primer orden. Y una de las 186 no está protegida: es cero en el punto simétrico, no a su alrededor. **No he calculado el signo de la masa a un lazo** de ese campo. Haría falta una función de dos puntos de estados girados.

**Una exigencia física de verdad apunta en otra dirección.** Lo observado es que la energía *total* es casi nula. En el punto E₆ del toro, M50 tiene 0,116 + 0 = 0,116. Con un desplazamiento de peso −0,040 en todos los puntos, el total es 0,076. Menor energía pide peso negativo, es decir, algo bajo cero por la izquierda. En ese punto ninguna de las 705 clases llega a cero.

## 4. Los otros órdenes con el mismo techo

He buscado cuerdas reales, orden por orden, en la clase de la sección 1. Son las 63 clases de elementos de E8 en orden 8 y las 90 en orden 9, por parejas. Es una lista completa y dura menos de un segundo.

| Orden | Giros de seis direcciones | Parejas con nada bajo cero |
|---|---|---|
| 3 | (4, 1, 1)/3, con supersimetría | 2 |
| 4 | (1, 1, 2)/4, con supersimetría | 2 |
| 4 | **(2, 2, 2)/4, el signo es su cuadrado** | **1** |
| 6 | **(2, 2, 2)/6, el signo es su cubo** | **2** (los dos tipos de punto fijo de `core-m50`) |
| 6 | (7, 1, 2)/6; (2, 3, 3)/6 y (8, 3, 3)/6 | 2; 1 |
| 7 | (8, 2, 4)/7, con supersimetría | 0 |
| 8 | **(2, 2, 2)/8, (2, 4, 4)/8 y (4, 4, 4)/8, el signo es una potencia** | **0** |
| 8 | (9, 3, 2)/8, el signo va mezclado con el giro | 1 |
| 9 | (10, 2, 4)/9 | 1 |

En los casos sin supersimetría la 4, la 8 y la 9 dejan estas fuerzas en los dos E8, aparte de los U(1):

- Orden 4: SO(10) × SU(4) y SU(8).
- Orden 8: SU(4) × SU(3) × SU(2)² y SU(4)² × SU(2).
- Orden 9: SU(3)³ × SU(2) en cada uno.

**Taquión.** Ninguna de las tres lo tiene a nivel árbol. Un taquión necesita los dos lados bajo cero. Aquí el izquierdo solo baja en la clase sin girar, y allí el derecho no baja. No depende del tamaño del toro.

**Por qué cae el 8 cuando el signo es un paso propio.** Hay demostración, para cualquier elemento de E8 × E8 y el toro girado en los dos lados, con tamaños genéricos:

1. *(2, 4, 4)/8 y (4, 4, 4)/8.* Se aplica el techo a la operación hecha dos veces, que es de orden 4 y deja quietos dos planos internos o los tres. El techo de orden 4 es 4, y quedarían 6 u 8 direcciones.
2. *(2, 2, 2)/8.* Se llega al techo, y eso fija las trazas: 0 para g, 4 para g² y −8 para g⁴, sobre 504 estados del primer nivel. Los invariantes son (504 − 8 + 2 × 4) ÷ 8 = 63. Dos son del espacio y quedan 61 bosones de fuerza. Pero la dimensión de un grupo menos su rango es siempre par, y el rango aquí es 16 u 8. **61 es impar. Imposible.** ∎

**Los órdenes 9 y 11.** El 9 es impar y no puede contener el signo. Aun así tiene electrones y rompe la supersimetría con el propio giro. El 11 cae con cualquier lado izquierdo (Astra, R2463): la traza sería −1/5.

**¿Queda solo el 2 × 3 si se pide el signo y materia distinta de antimateria?** No del todo:

- Con el signo mezclado, no: el 8 sirve.
- Con el signo como paso propio, quedan el 4 y el 2 × 3. En los dos las fases de una mano y de la otra son distintas.
- Para separar esos dos hace falta una condición más: llegar al techo, o peso cero. Las dos eligen el 2 × 3.

**La traza distinta de cero** (la condición de Astra). No le encuentro una razón física. Una traza cero solo dice que las fuerzas y vibraciones se reparten por igual entre las fases, y las cuerdas de órdenes 8 y 9 son sanas con ella. En esta clase no hace falta: «el signo es un paso propio» y «llegar al techo» ya dejan el 2 × 3.

**Una curiosidad.** Las cuerdas de órdenes 4 y 8 dan el mismo peso con las cifras calculadas, 0,028123575. No he buscado la razón.

## 5. ¿Se llega al techo por fuerza?

**No por sí solo.** El orden 4 vive en D = 4 con el techo en D = 6.

**Qué significa llegar.** Que no sobre sitio: toda clase girada tiene estados exactamente a energía cero por la izquierda, y la función que los cuenta no se anula nunca. Con sitio de sobra, alguna clase empieza por encima de cero o la función tiene ceros. En el orden 4 sobra en la clase del signo, contada con g: no tiene traza a energía cero.

**Pero si D = 4 ya se sabe, la igualdad no es otra condición.** El techo da 2 × ψ ≤ 24. Con el signo y un primo p, ψ = (1 + 2) × (1 + p), y entonces 1 + p ≤ 4. **El 3 es el primo más grande que cabe, y llena el sitio justo.**

**La cadena más corta que usa las dos cosas:**

1. *Observado:* la fuerza débil distingue materia de antimateria a igual mano. Con un solo giro a la derecha, queda quieto un solo plano: **D = 4** (R8220 sin supersimetría, R10729 con ella).
2. *Impuesto:* la supercuerda, el signo como paso propio y nada girado bajo cero. Quedan los órdenes 4 y 2 × 3.
3. *Impuesto:* los puntos fijos no pesan. Queda el **2 × 3**, con un tercio de vuelta en cada plano.
4. *Deducido:* 24 ÷ [(1 + 2) × (1 + 3)] = 2 se cumple como igualdad.

En esta cadena el 4 viene del dato y el 2 × 3 viene del peso. El techo no da el 4: lo permite.

## 6. La ley en cuatro pasos

| Paso | Impuesto | Observado | Deducido | Contraejemplo |
|---|---|---|---|---|
| 1. 24 vibraciones | cuerda cerrada bosónica | – | D − 2 ≤ 24 ÷ 1 | – |
| 2. El signo | supercuerda a la derecha; nada bajo cero | electrones | D − 2 ≤ 24 ÷ (1 + 2) | E8 × E8: también D = 10, sin que haga falta la condición |
| 3. Un giro de todo lo interno | el signo es un paso propio; nada bajo cero | materia distinta de antimateria | D = 4; orden 4 o 2 × 3 | si el signo va mezclado, orden 8 |
| 4. El tercio | los puntos fijos no pesan (o llegar al techo) | – | 2 × 3 y D − 2 = 24 ÷ [(1 + 2) × (1 + 3)] | orden 4: nada bajo cero, D = 4, y pesa 0,028 |

**Qué gana la ley.** «Los puntos fijos no pesan» pasa de acompañar a elegir. **Qué le falta.** Una razón para esa frase. La he buscado en tres sitios (consistencia, relajación y energía total) y en ninguno está.

## 7. Correcciones y límites

- **A `core-zero`, sección 5:** «si se quita el signo, el 8 y el 9 pasan la cota». El 8 la pasa también con el signo, mezclado con el giro. El 11 no la pasa como cuerda (Astra).
- **A `core-zero`, sección 5, la coincidencia:** (D − 2)/2 impar no basta para que la energía se anule (sección 2).
- **A R11284:** «nada bajo cero equivale a peso cero» vale para signo por tercio. En los órdenes 4, 8 y 9 hay cuerdas con nada bajo cero y peso distinto de cero.
- «Existe» quiere decir: ajuste de niveles, bloques calculados con las propiedades modulares correctas y sin taquión a nivel árbol. No he contado sus espectros ni sus familias, y no digo que sean nuevas.
- Solo desplazamientos de E8 × E8 y toro girado igual en los dos lados. No he mirado giros solo a la derecha, el intercambio de los dos E8, operaciones que no sean cíclicas ni otras redes.
- En (2, 3, 3)/6 y (8, 3, 3)/6 una potencia deja planos quietos. Hay otra parte que depende del toro y no la he calculado.
- Peso cero es a un lazo y con momento interno nulo. No dice nada de dos lazos.
- El dato «materia distinta de antimateria» se midió en cuatro dimensiones: encaja con D = 4, no lo explica.
- Ejecutado: `core_tension.py orders` y `tension`, y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11320 | Independent recheck of R11280-R11282: the turned sectors of sign x (1,1,1)/3 add zero one-loop energy; hypotheses listed; the left side need not turn like the right one | symbolic, checked numerically |
| R11321 | CORRECTION to core-zero section 5: odd weight is not enough for the zero; the exchange constant must be real; at orders 8 and 9 the Fricke exchange has an imaginary constant and gives no condition | symbolic |
| R11322 | With classes below zero on the left the ceiling becomes D - 2 <= (24/psi)(1 + sum of ways x depth); the standard T^4/Z6 string in D = 6 passes the order-six ceiling 2 without a tachyon | symbolic |
| R11323 | The fixed-point energy does not depend on any untwisted modulus, continuous Wilson lines included | symbolic |
| R11324 | The quantum symmetry forbids a linear term for blow-up fields at the symmetric point: a non-zero tension is not relaxed at first order, with -1/6 classes or without | symbolic, known argument |
| R11325 | A blown-up fixed point of the SO(16) x SO(16) string loses volume 1.5 r^3, so its energy falls past zero for large r | heuristic |
| R11326 | No physical requirement found for zero tension; a small total energy prefers negative tension: 0.076 against 0.116 M_s^4 at the E6 point | heuristic from numerical values |
| R11327 | In the class E8 x E8 with shifts and the torus turned alike, tachyon-free strings without supersymmetry and with nothing below zero on the left exist at orders 4, 6, 8 and 9 in D = 4 | numerical, complete list; full spectra not counted |
| R11328 | If the pure sign is a power of the operation, order 8 is impossible with nothing below zero: ceiling of g^2 for (2,4,4)/8 and (4,4,4)/8, and 61 gauge bosons (odd) for (2,2,2)/8 | symbolic; agrees with the list |
| R11329 | Fixed-point energies in M_s^4: order 4 +0.0281, sign x third 0, (7,1,2)/6 +0.0132, (2,3,3)/6 +0.0202 (constant part), order 8 +0.0281, order 9 +0.0274 | numerical |
| R11330 | In that class zero tension together with nothing below zero selects sign x third | numerical, complete list |
| R11331 | For the order 8 and order 9 strings the whole one-loop energy sits at the fixed points and does not depend on the torus | symbolic; value numerical |
| R11332 | Shortest chain: matter different from antimatter gives D = 4; the sign as a step of its own with nothing below zero leaves orders 4 and 6; zero tension, or saturation, leaves 2 x 3 | verdict, conditional on R8220 or R10729, R11328 and R11330 |

R11333 a R11339 quedan libres.

**Para el mapa.** M50: sigue de **laboratorio**. Cuerda de orden 9 con SU(3)³ × SU(2) en cada E8: **abierta**, sin espectro contado.

**Siguiente paso.** Contar las familias de la cuerda de orden 9. No tiene supersimetría ni taquión, deja color y fuerza débil separados en cada E8 y su energía no depende del toro. Si da tres familias, compite con M50 usando solo el primo 3, y el 2 de la ley perdería su sitio en el tercer paso.

## Nota al integrar (29 de diciembre, integración 63)

- Las hipótesis de clase (E₈ × E₈ con desplazamientos, toro girado igual en los dos lados, una operación) acompañan a R11327, R11329 y R11330 en el registro.
- R11332 se registra como *heurístico*: es un veredicto con dos eslabones impuestos.
- La cuenta de los 61 bosones y el techo corregido se han rehecho en la prueba de la integración 63.

## Nota al integrar (29 de diciembre, integración 64)

«Los puntos fijos no pesan» se retira como argumento a favor del 2 × 3: lo observado es la energía total (`core-nine`, R11370). La lista es correcta, con dos precisiones. «Solo el 2 × 3 pesa cero» quiere decir signo como paso propio, porque (7, 1, 2)/6 también es 2 × 3 y pesa 0,0132. Y la cuerda de orden 9, con color y fuerza débil separados, tiene cero familias netas (R11362, R11363).

## Nota al integrar (30 de diciembre, integración 66)

- **Alcance (`core-min`, R11500).** Poner en fila las energías de cuerdas distintas no dice cuál elige la naturaleza: por los campos sin girar no hay camino entre cuerdas de energía distinta.
