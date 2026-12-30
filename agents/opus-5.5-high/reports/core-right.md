**Decisión en 4D que cambia: el lado derecho solo no elige D = 4. El balance se cumple allí siempre y sin ceros, pero es contabilidad del giro ya escogido. A cambio, en M52 el tercer paso de la ley sale al pie de la letra, con el 1/6 incluido y sin mirar las cargas.**

# core-right: el balance de energía en el lado derecho

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. Encargo CORE-42. IDs R11520 a R11534, solo propuestas. Rama `opus-5.5-high/core-right`. Un autor, sin revisar, a nivel árbol. Programa: [core_right.py](../scripts/core_right.py), un par de minutos; salida en [core_right.txt](../data/core_right.txt). Parte de `core-share`, `core-one`, `core-rank` y `core-tension`.

*El encargo pedía el nombre `core-both`. Ese informe y esa rama ya existen (R10800 a R10812) y no los he pisado.*

## 1. En una página

**La cuenta que ya teníamos.** En el lado izquierdo, el de las cargas, cada dirección del espacio cuesta 1/24 en cada manera de cerrar la cuerda. La cuerda sin girar empieza en −1 y paga.

1. 24 × 1 ÷ 24 = 1. D = 26.
2. 8 × (1 + 2) ÷ 24 = 1. D = 10.
3. 2 × (1 + 2) × (1 + 3) ÷ 24 = 1. D = 4.

**¿Y en el derecho?** Ahí cada vibración tiene un compañero. Un compañero da la misma energía con el signo cambiado. Sumo sobre todas las maneras de cerrar:

| Vibración | Suma en todas las maneras |
|---|---|
| dirección quieta | −(maneras) ÷ 24 |
| dirección girada | 0 |
| compañero girado | 0 |
| compañero quieto | +(maneras) ÷ 24 |

Salen dos casos.

1. **Con supersimetría**, cada dirección quieta tiene un compañero quieto que devuelve el gasto. La suma es cero. De hecho *cada clase* de cuerda girada empieza en cero. No hay nada que repartir.
2. **Sin ella**, ningún compañero queda quieto y nadie devuelve el gasto. Entonces

        suma de profundidades − suma de alturas  =  (D − 2) × (maneras) ÷ 24

   sin ceros, para cualquier giro. *Demostrado; comprobado en todos los giros hasta orden 24.*

**Consecuencia.** *Una operación que rompe la supersimetría y deja espacio tiene siempre alguna clase bajo cero a la derecha.* Que no haya un taquión depende entonces de lo que haga la izquierda en esa misma clase.

**Dónde está el 1 de la derecha.**

| Cuerda | Clase bajo cero | Maneras × profundidad | Espacio |
|---|---|---|---|
| SO(16) × SO(16), D = 10 | la del signo | 2 × 1/2 = 1 | 8 × 3 ÷ 24 = 1 |
| M50, D = 4 | la del signo | 2 × 1/2 = 1 | 2 × 12 ÷ 24 = 1 |
| (2, 3, 3)/6 y (8, 3, 3)/6 | la del tercio | 3 × 1/3 = 1 | 1 |
| **M52, (7, 1, 2)/6** | **la de la operación entera** | **6 × 1/6 = 1** | 1 |
| orden 8 | la de la operación entera | 8 × 1/8 = 1 | 1 |
| orden 9 | la de la operación entera | 9 × 1/9 = 1 | 1 |
| orden 4, (2, 2, 2)/4 | la del signo | 1 × 1/2 = 1/2 | 2 × 6 ÷ 24 = 1/2 |

La estimación del encargo es correcta para SO(16) × SO(16) y M50. No es general: en M52 el 1 no está en el signo.

**Lo mejor: M52 dice la ley con sus propios números.** Divido cada balance por el orden de la operación.

1. Bosones a los dos lados: 1 ÷ (1/24) = 24. D = 26.
2. SO(16) × SO(16), derecha: (1/2) ÷ (1/24 + 1/48) = 8. D = 10.
3. M52, derecha: (1/6) ÷ (1/24 + 1/48 + 1/72 + 1/144) = 2. D = 4.

El numerador es la profundidad real de la clase de la operación: 1, 1/2, 1/6. Los sumandos son lo que gasta una dirección del espacio en las clases de 6, 3, 2 y 1 maneras, dividido entre 6. **No se ha supuesto nada de la izquierda.** Sí se ha escogido el giro.

**¿Elige el 4? No.** La misma cuenta, con otras operaciones, da D = 8 con orden 3, D = 6 con 4 y con 5, y D = 4 con 8 y con 9.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha; una operación; el giro | IMPUESTO | – |
| Balance derecho exacto y sin ceros, sin supersimetría | DEDUCIDO | *simbólico* |
| Con supersimetría, toda clase girada empieza en 0 a la derecha | DEDUCIDO | *simbólico* |
| Sin supersimetría y con espacio, alguna clase baja de cero a la derecha | DEDUCIDO | *simbólico* |
| (1/6) ÷ (1/24 + 1/48 + 1/72 + 1/144) = 2 en M52 | DEDUCIDO, dado su giro | *fracciones exactas* |
| D = 10 y 4 salen solo de la derecha | **falso** | contraejemplo: signo y media vuelta de dos planos, D = 6 |
| Nada girado bajo cero a la izquierda | **sigue IMPUESTO** en el paso 3 | – |
| No se observa un vacío inestable | OBSERVADO, usado como filtro | – |

**Lo primero que falla.** Que el balance derecho pueda elegir algo. Es una igualdad para *todo* giro, así que no descarta ninguno.

## 2. La demostración

**La función.** Es la suma de los estados del lado derecho con la operación puesta en el espacio a veces y en el tiempo b veces. Cuento cada pareja (a, b) sin factor común con el orden N.

1. Hay cuatro planos con ángulos t = (0, t₁, t₂, t₃). Los compañeros forman vectores y espinores.
2. La identidad de Riemann convierte «vectores menos espinores» en un solo producto: cuatro funciones θ₁, con los cuatro ángulos s del espinor. *Conocida; comprobada en siete giros, error 2 × 10⁻³³.*
3. θ₁ no se anula en el interior si su ángulo no es una vuelta entera. **Por eso no hay ceros.** A la izquierda sí puede haberlos: allí la suma sobre cargas no es un producto.
4. Energía de un plano: dirección girada x, −1/12 + x(1 − x)/2. Compañero girado x, lo mismo con el signo opuesto.
5. La suma sobre las maneras es cero para todo x que no sea entero (`core-share`). Quedan solo los planos quietos: −(D − 2) × (maneras) ÷ 24. ∎

**El peso.** La función pesa −(D − 2)/2, como la izquierda. Nada interno añade peso, ni siquiera el impulso del toro: la operación no deja quieta ninguna dirección interna.

**Cuando la supersimetría sobrevive.** Si algún s es una vuelta entera, la función vale cero en *todas* las maneras a la vez.

1. Hay que quitar primero la multiplicidad del compañero quieto. Lo que queda tiene otro peso.
2. Los cuatro ángulos s son entonces los mismos que los t, salvo signo. Cada dirección se cancela con su compañero, clase a clase.
3. El balance es 0 = 0. En exp(2πiY), M30 y M51, la derecha empieza en 0 en todas las clases.
4. Como la izquierda no tiene compañeros, allí el espacio se sigue pagando entero.

**Parejas con factor común.** En M50, las maneras que solo llevan el signo forman otro balance: el de D = 10, con sus 3 maneras. Las que solo llevan el tercio son supersimétricas. En M52, el cuadrado y el cubo de la operación conservan una supersimetría cada uno.

**No es una idea nueva en general.** Que sin supersimetría los niveles de bosones y fermiones queden desajustados de una forma obligada, y que eso limite cómo se rompe, está en Dienes ([hep-th/9402006](https://arxiv.org/abs/hep-th/9402006), abierto solo el resumen). No sé si esta cuenta por clases está escrita.

## 3. ¿Puede elegir el giro o el 2?

**Por sí solo, no.** En los 70 giros distintos sin supersimetría hasta orden 24, el balance se cumple siempre. *Lista completa de ángulos compatibles con una matriz entera; no he comprobado que exista una red en cada caso.*

**Con una condición más.** Pido que a la derecha solo baje de cero la clase del signo.

1. El signo combinado con un giro empieza en −1/2 + (suma de ángulos)/2, con cada ángulo tomado entre 0 y 1/2.
2. Entonces no baja de cero justo cuando **los planos se reparten una vuelta entera**.
3. En el caso de un primo p nuevo, eso equivale a (D − 2) × (1 + p) ≤ 8. Con al menos un plano de espacio, D − 2 = 2 y p = 3. No cabe nada más.

| Además del signo | Clases bajo cero a la derecha | D | ¿Cumple? |
|---|---|---|---|
| nada | signo | 10 | sí |
| **media vuelta de dos planos** | signo | **6** | **sí** |
| un tercio de dos planos | signo; signo con tercio, −1/6 | 6 | no |
| **un tercio de tres planos** | signo | **4** | **sí** |
| (1, 1, 2)/4 | signo | 4 | sí |
| (1, 1, 2)/6 | signo; signo con sexto, −1/6 | 4 | no |
| (1, 2, 4)/7 | signo; signo con séptimo, −1/14 | 4 | no |

**Lectura.** Si el segundo primo tiene que ser *distinto* del 2, la derecha sola da 10 y después 4, y el primo es el 3. Si se permite repetir el 2, aparece D = 6 en medio. Es la misma escalera de techos de `core-nine`, ahora sin tocar la izquierda. La lista de giros que cumplen ya estaba en `core-one`, sección 4.

**¿Tiene causa física esa condición?** No la he encontrado. Bajar de cero en un solo lado no da un taquión. Es la misma laguna de la izquierda, cambiada de sitio. Tiene una ventaja: habla solo del giro, no de cargas.

**Y no la cumple M52**, que es la que dice la ley con el 1/6. Las dos versiones del tercer paso son cuerdas distintas:

- «el signo es un paso propio»: M50, con 2 × 1/2;
- «una sola operación de orden 2 × 3»: M52, con 6 × 1/6.

**La versión de M52, en general.** Si lo único que baja es la clase de la operación y baja 1/N, sus N maneras suman 1. Entonces D = 2 + 24 ÷ (maneras):

| Orden | 2 | 3 | 4 | 5 | 2 × 3 | 8 | 9 |
|---|---|---|---|---|---|---|---|
| D | **10** | 8 | 6 | 6 | **4** | 4 | 4 |

Los siete aparecen en la lista de ángulos. En los órdenes 3, 4 y 5 son solo ángulos: no he construido nada fuera de D = 4.

## 4. Los dos lados juntos

**Restar los dos balances borra el espacio.** Los dos gastan lo mismo:

        suma de (maneras) × (inicio izquierdo − inicio derecho)  =  −(ceros de la izquierda)

En M50: la clase sin girar da −1 − 0 = −1. La del signo da 2 × (0 + 1/2) = +1. Total 0. **La D no aparece. Juntar los dos lados no puede fijarla.**

**¿Se obliga a la izquierda a tener toda su profundidad en la clase sin girar? No.**

1. La cuerda sin girar está siempre en −1, por la gravedad y las fuerzas. En D = 4 y orden 2 × 3 eso ya paga el espacio.
2. La ausencia de taquión solo vigila las clases donde baja la derecha: el signo en M50, la operación entera en M52. *Visto en las listas completas, salvo las cinco disfrazadas de abajo.*
3. En las demás clases puede bajar. Lo que sobra se compensa con ceros del recuento o con clases que empiezan por encima de cero.

| Giro | Sin las dos bajo cero en una misma clase | En el techo | Se compensa con ceros | Solo con una clase alta |
|---|---|---|---|---|
| (2, 2, 2)/6, clase de M50 | 18 | 2 | 13 | 3 |
| (7, 1, 2)/6, clase de M52 | 11 | 2 | 8 | 1 |
| (2, 3, 3)/6 | 6 | 1 | 4 | 1 |

*Los 18, 11 y 6 coinciden con las cuerdas sin taquión de `core-rank`. Aviso: bajar los dos lados en una clase no siempre es un taquión. En cinco parejas más de la primera fila la izquierda baja a −1 en el signo, la derecha a −1/2 y no casan: son las supersimétricas disfrazadas.*

**La de −1/3 y 174 fuerzas.** Izquierda: 1 + 3 × 1/3 = 2. Espacio: 1. Ceros: 1. Derecha: 2 × 1/2 = 1, en el signo. **Cede «sin ceros».** Nada en la derecha lo nota, porque en la clase del tercio empieza en 0.

**Tampoco basta «sin ceros».** Con ningún plano de carga girado un tercio, la izquierda empieza en −2/3 en el tercio y en +1/3 en la clase doble. Suma: 1 + 3 × 2/3 − 6 × 1/3 = 1. Cumple sin ceros y tiene una clase bajo cero.

**Lo que cuesta un plano de espacio más.** Con signo y tercio, cada plano quieto cuesta 1 de profundidad *en cada lado*. A mano, con 2j planos de carga girados un tercio y j planos del toro:

| Planos quietos | D | Izquierda, clase del tercio | Derecha, clase doble |
|---|---|---|---|
| 1 | 4 | 0 | 0 |
| 2 | 6 | −1/3 | −1/6 |

En la segunda fila los dos lados bajan en clases distintas. **Ningún balance ni el casado de niveles prohíbe D = 6 aquí.** La excluye otra cosa: la materia distinta de la antimateria a igual mano (R8220). *No he construido esa cuerda; es un control a mano, no una línea.*

## 5. Qué es el 1/2 de la derecha

**En una frase:** *es el estado sin vibraciones del lado con compañeros, un escalar que la supercuerda descarta en la cuerda sin girar y que reaparece en la clase del signo; no lo vemos porque en la izquierda no hay ningún estado de su misma energía con el que formar una cuerda cerrada.*

1. En SO(16) × SO(16), la clase del signo tiene a la izquierda dos tipos de estado: en 0 (cargas 16 y 16) y en 1/2 (cargas 16 y 128). *A mano: 1/2 + 1/2 − 1 y 1/2 + 1 − 1.*
2. El escalar derecho, en −1/2, solo puede unirse al segundo tipo. Las energías no son iguales: 1/2 frente a −1/2.
3. Hay que subir la derecha una unidad entera. Sale una partícula pesada.

**No es solo un número de contabilidad.** Al encender campos cargados en M50, parte de la carga pasa al lado derecho, la izquierda de ese estado baja de cero y el escalar se vuelve un taquión real (R11470 y R11471). En M52 el estado equivalente tiene −1/6 y no puede ocurrir con ningún campo sin girar (R11468).

## 6. La ley, con lo que cambia

| Paso | Impuesto | Observado | Deducido | Contraejemplo |
|---|---|---|---|---|
| 1. 24 ÷ 1 | cuerda bosónica | – | D = 26 | – |
| 2. 24 ÷ (1 + 2) | supercuerda; el signo | electrones; vacío estable | la derecha baja 1/2 en el signo; sin taquión, la izquierda no baja ahí: D = 10 | E8 × E8, sin el signo |
| 3. 24 ÷ [(1 + 2) × (1 + 3)] | el giro de orden 2 × 3 | hay espacio | M52: 6 × 1/6 = 1 a la derecha; la izquierda no puede bajar en la clase de la operación | órdenes 8 y 9: el mismo D |
| ¿por qué 2 × 3? | «el segundo primo es nuevo» | materia ≠ antimateria | sin eso, D = 6 cabe | signo y media vuelta |

**Qué gana la ley.** Una razón para que haya algo que pagar a la derecha: romper la supersimetría con espacio delante. Una cuerda en la que el 1/6 del numerador es una energía real. Y la explicación de la tabla de `core-rank`: la estabilidad vigila justo las clases donde cae el pago derecho.

**Qué no gana.** Una causa para el 2 × 3, ni para «nada bajo cero» a la izquierda.

## 7. Correcciones y límites

- **Al encargo:** la profundidad derecha está en la clase del signo solo si el signo es un paso propio.
- **A `core-three` y `core-one`:** sus totales derechos (1 + 2 = 3, con 36 maneras) cuentan compañeros libres con sus signos por separado. Con los estados que la supercuerda conserva, el total de un giro con supersimetría es 0. No hay contradicción: `core-one`, sección 9, ya decía que ahí todo empieza en cero.
- **Depende de la escritura.** M50 tiene otra, de orden 18. Allí la derecha baja en el signo (−1/2), en la clase de orden 9 (−1/9) y en la de orden 18 (−1/18). El total es 3, igual a 2 × 36 ÷ 24. El balance vale en las dos; el reparto cambia. Por tanto «6 × 1/6» es una propiedad de M52 *con su operación*. No he buscado otra escritura de M52.
- **En orden 4** la izquierda no suma con ceros interiores: el estado más bajo del signo se cancela en el recuento con fases, que empieza en 1/2 y no en 0. En los otros siete casos el estado más bajo y el recuento coinciden, y en la derecha siempre.
- «Ceros» en la sección 4 es, por tanto, ceros interiores más cancelaciones de ese tipo. No los he separado.
- Una sola operación, o el signo y un giro que conmutan. A nivel árbol.
- M52 no describe nuestro universo: k_Y = 17/3.
- No repito el cruce de los estados de 1/6 con la derecha, que es de Astra.
- Ejecutado: `core_right.py` entero y `ruff` sobre ese archivo. Ni pytest ni Lean. Ninguna lista nueva de cuerdas; la de ángulos dura dos segundos.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11520 | On the right side the sum over spin structures is a product of four theta1 at the spinor angles, so a block of primitive order without supercharge has no interior zero | literature (Riemann identity); numerical, 2e-33 |
| R11521 | Right balance without spacetime supersymmetry: weighted depths minus raised starts = (D - 2) psi/24 exactly, for every turn | symbolic; exact fractions for every turn to order 24 |
| R11522 | If the operation keeps a supercharge the right count vanishes for all primitive ways at once and every class starts at 0 on the right | symbolic; exact fractions to order 24 |
| R11523 | An operation that breaks all right supercharges and leaves at least one plane of space has a class below zero on the right; a tachyon is avoided only by the left side | symbolic |
| R11524 | Right depths: 2 x 1/2 in the sign class for SO(16) x SO(16) and M50, 3 x 1/3 in the third class for (2,3,3)/6 and (8,3,3)/6, 6 x 1/6, 8 x 1/8 and 9 x 1/9 in the class of the generator for M52, order 8 and order 9, 1 x 1/2 for order 4 | symbolic, exact fractions; agrees with the closed forms |
| R11525 | Right side of M52: (1/6) / (1/24 + 1/48 + 1/72 + 1/144) = 2, with 1/6 the depth of the class of the operation and the four terms the shares of one space direction in the four kinds of class | symbolic, given the turn |
| R11526 | If only the class of the generator is below zero, by 1/N, then D = 2 + 24/psi(N): 10, 8, 6, 6, 4, 4, 4 for N = 2, 3, 4, 5, 6, 8, 9 | symbolic; angles only for N = 3, 4, 5 |
| R11527 | With the sign and a supersymmetric turn of odd prime order p, only the sign class is below zero on the right if and only if (D - 2)(1 + p) = 8, so p = 3 and D = 4 | symbolic |
| R11528 | Repeating the 2 gives D = 6 with only the sign class below zero on the right (half turn of two planes): the right side alone does not select 10 and 4 | symbolic, counterexample |
| R11529 | The difference of the two balances does not contain D: sum of ways x (left start - right start) = -(zeros of the left count) | symbolic |
| R11530 | Without a class below zero on both sides, 18, 11 and 6 level-matched pairs for (2,2,2)/6, (7,1,2)/6, (2,3,3)/6; 2, 2 and 1 at the ceiling, 13, 8 and 4 with left zeros, 3, 1 and 1 with only a raised class | numerical, complete stored lists |
| R11531 | 'No zeros on the left' does not imply 'nothing turned below zero': starts -2/3 (third) and +1/3 (double) add to zero | symbolic, counterexample |
| R11532 | With sign and thirds each still plane costs depth 1 on each side; at D = 6 the left can pay in the third class and the right in the double class, so neither balance nor level matching excludes it | symbolic; string not built |
| R11533 | The 1/2 on the right in the sign class is the scalar without oscillators; in SO(16) x SO(16) its left partners start at +1/2, so it never forms a light closed string | symbolic |
| R11534 | The right balance does not choose the turn, the prime 3 or D | verdict |

R11535 a R11539 quedan libres.

**Mapa.** M52: **laboratorio**, sin cambio de estado; la cuerda en la que el tercer paso se lee entero a la derecha. M50: **laboratorio**, sin cambios.

**Siguiente paso.** Una pregunta corta: ¿qué partículas pesadas forma en M52 el estado derecho de −1/6 con su primera pareja izquierda, y qué cargas llevan? Es el candidato natural a «la partícula del paso 3», como el escalar de −1/2 lo es del paso 2.

## Nota al integrar (29 de diciembre, integración 65)

- `core_right.py` se ha repetido entero: misma salida. El balance, las profundidades y el orden de cada giro se han rehecho aparte en la prueba, con fracciones exactas.
- **M52 no es una cuerda de la cadena** de `core-chain`: su signo no es un paso propio. Que su lado derecho dé la ley al pie de la letra no la convierte en el tercer paso de esa cadena.

## Nota al integrar (30 de diciembre, integración 66)

- **La pregunta sobre el estado de −1/6 está contestada (`core-sixth`, R11560 a R11562).** Solo, no forma ninguna partícula. Con una vibración de 1/6 llega a cero y es un escalar cargado sin masa a nivel árbol. No es una partícula pesada; la primera pesada de esa clase es la siguiente, a 0,816 M_s.
