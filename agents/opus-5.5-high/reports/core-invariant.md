**Decisión en 4D que cambia: 1/24, 1/48, 1/72 y 1/144 se conservan como física, pero solo en el lado izquierdo y leídos en el número de estados por nivel. En el lado derecho se retiran. La cuenta de D no gana una deducción nueva.**

# core-invariant: qué es de la cuerda y qué de la forma de escribirla

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11060 a R11070, solo propuestas. Rama `opus-5.5-high/core-invariant`. Un autor, sin revisar, a nivel árbol. Programa: [core_invariant.py](../scripts/core_invariant.py), catorce segundos; salida en [core_invariant.txt](../data/core_invariant.txt).

## 1. En una página

**El problema.** La misma cuerda se puede escribir de varias formas, como un mismo punto se puede dar con distintas coordenadas. `core-check` encontró tres escrituras de una cuerda nuestra, con giros (1, 1, 2)/6, (1, 2, 3)/6 y (1, 4, 5)/12. Lo que cambia de una a otra no puede ser una ley. ¿Queda algo de los cuatro términos?

**Sí: cuántos estados hay en cada escalón de energía.** Eso es una lista de números enteros, y no depende de la escritura.

1. **Una vibración sola** de paso s tiene escalones 0, s, 2s, 3s… con un estado en cada uno. La llamo *torre*. Su energía más baja es −s/24.
   *Precisión del 29-12-2026, integración 61:* una torre es una dirección vibrante entera, con frecuencias s, 2s, 3s…, y en cada una caben cero, uno, dos o más cuantos. Por eso su energía más baja es −s/24. En el escalón n hay tantos estados como maneras de sumar n con enteros positivos, no uno solo. Con esa definición la lista 1, 2, 7, 16, 39, 80 sale exacta (rehecha en la prueba).
2. **Tomo los estados izquierdos** que llevan un sextete de cada SU(6), junto con los que se unen a ellos por cargas de E8 × E8. Los cuento sin mirar cómo se fabrican. Salen 36, 72, 252, 576, 1404, 2880… en escalones de 1/6.
3. **Divido entre 36:** 1, 2, 7, 16, 39, 80…
4. **Esa lista es exactamente la de ocho torres:** dos de paso 1, dos de 1/2, dos de 1/3 y dos de 1/6. No hay otro conjunto de torres que dé la misma lista.
5. **La energía más baja es menos la suma de los pasos, entre 24:**

        2 × (1 + 1/2 + 1/3 + 1/6) ÷ 24  =  2 × (1/24 + 1/48 + 1/72 + 1/144)  =  1/6

**Qué son entonces los dos términos nuevos.**

- **1/72 es la huella de una torre de paso 1/3.**
- **1/144 es la huella de una torre de paso 1/6.** Hay dos de ellas. Por eso el primer escalón sin masa tiene 36 × 2 = 72 estados. Son materia con carga: (3, 2; 6) y (6; 3, 2).

El 2 que multiplica a 1/144 y el 2 que da 72 estados son el mismo número.

**Qué no son.** No son la energía de cuatro objetos distintos. El mismo elemento de un E8 se puede escribir de 48 maneras, y 5/12 se reparte de otra forma en casi todas. En una de ellas no gira nada: los 72 estados son simplemente 72 vectores de carga.

### La ley, solo con enunciados de la cuerda

La regla de los tres pasos es una sola: **primer escalón = suma de los pasos ÷ 24.**

1. 24 torres de paso 1: 24 ÷ 24 = **1**.
2. 8 grupos de pasos 1 y 1/2: 8 × (1 + 1/2) ÷ 24 = **1/2**.
3. 2 grupos de pasos 1, 1/2, 1/3 y 1/6: 2 × (1 + 1/2 + 1/3 + 1/6) ÷ 24 = **1/6**.

Los grupos son 24, 8 y 2. Sumando 2 salen 26, 10 y 4. En el paso 2, el 1/2 es un compañero fermiónico, que no puede repetir vibración. Su energía más baja es la misma que la de una torre de paso 1/2; su lista de estados, no.

**Lo primero que falla.** En los pasos 1 y 2 los grupos son direcciones del espacio. En el 3 no tienen por qué serlo. Los dos E8 dan los mismos números en cualquier dimensión, porque la lista sale de ellos y de 8 vibraciones más, que se reparten entre espacio y toro. En D = 6, por ejemplo, el mismo lado izquierdo da la misma lista (allí la cuerda tiene un taquión, R11028). **El 2 de los grupos coincide con las dos direcciones del espacio; no las deduce.**

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha; exp(2πiY) en los dos E8 | IMPUESTO | – |
| Lista 36, 72, 252… y sus ocho torres | DEDUCIDO | *simbólico; contado hasta el nivel 4 y medio* |
| Vacío izquierdo −1/6 y sus cuatro términos | DEDUCIDO de la lista | *simbólico* |
| La misma lista desde cualquiera de las redes E8 × E8 que contienen estas fuerzas | DEDUCIDO | *lista completa: 16; niveles comparados hasta norma 16/3* |
| Vacío derecho −1/6 y reparto derecho | **de la escritura; se retira** | *numérico* |
| Dos grupos = dos direcciones del espacio | **no deducido** | contraejemplo en D = 6 |

## 2. La lista de enunciados de la ley

«Igual» quiere decir igual en las tres escrituras de la cuerda de 692 campos.

| Enunciado | ¿Igual? | Prueba o contraejemplo |
|---|---|---|
| D = 4 | **sí** | número de direcciones con momento continuo |
| Un plano quieto para g | sí en las tres | pero en la potencia 2 quedan uno, dos o uno |
| Vacío −1/6 a la **izquierda** | **sí** | es −1 más la carga² mínima ÷ 2: 5/6 − 1 |
| Vacío −1/6 a la **derecha** en g | no | −1/6, 0, −1/12 |
| Cuatro términos a la izquierda, como torres | **sí** | sección 3 |
| Cuatro términos a la izquierda, como hebras que giran | no | 48 escrituras por bloque |
| Cuatro términos a la derecha | no | solo en (1, 1, 2)/6 |
| 1 + 3, una quieta por cada tres | no | (1, 2, 3)/6 al cuadrado es (1, 2, 0)/3: dos planos quietos |
| Maneras de cerrar, a la derecha | no | 36, 24 y 144 |
| Resultado 2 de esa cuenta | sí | es una identidad: devuelve las direcciones quietas que se ponen |
| Camino 24 → 8 → 2 | no | con (1, 2, 3)/6 las potencias dejan 4, 4 y juntas 2 |
| Giro derecho de orden seis | no | 6, 6 y 12 |
| Elemento izquierdo de orden seis | sí | misma izquierda en las tres |
| Copias con las mismas cargas | **sí** | son números de estados |
| Simetría que hace la pareja y la suelta | no a la vista | sección 5 |

**El −1/6 derecho no es el de ningún estado.** Con supersimetría a la derecha, ninguna partícula tiene energía derecha negativa. Lo comprobé en las tres escrituras: el mínimo es 0 en todas. El −1/6 es un estado que la proyección elimina. Este argumento no necesita que las tres escrituras sean la misma cuerda.

**El −1/6 izquierdo sí existe, pero dentro de estados pesados.** La clase de los dos sextetes tiene energía izquierda −1/6. A la derecha necesita al menos 5/6, así que la izquierda añade una vibración entera. Es una partícula con masa de escala de cuerda, no un taquión.

## 3. El lado izquierdo: energía y contabilidad

**Por qué el reparto cambia y la suma no.** Dentro de SU(n), el elemento son n fases separadas 1/n. Su energía es la mitad de la suma de sus cuadrados.

1. Con n = 6: fases ±1/12, ±3/12, ±5/12. Energía 35/144.
2. Agrupo d fases separadas 1/d y digo «esto es un ciclo que gira». La energía se parte en dos:

        mitad de la suma de cuadrados = d × (media)² ÷ 2  +  (d² − 1) ÷ (24 × d)

3. El primer trozo se llama desplazamiento y el segundo giro. **Es la vieja regla de varianza: media más dispersión.** Agrupar de otra forma cambia los dos trozos y no la suma.

Con 6, 3 y 2 hay 12 × 2 × 2 = 48 formas. El giro puede llevarse desde 0 hasta 5/12.

Cambiar de escritura en la izquierda es una operación del grupo E8, que es simetría de la cuerda de partida y no toca la derecha. Aquí la equivalencia es exacta, **interacciones incluidas**. *Simbólico.*

**Otro reparto igual de bueno, por fuerzas.** Al estado más ligero de un bloque se le puede preguntar cuánta energía tiene en cada fuerza que sobrevive.

| Reparto de 1/12 | 6 | 3 | 2 |
|---|---|---|---|
| Por fuerza: SU(6), SU(3), SU(2) | 5/24 | −1/12 | −1/24 |
| Por ciclos de 6, 3, 2 | 5/144 | 1/36 | 1/48 |

Los dos son legítimos y distintos. Por eso no llamo «física» a la energía de cada término por separado. Llamo física a la lista de estados y a sus torres.

**Por qué las torres sí son únicas.** El primer escalón dice cuántas torres hay de paso 1/6. Quitadas esas, el segundo dice cuántas de 1/3. Y así con todas. No se elige nada. *Simbólico.*

- Por bloque salen 1, 1 y 1 torres de pasos 1/6, 1/3 y 1/2, y **−3** de paso 1. Un número negativo quita estados en vez de ponerlos.
- Las 8 vibraciones de espacio y toro añaden 8 de paso 1: 8 − 3 − 3 = 2.
- La lista se cuenta a carga de E6 cero, para no mezclarla con los momentos de E6.

**¿Qué estados se eligen?** El grupo «dos sextetes y lo que se une a ellos por E8 × E8». Hay 16 redes E8 × E8 distintas con las mismas fuerzas dentro. Las 16 dan la misma lista y el mismo −1/6. En las tres escrituras toda clase izquierda aparece en la cuerda terminada con algún estado derecho.

**Límite del método.** La lista es un producto limpio de torres porque ese elemento se puede escribir como un giro sin direcciones de carga quietas. Con un elemento izquierdo cualquiera no tiene por qué pasar.

## 4. ¿Se leen las cuatro fracciones en la cuenta de fuerzas?

`core-one` propone V + V′ = 24 + (1 + p) × F, que solo cuenta fuerzas. **No, no se leen ahí.**

1. En esa igualdad entran F₁, F₂ y F₃, las fuerzas que deja cada potencia. Son números de estados en un solo escalón.
2. Los pasos 1/3 y 1/6 están en los demás escalones. No aparecen.
3. Las fracciones entran como **condición**: la igualdad vale si ningún sector girado tiene energía negativa. Su suma con signo es esa energía.

| Elemento en los dos E8 | Torres de paso 1, 1/2, 1/3, 1/6 | Términos | Suma | Cuenta de fuerzas |
|---|---|---|---|---|
| exp(2πiY) | 2, 2, 2, 2 | −1/12, −1/24, −1/36, −1/72 | −1/6 | falla: 1608 frente a 744 |
| signo y tercios (M50) | 1, −2, −3, 6 | −1/24, +1/24, +1/24, −1/24 | 0 | se cumple |

**En M50 los cuatro términos pesan 1/24 cada uno,** con signos −, +, +, −. Es la versión sin escritura del «1/12 cada uno» de `core-one`. La lista de M50 también sale igual partiendo de Spin(32)/Z2 en vez de E8 × E8 (comparadas las cargas hasta norma 6).

**Hay por tanto dos lecturas distintas del paso 3, y se distinguen en los números de estados.** En la de la hipercarga todas las torres suman y el primer escalón paga 1/6. En la de M50 se cancelan y la materia no paga nada. La fórmula del dueño, 2 × (1 + 1/2 + 1/3 + 1/6), es la primera.

## 5. Pareja y suelta

Es la pregunta que dejó `core-check`. Miro qué simetrías de la red derecha conmutan con el giro:

| Escritura | Simetrías | Qué juntan |
|---|---|---|
| (1, 1, 2)/6 | 72 | los dos planos de 1/6 |
| (1, 2, 3)/6 | 36 | las dos direcciones del plano de 1/2 |
| (1, 4, 5)/12 | 12 | nada |

**La pareja de planos de 1/6 no se ve en las otras dos.** Si las tres cuerdas son iguales también en sus interacciones, la simetría está ahí pero escondida. Eso no está comprobado. Lo que sí es de la cuerda es que hay dos copias con las mismas cargas. La regla de masas iguales de `core-pairs` depende de la simetría y se sostiene en la escritura donde se ve.

## 6. La ley en cinco pasos, solo con enunciados de la cuerda

| Paso | Impuesto | Deducido | Contraejemplo |
|---|---|---|---|
| 1. 24 torres de paso 1 a cada lado | cuerda cerrada | primer escalón 24 ÷ 24 = 1; D = 26 | – |
| 2. Un lado lleva compañeros | el electrón, por esa vía | 8 × (1 + 1/2) ÷ 24 = 1/2; D = 10 | – |
| 3. Color y fuerza débil no caben en ese lado | – | van en el otro, que conserva 24 | – |
| 4. La materia tiene cargas distintas de su antimateria a igual mano | dato medido en 4D; dos cargas supersimétricas | D = 4 (R10729) | sin el dato, D = 10 y 6 |
| 5. Color y fuerza débil separados con el menor elemento, exp(2πiY), en los dos E8 | ese elemento | 2 × (1 + 1/2 + 1/3 + 1/6) ÷ 24 = 1/6: los cuatro términos, y 72 estados de materia | M20: otro elemento, sin esos términos; M50: los términos se cancelan |

**Lo que falta, dicho en una frase.** El 4 sale en el paso 4 y los cuatro términos en el 5, por caminos separados. Nadie ha mostrado que el 2 de los grupos tenga que ser el 2 del espacio.

## 7. Correcciones y límites

- **`core-both`, sección 1, y toda frase que lea los cuatro términos a la derecha:** poner «en la escritura (1, 1, 2)/6». A la izquierda se mantienen.
- **`core-one`, frase 3 de M50.** Su programa solo mira las potencias que giran algo. La potencia 3 es el signo solo, y a la derecha su sector empieza en −1/2. Ese sector sí está en la cuerda terminada: la clase (v; c) lleva ahí energía izquierda +1/2 como mínimo, y no hay taquión. La frase debe decir «ninguna potencia que gire direcciones». Lo mismo vale en D = 10, donde el signo es la única operación.
- **`core-one`, «las cuerdas corrientes E8 × E8 dejan 16 quietas».** Depende de la escritura. La cuerda E8 × E8 es también la de Spin(32)/Z2 dividida por −1 en las 16 cargas, sin tocar la derecha. Ahí no queda ninguna quieta.
- **M50 desde Spin(32)/Z2:** la misma operación deja quietas al menos dos direcciones de carga. Desde E8 × E8, ninguna. Refuerza R11054.
- La igualdad de las tres escrituras viene de R11003: estados, masas y cargas. Las interacciones siguen sin comparar.
- «Una de las 16 redes» no incluye Spin(32)/Z2: ninguna de sus copias contiene estas fuerzas con rango completo.
- Las torres son un hecho de conteo. No he encontrado un experimento que las vea: están en la escala de la cuerda.
- Ejecutado: `core_invariant.py` con sus ocho opciones y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11060 | With exp(2 pi i Y) in both E8, the left states of the class of two sextets, at zero E6 charge, are counted level by level by 36 times a unique product of free towers: two each of steps 1, 1/2, 1/3, 1/6; the lowest left energy is minus the sum of the steps over 24, -1/6 | symbolic; count repeated to level 27/6 per block |
| R11061 | In that count 1/144 is the zero-point share of a tower of step 1/6, whose number, two, also gives the 36 x 2 = 72 massless charged states; 1/72 is that of a tower of step 1/3 | symbolic |
| R11062 | The split of the left energy 5/12 of one E8 between turn and shift is a choice: 48 cuts into cycles, turn energy from 0 to 5/12, by the identity mean plus scatter; the cuts are conjugate in E8, so the strings agree with their interactions | symbolic |
| R11063 | Sixteen E8 x E8 gluings contain SU(6)^2 x SU(3)^2 x SU(2)^2 at full rank (none is Spin(32)/Z2); all give the same charge count and lowest left energy -1/6 in the sector of two sextets | complete list; counts compared to norm 16/3 |
| R11064 | In the finished string with right-side supersymmetry no state has negative right energy; in the three writings of R11003 the lowest is 0, while the free vacuum of sector 1 is -1/6, 0 or -1/12 | symbolic, numerical check |
| R11065 | For sign and thirds (M50) the same count per whole left side has 1, -2, -3, 6 towers of steps 1, 1/2, 1/3, 1/6, each kind weighing 1/24 with signs -, +, +, -, sum zero | symbolic; count repeated to level 28/6 per block |
| R11066 | The force count V + V' = 24 + (1 + p) F does not contain the steps 1/3 and 1/6: they enter only through the condition that no turned sector is below zero | symbolic |
| R11067 | First step = sum of the steps / 24 holds for 24 towers of step 1, 8 pairs of a boson and an antiperiodic fermion (1, 1/2) and 2 groups (1, 1/2, 1/3, 1/6); in the third case the 2 does not depend on D, so it does not deduce the two directions of space | symbolic |
| R11068 | The SO(16) x SO(16) string has seven sign gradings that keep its forces; only the parents E8 x E8 and Spin(32)/Z2 allow the operation to leave no charge direction still; the right sector of the sign alone starts at -1/2 | complete list |
| R11069 | Written from Spin(32)/Z2, the operation of M50 leaves at least two charge directions still; from E8 x E8, none | symbolic, complete list of signed cycles |
| R11070 | The symmetries of the E6 lattice that commute with the turn are 72, 36 and 12 in the three writings; the pair of planes appears only in (1,1,2)/6 | symbolic, complete enumeration |

R11071 a R11079 quedan libres.

**Siguiente paso.** Una pregunta corta: ¿qué obliga a que las torres de paso 1 sobrantes sean justo las del espacio? En números: 8 vibraciones de espacio y toro menos 3 y 3 de los dos bloques. Habría que ver si en D = 4 las seis del toro se cancelan contra esas seis por alguna simetría que relacione el toro con las cargas. Si no la hay, el 2 del paso 3 es una coincidencia y conviene decirlo en la ley.

**Mapa.** M50: sigue candidato. Ningún modelo cambia de estado.

## Nota al integrar (29 de diciembre, integración 62)

- La pregunta final queda contestada en `core-match`: en esta cuerda el 2 del paso 3 es una coincidencia, 8 − 3 − 3, igual en cualquier D (R11120, R11125, R11127).
- «Dos vibraciones de cada paso» son números **netos** de torres. Con sus cuatro vacíos quedan fijados (R11126).

## Nota al integrar (29 de diciembre, integración 64)

Hay otra lectura de 1/72 y 1/144 para las cuerdas que tocan el techo: la parte de una dirección quieta en cada clase (`core-share`, R11383). La de aquí sigue valiendo para exp(2πiY).
