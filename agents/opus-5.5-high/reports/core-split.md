**Decisión en 4D que cambia: el giro (1/6, 1/6, 1/3) se queda, y se elige por lo que hace a la materia, no por tener el vacío más bajo. Su huella son dos copias iguales y una suelta.**

# core-split: qué distingue 1/72 + 1/144 del 1/48 sin partir

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R10880 a R10891, solo propuestas. Rama `opus-5.5-high/core-split`. Un autor, sin revisar. Programa: [core_split.py](../scripts/core_split.py); salida guardada: [core_split.txt](../data/core_split.txt). R2454, R2452 y R2451 son de Astra y se citan como suyos.

## 1. En una página

**La pregunta.** En cuatro dimensiones la materia cuesta (1/2) ÷ 3 = 1/6, y la cuenta sale con un último 1/48 sin partir. ¿Tiene contenido físico escribirlo como 1/72 + 1/144?

**Respuesta.** Sí, pero no en la energía. Lo tiene en cómo se repiten las partículas.

1. **La energía no los distingue.** Una carga común pesa 1/24 en total. Un plano girado 1/6 pesa también 1/24. Son campos distintos con el mismo vacío.
2. **La simetría sí.** Con el giro (1/6, 1/6, 1/3) hay dos planos iguales y uno distinto. Queda una simetría exacta de 72 operaciones, hecha con el 2 y el 3, que mezcla los dos iguales. La carga común sola no la tiene.
3. **Consecuencia.** Las copias vienen en **pareja y suelta**, 2 + 1. A tres campos, los de pareja solo entran de dos en dos, uno de cada, y con la misma intensidad.

**El camino desde las cargas, por pasos.**

1. **Color y fuerza débil separados.** Dentro de un bloque E8, el elemento de menor orden que deja SU(3) y SU(2) como fuerzas separadas tiene orden 6. Es único y es exp(2πiY), con Y la hipercarga. Con órdenes 1 a 5 no hay ninguno.
2. **Cada partícula sin girar lee un ángulo.** Ese elemento da a cada partícula una fase. Para sobrevivir, su plano derecho tiene que girar lo mismo:
   - Q, con color y fuerza débil: 1/3 y 1/2 se combinan en **1/6**;
   - un triplete solo de color: **1/3**;
   - un doblete solo débil: **1/2**;
   - lo neutro, como el espacio: **0**.
3. **Los dos lados dan el mismo número de pasos.** Una potencia que actúa solo a la izquierda no rompe nada: devuelve las 480 cargas de E8 × E8. En la cuerda de orden 12, la que actúa solo a la derecha devuelve las 4 supersimetrías. Si se quitan esos pasos vacíos, 6 a la izquierda obliga a **6 a la derecha**.
4. **Quedan dos giros,** (1/6, 1/6, 1/3) y (1/6, 1/3, 1/2). El primero tiene dos planos para Q. El segundo, uno.
   *Corrección del 29-12-2026, integración 61 (`core-check`, R11003):* en la red E6 los dos giros son **la misma cuerda**: iguales estados, masas y cargas. El segundo da otra cuerda solo en A2 + D4. «Dos planos para Q» es de la escritura.
5. **Dos Q iguales sin girar** eligen el primero. Con él vienen 1/72 y 1/144.

**Respuesta a la pregunta decisiva.** El elemento exp(2πiY) **sí** obliga al giro a tener orden 6, con esta hipótesis exacta: *un solo generador, sin giro izquierdo; ese elemento en los dos bloques E8; y que las fuerzas finales sean justo las que él deja, SU(6) × SU(3) × SU(2) en cada bloque.* **Las cargas observadas solas no obligan.** Hay cuerdas con tres familias y otro elemento a la izquierda: M20 y M21 giran con orden 3.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha, supersimetría, un generador, sin giro izquierdo | IMPUESTO | – |
| El elemento izquierdo es exp(2πiY) en los dos E8 | IMPUESTO; dentro de un E8 es el más pequeño que separa las dos fuerzas | *simbólico, lista completa* |
| Las fuerzas finales son justo las que deja ese elemento | IMPUESTO | – |
| El giro derecho tiene orden 6 | **DEDUCIDO** de lo anterior | *numérico, más argumento* |
| Hay dos Q iguales sin girar | IMPUESTO; inspirado en que hay familias repetidas | – |
| Entonces (0, 1/6, 1/6, 1/3), vacío −1/6, reparto 1/72 + 1/144 | DEDUCIDO | *simbólico* |
| Pareja y suelta, y su regla a tres campos | DEDUCIDO; la paridad ya la daban las cargas | *simbólico y numérico* |
| Preferencia por el vacío más bajo | **no hay razón** | *numérico y argumento* |

**Lo primero que falla.** Las cargas no eligen entre los dos giros de orden 6. El que **no** da el reparto, (1/6, 1/3, 1/2), tiene algo que el nuestro no tiene: un término de masa completo sin girar, Q × triplete × doblete, porque 1/6 + 1/3 + 1/2 = 1. Con el nuestro ese término sale entre los sectores 1, 2 y 3.

**Contraejemplo buscado.** El giro (1, 4, 5)/12 con exp(2πiY) a la izquierda parecía tumbar el «orden 6». Es consistente y tiene las mismas fuerzas. Resultó ser **la misma cuerda** que la de orden 6, escrita de otra forma (apartado 4).

## 2. Carga común y plano girado

Los dos tienen vacío −1/24. Se ve paso a paso lo que cuestan sus primeros estados, medidos desde el vacío:

| Energía | 0 | 1/6 | 1/3 | 1/2 | 2/3 |
|---|---|---|---|---|---|
| Carga común | 1 | 2 | 0 | 0 | 2 |
| Plano girado 1/6 | 1 | 1 | 2 | 2 | 3 |

- **No son dos descripciones de lo mismo.** Uno es un campo de tamaño 1; el otro, de tamaño 3 (dos bosones y dos fermiones). Coincide un número, no los estados.
- **Qué tiene de especial este giro.** El lado derecho son 12 unidades: 3 del espacio, 1 de la carga común y 8 de resto. El resto siempre pesa cero para la **materia**. Para los estados con **índice de espacio** solo pesa cero con (1/6, 1/6, 1/3). En los otros ocho pesa entre 1/24 y 1/3.
- **Dicho sin el vacío.** El vacío −1/6 lo elimina la proyección, así que no es un estado. Lo que se puede medir es el estado más ligero con índice de espacio del sector 1: está en energía 1/3. En los otros giros está más alto.

**¿Qué operador hay para 1/72 + 1/144 y no para el 1/48?** La carga de girar **solo** ese plano. No se conserva entera: queda un resto discreto, el del apartado siguiente.

## 3. La simetría que deja el giro

**Qué se calcula.** Los momentos derechos forman una red, la de E6. Tomo sus simetrías que conmutan con el giro y no tocan el pegado con la izquierda. Como el lado izquierdo no gira, cada una es una simetría exacta de la cuerda en ese punto.

| Giro | Red derecha | Simetrías | Cómo actúan en los planos |
|---|---|---|---|
| **(1, 1, 2)/6** | E6 | **72** | **una pareja y uno suelto** |
| (1, 1, 1)/3 | E6 | 648 | un trío |
| (1, 1, 2)/4 | D6 | 128 | pareja y suelto, solo con el primo 2 |
| (1, 1, 2)/4 | D4 + A1 + A1 | 64 | ídem |
| (1, 1, 2)/4 | A3 + A3 | 16 | tres sueltos |
| (1, 2, 3)/6 | A2 + D4 | 18 | tres sueltos |
| (1, 2, 3)/8 y (1, 3, 4)/8 | D6; D5 + A1 | 16 | tres sueltos |
| (1, 4, 5)/12 | E6 | 12 | tres sueltos |
| (1, 2, 3)/7 | A6 | 7 | tres sueltos |
| (1, 5, 6)/12 | – | – | no existe sin giro izquierdo |

Las 72 son SL(2,3) × Z3. **SL(2,3) es el grupo tetraédrico binario**, de 24 elementos. Una descripción a mano: los dos planos iguales forman un cuaternión. El giro de 1/6 es multiplicar por un lado por (1 + i + j + k)/2, y las 24 operaciones son multiplicar por el otro lado por las 24 unidades de Hurwitz.

**Sector a sector.**

1. **Sector 0.** Los dos planos de 1/6 dan la pareja. El de 1/3, la suelta.
2. **Sector 1.** Una copia.
3. **Sector 2.** Tres vacíos. La simetría los separa en 2 + 1, sin poner nada: tres puntos dan dos funciones pares y una impar, y el giro distingue pares de impares.
4. **Sector 3.** Una copia de cada clase.

core-bridge había contado «como mucho dos copias iguales». Aquí está la razón.

**Qué parte es nueva.** El propio giro está entre las 72, y sobre los estados que sobreviven equivale a una fase de sus cargas izquierdas. Descontado, quedan 72 ÷ 6 = 12 operaciones: el grupo A4, el del tetraedro. Eso es lo que no se puede leer en las cargas.

**La regla.** *En un término de tres campos, el número de miembros de pareja es par, y si entran dos son las dos copias distintas, combinadas con signo opuesto.*

- La primera mitad **no es nueva**: es el elemento −1, que equivale a una fase de las cargas. Conservar la carga ya la garantiza.
- La segunda mitad sí viene de la simetría: dos dobletes solo dan una combinación que no cambia, la antisimétrica.

La primera mitad y que las copias sean distintas están comprobadas en los términos 0·0·0, 0·3·3, 1·2·3 y 2·2·2 del lado derecho, es decir, para toda cuerda de esta clase:

- 1·2·3 solo usa la suelta del sector 2. Lo mismo 0·3·3 con la del sector 0.
- El signo opuesto y la igual intensidad son teoría de grupos; el programa no calcula coeficientes.

**Qué se vería.**

- Un Q de pareja con un quark suelto y un Higgs suelto: masa prohibida a primer orden. Una familia pesada y dos ligeras es lo natural si las familias se reparten 2 + 1.
- Q de pareja con quark de pareja y Higgs suelto: dos masas **iguales** a nivel árbol. En la naturaleza no las hay, así que esa combinación tiene que faltar o romperse.
- El grupo se conoce en modelos de sabor con reparto 2 + 1 ([Aranda, Carone y Lebed](https://arxiv.org/abs/hep-ph/0002044), leído el resumen). Allí se supone; aquí sale del giro. No he encontrado publicado este origen, pero la búsqueda fue corta.

**Límite importante.** Vale en el punto exacto y sin campos encendidos. Los valores de los campos del vacío la rompen. No la he seguido en M30 ni en M43. No es una familia completa: la pareja y la suelta pueden llevar cargas distintas.

## 4. De las cargas al giro

**Un E8.** Los elementos de orden finito de E8 se leen en su diagrama. Pido que queden SU(3) y SU(2) como fuerzas separadas:

- órdenes 1 a 5: ninguno;
- **orden 6: uno,** el de la hipercarga. Coincide con la unicidad de Astra (R2452), pedida allí por la energía y aquí por las fuerzas;
- orden 7: tres; orden 8: tres. Por eso «el más pequeño» es parte de la hipótesis.

**Los nueve giros con exp(2πiY) en los dos bloques.** El ajuste de energías entre los dos lados lo cumplen los nueve. **No sirve para elegir.** Lo que decide son las potencias que actúan en un solo lado:

| Orden derecho | Potencia sobrante | Qué hace |
|---|---|---|
| 3, 4, 8 | actúa solo a la izquierda | devuelve 480 cargas: E8 × E8 rehecho |
| 7 | ídem, el elemento entero | ídem |
| 12, (1, 4, 5) | la sexta, solo a la derecha | devuelve las 4 supersimetrías |
| 6 | ninguna | – |

1. **Ejemplo con el 3.** Con (1/3, 1/3, 1/3) aparecen 80 cargas nuevas en el sector 3. Las fuerzas suben a E6 × E6 × E6 × SU(3) × SU(3). La fuerza débil ya no queda separada. La operación de orden 2 se ha deshecho sola.
2. **Regla.** Quitadas esas potencias, el orden izquierdo divide al derecho. Si el izquierdo sigue siendo 6, el derecho es 6 o 12.
3. **El 12.** Calculé la cuerda (1, 4, 5)/12. Tiene 692 campos, como la de orden 6. Sus cargas coinciden una a una al intercambiar los SU(2) de los dos bloques y cambiar el signo de todas. También coinciden los niveles con masa: 5760 estados en 1/6 y 19 440 en 1/3. *Numérico; no es una demostración de igualdad a todos los niveles.*
4. **El otro 12,** (1, 5, 6), necesita girar la izquierda y queda fuera de la hipótesis.

**En un solo bloque no funciona.** Con orden 6 no se ajustan las energías. Con (1, 4, 5)/12 sí, pero salen dos supersimetrías y ninguna mano. El elemento tiene que estar en los dos bloques.

**Las dos cuerdas de orden 6.**

*Corrección del 29-12-2026, integración 61 (`core-check`, R11003):* léase «las cuerdas de orden 6 en las redes E6 y A2 + D4».

| | (1, 1, 2)/6 | (1, 2, 3)/6 |
|---|---|---|
| Red derecha | E6 | A2 + D4 |
| Vacío del sector 1 | −1/6 | 0 |
| Campos / sin pareja conjugada | 692 / 612 | 778 / 522 |
| Q sin girar, por origen | **dos planos** | un plano |
| Q × triplete × doblete sin girar | no | **sí** |
| Anomalías, taquión | ninguna | ninguna |

**Dos criterios que eligen la primera:**

- **El de Astra (R2454):** orden 6 y un estado sin masa del sector 1 hecho con un oscilador positivo. Con (1, 2, 3)/6 el vacío ya vale 0 y no hay oscilador. Su hipótesis de orden 6 queda ahora deducida, bajo las mías.
- **El de las copias:** dos Q iguales sin girar piden dos planos de 1/6. La supersimetría fija el tercero: 1/6 + 1/6 = 1/3. No usa el vacío ni el orden. Además gasta tres planos de cuatro, así que queda **como mucho uno** para el espacio: D ≤ 4. El gravitón pide al menos uno. *Simbólico, con esas hipótesis.*

Ninguno de los dos es un hecho medido. Se ven familias repetidas; no se ve si dos Q nacen sin girar.

## 5. ¿Hay razón para el vacío más bajo?

**No.**

1. Todas estas cuerdas tienen energía cero: hay supersimetría. No hay pendiente entre ellas.
2. El vacío del sector 1 ni siquiera es propio de la cuerda. La misma cuerda tiene −1/6 escrita con orden 6 y −1/12 escrita con orden 12.
   *Corrección del 29-12-2026, integración 61 (`core-check`, R11003):* y 0 escrita con (1, 2, 3)/6. Tampoco a orden 6 es una propiedad de la cuerda.
3. A temperatura baja gana quien tenga más campos ligeros. Con la misma izquierda, contando multipletes quirales y vectoriales: 862 con (1, 1, 2)/6, 906 con (1, 2, 3)/6 y 1222 con (1, 1, 1)/3. **Pierde la nuestra.**
4. A temperatura alta el crecimiento de estados lo fija el vacío sin girar, común a todas. No distingue. *Argumento.*

Se retira ese criterio de la ley.

## 6. Los nueve giros, lo que podría medirse

«Escalón» es la separación más fina de niveles que permite el giro. «Índice» es el estado más ligero del sector 1 con índice de espacio. Energías en α′M²/4.

| Giro | Escalón | Índice | Copias iguales por planos | Potencias que dejan quieto un plano interno |
|---|---|---|---|---|
| **(1, 1, 2)/6** | **1/6** | **1/3** | **2 + 1** | la 3 |
| (1, 2, 3)/8 | 1/8 | 3/8 | no | la 4 |
| (1, 4, 5)/12 | 1/12 | 5/12 | no | 3, 6, 9 |
| (1, 2, 3)/7 | 1/7 | 3/7 | no | ninguna |
| (1, 5, 6)/12 | 1/12 | 1/2 | no | las pares |
| (1, 3, 4)/8 | 1/8 | 1/2 | no | las pares |
| (1, 2, 3)/6 | 1/6 | 1/2 | no | 2, 4 y 3 (dos planos) |
| (1, 1, 2)/4 | 1/4 | 1/2 | 2 + 1 | la 2 |
| (1, 1, 1)/3 | 1/3 | 2/3 | 3 | ninguna |

- La última columna dice qué sectores cambian las intensidades de las fuerzas con el tamaño de un plano. No he calculado esas correcciones.
- El escalón real puede ser mayor si la izquierda no llega: la cuerda de orden 12 de arriba tiene escalón 1/6.
- **Lo accesible son las copias y su regla.** Los niveles están en la escala de la cuerda.

## 7. La ley, con esto

1. 24 direcciones: D = 26.
2. Un signo de orden 2 para el electrón: 8 direcciones, D = 10.
3. El quark no cabe en ese lado; el otro conserva 24.
4. Materia distinta de su antimateria a igual mano: 2 direcciones, tres planos, coste 1/6, D = 4.
5. **Nuevo.** Separar color y fuerza débil dentro de un E8 pide el 3 y el 2 juntos, orden 6. Los dos lados dan los mismos pasos: el giro es de orden 6. Con dos copias iguales de Q, es (0, 1/6, 1/6, 1/3), y 1/48 = 1/72 + 1/144.

El paso 5 ya no usa «el vacío más bajo». Usa tres hipótesis: el elemento más pequeño, los dos bloques y las dos copias.

## 8. Correcciones y límites

- **Corrige a core-left:** su paso 5, «el giro menos brusco», no tiene motivo físico y se cambia por el de arriba. Sus nueve giros son nueve descripciones, y al menos dos pueden dar la misma cuerda.
- **Matiza a core-bridge:** 1/72 y 1/144 y la hipercarga van juntos en su cuerda, pero el mismo elemento izquierdo cabe con (1, 2, 3)/6, que no da ese reparto.
  *Corrección del 29-12-2026, integración 61 (`core-check`, R11003):* correcto como suma de energías. En E6 es la misma lista de estados: el reparto 1/72 + 1/144 depende de la escritura.
- Sin girar la izquierda y con un generador. M1 queda fuera.
- «Quitar las potencias de un lado» está calculado para exp(2πiY), exp(4πiY), exp(6πiY), para el orden 12 y para el giro de orden 3. Para los órdenes 4, 7 y 8 lo aplico sin construir la cuerda.
- Para (1, 2, 3)/6 solo he construido la red A2 + D4.
- Las dos cuerdas de orden 6 no son nuestro universo: 18 Q netos en la primera (core-bridge).
- La simetría es del tipo R o de sabor según el elemento. No he fijado sus fases sobre cada campo ni sus anomalías.
- Ejecutado: `core_split.py` con sus nueve opciones, `ruff` sobre ese archivo. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R10880 | The common charge and the plane turned by 1/6 share the vacuum energy -1/24 and not their states; only for (1,1,2)/6 do the other eight units add zero to the class with a space index | symbolic |
| R10881 | The symmetries of the E6 lattice that keep the glue and commute with the turn (1,1,2)/6 form SL(2,3) x Z3, order 72, acting on the inner planes as an irreducible pair plus a single; modulo the turn itself, A4 | symbolic, by complete enumeration |
| R10882 | The three ground states of sector 2 split as 2 + 1 under that group | symbolic |
| R10883 | In every string with this turn and no left turn the number of paired fields in a three-field term is even (already implied by the left charges) and two paired fields enter as the antisymmetric combination; 1·2·3 uses only the single copy of sector 2 | symbolic; numerical check of all massless right states |
| R10884 | Of nine lattice turns, eight exist without a left turn; irreducible pairs of planes appear only for (1,1,2)/6 and (1,1,2)/4, and only the first uses the prime 3 | symbolic, in the lattices listed |
| R10885 | The smallest order of an E8 element that leaves SU(3) and SU(2) as separate simple factors is 6, and that element is unique: exp(2 pi i Y) | symbolic, complete list |
| R10886 | Powers of exp(2 pi i Y) acting on both E8 of the left side alone give back 480 charged gauge bosons | numerical |
| R10887 | With exp(2 pi i Y) in both E8, the turn (1,4,5)/12 gives the string of (1,1,2)/6: same matter up to exchange of the SU(2) and conjugation, same levels up to 1/3; its sixth power alone gives back four gravitini | numerical |
| R10888 | One generator, no left turn, exp(2 pi i Y) in both E8 and forces equal to its centraliser force a right turn of order six: (1,1,2)/6 or (1,2,3)/6 | symbolic argument with numerical inputs |
| R10889 | With that element an untwisted quark doublet needs a plane turned by 1/6; two equal ones and supersymmetry give (0,1,1,2)/6 and D at most 4 | symbolic |
| R10890 | exp(2 pi i Y) in one E8 only fails level matching at order six and gives two supersymmetries and no net matter with (1,4,5)/12 | numerical |
| R10891 | No energetic or thermal reason prefers the lowest twisted vacuum: it depends on the description, and the string of (1,1,2)/6 has fewer light fields than those of (1,2,3)/6 and (1,1,1)/3 | numerical and heuristic |

R10892 a R10899 quedan libres.

**Siguiente paso.** En M30 y M43, marcar cada Q, u y d como de pareja o suelto, y ver si el campo pesado de cada tipo es el suelto y si alguna pareja recibe dos masas iguales. Después, qué campo encendido rompe A4 y a qué orden da masa a la pareja. Es una cuenta corta con datos guardados y daría relaciones sin coeficientes sorteados.

## Nota al integrar (29 de diciembre, integración 60)

- Precisión de `core-pairs` (R10964): «una familia pesada y dos ligeras es lo natural» necesita además que Q y u no vayan los dos en pareja con un Higgs suelto. M43 es el contraejemplo. El reparto lo permite, no lo obliga.
- La lectura de `core-top` (R10928) no necesita el orden 6 para tener 1/72 y 1/144: ya están en la parte de orden 3.

## Nota al integrar (29 de diciembre, integración 61)

- El criterio del oscilador (R2454, de Astra) y el de las dos Q sin girar (R10889) eligen una **escritura** cuando la red es E6, no una cuerda. Las copias iguales sí son de la cuerda. Falta comprobar si la simetría de 72 operaciones aparece también en las otras dos escrituras.
- La igualdad de las tres escrituras no incluye las interacciones.
