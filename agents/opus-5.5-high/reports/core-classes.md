**Decisión en 4D que cambia: para la versión B (con supersimetría en el espacio), el tercer paso se puede contar como «el lado derecho separa fuerza, materia y antimateria; hacen falta tres planos internos, y con cuatro ya no hay fuerzas». D = 4 sale de ahí. Para la versión A (sin supersimetría) las clases existen y son exactas en M50, pero no escogen D = 4.**

**Veredicto: ley parcial. «Seis clases = espín × materia» es cierto en D = 4 y falso como origen de la operación de orden seis de la versión B. No da −1/6, 1/72 ni 1/144.**

> **Nota del 30 de diciembre de 2026, integración 71.** La pregunta que quedaba abierta, qué obliga al 2 de la operación 2 × 3, tiene respuesta: nada de lo observado que se ha probado. Es una elección, útil para que un solo up pese mucho (R12053, `core-second2`).

> **Nota del 30 de diciembre de 2026, integración 72.** 8 = 2 + 3 + 3 cuenta polarizaciones de la cuerda madre. No identifica estados físicos entre sí: el flujo espectral cambia también el peso ([revisión independiente de Astra, R8391](https://github.com/Eianex/4d-strings/issues/1118)). El 3 cuenta planos y no es el giro de un tercio (R12190).

# core-classes: el 2 separa bosón de fermión y el 3 materia de antimateria. ¿Es esa la ley?

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12020 a R12034, solo propuestas. Rama `opus-5.5-high/core-classes`. Un autor, sin revisar, a nivel árbol. Programa: [core_classes.py](../scripts/core_classes.py), tres segundos, fracciones exactas; salida en [core_classes.txt](../data/core_classes.txt). Las piezas de teoría de grupos son conocidas; no presento nada como nuevo.

## 1. En una página

**El punto de partida.** El lado derecho de la cuerda tiene 8 direcciones libres. Llamo n al número de planos internos, de dos direcciones cada uno. El espacio se queda con 8 − 2n, y D = 10 − 2n. Una partícula lleva a la derecha dos etiquetas:

- **El signo de espín.** Bosón o fermión. Son 2 posibilidades.
- **La carga interna q.** Dice cómo gira la partícula cuando giran a la vez los n planos.

**La cuenta, en una línea.** Los 8 estados bosónicos sin masa se reparten así:

        8 = (8 − 2n)  +  n  +  n
            fuerzas     q=+1  q=−1

Con supersimetría en el espacio, q solo tiene sentido salvo múltiplos de n (`core-gauge2d`). Voy subiendo n:

1. **n = 1, D = 8.** Todo es el mismo resto. La materia se confunde con las fuerzas.
2. **n = 2, D = 6.** +1 y −1 son el mismo resto. La materia se confunde con la antimateria.
3. **n = 3, D = 4.** 8 = 2 + 3 + 3. Tres restos distintos: fuerza, materia, antimateria.
4. **n = 4, D = 2.** 8 = 0 + 4 + 4. **No queda ningún estado para las fuerzas ni para la gravedad.**

**El 3 es a la vez el mínimo y el máximo.** Menos planos no separan la materia de la antimateria. Más planos dejan el mundo sin luz ni gravedad. Son dos hechos observados, y juntos solo dejan n = 3. *Simbólico, a mano; con supersimetría en el espacio.*

**Los tres pasos, para contarlos de seguido.** En cada paso se multiplica el número de clases del lado derecho:

1. **1 clase.** Solo posiciones que vibran. D = 26.
2. **1 × 2 clases.** El 2 es el espín: bosón o fermión. D = 10.
3. **1 × 2 × 3 clases.** El 3 es la carga: fuerza, materia o antimateria. D = 4.

**Por qué no hay cuarto paso.** El siguiente sería n = 4, y ahí la clase de las fuerzas se queda vacía.

**Lo que esta frase no dice.** El 26 y el 10 no salen de contar clases: salen del precio de la superficie (`core-gauge2d`). Solo el paso de 10 a 4 sale de las clases, y pide supersimetría.

**Qué pasa sin supersimetría.** En M50 he hecho la lista completa. Cada estado izquierdo va con una sola clase, sin gemelos. Pero fallan dos cosas:

- **Primer estado que rompe «clase 0 = fuerzas»:** el fermión derecho (½; ½, ½, ½). En M50 son 88 fermiones con carga que no son compañeros de ninguna fuerza. Vienen siempre con las dos manos.
- **La clase ya no escoge D.** Sin supersimetría hay una cuerda de D = 4 con media vuelta en los tres planos. Su operación separa materia de antimateria con **cuatro** fases, no con tres. Es el contraejemplo al «hace falta un 3».

| Enunciado | Tipo | Límite o contraejemplo |
|---|---|---|
| Cuerda heterótica: el lado derecho tiene 8 direcciones | IMPUESTO | – |
| Supersimetría en el espacio (solo versión B) | IMPUESTO | sin ella, la media vuelta triple y D = 8 |
| Hay fuerzas que viajan (luz, gravedad) | OBSERVADO | quita n = 4 |
| A igual mano, materia y antimateria llevan cargas distintas | OBSERVADO | medido en 4D |
| n = 3, D = 4 | **DEDUCIDO** de las cuatro filas | supone D par |
| En D = 4 las clases derechas son 2 × 3 = 6, todas ocupadas | **DEDUCIDO** | con el signo de M50 hay una etiqueta más: 12 |
| Un tercio de vuelta en los tres planos mide las seis de una vez | **DEDUCIDO** | es la mitad derecha de M50 |
| La operación de orden seis de la versión B mide las seis | **FALSO** | mide el 3; su 2 es otro |
| 24 ÷ [(1 + 2)(1 + 3)] = 2 sale de las clases | **FALSO** | sale 8 − 6 = 2 |
| 1/72 y 1/144 miden clases | **FALSO** | son partes de las maneras de cerrar |

## 2. Seis clases, a mano (R12020 a R12022)

**La etiqueta.** Un estado derecho tiene cuatro números, r = (r₀; r₁, r₂, r₃). El primero es el espín en el plano del espacio. Los otros son los giros internos. Con n planos:

- q = suma de los n números internos.
- c = q − n × r₀, contado módulo n.

El segundo término es una corrección para que un bosón y su compañero lleven el mismo c. La supercarga tiene r = (½; ½, ½, ½): c = 3/2 − 3/2 = 0. La definición de c no necesita que haya supersimetría.

**Los 16 estados sin masa en D = 4.**

| Estado | r₀ | q | c | Cuántos |
|---|---|---|---|---|
| Fuerzas y gravedad | ±1 | 0 | 0 | 2 |
| Escalares | 0 | +1 | +1 | 3 |
| Escalares conjugados | 0 | −1 | −1 | 3 |
| Fermiones | +½ | −½ | +1 | 3 |
| Fermiones conjugados | −½ | +½ | −1 | 3 |
| Fermiones de clase 0 | ±½ | ±3/2 | 0 | 2 |

Es 2 + 3 + 3 para los bosones y 2 + 3 + 3 para los fermiones. En grupos: c distingue el triplete de SU(3), el antitriplete y el singlete. SU(3) es aquí el grupo que gira los tres planos, no el color. El 3 no es equivalente a su conjugado. **En SU(2) el doblete sí lo es. Ese es todo el contenido de «tres es el primero».**

**¿Las mide un solo giro?** Pruebo el giro de 1/n de vuelta en los n planos. Su fase es q ÷ n, que se puede escribir

        fase = c ÷ n + (½ si es fermión)

Repetido n veces da n vueltas enteras. Cada vuelta entera cambia el signo de un fermión, así que sale (−1)ⁿ.

| n | D | Clases (espín, c) | Fases distintas del giro | ¿Un solo giro las mide? |
|---|---|---|---|---|
| 1 | 8 | 2 × 1 | 2: el signo | sí, pero solo es el espín |
| 2 | 6 | 2 × 2 | 2 | **no**: hacen falta dos operaciones |
| **3** | **4** | **2 × 3** | **6: 0, 1/6, 1/3, 1/2, 2/3, 5/6** | **sí** |
| 4 | 2 | sin espín | 4 | no |

**El bonito detalle de n = 3:** tres vueltas de un tercio dan tres vueltas enteras, y tres es impar. **El signo del paso 2 está dentro del tercio del paso 3.** Aviso: esto vale para (1, 1, 1)/3. El giro (1, 1, −2)/3 mueve igual las posiciones, no lleva el signo y conserva supersimetría. Cuál se toma es parte de lo impuesto. Con n = 2 las cuatro clases forman un 2 × 2, que no es cíclico.

**Las fases en D = 4.** Fuerzas 0. Escalares ±1/3. Materia fermiónica ±1/6. Fermiones de clase 0, 1/2. Ese 1/6 es una **fase**. No es la energía 1/6 de la ley ni la hipercarga 1/6 del quark. No he encontrado nada que los una.

**¿Exactamente seis?** Sí, para los estados que tiene la versión B. M50 tiene además cuerdas cerradas con el signo. Traen el otro espinor, de manos opuestas. Son 2 × 2 × 3 = 12 clases, con 9 ocupadas sin masa. Ese 12 no es el (1 + 2) × (1 + 3): en el paso 2 las clases serían 2 × 2 = 4 y las maneras son 3.

## 3. M50, estado por estado (R12023 a R12025)

El programa rehace el espectro y da lo publicado: 84 fuerzas, 896 fermiones y 369 + 9 escalares.

| Cuerda cerrada | Clase 0 | Clase +1 | Clase −1 |
|---|---|---|---|
| sin girar | 84 fuerzas, gravedad, **88 fermiones de cada mano** | 252 fermiones, mano +; 243 escalares | 252, mano −; 243 |
| con signo | **88 fermiones de cada mano** | 252, mano − | 252, mano + |
| un tercio | – | 108, mano +; 135 escalares | – |
| dos tercios | – | – | 108, mano −; 135 |
| signo y un tercio | – | 108, mano − | – |
| signo y dos tercios | – | – | 108, mano + |

*Numérico, exacto. Los escalares conjugados cuentan en la otra clase.*

**Pregunta 1: ¿cada estado cae en una sola clase?** Sí. Los 766 lados izquierdos distintos llevan una sola clase cada uno.

**Pregunta 2: ¿algún estado de materia tiene gemelo de clase opuesta con el mismo lado izquierdo?** Ninguno.

**Qué sustituye a «q es lo mismo que q − n».** La propia operación. La regla de proyección exige que las fases de los dos lados se compensen. A la derecha la fase del tercio es c ÷ 3. Así que **la clase derecha es una fase del lado izquierdo, y un mismo lado izquierdo solo puede tener una**. En las cuerdas giradas m tercios, los estados sin masa tienen c = m, y sus cargas izquierdas están en redes que no se tocan. *A mano; el programa lo confirma.*

Hay una diferencia importante con el caso supersimétrico:

- Con supersimetría, «q igual a q − n» **vale para cualquier interior** y por eso escoge n.
- Sin ella, la clase es la fase de una operación **elegida**. Clasifica, pero no escoge nada.

**Qué falla.**

1. *Clase 0 no es «fuerzas».* Son 88 + 88 fermiones de cada mano, con carga. Ocupan el sitio de los compañeros de las fuerzas sin serlo. La clase 0 es su propia antipartícula, así que su contenido izquierdo siempre viene con sus opuestos. **Lo que sobrevive es: todo fermión de una sola mano tiene clase ±1.**
2. *La clase ya no fija la mano.* Con clase +1 hay 360 fermiones de mano + y 360 de mano −, con cargas izquierdas distintas. La mano la fijan la clase **y** el signo de la cuerda. En la versión B basta la clase. Esto limita R12009.
3. *Con masa.* Una vibración interna derecha también gira. Desde el primer nivel con masa hay que usar la fase total del giro, no solo q. Con esa corrección la regla sigue siendo exacta.

**Interacciones de tres campos.** Las clases suman 0 módulo 3. En fermión–fermión–escalar los q suman cero y las dos manos son iguales, así que la suma de c es ∓3. *A mano.*

*Alcance:* cuento cargas completas de M50. Tras romper sus fuerzas, un quark puede encontrar un espejo entre otras cargas. Eso ya ocurre en `core-m50`: 4 Q y 1 espejo.

## 4. El rival que tumba «hace falta un 3» (R12026, R12027)

**Media vuelta en los tres planos.** Es la cuerda de orden 4 de `core-tension` y `core-chain`: D = 4, sin supersimetría ni taquión. Repetida da el signo, igual que el tercio.

| | Fuerzas | Escalares | Fermiones, mano + | Fermiones, mano − |
|---|---|---|---|---|
| Un tercio | 0 | 1/3 y 2/3 | 5/6, y 1/2 el de clase 0 | 1/6, y 1/2 el de clase 0 |
| **Media vuelta** | 0 | 1/2 | **3/4** | **1/4** |

- **Separa los fermiones de materia y antimateria.** En el sector sin girar cada lado izquierdo lleva una sola mano: 256 de 256.
- **No usa clases módulo 3.** En 374 de los 484 lados izquierdos conviven dos valores de c. Por ejemplo, q = 3/2 y q = −1/2.
- **No separa los escalares.** El escalar y su conjugado tienen la misma fase, 1/2.

*Numérico, solo el sector sin girar.* Las cuatro clases son 0, 1/4, 1/2 y 3/4: un 4, no un 2 × 3. Lo que la quita es la supersimetría, o contar copias impares con los límites de `core-chain`.

**¿Basta con pedir que también los escalares se distingan?** Quita la media vuelta, pero no trae el 3. Un escalar y un conjugado comparten fase solo si dos ángulos suman una vuelta entera. Si ningún plano gira media vuelta, siempre puedo orientar los planos para que todos los ángulos estén entre 0 y 1/2, y entonces nunca la suman. (1, 1, 1)/4 pasa, y un plano solo con 1/3 también. **Lo que hace la supersimetría es fijar la orientación:** pide a₁ + … + aₙ = 0. Con dos planos eso obliga a a₁ + a₂ = 0 y los mezcla siempre. Con tres, a₁ + a₂ = −a₃, que no es cero si el tercero gira. *A mano (R12034).* Es otra demostración corta de por qué n = 2 falla y n = 3 no.

**Y en D = 8.** Un tercio de vuelta en un solo plano ya da tres fases, 0 y ±1/3, y ahí la antipartícula tiene la mano contraria. Así que las fases módulo 3 tampoco escogen D. D = 8 cae por otra razón: los quarks observados darían una inconsistencia (R8220 y `core-audit`, 2.3).

**En D = 6** un tercio en dos planos también da tres fases, pero las dos manos no distinguen: `core-chain` cuenta 784 y 784, sin diferencia.

**Conclusión para la versión A.** D = 4 sigue saliendo por el camino de `core-audit`: la mano de la antipartícula. Las clases describen el resultado y no lo causan.

## 5. La operación de orden seis de la versión B es otra (R12028)

La versión B gira (1, 1, 2)/6. Con los signos que conservan la supercarga es (1, 1, −2)/6. Miro cada parte sobre los estados sin masa:

| Parte | Clase 0 | Clase +1 | Clase −1 | Qué mide |
|---|---|---|---|---|
| g² (orden 3) | 0 | 1/3 | 2/3 | **exactamente la clase c** |
| g³ (orden 2) | 0 | 0 y 1/2 | 0 y 1/2 | si el plano es de la pareja o el suelto |
| g entera | 0 | 1/6 y 2/3 | 1/3 y 5/6 | las dos cosas |

- **El 3 es el mismo en las dos versiones.** La parte de orden 3 de M50 y g² dan la misma fase en los 16 estados.
- **El 2 es distinto.** En M50 es el signo de espín. En B, g³ da lo mismo a un bosón y a su compañero: no puede ver el espín. Ve «dos planos iguales y uno suelto».

**Respuesta estricta: el 2 × 3 de la operación de B no es el 2 × 3 de las clases.** Comparten el 3. Las seis clases existen en B, pero su 2 lo cambia la supercarga y no lo mide ninguna operación. Coincide con `core-two-one`: ese 2 reparte copias, no espín.

## 6. La aritmética del propietario (R12029, R12030)

**Qué se sigue de las clases.** Las direcciones que quedan quietas son la media de las fases del giro sobre las 8:

- Tercio en tres planos: (8 − 1 − 1) ÷ 3 = 2.
- Es 8 − 2 × 3 = 2. Es decir, D − 2 = 8 − 2n, y nada más.

**Qué no se sigue.** Los (1 + 2) × (1 + 3) = 12 cuentan maneras de cerrar la cuerda. El 24 es del lado izquierdo. Para dividir 24 entre 12 hace falta que ninguna cuerda girada empiece bajo cero a la izquierda, la condición «Cero» de la versión A. M56 y M30 no la cumplen.

**¿Coinciden las dos cuentas solo en el 3?** Las comparo:

| n | 8 − 2n | 24 ÷ maneras, con el signo y un orden n | ¿Igual? |
|---|---|---|---|
| 0 | 8 | 24 ÷ 3 = 8 | sí |
| 1 | 6 | 24 ÷ 3 = 8 | no |
| 2 | 4 | 24 ÷ 6 = 4 | **sí** |
| 3 | 2 | 24 ÷ 12 = 2 | sí |

Para n primo impar la igualdad es 8 ÷ (1 + n) = 8 − 2n, que da n × (3 − n) = 0. Parece señalar el 3. **El n = 2 lo estropea**, porque un 2 repetido multiplica por 2 y no por 1 + 2. Es una coincidencia que no uso.

**¿Qué miden entonces 1/72 y 1/144?** En las clases, nada. En M50 son lo que decía `core-share`:

- 1/72 es la parte de una dirección del espacio en las cuerdas cerradas con el signo solo. Son 2 maneras.
- 1/144 es su parte en las cuerdas sin girar. Es 1 manera.

Un tipo de cuerda cerrada no es una clase de partícula. Las cuerdas sin girar de M50 ya contienen los tres valores de c. Y los números no casan: las maneras son 6, 3, 2 y 1; las clases con fase de orden 6, 3, 2 y 1 son 2, 2, 1 y 1. La energía −1/6 tampoco aparece: las clases son restos, no energías.

## 7. ¿Por qué tomar n = 3 y no preguntar por n = 4? (R12031)

La condición «queda al menos un plano transversal» se puede cambiar por otra con contenido: **existen las fuerzas**. En n = 4 los 8 estados bosónicos derechos son 4 + 4, todos de clase ±1. Falta el de clase 0. Sin él no hay fotón, ni gluón, ni gravitón que viaje.

No es más fuerte que antes. En dos dimensiones ninguna fuerza tiene ondas, y las dos frases dicen lo mismo. Lo que gana es que ya no parece una regla puesta a mano: es un hecho observado.

**Lo que sigue impuesto.**

1. La cuerda heterótica, con la supercuerda a la derecha.
2. La supersimetría en el espacio, si se quiere que las clases escojan D. No está observada.
3. D par. En D impar no hay manos.
4. Nada de esto da el orden 2 × 3 de la operación, el −1/6 ni las tres familias.

## 8. Correcciones

- **A `core-gauge2d`, R12009 y apartado 8:** «la carga interna fija la mano» vale con supersimetría. Sin ella hace falta también el signo de la cuerda.
- **A la parte 70 del LEAD:** «el 3 separa materia de antimateria» es correcto. «Hace falta un 3» solo con supersimetría.
- **A `core-mode`, apartado 5:** sus tres clases W, A y Ā son las de aquí. «W es la fuerza» falla en M50: ahí la clase 0 incluye 176 fermiones de cada mano.
- **Al encargo, punto 2:** D = 6 es 2 × 2, como se decía. No es una sola operación.
- **A `core-join`:** «el orden 3 es el primero que puede» se entiende contado sobre los espinores, como ya avisó `core-audit`. La media vuelta triple tiene orden 4 ahí.

## 9. Límites

- La igualdad de clases en M50 es para la cuerda sin líneas de Wilson. Con líneas el argumento de las fases sigue en el sector sin girar; no he hecho la lista.
- De la cuerda de media vuelta solo he hecho el sector sin girar. Que no tenga taquión lo tomo de `core-tension`.
- La versión B está comprobada en los 16 estados derechos sin masa, no en el espectro de M56.
- Usa la misma observación de siempre, medida en 4D: une hechos, no explica por qué el mundo es así.
- Ejecutado: `core_classes.py` entero y `ruff` sobre él. Ni pytest ni Lean. No he abierto literatura nueva.

## 10. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R12020 | With n inner planes the label c = q - n r0 mod n is defined on the whole right weight lattice, needs no supersymmetry and is the n-ality of SU(n); in D = 4 the massless right states are 2 + 3 + 3 bosons and 2 + 3 + 3 fermions | symbolic; checked by code |
| R12021 | The right classes (spin sign, c) form Z2 in D = 8, Z2 x Z2 in D = 6 and Z2 x Z3 = Z6 in D = 4, all six occupied by massless states | symbolic; checked by code |
| R12022 | A turn by 1/n in the n inner planes has phase c/n + F/2 and its n-th power is (-1)^(nF): for n = 3 the turn (1,1,1)/3, of order six on spinors, measures all six classes and contains the sign of step two (the supersymmetric form (1,1,-2)/3 does not); for n = 2 no single turn does | symbolic; checked by code |
| R12023 | In M50 each of the 766 massless left sides carries a single class, and none appears with two classes, because the right class is minus the left phase of the third | numerical, exact; symbolic argument |
| R12024 | In M50 class 0 is not the forces alone: 88 + 88 charged fermions of each hand, right weight (1/2;1/2,1/2,1/2), sit in it, always two-handed; every one-handed fermion has class +1 or -1 | numerical, exact |
| R12025 | Without spacetime supersymmetry the class does not fix the hand: in M50 class +1 has 360 fermions of each hand, told apart by the sign sector; limits R12009 | numerical, exact |
| R12026 | Counterexample to 'a 3 is needed' without supersymmetry: the half turn in three planes separates matter fermions from antimatter with phases 1/4 and 3/4, mixes classes modulo 3 and does not separate scalars | numerical, unturned sector; tachyon-freedom from core-tension |
| R12027 | Without supersymmetry classes modulo 3 do not select D = 4: a third of a turn gives three phases in D = 8 and D = 6 as well | symbolic |
| R12028 | In version B the order-3 part of (1,1,-2)/6 measures exactly the class c, while its order-2 part is blind to spin and tells the pair of planes from the single one: its 2 x 3 is not the 2 x 3 of the classes | symbolic; checked by code |
| R12029 | The classes give only D - 2 = 8 - 2n; 24/12 = 2 needs the left side and the condition Zero, and the agreement of both counts at n = 0, 2 and 3 is not a selection of 3 | symbolic |
| R12030 | 1/72 and 1/144 measure ways of closing (sign alone, unturned) and not classes of particles; the unturned sector of M50 holds all three classes | symbolic and numerical |
| R12031 | With spacetime supersymmetry n = 3 is the only case with carriers of force (excludes n = 4, 8 = 0 + 4 + 4) and matter different from antimatter (excludes n = 1, 2); even D | symbolic, two observed inputs, uses R12007 |
| R12032 | Three-field terms conserve c modulo 3 | symbolic |
| R12034 | Asking that scalars also differ from their conjugates only forbids half-turned planes and selects neither n nor 3; the supercharge does, because a1 + ... + an = 0 forces a1 + a2 = 0 for n = 2 and a1 + a2 = -a3, not zero, for n = 3 without still planes | symbolic |
| R12033 | Verdict: step three as '2 x 3 right classes, hence D = 4' is a conditional law for version B, a description for version A, and gives neither the order six of the operation nor -1/6 | verdict |

R12035 a R12039 quedan libres.

**Mapa.** Vía «tres planos, tres clases»: **abierta** y recomendada para contar el paso 10 → 4 de la versión B. Vía «el 2 × 3 de la operación son las clases»: **apartada** en B; en M50 es cierta. M50 no cambia: descartada como nuestro mundo, útil como control.

**Siguiente paso.** No hace falta otro cálculo en esta vía. La hipótesis que hace el trabajo en la versión B es la supersimetría en el espacio, y nada de lo mirado la sustituye. La pregunta que queda para la ley es otra: qué obliga al **segundo 2** de la versión B, el que separa la pareja de planos del plano suelto. Las clases no lo dan: (1, 1, −2)/3 solo ya tiene las seis. El primer control a mano es comparar, en la misma red de partida, qué se pierde al usar g² en lugar de g: fuerzas que quedan, hipercarga y número de copias.
