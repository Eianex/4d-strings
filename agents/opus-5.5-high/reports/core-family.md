**Decisión en 4D que cambia: el contenido de una familia deja de elegirse. Con color y fuerza débil a nivel 1, k_Y entre 1 y 8/3 y cargas enteras, la materia con mano solo puede venir en familias completas del Modelo Estándar. Queda libre cuántas. Y el 5/3 no hace falta: basta con que exista el electrón y con que k_Y sea menor que 8/3.**

**La letra pequeña, primero.**

- La frase vale para cargas enteras. **Con cargas fraccionarias falla:** hay conjuntos con mano que no son familias y que caben en la cuerda. Los quita la observación, no las matemáticas.
- Que las anomalías fijen una familia es de libro. Aquí solo se junta con el tope de energía de la cuerda. No reclamo novedad.
- Las cuerdas guardadas **no** son una prueba independiente. El programa que les buscó la hipercarga ya exigía tres familias exactas.

# core-family: ¿da la ley el contenido de una familia?

> **Nota del 30 de diciembre de 2026, integración 79.** **CORRECCIÓN** (R12967, `core-places`): el número de dobletes débiles tiene que ser par. Los ejemplos de medias cargas (9) y de sextos (3) solo valen duplicados, y z es par en n_L = n_Q − 2z. La conclusión no cambia.

> **Nota del 30 de diciembre de 2026, integración 74.** El ejemplo de nivel 2 (dos familias de quarks y un sextete) es correcto, pero tiene 48 piezas y no es el menor: el mínimo tiene 17 (R12423, `core-levels`).

> **Nota del 30 de diciembre de 2026, integración 73.** La frase de la familia única necesita una condición más, «sin ninguna fuerza oculta que ate»: Astra da un contraejemplo sin ella (su [R8392](https://github.com/Eianex/4d-strings/issues/1124)), solo para 5/3 ≤ k_Y < 8/3, que desaparece con tres Q y tres L netos. El título registrado de R12240 ya la lleva. En §5, el electrón ligero no es una hipótesis aparte: sale (R12286).

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. CORE-77. IDs R12240 a R12251, solo propuestas. Rama `opus-5.5-high/core-family`. Un autor, sin revisar por otro modelo. Programa: [core_family.py](../scripts/core_family.py), fracciones exactas, menos de un minuto. Salida: [core_family.txt](../data/core_family.txt) y [core_family.json](../data/core_family.json).

**Palabras.** *Mano*: sentido de giro respecto al movimiento. *Número neto*: partículas zurdas de una clase menos zurdas con las cargas opuestas; lo que no se cancela no puede ganar masa sin ayuda del Higgs. *Nivel*: cuántas copias de la fuerza básica forman la nuestra; aquí, una. *k_Y*: lo mismo para la hipercarga Y; 5/3 es el valor de SU(5). *Carga libre*: la carga eléctrica que queda tras atar el color con quarks. *Q, L*: los dobletes de quarks y de leptones. *u, d, e*: las partes sin fuerza débil. *X*: triplete de color, doblete débil, Y = −5/6.

## 1. Resultado

| Qué | Estado |
|---|---|
| Color, fuerza débil e hipercarga a nivel 1; espacio de 4D con materia con mano | IMPUESTO |
| Cargas libres enteras en la materia con mano | IMPUESTO aquí; OBSERVADO en toda la materia vista |
| Fotón sin masa, electrón ligero, ninguna partícula cargada sin masa | OBSERVADO |
| k_Y menor que 8/3 | IMPUESTO; las fuerzas medidas piden de 1,25 a 1,45 |
| La lista de clases posibles | DEDUCIDO de lo anterior, *exacto* |
| n_X = 0 y n_Q = n_u = n_d = n_L = n_e | **DEDUCIDO**, *exacto y a mano* |
| Cuántas familias, y las masas | **libre** |

**Lo primero que falla:** las cargas fraccionarias con mano (sección 4).

## 2. La cuenta a mano

**Paso 1. Qué cabe.** Una partícula sin masa cumple por la izquierda −1 + peso + vibraciones = 0. Su peso no pasa de 1.

        peso = 1/3 si tiene color + 1/4 si siente la fuerza débil + Y² / k_Y + lo oculto

A nivel 1, con carga libre entera y k_Y = 5/3, caben siete clases: neutro, e, L, d, u, Q y X. X cabe justo, con peso 1. He rehecho la lista y coincide con R12220.

**Paso 2. Qué debe sumar cero.** Son las cinco anomalías. Cuento todo en partículas zurdas; por eso u, d y e entran como antipartículas.

1. Color al cubo: 2 n_Q + 2 n_X − n_u − n_d = 0
2. Color² × Y: 2 n_Q/6 − 10 n_X/6 − 2 n_u/3 + n_d/3 = 0
3. Débil² × Y: 3 n_Q/6 − 15 n_X/6 − n_L/2 = 0
4. Gravedad² × Y: n_Q − 5 n_X − 2 n_u + n_d − n_L + n_e = 0
5. Y al cubo: n_Q/36 − 125 n_X/36 − 8 n_u/9 + n_d/9 − n_L/4 + n_e = 0

**Paso 3. Quito las familias.** Una familia completa cumple las cinco. Resto n_Q de ellas y me quedo con lo que sobre: ahora n_Q = 0 y llamo x a n_X.

- De 1 y 2: n_u = −x, n_d = 3x.
- De 3: n_L = −5x.
- De 4: n_e = −5x.
- En 5 queda (−125 + 32 + 12 + 45 − 180) x / 36 = **−6x = 0**.

Luego x = 0 y no sobra nada. **Es la única solución.** Lo que decía el coordinador es correcto.

**Dos detalles útiles.**

- Con X en la lista hacen falta las cinco ecuaciones. Quitando cualquiera aparece un conjunto con X.
- Sin X (k_Y menor que 5/3) bastan cuatro, cualesquiera.

### El mismo resultado por un camino más físico

En lugar de cinco ecuaciones, uso un hecho: *no hay ninguna partícula cargada sin masa*. Con el color y el electromagnetismo enteros, cada carga zurda necesita su pareja diestra.

1. X tiene una parte de carga −4/3. Nada más en la lista la tiene. Luego n_X = 0.
2. Carga 2/3: n_Q = n_u. Carga −1/3: n_Q = n_d. Carga −1: n_L = n_e.
3. Quedan dos piezas sueltas: quarks completos y leptones completos.
4. **Una sola ecuación las une**, la 3: tres colores × (1/6) = 1 × (1/2). Un quark completo pide un leptón completo.

La regla del paso 4 es general. Un doblete de hipercarga y, junto a los dos singletes que el Higgs le empareja, solo aporta a las anomalías (número de colores) × y. Las dos de color y la de gravedad se anulan solas. La de Y al cubo repite la misma cuenta: 2y³ − (y + 1/2)³ − (y − 1/2)³ = −(3/2) y.

## 3. Quién escapa de la lista (revisión de R12220 y R12222)

**R12222 se sostiene.** Lo he rehecho así:

1. A nivel 1 un octete de color, o un triplete débil, solo sale de la corriente de la propia fuerza. Ya pesa 1. A la izquierda no cabe nada más.
2. Si es un escalar, a la derecha queda un campo solo, de peso 1/2. Un campo así es un fermión libre, compañero de una dirección interna quieta.
3. Multiplicado por el fermión del espacio da una operación que cambia la mano y no toca las cargas de la izquierda. Cada partícula tendría gemela de la otra mano.
4. Si es un fermión, a la derecha queda la corriente de la supersimetría. Entonces hay gravitino, y con materia con mano solo uno: un gluino y un wino.

No afecta al resultado: octetes y tripletes sin hipercarga son iguales a su antipartícula y no pueden tener número neto.

| Escapa de la lista | ¿Rompe la conclusión? |
|---|---|
| Nivel 2 o más | **sí**, sección 4 |
| Partículas atadas por una fuerza oculta | no para las elementales; las anomalías cuentan las elementales |
| Valores grandes de los campos | no: el número neto no cambia mientras color, débil e Y sigan enteros |
| Cargas fraccionarias | **sí**, sección 4 |
| Neutros (neutrinos diestros) | su número no lo fija nada de esto |

## 4. Las hipótesis, una a una

| Quito | Contraejemplo | ¿Lo salva la observación? |
|---|---|---|
| Y sin anomalía (Green-Schwarz) | una X, dos antielectrones, cuatro antiquarks d, dos quarks u y siete dobletes de Y = +1/2, todos zurdos | **sí**: Y tendría masa y no habría fotón |
| Tope de energía | un quark de cargas 5/3 y 2/3, y siete familias de leptones | sí: con 3 y 3 no cuadra, y no se ve |
| Cargas enteras | cuatro ejemplos abajo | sí, con matices |
| Nivel 1 | dos familias de quarks y un sextete de color, sin leptones | sí |
| k_Y = 5/3 | ninguno entre 1 y 8/3 | no hace falta |

**Green-Schwarz.** Una fuerza anómala puede salvarse si color, débil, Y y gravedad fallan en proporción fija. Hay entonces un segundo conjunto, con suma de hipercargas 12. Esa fuerza gana masa. Como el fotón no la tiene, las cinco ecuaciones valen. La normalización está comprobada con la carga anómala de M43: 200, 200 y 200.

**Nivel 2.** Con niveles (2, 2, 10/3) caben 17 clases y 12 conjuntos independientes. El más corto que he encontrado: dos familias de quarks y un doblete sextete con sus singletes, sin ningún leptón. Su peso mayor es 69/80. La frase de la familia única **no vale para M51 ni M55**.

### Cargas fraccionarias con mano

Llamo *multiplete y* a un doblete de hipercarga y con los dos singletes que el Higgs le empareja. Puede ganar masa como el top. Todos estos caben con 5/3 y anulan las cinco sumas.

| Unidad | Ejemplo | Peso mayor |
|---|---|---|
| 1/2 | dos familias de quarks y un multiplete de quark y = −1/3, sin leptones | 3/4 |
| 1/3 | una familia de quarks y un multiplete de quark y = −1/6, sin leptones | 3/5 |
| 1/4 | un multiplete de quark y = −1/12 y uno de leptón y = 1/4 | 47/80 |
| 1/6 | un multiplete de quark y = 0, él solo | 7/12 |

**¿Están excluidas?** Hay dos casos.

1. *Dejan algo cargado sin masa.* Excluidas en lo esencial. Una partícula sin masa de carga 1/2, sin color ni fuerza débil, sumaría 8,9 MeV a la anchura del Z. LEP mide 2495,2 ± 2,3 y el Modelo Estándar da 2496,5 ± 1,5 ([hep-ex/0509008](https://arxiv.org/abs/hep-ex/0509008), tabla abierta). Para cargas de 1/4 o menos el Z no basta; harían falta las búsquedas de cargas pequeñas, que no he revisado.
2. *Ganan masa del Higgs.* Pesan como mucho unos cientos de GeV. Un multiplete con color multiplicaría por unas nueve la producción del Higgs con gluones (*estimación*). ATLAS mide 1,05 ± 0,06 veces lo esperado ([arXiv:2207.00092](https://arxiv.org/abs/2207.00092)). Una cuarta familia corriente quedó excluida a 5,3 sigmas ([arXiv:1209.1101](https://arxiv.org/abs/1209.1101)). CMS excluye cargas de 1/3 a 0,9 hasta 640 GeV en su modelo de producción ([arXiv:2402.09932](https://arxiv.org/abs/2402.09932)). *No es una prueba:* con varios Higgs, o con una fuerza oculta que las ate, habría que rehacer la cuenta.

**Una regla útil para nuestras cuerdas.** Todas las guardadas con 5/3 solo tienen medias cargas. Si nada cargado queda sin masa, ahí el único multiplete nuevo es y = −1/3. Sea z su número:

        n_L = n_Q − 2z

Con tres familias de quarks y tres de leptones, z = 0. **Contar tres y tres ya prohíbe las medias cargas con mano.** Vale hasta k_Y = 49/24. En tercios, cuartos y sextos no basta con contar.

## 5. ¿Qué k_Y hace falta?

La X y las demás van entrando al subir k_Y. La regla es siempre peso ≤ 1.

| k_Y desde | Entra | ¿Familia única? |
|---|---|---|
| 2/3 | u (Q, d y L ya cabían) | no hay materia con mano posible |
| **1** | **e** | **sí** |
| 5/3 | X | sí: la anulan las anomalías |
| **8/3** | triplete de carga −4/3 | **no**: X encuentra pareja |
| 3 | doblete de cargas 1 y 2 | no |
| 4 | carga 2 | no |

1. **De 1 a 8/3, sin incluir el 8/3, la conclusión es la misma.** De 1 a 5/3 la lista es exactamente la del Modelo Estándar más el neutro, sin X.
2. **El 5/3 no aporta nada aquí.** Es justo el punto donde X empieza a caber.
3. **La hipótesis débil** es: el electrón existe como partícula ligera de la cuerda (k_Y ≥ 1) y k_Y < 8/3.
4. **¿Por qué menor que 8/3?** Las fuerzas medidas, llevadas a la escala de la cuerda, piden 1,25 con lo conocido y de 1,33 a 1,45 con supercompañeras (*numérico, un lazo*). Materia extra puede moverlo; no es una deducción.
5. **Desde 8/3** aparece un segundo conjunto: X con dos tripletes de cargas −4/3 y −1/3, y cinco leptones de la otra mano. Si no hay cargas sin masa, n_L = n_Q − 5 n_X hasta k_Y = 4. Con tres y tres, n_X = 0 también. Esto cubre M30, con k_Y = 3, pero usando la observación.

## 6. Las cuerdas guardadas

| Cuerda | k_Y | Neto de Q, u, d, L, e | Clases fraccionarias | Neto fraccionario |
|---|---|---|---|---|
| M30 | 3 | 3, 3, 3, 3, 3 | ninguna | – |
| M43 | 5/3 | 3, 3, 3, 3, 3 | 2, medias | 0 |
| M56 | 5/3 | 3, 3, 3, 3, 3 | 2, medias | 0 |
| M57 | 5/3 | 3, 3, 3, 3, 3 | 1, medias | 0 |
| M58 | 5/3 | 3, 3, 3, 3, 3 | 2, medias | 0 |
| M59 | 5/3 | 3, 3, 3, 3, 3 | 2, medias | 0 |
| M46, M47 | 3/2 | 3, 3, 3, 3, 3 | 4, tercios y cuartos | 0 |
| M54 | 7/3 | 3, 3, 3, 3, 3 | 5, medias, tercios y sextos | 0 |

*Numérico.* Las cinco sumas dan cero, el número de dobletes débiles es par y ninguna clase pasa del tope de peso.

**Qué prueba y qué no.** El buscador de hipercargas (`sixth_lattices_charge.h`) descarta toda Y cuyo neto no sea exactamente tres familias. Que salga 3, 3, 3, 3, 3 y cero fraccionario es, pues, un control de los datos. No confirma la regla.

**Consecuencia práctica.** Con cargas enteras y k_Y entre 1 y 8/3, ese filtro sobra: basta pedir tres Q netos e Y sin anomalía. Lo demás sale solo. Con medias cargas hay que pedir además tres L y nada cargado sin masa.

## 7. Qué añade a la ley 26 → 10 → 4

1. **Paso 3 da la mano.** Girar los tres planos permite materia con mano, y deja D = 4.
2. **Las tres fuerzas dan el contenido.** Con ellas, a nivel 1, y el tope de energía, la unidad mínima de materia es una familia entera. No hay que elegir qué partículas ni qué cargas.
3. **Lo que falta.** La ley no dice por qué están esas tres fuerzas, ni el nivel, ni cuántas familias.
4. **No es del 2 × 3.** El argumento usa la izquierda de la cuerda y las anomalías de 4D. Vale igual para el tercio de vuelta y para las dos medias vueltas.

**Queda libre:** el número de familias (también cero), los neutrinos diestros, las parejas extra y los Higgs, y todas las masas y mezclas.

## 8. Correcciones y límites

- *Encargo y parte 84:* «la materia con mano viene solo en familias enteras» necesita añadir **de carga entera**, o el hecho observado.
- *Encargo:* 5/3 no es necesario; sobra entre 1 y 8/3.
- Ninguna corrección a resultados registrados.
- El tope de energía dice qué *puede* existir. No dice que exista una cuerda con cada conjunto de la sección 4.
- Neto cero ante nuestras fuerzas no asegura masa: una fuerza oculta puede impedirla.
- La exclusión de la sección 4 es una lectura de límites publicados, no un ajuste.
- De 1209.1101 y 2402.09932 he abierto el resumen; de hep-ex/0509008 y 2207.00092, también la cifra citada en el texto.
- **Conocido:** que las anomalías fijan las hipercargas de una familia, [Geng y Marshak, 1989](https://inspirehep.net/literature/24389) y [Minahan, Ramond y Warner, 1990](https://inspirehep.net/literature/279403) (resúmenes abiertos); repaso en [hep-ph/9209259](https://arxiv.org/abs/hep-ph/9209259) (resumen). El tope de peso, en [Dienes](https://arxiv.org/abs/hep-th/9602045), ya citado en core-predict.
- **Ejecutado:** los ocho comandos de `core_family.py`; `test_core_family.py`, 3 pruebas bien; `ruff` en ambos archivos. Ni pytest completo ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12240 | At levels (1, 1, 5/3), whole free charge and anomaly-free Y, the net numbers satisfy n_X = 0 and n_Q = n_u = n_d = n_L = n_e: handed matter comes only in whole Standard Model families | symbolic, by hand and exact code |
| R12241 | The same for every k_Y in [1, 8/3); below 1 no handed matter fits, from 8/3 on a second set exists; 5/3 is not needed | symbolic |
| R12242 | Without X (k_Y < 5/3) any four of the five anomaly equations are enough; with X all five are needed | symbolic |
| R12243 | Second road: whole charges and no massless charged field leave only whole quark and whole lepton multiplets, joined by one equation, 3 x 1/6 = 1/2 | symbolic |
| R12244 | A doublet of hypercharge y with the two singlets that the Higgs joins to it adds (colours) x y to weak^2 Y, -3/2 of that to Y^3 and nothing to the other three | symbolic |
| R12245 | If Y had a Green-Schwarz anomaly a second handed set would exist at 5/3; the massless photon excludes it | symbolic + observation |
| R12246 | Handed sets with free charges in 1/2, 1/3, 1/4 and 1/6 that can get mass from the Higgs exist within weight 1 at 5/3; consistency does not exclude them | symbolic, explicit examples |
| R12247 | With free charges in 1/2, 25/24 <= k_Y < 49/24 and no massless charged field, n_L = n_Q - 2z: equal numbers of quark and lepton families forbid handed half charges | symbolic |
| R12248 | At levels (2, 2, 10/3) uniqueness fails: two quark families and one colour-sextet multiplet, no leptons | symbolic, weight bound only |
| R12249 | Nine stored strings (M30, M43, M46, M47, M54, M56-M59) have net numbers of exactly three families and no net fractional field; imposed by the hypercharge search, so a control | numerical |
| R12250 | R12222 redone by hand by a second author of the same line: holds | symbolic, by hand |
| R12251 | Handed fractional sets are disfavoured by the Z width, Higgs production and direct searches, with loopholes (hidden binding, several Higgs doublets) | heuristic + literature |

R12252 a R12259 quedan libres.

**Mapa.** Contenido de una familia: **cerrado con hipótesis** (carga entera, nivel 1, 1 ≤ k_Y < 8/3). Número de familias: **abierto**. Las cuerdas: sin cambio.

## 10. Siguiente paso

Una prueba que sí pueda fallar: en M56, tomar las hipercargas con fotón sin masa y k_Y entre 1 y 8/3 **sin** exigir tres familias, y ver si alguna deja medias cargas con mano. Si aparece, la observación hace trabajo real; si no, falta saber por qué la cuerda las evita.
