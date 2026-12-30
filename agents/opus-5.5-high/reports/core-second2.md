**Decisión en 4D que cambia: la ley termina en «un tercio de vuelta en tres planos». El 2 de la operación 2 × 3 es una elección de modelo, con una buena razón pero no una obligación: con el 3 solo, charm y top salen iguales a primer orden. Para M56 cambia además cómo se lee: es una cuerda de color ampliado con seis familias, partida por el 2.**

**Veredicto: nada de lo observado obliga al segundo 2.** El tercio solo ya da D = 4, tres familias, color y fuerza débil separados y k_Y = 5/3, en la misma red de partida que M56. Pierde una cosa: *un solo quark up pesado* a primer orden.

> **Nota del 30 de diciembre de 2026, integración 71.** El patrón de M56 (SU(4) × SU(2) × SU(2), seis familias y k_Y = 2/3 + 1) **no** es la causa común del 5/3 que pregunta el §11: `core-fourth` lo encuentra en 20 de 473 cuerdas, ninguna de ellas con un solo up pesado (R12105, R12107, R12114). Es cierto dentro de M56 y M38. En §7, «ahí termina la ley» vale para la versión B y con supersimetría.

> **Nota del 30 de diciembre de 2026, integración 72.** «La ley termina en un tercio de vuelta en tres planos» pasa a «termina en tres planos que giran». Un tercio es la forma con una sola operación; dos medias vueltas son la otra (R12190, `core-halves`). El resto del informe no cambia.

# core-second2: ¿qué obliga al 2 de la operación 2 × 3?

> **Nota del 30 de diciembre de 2026, integración 85.** Corregido: con D = 0 quedan 5 de las 14 cuerdas, no 7. Los «sí» de [5,10,8,30] y [5,11,8,30] eran falsos, de la función `level` de `core_direct.py` (R13827).

> **Nota del 30 de diciembre de 2026, integración 73.** Las listas de R12047 no prueban las tres copias de los puntos fijos: el programa multiplica por 3 a mano. La cuenta de anomalías de las 14 cuerdas las confirma (R12306). Las tres familias de esas 14 son un filtro.

> **Nota del 30 de diciembre de 2026, integración 72 (segunda).** «Pierde un solo quark up pesado» vale para el término de tres campos. En una de las 14 cuerdas, M60 = [8, 6, 9, 24], el primer término lleva un valor y da una sola masa (R12121, R12123). El segundo 2 pierde así su única razón conocida, el top.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. CORE-68. IDs R12040 a R12053, solo propuestas. Rama `opus-5.5-high/core-second2`. Un autor, sin revisar, a nivel árbol y con supersimetría en el espacio. Programas: [core_second2.py](../scripts/core_second2.py) y [core_second2_torus.py](../scripts/core_second2_torus.py). Salidas: [core_second2.txt](../data/core_second2.txt) y [core_second2.json](../data/core_second2.json).

## 1. En una página

**El punto de partida.** La operación de nuestras cuerdas, g, gira los tres planos internos (1, 1, 2)/6 de vuelta. Tiene dos partes:

- **g², la parte de orden 3.** Gira los tres planos un tercio cada uno. Deja quietas 8 − 6 = 2 direcciones, así que da D = 4. También separa fuerza, materia y antimateria.
- **g³, la parte de orden 2.** Da media vuelta a dos planos y deja quieto el tercero. No quita ninguna dirección más.

**La prueba.** Quito g³ y dejo g² sola. Miro qué se rompe, paso a paso.

1. **La dimensión.** No cambia: D = 4.
2. **La materia distinta de la antimateria.** No cambia.
3. **Las copias.** Los tres planos son iguales y hay tres puntos fijos. Todo viene **de tres en tres**. Una clase de quark da tres familias.
4. **La hipercarga.** Sale k_Y = 5/3, igual que en M56. No hace falta el 2.
5. **Las masas.** Aquí falla. Con tres copias de Q, de u y de Higgs, la única manera de unirlas es «una de cada, las tres distintas». Las masas son **(m, m, 0)** apunte el Higgs donde apunte. El charm pesa igual que el top. En la naturaleza pesa más de cien veces menos.

**Qué hace el 2.** Distingue un plano de los otros dos. Entonces puede quedar una sola masa. Lo permite; no lo obliga.

**El cambio, en una línea.** *El 3 solo da bien el número de familias y mal las masas. Al añadir el 2, las masas pueden salir bien y el tres deja de salir solo.*

**Lo que hace el 2 dentro de M56.** Es el resultado más concreto (§3). Con g² sola, sobre la misma red:

| | Con g² sola | Con g entera: M56 |
|---|---|---|
| Color | SU(4): el leptón es un cuarto color | SU(3) |
| Débil | SU(2) izquierda y otra SU(2) derecha | SU(2) izquierda |
| Familias netas | **6** | **3** |
| Copias de Q | dos grupos de tres iguales | una pareja y una suelta |

La hipercarga de M56 está entera dentro de SU(4) × SU(2) derecha. De ahí sale su 5/3.

| Enunciado | Tipo | Contraejemplo o límite |
|---|---|---|
| Supercuerda a la derecha, supersimetría en el espacio, una operación, izquierda solo con fases | IMPUESTO | – |
| Hay fuerzas; materia y antimateria distintas a igual mano | OBSERVADO | medido en 4D |
| Tres planos, D = 4 | DEDUCIDO de lo anterior (`core-classes`) | supone D par |
| El top pesa mucho más que el charm | OBSERVADO | – |
| Con g² sola en la red E6: masas (m, m, 0) a primer orden | **DEDUCIDO** | una clase de Q y una de u; valores que rompan las copias |
| «Un solo up pesado obliga al 2» | **FALSO** como obligación | M25: orden 3, un Higgs y top separado, con tres valores encendidos |
| «k_Y ≤ 5/3 o tres familias piden el 2» | **FALSO** | 14 cuerdas de orden 3 aquí, y M21 |
| «La paridad que protege la materia sale del 2» | **FALSO** | M20 y M21, de orden 3, la tienen |
| 2 × 3 es la operación más corta con planos distintos | **FALSO** | orden 4, (1, 1, 2)/4 |
| 2 × 3 es la más corta que contiene el tercio en los tres planos y los distingue | DEDUCIDO | «la más corta» es una preferencia |

## 2. Copias y masas con g² sola (R12040 a R12043)

**Dónde puede vivir.** El giro actúa solo a la derecha. Entonces no puede mover las clases de la red derecha en su dual, y eso limita el tamaño del cociente:

1. Tiene que ser 3^k con k ≤ 3, porque el determinante de «1 menos el giro» en seis direcciones es 27.
2. La red es par y de dimensión 6. Eso excluye k = 0 y k = 2.
3. Con k = 1 es E6. Al pegarle un A2 sale una red par, unimodular, de dimensión 8. Solo existe E8, y dentro de E8 lo que queda al quitar un A2 es E6.
4. Con k = 3 es A2 + A2 + A2. La cota de Hermite obliga a que haya un vector de longitud² 2; él y su girado forman un A2 que se separa del resto. Se repite dos veces.

**Hay exactamente dos casas para el tercio: E6 y A2 + A2 + A2.** *Simbólico, a mano.* Las copias de un estado de los puntos fijos son √(27 ÷ 3^k): **tres en E6 y una en A2 + A2 + A2**. En los planos son siempre tres.

**En E6, la regla exacta.**

1. *Campos.* Q, u y Higgs vienen en tríos. El acoplo de tres campos es ε, el que pide tres copias distintas (R9542). Vale para tres campos de los planos y para tres de los puntos de la misma clase. Con tres clases distintas es cero.
2. *Qué Higgs.* Cualquiera. Si el Higgs ligero es una mezcla de varios tríos, los acoplos se suman en un solo vector v y la matriz vuelve a ser ε · v.
3. *Resultado.* Masas |v|, |v| y 0. *Simbólico; ya estaba en R9446, R9545 y R10962 para un trío de Higgs.*
4. *Orden.* Es exacto a primer orden. No vale con valores encendidos: todo campo neutro viene también en trío, así que encenderlo ya rompe la igualdad de las copias.

**Lo que supone.** Una sola clase de Q y una sola de u, sin espejos de ninguna. Se cumple en las 14 cuerdas de §4. Con varias clases de u y espejos, los u ligeros pueden ser una mezcla y la regla no obliga.

**Las salidas, con el 3 solo.**

| Salida | ¿Existe? | Precio |
|---|---|---|
| Valores que rompen las copias | Sí: M25 tiene un solo Higgs ligero y el top separado (R9621) | la corrección debe ser de al menos medio top (R9545); allí el top nace con tres valores y es muy pequeño (R9627), y las fuerzas fallan (R9955) |
| La otra red, A2 + A2 + A2 | Los campos sueltos existen, así que una sola masa está **permitida** | se pierde «de tres en tres»; no la he encontrado (abajo) |
| Líneas de Wilson | cambian la red izquierda, o llevan de E6 a la otra casa | lo mismo |
| Varias clases de u con espejos | permitida | no aparece en las 14 |

**Miré la otra casa, con límite.** Partí de dos cuerdas de orden 3 sobre A2 + A2 + A2 y les añadí desplazamientos de orden 2 que solo tocan la izquierda. Son 151 contenidos, 13 con tres familias, cargas enteras y k_Y = 17/3. En 12 ningún up pesa a primer orden. En la otra pesan dos o ninguno. **Un solo up pesado no apareció.** *Numérico; dos puntos de partida de 20. No es una prueba de que no exista.*

**Con el 2.** g distingue un plano. Hay parejas y sueltos. «Suelta × pareja × pareja» deja una sola masa (R11947). Encender campos sueltos no rompe la igualdad de una pareja (R10961). Así, pesada y ligeras pueden quedar separadas por una simetría y no por un ajuste. Pero 229 de 311 lecturas con masa up dan igualmente dos up iguales (R11948): **el 2 abre la puerta, no empuja.**

## 3. Qué hace g³ dentro de M56 (R12044 a R12046)

He tomado la red izquierda de M56 y su desplazamiento doble, 2V, con g² sola. Es una cuerda consistente: es un paso intermedio de la propia M56. *Numérico, enteros exactos; anomalías comprobadas.*

1. **Fuerzas.** SU(4)² × SO(8) × SU(3) × SU(2)³ × U(1)⁷, 82 en total. El color de M56 está dentro de un SU(4). El portador de carga 1 que une u con d está en un SU(2) distinto del débil.
2. **Es el patrón de Pati y Salam:** SU(4) × SU(2) × SU(2), con el leptón como cuarto color.
3. **Hipercarga.** 2Y² vale 5/3 y está **entera** dentro de SU(4) × SU(2) derecha. La cuenta a mano: SU(2) derecha pone 1 y SU(4) pone 2/3. Suma, 1 + 2/3 = 5/3.
4. **Familias.** Q, u y e netas: 6, 6 y 6. Son dos grupos de tres.

**Qué cambia al añadir g³.** Tres cosas a la vez:

- SU(4) pasa a SU(3), y SU(2) derecha pasa a U(1).
- Las seis familias pasan a tres. De un grupo de tres quedan dos copias; del otro queda una. Es 3 + 3 → 2 + 1.
- Aparecen dos clases nuevas de cuerda girada, que traen Higgs, neutros y medias cargas (R11885).

**Lo que esto no dice.** Que el 2 sea *necesario* para romper SU(4). En la misma red hay otros desplazamientos de orden 3 que dejan SU(3) × SU(2) separados y tres familias (§4). Es lo que hace el 2 **en M56**.

**No confundir con `core-rung`.** Allí se vio que el estado de energía −1/6 no es el origen de k_Y = 5/3. Esto es otra razón, propia de M56, y no la he comprobado en otras cuerdas.

## 4. Fuerzas e hipercarga con el 3 solo (R12047, R12048)

**Ya estaba guardado.** M21 tiene orden 3, tres familias, color y débil separados y k_Y = 5/3 (R9443, R9444). Esa lista pedía que las Q nacieran en los planos.

**Lo que he completado.** Las redes de M54, M56 y M58, con las Q en cualquier sitio. Todos los desplazamientos de orden 3, salvo simetría:

| Red de partida | Cuerda nuestra | Desplazamientos | Con SU(3) y SU(2) | Con tres Q netas | Tres familias y k_Y = 5/3 |
|---|---|---|---|---|---|
| N(E6⁴) − A2 | M54 | 62 | 11 | 5 | 0 |
| N(A7² D5²) − A2 de A7 | M56 | 508 | 307 | 185 | **7** |
| N(A7² D5²) − A2 de D5 | la misma red, otro bloque | 470 | 255 | 147 | **6** |
| N(A11 D7 E6) − A2 de E6 | M58 | 195 | 58 | 25 | **1** |

*Numérico. Lista completa de desplazamientos. La hipercarga se busca hasta k_Y = 5/3 con cargas en unidades de 1/2 y 1/3. Color y débil son factores separados desde el principio. M56 es la segunda fila: antes del giro tiene SU(8) × SO(10)² × SU(5) × U(1) (R11882).*

**Lectura de las 14:**

- **k_Y = 5/3 en todas.** Ninguna por debajo.
- **Todas tienen una sola clase de Q y una sola de u.** Luego charm = top, o ninguna masa, a primer orden. En 6 de las 14 hay masa up a primer orden, siempre del tipo (m, m, 0). En las otras 8, ninguna.
- **Solo nuestras fuerzas.** En 7 hay solución de D = 0 por cargas y no queda ninguna fuerza extra que sienta la materia ordinaria. En las otras 7 no hallo D = 0.
- **Las fuerzas se pueden juntar** en las 14, en alguna lectura, con la masa de cada pareja extra elegida a mano y supercompañeras a unos 10¹¹ GeV o más. Es una prueba muy generosa: hay decenas de parejas extra. Cuatro cuerdas la pasan en una lectura que tiene además D = 0 y masa up a primer orden.

M21 sí fallaba en las fuerzas, en su lectura con D = 0. **Ese fallo era suyo, no del orden 3.**

## 5. ¿Alguna otra cosa pide el 2? (R12049)

| Hecho | ¿Pide el 2? | Por qué |
|---|---|---|
| Solo nuestras fuerzas sobre la materia | no | el argumento de `core-forces` usa la supersimetría, no el orden; M20 deja exactamente las nuestras y un SU(2)³ oculto (R9452) |
| D = 0 | no | M20, M21 y 7 cuerdas de aquí |
| F = 0 | no | M20 y M21 tienen puntos con F = 0 hasta cuatro campos (R9554) |
| Protón | no | una paridad es un elemento de orden 2 **de las fuerzas**, y toda fuerza U(1) los tiene. La operación no hace falta. M20 y M21 tienen paridad de materia exacta (R9540) |
| Higgs ligero protegido por una simetría | aquí el orden 2 sí cuenta, pero es otro | con el 3 solo hace falta media vuelta de **los tres** planos (R9549). g³ gira dos |

**¿Es la paridad de materia de M56 la propia g³?** No. En M56 la fase de g³ sobre las cargas vale 1/2 en la pareja de Q y 0 en la suelta. Lo mismo en u, d y e. La paridad de materia tiene que valer lo mismo en las tres familias. *Exacto, con la lista de cargas.*

## 6. Otras operaciones que distinguen los planos (R12050)

Solo hechos guardados.

| Orden | Giro | ¿Planos distintos? | Copias | Qué se sabe |
|---|---|---|---|---|
| 3 | (1, 1, 1) | no | 3 en E6; 3 y 1 en A2³ | charm = top en E6 |
| **4** | (1, 1, 2) | **sí** | 2, o 2 y 1 | tres familias con k_Y = 17/3 (R11263); D = 6 también es posible |
| **2 × 3** | (1, 1, 2) | **sí** | 2 y 1 | M30, M43, M56 |
| 2 × 3 | (1, 2, 3) | sí | 1 | |
| 7 | (1, 2, 4) | sí | 1 | |
| 8 | (1, 2, 3) y (1, 3, 4) | sí | 1 o 2; 1 | la búsqueda publicada tiene más cuerdas de orden 8 que de 6 (R11750) |
| 12 | (1, 4, 5) | sí | 1 | en E6 es la misma cuerda que (1, 1, 2)/6 (`core-check`) |

**2 × 3 no es la más corta que hace planos distintos: lo es el 4.** Lo que sí es cierto, a mano:

1. Quiero conservar el tercio en los tres planos, el que mide fuerza, materia y antimateria.
2. Entonces el orden es múltiplo de 3. Si es 3, los planos son iguales.
3. El siguiente múltiplo es 6 = 2 × 3. Añadir un orden 2 que distinga los planos da (1, 1, 2)/6 y ninguno más (R11208).

Hace falta aceptar el tercio y además elegir «el más corto». El 4 no contiene ese tercio, pero también separa materia de antimateria.

## 7. La ley en tres pasos, con esta pieza

1. **26.** Solo posiciones que vibran: 24 direcciones y el espacio-tiempo. *Conocido.*
2. **10.** Entra el espín. Un signo de orden **2** separa bosón de fermión. Quedan 8 direcciones a la derecha. *Conocido, con la supercuerda impuesta.*
3. **4.** Entra la materia distinta de la antimateria. Los 8 estados se reparten 8 = 2 + 3 + 3, y eso pide **3** planos. Quedan 8 − 6 = 2 direcciones, D = 2 + 2 = 4. *Deducido, con supersimetría y dos hechos observados.*

**Ahí termina la ley.** Lo que sigue es una elección:

- **Un 2 más.** Distingue un plano de los otros dos. No cambia la dimensión. *Elegido, porque el top pesa mucho más que el charm y porque es lo más corto que conserva el paso 3.*

**El número (1/6) ÷ (1/24 + 1/48 + 1/72 + 1/144) = 2.** A la derecha describe el giro con ese 2 de más. Si el 2 es una elección, **la fórmula describe nuestro modelo y no la causa de D = 4**. Con g² sola el vacío derecho es 0 y D sigue siendo 4. En la versión A el 2 es otro, el del espín, y no lo toca este informe.

## 8. Correcciones

- **Al encargo:** «copias en tres o múltiplos en cada clase» vale en E6. En A2 + A2 + A2 hay copias sueltas.
- **A la idea «sigue 2 × 3 siendo lo más corto»:** solo si se exige conservar el tercio.
- **A `core-check56`, §2:** decía que color y débil de M56 «no vienen de una misma fuerza unificada, aunque k_Y sea 5/3». Es correcto. Ahora hay una razón para el 5/3: el patrón SU(4) × SU(2) × SU(2) de su mitad de orden 3.
- **A `asym-planes-2`, §8:** que las fuerzas no se junten era de las cuerdas con Q en los planos dentro de un A_n, con los límites de aquella prueba. Con las listas completas no se extiende al orden 3.

## 9. Límites

- Nivel árbol. Las masas son las permitidas a primer orden por cargas y copias. No he calculado vacíos nuevos.
- D = 0 está mirado solo por cargas, y F = 0 no está mirado en las 14. No sé si sus cargas fraccionarias quedan encerradas.
- Con k_Y ≤ 5/3 solo miro hipercargas con las cargas en mitades o tercios, y color y débil como factores simples. Una cuerda como la de §3, con SU(4), no entra en la tabla de §4.
- Las listas cubren cuatro sitios de tres redes de Niemeier. No es un catálogo.
- «El 2 no es obligatorio» no quiere decir que una cuerda de orden 3 describa el mundo. **Ninguna conocida aquí lo hace:** todas necesitan que los valores encendidos arreglen el charm.
- Ejecutado: `core_second2.py` con `hand`, `list` en los cuatro sitios, `m56` y `control`; `core_second2_torus.py` con la cuerda guardada y con las n.º 10 y 5 de 20; `ruff`. Ni pytest ni Lean. No he abierto literatura nueva. El nombre «Pati y Salam» es el uso común; no cito fuente.

**Control del programa de listas: pasa.** Le doy la red A5⁴D4 y le pido los desplazamientos que separan las raíces igual que M21, componente por componente. Salen 612, todos con la misma cuenta: 42 raíces, 39 estados de planos, 99 de puntos, tres familias, k_Y = 5/3, y Q y u en los planos. Una de sus tres lecturas tiene D = 0 y ahí las fuerzas no se juntan. Es lo que decían los informes anteriores.

**Lo que no terminé.** La lista completa de A5⁴D4: es demasiado grande para este programa. Tampoco un primer control más amplio, sin fijar las fases: lo corté tres veces por tiempo. Una pasada parcial dio otra cuerda con las mismas cuentas que M21 pero con Q en los puntos; no la uso.

## 10. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R12040 | A right-only third turn of the three inner planes lives on exactly two even lattices of rank six, E6 and A2 + A2 + A2 | symbolic |
| R12041 | Its fixed-point states come in three copies on E6 and one on A2 + A2 + A2; plane states always in three | symbolic; agrees with R9528 and R11205 |
| R12042 | On E6 with one class of Q and one of u the first-order up masses are (m, m, 0) for any light Higgs, mixtures of several triplets included | symbolic; extends R10962 |
| R12043 | On A2 + A2 + A2 a single heavy up is allowed by copies but none was found: 151 contents from two starting strings with half shifts, 13 with three families at k_Y = 17/3, first-order up rank 0 or 2 | numerical, bounded search |
| R12044 | The order-3 part of M56 alone on the same left lattice leaves SU(4)^2 x SO(8) x SU(3) x SU(2)^3 x U(1)^7, with the colour of M56 inside an SU(4) and the u-d boson in a second SU(2) | numerical, exact integers |
| R12045 | The hypercharge of M56 lies wholly inside that SU(4) x SU(2)_R, which gives k_Y = 1 + 2/3 = 5/3 | numerical, exact; sum by hand |
| R12046 | That parent has six net families, two triples; the order-2 part of M56 leaves two copies of one and one of the other, and breaks SU(4) x SU(2)_R to SU(3) x U(1)_Y times one more U(1) | numerical, exact |
| R12047 | Complete lists of order-3 shifts with the right-only third turn on N(E6^4), N(A7^2 D5^2) (both places) and N(A11 D7 E6) minus an A2: 62, 508, 470 and 195 up to symmetry; three families with k_Y = 5/3 in 0, 7, 6 and 1, none lower | numerical, charges in halves or thirds |
| R12048 | All 14 have one class of Q and one of u, so charm equals top or neither has a first-order mass; 7 have D = 0 by charges with no extra force on ordinary matter | numerical, necessary condition |
| R12049 | The order-2 part of M56 is not its matter parity: its phase differs between the paired and the single copy of Q, u, d and e | numerical, exact |
| R12050 | Order 4 is the shortest right-only turn of all three planes with unequal planes; 2 x 3 is the shortest that also contains the third of a turn in all three planes | symbolic, uses R11208 |
| R12051 | D = 4, chirality, three families, k_Y = 5/3, separate colour and weak force, D = 0 and matter parity are all found with the order-3 turn alone | verdict from R9444, R9452, R9540, R12047 |
| R12052 | The right-hand formula with -1/6, 1/72 and 1/144 describes the turn with the extra 2 and is not the cause of D = 4: with the order-3 part alone the right vacuum is 0 and D is still 4 | symbolic, version B |
| R12053 | Step three of version B ends in a third of a turn in three planes; the second 2 is a choice, motivated by the one heavy up quark and by brevity | verdict |

R12054 a R12059 quedan libres.

**Mapa.** M56: **candidata**, sin cambio; se añade que nace de un patrón SU(4) × SU(2) × SU(2) con seis familias. Vía «orden 3 solo»: **en reserva**; da fuerzas y familias, falla en charm = top a primer orden. M20 y M21: sin cambio.

## 11. Siguiente paso

Ver si el patrón de M56 es general: en las 70 cuerdas con un solo up pesado, comprobar si con g² sola la hipercarga queda entera dentro de SU(4) × SU(2). Es un cálculo corto con el programa `m56`. Si se cumple en todas las de k_Y = 5/3, el 5/3 tiene una causa común. Y sirve ya para M56: SU(4) relaciona quarks y leptones, así que algunos acoplos de M56 deben ser iguales por parejas.
