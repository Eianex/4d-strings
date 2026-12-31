> **AVISO (integración 109).** D16 falla las fuerzas por un 27 %, no por un 21 %, y queda *apartada*. Ver la corrección de abajo y [build-color](build-color.md).

**Qué se ha construido:** una cuerda sin supercompañeras, *sin taquión por profundidad*, con tres familias exactas, etiquetas en equilibrio, el campo que rompe la fuerza débil derecha *y su espejo*, y una masa por Higgs. La llamo **D16**. Sus fuerzas visibles son SU(4) × SU(2) × SU(2) derecha, y de ahí se baja exactamente a las nuestras.
**Qué elección cambia:** *N153 queda sustituida y el camino «izquierda-derecha con esta división» sigue abierto.* La cuenta anterior decía que no cabía porque solo había mirado un tipo de bloque visible. Mirando todos, el bloque llega a 26, 30 y 30 en vez de 20. Lo que falla ahora son *las fuerzas*: el color no llega al punto común por un 21 %.
**Qué es nuevo y qué es comprobación:** nuevo en este repositorio, la cota del bloque visible, la condición del espejo y D16. Conocido: el radio de recubrimiento de E8, la unificación SU(4) × SU(2) × SU(2) y que el potencial de las fuerzas empuja hacia valores compensados. **Elegido:** la red, dos traslaciones, la división, una fase y qué escalares se encienden. **Calculado:** todo lo demás. **No calculado:** las masas a un lazo y la energía del vacío.

# build-deep: hasta dónde puede ser hondo el bloque de nuestras fuerzas

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17531 a R17536 y R17577 a R17590, solo propuestas. Un autor, sin lector, nivel árbol salvo las fuerzas (un lazo). Programa: [build_deep.py](../scripts/build_deep.py). Salidas: [build_deep.txt](../data/build_deep.txt) y [build_deep.json](../data/build_deep.json). Viene de [build-wr](build-wr.md).

> **Corrección (build-color, R17582 y R17584, propuestas).** La regla de tres campos usada aquí admitía términos de una misma clase w, wt o wtt, que no conservan el momento. Con la regla corregida D16 mantiene un up por Higgs, pero le quedan cinco (2, 1, 2) ligeros en vez de ninguno, y sus fuerzas fallan un 27 % (34 % en la segunda lectura), no un 21 % (22 %). La hermana falla un 16 % o un 14 %, no un 11 %. D16 queda apartada: ver [build-color](build-color.md).

## 1. Una página para el propietario

**Paso 1. La regla.** La división que quita las supercompañeras abre tres puertas por las que puede entrar un taquión. Cada puerta se cierra si los tres bloques de la cuerda, el nuestro y los dos ocultos, suman bastante profundidad:

  profundidad visible + oculta 1 + oculta 2 ≥ 72 (en unidades de 1/36).

**Paso 2. El límite.** La profundidad es la distancia al cuadrado hasta el punto más cercano de la red. En E8 ningún punto está más lejos de 1, así que un bloque da como mucho 36. Con nuestras fuerzas y la débil derecha dentro, estos son los bloques posibles:

| Profundidad de la puerta más baja | 20 | 22 | 24 | 26 | 28 | 30 | 32 | 36 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Bloques | 111 | 69 | 36 | 21 | 10 | 2 | 6 | 1 |

El 20 de la entrega anterior era solo el primero de la fila. *El límite real es 36 y se alcanza.*

**Paso 3. Muy hondo tampoco sirve.** Los bloques de 32 y 36 tienen grupos grandes, como SU(9), y no dan tres familias nunca. En 30 aparecen las primeras, pero falla otra cosa: el campo que debe romper las fuerzas no tiene espejo.

**Paso 4. Por qué hace falta el espejo.** Un campo encendido con carga cuesta energía, como un condensador cargado. Si hay otro con la carga contraria, las dos se compensan y el coste es cero. Sin espejo, el sistema se va a otro sitio, y en estas cuerdas ese sitio rompe también nuestra débil izquierda (argumento físico, no calculado).

**Paso 5. El punto justo.** Entre 26 y 30 hay bloques con todo. Su grupo visible es SU(4) × SU(2) × SU(2) o SU(6) × SU(2). En ellos el campo que rompe *vive en nuestro propio bloque* y no gasta profundidad oculta. Los 12 que antes faltaban ya no hacen falta.

**Paso 6. D16.** Sumas en las tres puertas: 26 + 36 + 22 = 84, 30 + 32 + 22 = 84 y 30 + 32 + 22 = 84. Todas pasan de 72. Lo que sale:

- tres familias, ni una más, y ningún quark de sobra;
- toda la materia con la misma etiqueta, así que nadie queda atrapado;
- las cargas fraccionarias, encerradas por una fuerza oculta SU(8);
- tres Higgs que se acoplan, y *cada uno da masa a un solo quark de tipo up*, a uno de tipo down y a un leptón.

**Paso 7. Lo que falla.** Con las masas que la cuerda da de verdad, las tres fuerzas no se juntan en la escala de la cuerda:

| | Escala de la débil derecha | Débil | Color | Falta |
|---|---:|---:|---:|---:|
| N759 (antes, solo partículas conocidas) | 5 × 10¹¹ GeV | 47,6 | 55,6 | 17 % |
| D16 | 2 × 10¹⁵ GeV | 40,2 | 48,5 | **21 %** |
| D16 leída con izquierda y derecha cambiadas | 4 × 10¹² GeV | 40,1 | 48,9 | 22 % |
| Su hermana con SU(6) oculto | 1 × 10¹⁴ GeV | 41,4 | 46,1 | **11 %** |

La hermana mejora porque tiene tres campos de color de más, los (6). Pero en ella ningún Higgs da masa al top a primer orden.

**Qué significa.** Ya no falta estabilidad ni familias ni ruptura. Falta *materia con color* por encima de 10¹⁴ GeV, que frene la subida del color. Es una petición concreta.

## 2. La cuenta

**2.1. La cota [literatura y cálculo].** El radio de recubrimiento de E8 es 1, luego 36/36 por bloque. Para E6* el máximo encontrado es 24/36. He recorrido los 95 pares de traslaciones de E8 con todas sus divisiones: 1663 casos. La hipercarga usual con k = 5/3 se lee de un SU(5) regular de E8. La entrega build-notachyon había fijado la primera traslación y un único cierre de familias; por eso vio 20 y 28.

**2.2. La lista [numérico].** He tomado dos capas completas:

- capa A, puerta más baja de 30 o más: 9 bloques, 109 960 cuerdas dentro de la regla;
- capa B, entre 26 y 29: 17 bloques, sin contar dos veces los que solo cambian el nombre de las puertas, 40 710 cuerdas.

El corte en 26 es una elección. Por debajo hay más bloques, sin mirar.

| Capa | Cuerdas × fases | Con tres familias | Lecturas con tres familias | En equilibrio |
|---|---:|---:|---:|---:|
| A (30 o más) | 329 880 | 3 030 | 53 604 | 53 604 |
| B (26 a 29) | 122 130 | 3 155 | 48 574 | 48 574 |

Una lectura es una manera de decir qué SU(3) es el color y qué SU(2) es la débil; muchas son equivalentes. La cuenta usa tablas por bloque. La he comparado con el espectro completo en 312 casos al azar, 196 con familias o restos: coinciden todos.

**2.3. La etiqueta sale sola [numérico].** *Todas* las lecturas con tres familias de las dos capas están en equilibrio etiqueta por etiqueta. Encaja con build-wr: el desequilibrio aparecía al evitar un taquión con la fase, y aquí no hay ninguno que evitar.

**2.4. El espejo [simbólico por cuerda, recuento numérico].** Un generador sin traza de nuestro bloque tiene suma cero cuando D = 0. Si todos los escalares neutros llevan esa carga con el mismo signo, los que la tienen no pueden encenderse. Pasa en las 3030 de la capa A. En la capa B pasa en las 2529 de los bloques SU(3)³ y en 30 del bloque 3. En todas quedan al menos dos raíces visibles de más, es decir, la débil derecha sigue entera.

**2.5. Los que llegan a nuestras fuerzas [numérico].** Quedan 596 combinaciones de cuerda y fase, en tres bloques: 78 con SU(4) × SU(2)³ y 518 con SU(6) × SU(2). En las 596, D = 0 baja exactamente a SU(3) × SU(2) × U(1). Forman 66 contenidos distintos, y en 64 un grupo oculto encierra las cargas fraccionarias. En 63 el punto existe también con escalares sin carga bajo ese grupo oculto. De esos, 15 tienen una sola masa de tipo up por Higgs y ningún quark de sobra; 12 son del bloque SU(4). D16 es el que menos falla en las fuerzas de esos 12.

Los contenidos con SU(6) no los he calculado por etapas. A mano: SU(6) une color y débil hacia 10¹⁷ GeV, y ahí la hipercarga da 61 donde haría falta 78 [heurístico].

**2.6. El sitio del campo que rompe.** En D16 hay dos raíces neutras de E8 con carga derecha +1 y dos con −1, todas en la clase sin giro. Su norma oculta es 0, así que cuestan 0. La regla «12 en la parte oculta» valía solo para la clase t con la traslación E6 × SU(3). Con la traslación de D16, que deja SO(14), la clase sin giro contiene las dos manos a la vez.

**2.7. Las otras dos salidas del encargo.** Una división distinta: la lista ya incluye todas las de orden dos de esta red. El giro de orden seis: no lo he calculado, porque la página 1 ya dio un bloque suficiente. Tiene una sola puerta de 60/36 en vez de tres, y queda en reserva. N759 y sus hermanas tampoco se han vuelto a mirar, porque el encargo lo pedía solo si la página 1 salía mal.

**2.8. Fuerzas.** Con los valores que conservan izquierda y derecha, D = 0 deja exactamente SU(4) × SU(2) × SU(2) × SU(8), *sin ninguna fuerza U(1) suelta*. Los fermiones que quedan sin masa a primer orden, además de las tres familias, son:

- un (6, 2, 2), que es lo que queda de los compañeros de fuerzas rotas y se acopla por igual al color y a la débil;
- dos dobletes con color oculto SU(8);
- 112 neutros.

He supuesto un Higgs (2, 2) y el campo que rompe con su espejo, ambos ligeros. Los demás escalares, pesados. Si el (6, 2, 2) pesa lo que la escala de la cuerda, D16 falla un 18 % (14 % en la otra lectura) y la hermana un 7 %. No he calculado esa masa.

## 3. Elegido y reproducido

| Elegido | Reproducido |
|---|---|
| E8 + E8 + E6* a la izquierda, plano E6 a la derecha | tres familias, ni una más, sin quarks de sobra |
| dos traslaciones de orden tres | hipercarga con k = 5/3 |
| la división de orden dos | sin taquión en las tres fases, por profundidad |
| una fase de tres (la que da 3; otra también da 3 y la restante da 6) | cargas de tercios encerradas por SU(8) |
| los escalares encendidos | bajar exactamente a SU(3) × SU(2) × U(1) con D = 0 |
| una escala: la derecha | una masa de cada tipo por Higgs |

No reproducido: que las tres fuerzas se junten.

## 4. Límites

- D = 0 dice que el punto existe sin coste de fuerzas. No he comprobado los términos cúbicos ni que el sistema quiera ir ahí.
- La escala derecha se ajusta con la hipercarga; no sale de la cuerda.
- La energía del vacío y el signo de las masas a un lazo no están calculados.
- En la primera lectura hay dobletes de *nuestra* fuerza débil con color SU(8). Qué hacen al volverse fuerte SU(8) está sin estudiar. En la segunda lectura son dobletes de la derecha.
- Quedan un par (3, 2) con hipercarga 5/6 y muchos neutros sin masa a primer orden. La etiqueta permite que el par gane masa, pero no la he calculado.
- De cada contenido distinto he mirado una cuerda representante para las masas.

## 5. Fichas propuestas (en inglés, para el registro)

| ID | Título | Estado |
|---|---|---|
| R17531 | Depth of one E8 block is at most 36/36; with colour, weak and W_R (k_Y = 5/3) the blocks reach 36, against 20 for the lock of build-notachyon | numerical |
| R17532 | Blocks of depth 32 and 36 with a left-right group never give three families; the first ones appear at 30 | numerical |
| R17533 | Every three-family reading of the two layers closed by depth is balanced for each label | numerical |
| R17534 | The breaker needs its mirror: scalars of one sign under a traceless visible charge cannot be on with D = 0 | symbolic |
| R17535 | No three-family string of the SU(3)^3 blocks, nor of SU(6) x SU(3) x SU(2) at depth 30, can be broken to the Standard Model group with D = 0 | numerical |
| R17536 | The breaker can sit in the unturned class of the visible block with hidden norm 0 and with both signs | symbolic |
| R17577 | String D16: no superpartners, no tachyon by depth, three exact families, breaker and mirror, D = 0 down to the Standard Model group | numerical |
| R17578 | D16: each coupled Higgs component gives first-order mass to one up; no spare quark | numerical |
| R17579 | D16 with left-right kept: SU(4) x SU(2) x SU(2) x SU(8) without any U(1); light (6,2,2) and (2,1,1;8) x 2 besides the families | numerical |
| R17580 | One-loop forces of D16 miss by 21 % (22 % in the exchanged reading); the sister with hidden SU(6) misses by 11 % and has no first-order top | numerical |
| R17581 | Correction: the room of build-n138 and build-lr10 (breaker cost 12, LR block 20) holds only for the first shift E6 x SU(3) with the family lock | numerical |

R17582 a R17590 quedan libres.

## 6. Siguiente paso exacto

Las fuerzas piden (6) de SU(4): la hermana tiene tres y falla un 11 %; harían falta entre tres y seis más, según lo que pese el (6, 2, 2). Es una condición sobre un solo bloque oculto. Hay que contar a mano qué vectores ocultos dan un (6) en la clase wt y cuántos caben sin bajar de 72. Antes conviene calcular a un lazo la masa del (6, 2, 2), que vale por sí sola unos cuatro puntos. Si no caben, este camino se cierra por las fuerzas y no por la estabilidad.

**Mapa**

| Modelo | Estado |
|---|---|
| D16 | abierto: cumple todo lo pedido salvo las fuerzas (21 %) |
| Hermana de D16 con SU(6) oculto | abierto: 11 % en fuerzas, sin masa del top a primer orden |
| N153 | descartado, sustituido por D16 |
| N759 y sus hermanos | en reserva |
| Bloques SU(3)³ hondos | descartado: el campo que rompe no tiene espejo |
| Giro de orden seis | en reserva |
