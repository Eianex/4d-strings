# build-sixsplit: de la SU(6) con tres familias a nuestras tres fuerzas

**Qué se ha construido.** El último paso de la cuerda 8 (y de la 5 y la 6): romper su SU(6) hasta SU(3) × SU(2) × hipercarga. Primero con sus propios campos; después con una segunda operación, sobre la lista cerrada de 1.124 cuerdas de orden dos y tres.

**Qué cambia.** *La 8, la 5 y la 6 se cierran, y con ellas las ocho.* La SU(6) no baja a nuestras fuerzas por ninguno de los dos caminos. La cuerda siguiente se elige con una condición nueva que se mira en un minuto: que los escalares de dimensión 15 vengan *con las dos manos*.

**Qué es nuevo y qué es comprobación.** Nuevo: la hipercarga que cruza SU(6) con la SU(2) vecina; por qué el 15 no puede encenderse solo; que añadir un desplazamiento equivale a cambiar de red, y que muchas veces devuelve la misma cuerda. Comprobación: las tres familias y k_Y = 5/3, ya vistas en build-exact24 con otra lectura.

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18683 a R18689 y R18735 a R18739, solo propuestas. Un autor, sin lector. La sección A se subió antes de calcular (34e4f839) y no se ha tocado.

---

## Una página, por pasos

**1. De dónde partimos.** La cuerda 8 se cae sola desde el origen. Lo que se enciende es neutro para una fuerza SU(6) que lleva tres familias exactas. Una SU(6) junta el color y la fuerza débil en una sola. Nuestro mundo las tiene separadas, así que falta un último paso que la parta.

**2. Una hipercarga que no habíamos visto.** La carga eléctrica puede repartirse entre la SU(6) y una SU(2) vecina:

    Y = (1/6, 1/6, 1/6, 0, 0, −1/2) de SU(6)  +  T₃ de la SU(2)

Con ella cada familia es una pieza entera: un quince y dos seises. Salen las tres familias justas y la normalización habitual, k_Y = 5/3. *Comprobado con código.* La ventaja es que una casilla del quince queda sin ninguna carga nuestra. Si esa casilla se encendiera, partiría la SU(6) en los trozos correctos, sin tocar el fotón ni los gluones.

**3. Por qué no se enciende.** Un campo encendido empuja a la SU(6) en una dirección. Para que haya equilibrio, otro tiene que empujar en la contraria. El contrario de un quince es un quince-barra. La cuerda 8 tiene tres escalares de tipo quince, y *los tres son de la misma mano*. No hay con qué compensar. Además, los tres tienen masa² positiva en el origen: tampoco se encenderían por su cuenta.

Los seises sí vienen con las dos manos, y se compensan. Pero un seis deja la SU(6) en SU(5), y ahí se acaba. En la 5 y la 6 pasa lo mismo.

**4. Segundo intento: otra operación.** Se puede pedir a la cuerda una simetría más: un desplazamiento de orden dos o tres que conmute con la que ya tiene y no moleste a los campos encendidos. A mano salen dos cosas:

- *de orden dos no basta sola.* Un signo solo distingue dos clases de índices, y necesitamos tres: color, débil y el que sobra;
- *no son en realidad dos operaciones.* Un desplazamiento que solo toca el lado izquierdo equivale a cambiar la red del lado izquierdo y dejar una sola operación. El precio era menor de lo que pensábamos.

**5. La cuenta cerrada.** Para la 8, la 5 y la 6 hay 1.124 cuerdas así.

| se pide, una condición tras otra | la 8 | la 5 | la 6 |
|---|---:|---:|---:|
| segunda operación que respeta lo encendido | 401 | 438 | 285 |
| sin taquión ni supersimetría | 75 | 101 | 56 |
| que no sea la cuerda de partida otra vez | 23 | 24 | 10 |
| color y débil, donde sea, con neto tres en Q | 4 | 0 | 0 |
| además, hipercarga con tres familias o SU(5) que se pueda romper | **0** | **0** | **0** |

*Lo inesperado: 175 de las 232 cuerdas limpias son la de partida.* La segunda operación quita unas partículas y los cajones nuevos devuelven otras tantas. La SU(6) se parte y se vuelve a pegar.

**6. Las cuatro que más se acercan.** Son dos, cada una con su imagen al cambiar una SU(6) por la otra.

- En una, el grupo que cae deja *solo* SU(3) × SU(2) con tres quarks Q netos. Era justo lo que buscábamos. Pero ninguna carga da a la vez la Q y los quarks u y d: la única que acierta con las tres Q reparte a los demás cargas como 0,13 o 0,37.
- En la otra queda una SU(5) con tres familias y ningún escalar de tipo diez. Es el mismo atasco del paso 3.

**7. Qué decisión permite tomar.** Se cierran las ocho cuerdas de la red nueva. Y queda una regla para la siguiente: *antes de mirar masas, mirar si los escalares que parten la fuerza grande vienen con las dos manos.* La cuerda que buscamos necesita quince y quince-barra entre sus escalares, o que la SU(3) × SU(2) salga ya suelta del primer grupo.

**8. Qué se eligió.** Cuatro dimensiones grandes y seis compactas; la red; el giro de orden doce. También que la segunda operación sea un desplazamiento que respeta los campos ya encendidos.

---

## Cálculo

### 1. La hipercarga, contada en el espectro `numerical`

`read 8 …`, con la Y′ de la sección A, en los dos bloques con SU(6) × SU(2):

- neto: tres familias exactas; con la mano contraria en el otro bloque;
- k_Y = 1,6667; traza de Y′ nula; los diez campos encendidos tienen carga 0 bajo toda la SU(6) × SU(2);
- 24 de 456 fermiones y 48 de 676 escalares tienen carga fuera de lo habitual, siempre múltiplos de 1/2. *Todos* son dobletes de la SU(2) del otro bloque: ese es el candado, mientras no se rompa.

El escalar impar más bajo del bloque está en +0,0376. Condiciones 2 y 5: sí. Condición 3: sí con el aviso del candado.

**La regla que lo impedía ver.** El programa de build_readafter pide que Y conmute con toda fuerza simple que queda. Una Y con T₃ no lo hace. Esto no explica el error que se le busca; es otra exclusión.

### 2. Romper la SU(6) con lo que hay

**A mano.** `symbolic` Dentro del bloque E6, un 27 tiene dos casillas neutras para SU(3) × SU(2) × Y. Hay tres maneras de colocar nuestras fuerzas en SU(6) × SU(2):

| colocación | casillas neutras | deja, si se encienden las dos |
|---|---|---|
| débil dentro, Y′ volteada | (45) del 15 e índice 6 del (6̄, 2) | SU(3) × SU(2) × Y |
| débil dentro, Y de siempre | índice 6 del (6̄, 2), con sus dos T₃ | SU(5) |
| débil = la SU(2) de fuera | dos casillas del 15 | SU(3) × SU(2) × Y |

En las dos que sirven hace falta un 15. Los pesos de (45), (46) y (56) caen todos del mismo lado del plano 4-5-6; un 6 o un 6̄ con el índice 6 no los compensa. Solo valen un 15-barra o, en la primera colocación, la entrada (123) de un (20, 2), que es contraria a (456). Con un 20 la cuenta cierra: (45) + (123) + un 6 dan cero. La 8 no tiene ningún escalar 20.

**En el espectro.** `numerical` Escalares con SU(6), cuerda 8, bloque 2. Masa² exacta en el origen, en g² M_s²:

| campo | cuántos | masa² |
|---|---:|---|
| (15, 1) | 3 | +0,0253; +0,0253; +0,0579 |
| (15-barra, 1) | **0** | |
| (20, ·) | **0** | |
| (6̄, 2) | 4 | −0,0042; −0,0042; +0,0253; −0,0532 |
| (6, 2) | 1 | +0,0228 |

Programa lineal sobre *todas* las casillas neutras, con cualquier tamaño positivo y D = 0 de SU(6): pueden encenderse solo los seises, que bajan el rango en 1. El 15, en ninguna combinación. Igual en los dos bloques de la 8, la 5 y la 6.

**Respuesta a la pregunta 1: no.** La lectura existe; la rotura, no. Con D distinto de cero un 15 solo cuesta energía dos veces: su masa² y D².

### 3. La segunda operación, a mano `symbolic`

Sea W = Λ/n un desplazamiento del lado izquierdo, con Λ en la red y n = 2 o 3.

- **Nivel.** Λ² tiene que ser múltiplo de 2n. Y 12 (V·W + k/n) tiene que ser entero, con k un signo libre de la suma conjunta.
- **Qué parte.** En SU(6), W pone a cada índice una fase de orden n. Con n = 2 hay dos clases: 5 + 1, 4 + 2 o 3 + 3. Para 3 + 2 + 1 hacen falta tres clases, n = 3. Con n = 2 habría que encender además un seis.
- **Un desplazamiento a la derecha no añade nada.** El giro de orden doce solo deja quietos tres puntos de la red derecha, y son los de sus clases. Equivalen a un desplazamiento izquierdo.
- **Es un cambio de red.** Quedarse con los estados de W entero y añadir los cajones de W da otra red izquierda, par, de rango 22 y con las mismas tres clases. Sobre ella actúa la misma operación de orden doce. *Una cuerda con t y W es una cuerda con t sola en otra red.*
- **Familias.** El número neto no se reparte entre tres sin más: cada cajón de W añade las suyas. Hay que contarlas.

### 4. La lista cerrada `numerical`

Las que conmutan con t y dejan quietos los campos del primer grupo se obtienen resolviendo ecuaciones lineales módulo 2 o 3. Para la 8: de 2²³ y 3²³ quedan 8.192 y 4.782.969; con nivel, 4.096 y 1.594.323. Se juntan las que se convierten una en otra por reflexiones que no mueven ni V ni lo encendido: 37 y 366 (con la trivial). De cada una se calcula el espectro completo en sus 24 o 36 cajones.

| | orden | cuerdas | con taquión | solo con gravitino | limpias | la misma |
|---|---:|---:|---:|---:|---:|---:|
| 8 | 2 | 36 | 20 | 1 | 15 | 13 |
| 8 | 3 | 365 | 305 | 0 | 60 | 39 |
| 5 | 2 | 73 | 52 | 1 | 20 | 16 |
| 5 | 3 | 365 | 284 | 0 | 81 | 61 |
| 6 | 2 | 65 | 52 | 1 | 12 | 10 |
| 6 | 3 | 220 | 176 | 0 | 44 | 36 |

*«La misma»* quiere decir: mismas fuerzas, mismo número de fermiones y escalares, mismas normas bajo cada fuerza y mismas manos. No he construido la equivalencia exacta. En todas ellas los campos encendidos dejan lo mismo que antes, SU(6) × SU(6) × SU(2)³ en la 8.

**Cuántas saldrían por azar.** En la 8, la 5 y la 6, una SU(6) acaba partida en SU(3) × SU(2) en 240 de las 1.124. De ellas son limpias 18, y ninguna sirve: o son otra vez la cuerda de partida, o no tienen neto tres, o les falla la hipercarga.

**Filtro que no depende de la hipercarga.** En cada clase limpia se prueban todas las parejas color + débil hechas con raíces de las fuerzas que quedan, estén en el bloque que estén. Se pide neto tres en (3, 2). Solo pasan dos clases, las dos de la 8.

### 5. Las dos que se acercan `numerical`

**SU(2)² × SU(3)² × SU(5), dos cuerdas.** Una de las SU(3) siente los campos encendidos y se queda en SU(2). Después del grupo: SU(3) × SU(2) × SU(5)′ × SU(2)′ × U(1)⁴.

- (3, 2): cinco y dos conjugadas, neto 3. En 3-barra, neto 6. Hasta aquí, perfecto.
- Las ecuaciones «tres Q con 1/6, las otras dos emparejadas» tienen una sola solución para las cuatro U(1). Da k = 1,43 y cargas como −0,334, 0,37 o 0,130.
- Con T₃ de SU(2)′ añadida hay una incógnita más, y tampoco. Con la SU(5)′ entera, tampoco.

**SU(5) × SU(4) × SU(2)⁴, dos cuerdas.** La SU(5) queda intacta con tres familias. Sus escalares son solo cincos: cinco de una mano y cinco de la otra, ningún diez. Un cinco la deja en SU(4).

### 6. Lo que pedía el coordinador

**Los gemelos sin la traza.** Unidad g² M_s²/48π² = 0,00211 g² M_s². Regla de orden doce, cuerda 8, bloque 2:

| escalar | fuerzas | productos | impares | **sin traza** | traza | exacta |
|---|---:|---:|---:|---:|---:|---:|
| 15, cajón 4 (dos) | +4 | −6 | +2,7 | **+0,7** | +13,3 | +12,0 |
| 15, cajón 4 | +4 | 0 | +4 | **+8,0** | +18,7 | +27,4 |
| (6̄, 2), cajón 2 (dos) | −4 | +2 | −2,7 | **−4,7** | +4,7 | −2,0 |
| (6̄, 2), cajón 4 | −4 | 0 | −1,3 | **−5,3** | +18,7 | +12,0 |
| (6̄, 2), cajón 6 | −4 | 0 | 0 | **−4,0** | −18 | −25,2 |

Los gemelos de Q y de d pasan esa condición. Los de u, L y e, que viven en los seises, *no*: entre −4,0 y −5,3, o sea cerca de −0,010 g² M_s². Es menos que los −21 de la cuerda 34.

**El producto de cuatro campos del primer grupo.** No lo he mirado: se pedía solo si la 8 pasaba.

## Veredicto de las condiciones para la 8

| condición | |
|---|---|
| 1. solo nuestras tres fuerzas | **no**: se queda en SU(6) o SU(5) |
| 2. tres familias exactas | sí |
| 3. candado | sí, mientras la SU(2) del otro bloque no se rompa |
| 4. top y bottom con la misma Q | permitido por las cargas de SU(6); no calculado |
| 5. ningún impar negativo | sí en el bloque, +0,0376 |
| 6. primer grupo neutro | sí; **no** la rotura de SU(6) con D = 0 |

El paso 3 del encargo (masas de top y bottom, encuentro de fuerzas) no se ha hecho, porque no pasó nada.

## Límites

- Lista cerrada solo para desplazamientos de orden dos y tres *que respetan el primer grupo*. Quedan fuera los que lo rompen, los de orden mayor, los unidos al signo de los fermiones, y un giro extra como invertir los seis ejes.
- Solo se han leído fuerzas cuyas raíces son raíces de la cuerda. No se ha mirado un color o una débil repartidos en diagonal entre dos fuerzas.
- La hipercarga del apartado 5 se ha buscado entre las U(1) que quedan y la Cartan de las fuerzas ocultas, con Q extra siempre emparejadas.
- Las masas son a un lazo y en el origen. Que el 15 tenga masa² positiva *allí* no dice qué pasa lejos.
- «Necesita 15 y 15-barra» supone D = 0.

## Correcciones a la sección A

- A4 decía «no hace falta una segunda operación» si existían los campos. No existen.
- A5 no se ha comprobado.

## Títulos propuestos para el registro

- R18683 [`symbolic`]: en SU(6) × SU(2) ⊂ E6 hay una hipercarga Y = diag(1/6,1/6,1/6,0,0,−1/2) + T₃ con k_Y = 5/3 en la que cada familia es un 27 entero y el 15 tiene una casilla neutra.
- R18684 [`numerical`]: en las cuerdas 8, 5 y 6 esa hipercarga da tres familias exactas y es neutra para el primer grupo; en la 8, toda carga semientera es doblete de otra SU(2).
- R18685 [`symbolic`]: para romper SU(6) × SU(2) a SU(3) × SU(2) × Y con campos neutros y D = 0 hace falta un 15 compensado por un 15-barra o por un 20.
- R18686 [`numerical`]: la 8, la 5 y la 6 tienen los escalares 15 de una sola mano y ningún 20; por sus propios campos no pasan de SU(5).
- R18687 [`symbolic`]: añadir a t un desplazamiento que conmuta con ella equivale a la misma t en otra red izquierda con las mismas clases.
- R18688 [`numerical`]: lista cerrada de 1.124 cuerdas con segundo desplazamiento de orden dos o tres que respeta el primer grupo; 232 limpias, 175 con el mismo espectro que la de partida.
- R18689 [`numerical`]: ninguna de las 1.124 da SU(3) × SU(2) × Y con tres familias; dos clases llegan a neto tres en (3, 2) y fallan por la hipercarga o por falta de dieces.
- R18735 [`numerical`]: sin la traza, los gemelos de Q y d en la 8 son positivos y los de u, L y e negativos (regla de orden doce).

R18736 a R18739 quedan sin usar.

## Siguiente paso exacto

Aprovechar que *una segunda operación es un cambio de red*. En vez de añadir operaciones a estas cuerdas, tomar una sola t de orden doce en las otras redes de rango 24 que contienen una SU(3), y filtrar antes de cualquier masa por dos condiciones:

1. tres familias en SU(3) × SU(2), SU(5) o SU(6);
2. escalares que rompan la fuerza grande *con las dos manos*.

La segunda se aplica ya, en minutos, a las listas que la línea tiene guardadas.

---

## A. Condiciones y cuenta a mano, subidas antes de calcular

N8 es la cuerda 8 de la red nueva (build-freeweak, build-exact24). Al caer deja una SU(6) con tres familias.

### Condiciones para que N8 sea cuerda de trabajo

1. De nuestro lado quedan SU(3) de color y SU(2) débil, sueltas, y una sola hipercarga.
2. Tres familias exactas.
3. Candado: todo estado de carga fraccionaria siente una fuerza oculta que no se rompe.
4. El top y el bottom comparten Q a primer orden.
5. Ningún escalar impar negativo (masa² mayor que +0.002 g² M_s²).
6. El primer grupo que cae es neutro para nuestras fuerzas. Y la rotura de SU(6) se hace con campos neutros, D = 0 y F = 0.

No se mueven.

### A1. Lo que tiene que cumplir la hipercarga `symbolic`

Índices de SU(6): 1, 2, 3 son color; 4 y 5, débil; 6, el que sobra. Escribo Y′ = diag(a, a, a, b, b, c) + X, con 3a + 2b + c = 0 y X una carga de fuera de SU(6). Sea x el valor de X en los quinces de las familias.

Quiero que la entrada (45) de un quince sea neutra, para poder encenderla: 2b + x = 0. Y quiero Q en (14): a + b + x = 1/6. Salen

    b = -x/2,   a = 1/6 - x/2,   c = -1/2 + 5x/2

El quince da entonces: Q con 1/6, d con 1/3, un neutrino con 0, y un cinco de más con cargas (-1/3 + 3x, -1/2 + 3x).

### A2. Los seises `symbolic`

Cada familia trae dos 6̄, con cargas de fuera z y z′. Uno ha de dar u y L; el otro ha de anular el cinco de más:

    z = -1/2 - x/2,   z′ = 1/2 - 7x/2

Sobran dos solteros, con cargas -3x y 1 - 6x. Para que haya un electrón derecho, de carga 1, y nada raro: **x = 0**. Luego

    z = -1/2,   z′ = +1/2

*Son los dos valores de T₃ de un doblete.* Y build-exact24 ya contó que en N8 los seises vienen como (6, doblete de una SU(2)). Esa SU(2) queda viva tras el primer grupo.

### A3. La hipercarga `symbolic`

    Y′ = diag(1/6, 1/6, 1/6, 0, 0, -1/2) + T₃ de esa SU(2)

- k_Y = 2 |Y′|² = 2 (3/36 + 1/4 + 1/2) = **5/3**. Otra vez 5/3.
- Y′ no lleva ninguna U(1) suelta: su traza es cero sola y no puede ser anómala.
- SU(6) × SU(2) es un trozo de E6, y 27 = (15, 1) + (6̄, 2). *Cada familia es un 27 entero de E6.*

**Por qué no salió antes.** El programa de build_readafter pide que Y conmute con todas las fuerzas simples que quedan. Una Y que lleva T₃ no conmuta con esa SU(2). Estaba excluida de entrada, no por error.

### A4. Cómo se rompe `symbolic`

- (45) de un quince: carga 0. Deja SU(4) × SU(2) débil × SU(2).
- Índice 6 de un (6, 2), con T₃ = +1/2: carga -1/2 + 1/2 = 0. Rompe SU(4) a SU(3) y la SU(2) de fuera.
- E6 tiene rango 6. Cada uno quita uno. Queda rango 4: **SU(3) × SU(2) × Y′, y nada más de ese bloque.**

*No hace falta una segunda operación.* Hace falta que esos campos existan como escalares con cargas que se compensen: un 15 y un 15-barra, un (6, 2) y un (6̄, 2). Es lo que hay que contar.

### A5. Masas `symbolic`

- Bottom: 15 · 15 · 15.
- Top: 15 · 6̄ · 6̄, con los dos 6̄ de T₃ opuesto.

El top y el bottom pueden salir del mismo quince, o sea del mismo Q. La lectura no lo prohíbe; que ocurra depende de los planos.

### A6. Lo que puede fallar

- **Las medias cargas.** En la lectura anterior no quedaba ninguna. Un estado que sea doblete de esta SU(2) y no lleve SU(6) tiene ahora carga ±1/2. En N8 hay seis fermiones así, (1, 2; 2′), todos dobletes de *otra* SU(2)′. El candado sería esa SU(2)′, y tendría que no romperse.
- **El defecto conocido de la familia volteada** (build-onesix, S0 a S12): las parejas 10 + 10-barra de más cogían masa demasiado grande o las fuerzas no se juntaban, y caían parejas de campos de la división. Aquí hay que mirar lo mismo.
- Que los escalares 15 no tengan un 15-barra con que compensar D.

**Lo que desmentiría esta cuenta:** un contenido neto distinto de tres familias con esa Y′, o una carga que no sea múltiplo de 1/2.
