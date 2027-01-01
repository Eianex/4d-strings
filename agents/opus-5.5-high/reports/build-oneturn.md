**Qué se ha construido:** cuerdas con *una sola* operación, que a la vez gira los planos ocultos, quita las supercompañeras, separa las fuerzas y fija las cargas. Hay 450 limpias con tres familias en una red; 318 tienen candado, y 75 de ellas dejan solo SU(3) × SU(2) en nuestro lado.
**Qué cambia:** para quitar las supercompañeras y cortar las fuerzas *basta una operación*. Lo que no da una sola es un único quark pesado: en esas 75, las familias son los tres planos, dos planos son gemelos, y top y charm salen iguales a primer orden.
**Nuevo y comprobación:** nuevo, la ley «fracción de carga = fracción de vuelta» en los 609 722 estados, los dos recuentos y el argumento de los planos gemelos. Comprobación: la condición de V y las anomalías.

# build-oneturn: una sola operación que gira los planos y lee las cargas

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18500 a R18519, solo propuestas. Un autor, sin lector; nivel árbol. *La sección A se escribió y se subió antes de contar (634273fa) y no se ha tocado; sus correcciones están en el apartado 1.* Datos: `data/build_oneturn.txt` y `data/build_oneturn_strings.txt` (las 450, con su V). Código: `scripts/build_oneturn.py` y `scripts/build_onebest.py`.

## Para el propietario

**Paso 1. La idea.** Hasta ahora usábamos tres operaciones: una giraba los planos ocultos, otra separaba color y fuerza débil, y otra quitaba las supercompañeras. Aquí hay una sola, h. Repetida seis veces, es como no hacer nada.

**Paso 2. Cómo hace las tres cosas.** Gira los tres planos 1/6, 1/6 y 2/6 de vuelta. Al primero le da además una vuelta entera. Una vuelta entera no cambia un bosón, pero cambia el signo de un fermión: eso quita las supercompañeras. Y mueve a la vez las direcciones de las cargas.

**Paso 3. La ley.** Una cuerda cerrada puede necesitar a veces h para cerrarse, con a = 0, 1, 2, 3, 4 o 5. Entonces, sin elegir nada más que una raíz:

- los planos dan a vueltas de 1/6;
- la carga, más un tercio del color, es entera si a es par y *semientera* si a es impar.

Las dos cosas las cuenta el mismo número a. Lo he mirado estado por estado en las 450 cuerdas: 609 722 estados, ninguno fuera de la ley.

**Paso 4. Lo que la ley prohíbe.**

- No hay tercios ni sextos sueltos: la única carga rara posible es la media.
- Ninguna media carga puede moverse libre por los planos 1 y 2. Está siempre pegada a un punto.
- Ninguna partícula normal nace en los cajones impares, donde actúa el signo que quita las supercompañeras.
- Por eso ningún escalar de esos cajones puede ser el Higgs. Tampoco puede encenderse ninguno sin romper la electricidad, salvo junto con las fuerzas del candado.

**Paso 5. ¿Salen tres familias?** En la red de D20 y 10:19, nunca: 0, 6, 9 o 18. En la segunda red, sí: 450 cuerdas limpias. De ellas, 318 con candado, y 75 sin fuerza de la derecha.

**Paso 6. De dónde sale el tres.** En esas 75, cada plano oculto trae un quark Q, un u y un electrón e. *Tres familias porque hay tres planos.* Los d y los L vienen de otro cajón, el 4.

**Paso 7. El precio.** El producto que da masa al top necesita un campo de cada plano: Q del 1, u del 2 y Higgs del 3; o bien Q del 2, u del 1 y Higgs del 3. Los planos 1 y 2 giran lo mismo, y nada los distingue. Salen *dos* quarks pesados iguales y uno sin masa. En la naturaleza, el top pesa más de cien veces lo que el charm.

**Paso 8. ¿Se puede evitar con una sola operación?** No por ahí. Para tener familias, h² debe girar los tres planos un tercio. Entonces h solo puede ser, en cada plano, 1/6 o 1/6 más media vuelta. Son dos opciones para tres planos: *al menos dos planos coinciden siempre.*

**Paso 9. Qué decisión permite tomar.** La segunda operación no hace falta para quitar las supercompañeras ni para cortar las fuerzas. Hace falta, o algo que haga su papel, para *distinguir el plano 1 del plano 2*. Y tiene un precio, que también sale a mano: los Q de los planos 1 y 2 llevan las mismas cargas, así que una operación que distinga sus planos *deja solo uno de los dos*. La tercera familia tendrá que nacer en otro cajón.

## 1. Correcciones a la sección A

- **A4** pensaba en E7 cortada a SU(8). En la segunda red no hay E7. El candado lo hace una E6 oculta, cortada a SU(6) × SU(2) o a SU(4) × SU(2) × SU(2): cuentan *todas sus fuerzas juntas*, no una sola. Las medias cargas son impares en ese producto.
- **A7** esperaba escalares malos en casi todas. Con candado, 176 de 318 no tienen ningún escalar impar con color. Hay 12 donde no sienten ni color ni fuerza débil.
- **A8(d)** temía que faltara un (4,1,2). En las 75 no hace falta: no hay fuerza de la derecha que romper.

## 2. El recuento

**Primera red, E8 × E8 × E6** (`build_oneturn.py count, square, squares`; completa). `numerical`

| Paso | quedan |
|---|---:|
| ternas de etiquetas | 101 331 |
| 6V en la red, una de cada intercambio | 18 522 |
| V² múltiplo de 1/3 | 3117 |
| sin taquión | 426 |
| y sin gravitino | 377 |
| y con sitio para color y débil, k_Y = 5/3 | 307 |
| **y con tres familias iguales** | **0** |

Sitios limpios con familias iguales: 0 en 201; 6 en 12; 9 en 4; 18 en 4. Con 6 y 9 hay candado en SU(8). Con k = 1 o 2 el número nunca es igual para Q, u, d, L y e.

*Por qué nunca tres.* Con k = 3, Q + u = N, donde N son los dieces netos de la cuerda de h². Lo da la mano, y se cumple en los 4169 sitios. Tres familias piden N = 6. Los 40 giros de orden tres de esta red dan N = 0, 9, 12, 18 o 36. `numerical`, lista cerrada

- *No casa:* build-noexo cuenta 3136 desplazamientos donde yo cuento 3117. Mi número sale de dos maneras; no sé de dónde vienen los otros 19.

**Segunda red, N(E6⁴) menos una SU(3)** (`squares`, `six`). Aquí N = 0, 3, 6, 9, 12, 15, 18 o 21. De 10 137 giros de orden tres que cierran, 6480 sitios tienen N = 6. Los reduzco a 309 por el recuento de fases de sus raíces, y pongo encima todas las mitades, también una por recuento. `numerical`, acotado

| Paso | quedan |
|---|---:|
| V | 745 848 |
| cierran | 373 014 |
| sitio para color y débil con k = 3, k_Y = 5/3 | 112 464 |
| tres familias iguales | 15 582 |
| **sin taquión, y ninguna tiene gravitino** | **450** |
| con candado en toda media carga | 318 |
| sin escalares impares de color | 176 |
| **nuestro lado, solo SU(3) × SU(2)** | **75** |

Son 132 contenidos distintos; las 75 son 16. Las demás de las 318 llevan dentro fuerza de la derecha, sola o en SU(6).

**¿Por azar?** En 4393 V al azar con sitio, 23 % tienen tres familias, 6 % no tienen taquión y 24 % tienen candado. Las dos primeras juntas serían 63; hay 112. *El tres no es raro en esta red: la red ya lo trae.* El filtro duro es el taquión.

**Controles.** Anomalías cero, salvo el axión, en una de cada nueve de las 450 y en 60 de la primera red.

## 3. La ley, estado por estado (`build_onebest.py law, every`)

Cuerda 38, 1210 estados sin masa:

| cajón a | vuelta de planos 1, 2, 3 | Q + color/3 | fermiones | escalares |
|---:|---|---|---:|---:|
| 0 | 0, 0, 0 | entero | 159 | 194 |
| 1 | 1/6, 1/6, 2/6 | **media** | 32 | 64 |
| 2 | 2/6, 2/6, 4/6 | entero | 0 | 185 |
| 3 | 3/6, 3/6, 0 | **media** | 32 | 64 |
| 4 | 4/6, 4/6, 2/6 | entero | 193 | 185 |
| 5 | 5/6, 5/6, 4/6 | **media** | 0 | 64 |

Más 38 bosones de fuerza, todos en el cajón 0. «Media» quiere decir semientero. Los fermiones se cuentan de mano izquierda.

La ley vale también para los estados pesados: sale de p ∈ red + aV, sin usar la masa. `symbolic`. *Qué es elegido:* que V · x = 1/2, o sea k = 3. *Qué se reproduce:* que toda media carga esté en un cajón con signo, y que las medias cargas giren los planos 1 y 2.

## 4. Las familias son los planos

**Lo contado** (75 de 75, `every`). `numerical`

- Q, u, e: uno por plano, los tres en el cajón 0. Los d y L netos, del cajón 4, menos lo que restan uno y dos del cajón 0.
- Productos Q u H de primer orden: exactamente (1,2,3) y (2,1,3), con el mismo Higgs.
- Los Q de los planos 1 y 2 tienen *las mismas cargas bajo todas las fuerzas*. Ningún término D los separa.

**A mano, la causa.** `symbolic` los pasos 1 a 3, a nivel árbol

1. h² gira (1,1,1)/3 salvo vueltas enteras: trata igual los tres planos. Si un diez nace en el cajón 0, nace tres veces. Seis dieces netos son dos dieces por tres planos.
2. h³ gira media vuelta los planos 1 y 2, no el 3. De un diez deja Q en 1 y 2, y u, e en 3. Del otro, al revés. Queda uno de cada por plano.
3. El producto es antisimétrico en los planos: pide uno de cada. Los planos 1 y 2 giran lo mismo, y una rotación entre ellos respeta h. Las dos masas son iguales.

**Planos gemelos, enunciado.** *Hipótesis:* un solo generador de orden seis, k = 3, familias quirales. Entonces h² debe girar los tres planos ±1/3: si dejara uno quieto, N = 0 y Q + u = 0. Raíz cuadrada de 1/3 de vuelta hay dos, 1/6 y 4/6. Tres planos, dos opciones: dos coinciden. `symbolic`

- *Consecuencia probada:* si Q y u nacen en el cajón 0 y el Higgs en el plano distinto, hay dos quarks pesados iguales a primer orden.
- *No probado:* que no haya salida por productos de orden más alto, ni con familias de otro cajón. Con candado, 243 cuerdas sí dan Higgs con un solo quark pesado. *Todas llevan fuerza de la derecha.*
- Un giro (1,2,3)/6, con tres planos distintos, no sirve con k = 3: su cuadrado deja un plano quieto.

**Qué tendría que hacer la segunda operación.** Una operación nueva g deja pasar un estado si su fase es entera: p · W más la vuelta de su plano. Q₁ y Q₂ tienen el mismo p. Si g gira distinto los planos 1 y 2, las dos fases difieren: *como mucho pasa uno de los dos*. Lo mismo vale para los u. Entonces el producto doble se queda en uno, y hay un solo quark pesado, pero el cajón 0 da a lo sumo dos familias. La otra debe nacer en un cajón de g. `symbolic`. *Es una condición sobre la cuerda siguiente, no una cuerda.*

## 5. Las mejores, frente a 10:19

| | 10:19 | **12** | **32** |
|---|---|---|---|
| operaciones | 3 | **1** | **1** |
| fuerzas de nuestro lado | SU(4) × SU(2) × SU(2) | **SU(3) × SU(2)** | **SU(3) × SU(2)** |
| candado | SU(8) | SU(4) × SU(2) × SU(2) juntas | SU(6) × SU(2) juntas |
| familias; k_Y | 3; 5/3 | 3; 5/3 | 3; 5/3 |
| parejas de más | 2 Q, 2 u, 2 e, 9 d, 8 L | 8 d, 7 L | 8 d, 13 L |
| medias cargas | 32 dobletes débiles | **no sienten color ni débil** | sienten las dos |
| escalares impares con color / débiles | sí / sí | **0 / 0** | 0 / 96 |
| Higgs con producto Q u | 11, un quark cada uno | 1, *dos quarks iguales* | 1, *dos quarks iguales* |
| fuerzas que se juntan: fallo, 1 ÷ α | 0,0; 20 | **6,1**; 41 | 0,0; 23, *con parejas del candado ligeras* |

- **La 12 es la más limpia.** Sus medias cargas solo sienten la electricidad y el candado. Con D = 0 caben encendidos neutros que dejan solo la hipercarga y el candado: no he mirado F = 0. *Sus fuerzas no se juntan* con las parejas que trae: le faltan parejas Q.
- **La 32** las junta solo si bajan parejas con media carga que sienten el candado. Son masas elegidas, y el candado confinaría antes.
- La prueba de caída y la de quién se enciende primero son de build-onetest. Su lista ya está subida.

## 6. Límites

- Dos redes, y un solo giro, (7,1,2)/6. Color y débil en un mismo bloque, a nivel uno.
- La segunda red está reducida por recuentos de fases: puede haber V distintas que he tomado por iguales.
- Se eligen cuatro dimensiones, seis coordenadas compactas y k = 3.
- No casan las frases «una sola familia pesada» y, en la 12, «las fuerzas se juntan».

## 7. Títulos propuestos

- **R18500** Con un generador de orden seis y V · x = k/6, Q + color/3 = a · k/6 (mod 1): la carga y el giro de los planos los cuenta el mismo cajón. `symbolic`; 609 722 estados, `numerical`
- **R18501** La vuelta entera de más no cambia la condición de V. `symbolic`
- **R18502** k = 3: Q + u = N, los dieces netos de h². `symbolic` y `numerical`
- **R18503** En E8 × E8 × E6, un generador nunca da tres familias: N nunca es 6. `numerical`, lista cerrada de los giros (7,1,2)/6
- **R18504** En N(E6⁴) menos SU(3) hay 450 cuerdas limpias de un generador con tres familias; 318 con candado. `numerical`, acotado
- **R18505** 75 dejan en nuestro lado solo SU(3) × SU(2). `numerical`
- **R18506** En ellas cada plano trae un Q, un u y un e. `numerical`, con causa `symbolic`
- **R18507** Un generador con k = 3 y familias tiene siempre dos planos gemelos. `symbolic`
- **R18508** Con Q y u en el cajón 0 y Higgs en el plano distinto, top y charm son iguales a primer orden. `symbolic`
- **R18510** Una segunda operación que distinga los planos gemelos deja un solo top y como mucho dos familias en el cajón 0. `symbolic`
- **R18509** La cuerda 12: medias cargas y escalares impares ciegos al color y a la débil; las fuerzas fallan en 6,1. `numerical`

## 8. Siguiente paso exacto

Tomar la 12 y añadir *una* media vuelta g que distinga los planos 1 y 2, (0,1,1)/2 o (1,0,1)/2, con un desplazamiento W de orden dos que no corte ni SU(3) × SU(2) ni el candado. El apartado 4 dice ya lo que pasa en el cajón 0: un solo top, y como mucho dos familias. *Pregunta concreta:* ¿qué W dejan en los cajones de g exactamente lo que falta, un Q, un u y un e? Es un recuento corto: un solo V, y W por mitades de raíz en cinco bloques.

## A. A mano, antes de contar

**Qué es.** Un solo elemento de orden seis, h. A la derecha gira los planos (7,1,2)/6: es (1,1,2)/6 con una vuelta entera de más en un plano. Una vuelta entera no mueve un bosón y cambia el signo de un fermión. A la izquierda desplaza V. Solo hay seis cajones, a = 0…5, el número de veces que la cuerda da h al cerrarse.

**A1. La condición de V.** La vuelta de más es la flecha f = (1,0,0,0), y v · f = 0. El cuadrado del giro sube en 1, y 6 × 1 ÷ 2 = 3 es entero. *La condición de V es la misma que sin la vuelta:* la lista de desplazamientos de orden seis que ya teníamos sirve entera. `symbolic`

**A2. Cubo y cuadrado.** h² es un giro de orden tres sin signo, y conserva una supersimetría. h³ es media vuelta con signo, y la quita.

- Cajones pares: nacen de una cuerda con supercompañeras, la de h², y h³ deja pasar de cada pareja *o* el bosón *o* el fermión.
- Las fuerzas que quedan no tienen gauginos. Los fermiones del cajón 0 con carga de fuerza son de las fuerzas perdidas.

**A3. La ley de cargas.** Sea x la raíz perdida que unía color y fuerza débil, con V · x = k ÷ 6. En el cajón a,

    Q + color/3 = a · k/6      (mod 1)

La fracción de carga es el número del cajón. Como h también gira los planos a veces:

- k = 1: fracción de carga = *fracción de vuelta del plano 1* que dan los planos al recorrer la cuerda;
- k = 2: fracción de carga = fracción de vuelta del plano 3;
- k = 3: fracción de carga = tres veces la del plano 1.

*Esta es la frase que une planos y cargas.* Vale para todo estado, y no se pone a mano: sale de que hay un solo generador. Lo que sí se elige es k. `symbolic`

**A4. ¿Atado?** Hace falta una raíz oculta y con V · (x + y) entero, en el centro de fuerzas que queden. k = 3: E7 cortada a SU(8). k = 2: E6 a SU(3)³, o E8 a SU(9). k = 1: E8 a SU(6) × SU(3) × SU(2), las tres juntas (build-onelaw). Si se cumple, ninguna fracción queda suelta.

**A5. De dónde salen las familias.** Una partícula normal tiene Q + color/3 entero, así que a · k es múltiplo de 6:

| k | cajones con partículas normales |
|---|---|
| 1 | solo 0 |
| 2 | 0 y 3 |
| 3 | 0, 2 y 4 |

Con k = 3, h² deja SU(5) entera, y h³ corta cada diez: pasa Q, o pasan u y e. Para tres familias la cuerda de h² necesita *seis* dieces netos.

**A6. ¿Qué plano, qué partícula?** En el cajón 0, un escalar del plano i cumple p · V = φᵢ (1/6, 1/6, 2/6), y un fermión, φᵢ + 1/2. Dentro de un mismo diez o cinco de SU(5), las partes difieren en V · x. Con k = 3: *lo que siente la fuerza débil y lo que no la siente están en planos de distinta clase* (1 y 2, o 3). La regla separa débil de no débil. No separa quark de leptón: para eso h tendría que cortar también SU(4).

**A7. Los escalares malos.** Están en los cajones impares, con k = 3 justo los de media carga. Con un solo generador esos cajones siguen ahí. *Espero que aparezcan en casi todas.* Es otra operación, no otro sitio.

**A8. Qué la mata, dicho antes.** (a) taquión en los cajones 1 o 5; (b) seis dieces que no se reparten tres y tres; (c) candado: la misma V debe cortar las dos raíces a la vez; (d) ningún (4,1,2) para romper la fuerza derecha.
