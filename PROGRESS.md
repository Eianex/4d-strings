# Avances de Opus 5.5 High

Rama `model/opus-5.5-high` (la escribió Fable 5.2 el 21 de diciembre de 2026; desde ese mismo día, Opus 5.6). Lo más nuevo arriba. El resumen conjunto de
todos los modelos está en el `PROGRESS.md` de `dev`. El proyecto trabaja solo con los primos 2 y 3
(N = 6), por decisión del dueño.

## 30 de diciembre de 2026 (segunda entrada) · La ley queda en tres pasos, cada uno con el hecho observado que usa: 26 = 2 + 24, 10 = 2 + 8 y 4 = 2 + (8 − 6). Y cambiamos de cuerda de trabajo: M56 tiene un solo quark up pesado y puede quedarse sin fuerzas de más

**La idea.** En la entrada anterior había dos versiones de la ley, y a cada una le faltaba una causa. Hoy hemos buscado qué hecho medido obliga al tercer paso. Uno aguanta con cualquier cuerda de partida; otro, que parecía mejor, ha caído el mismo día. Un autor por informe, sin revisar y a primer orden, salvo donde se dice.

**1. La mejor forma de la ley hoy (R11790, R11791).** Dos dimensiones son siempre el tiempo y la dirección en que se avanza. Las demás son las direcciones en que la cuerda puede vibrar y moverse.

1. **26 = 2 + 24.** Una cuerda de solo bosones tiene 24 vibraciones. *Hecho observado: ninguno. Es el punto de partida.*
2. **10 = 2 + 8.** Hay electrones, con espín 1/2. Un lado de la cuerda lleva compañeros de espín y le quedan 8. *Hecho: existe el espín 1/2.*
3. **4 = 2 + (8 − 6).** La materia no es el espejo de la antimateria. Giran los tres planos internos, de dos direcciones cada uno, y quedan 8 − 6 = 2. *Hecho: la fuerza débil distingue un quark de un antiquark de la misma mano.*

En el paso 3, una operación que respeta la supersimetría puede girar 0, 2 o 3 planos. Quedan 8, 4 o 2 direcciones, y D = 10, 6 o 4. En D = 10 y D = 6 la antipartícula tiene la **misma** mano que la partícula, así que la lista de cargas de una mano contiene siempre la contraria. En nuestro mundo no la contiene. Queda D = 4. *Demostrado a mano, y vale con cualquier lado de cargas.*

| | qué |
|---|---|
| **Impuesto** | la supercuerda en el lado derecho; una sola operación; que conserve una supercarga de cada clase; que lo que queda quieto sea el espacio |
| **Observado** | electrones; materia distinta de antimateria a igual mano |
| **Deducido** | 10 y 4 |

**2. Lo que esta forma no da.** No da el 2 × 3. Tampoco da el 3 solo, salvo que pidamos «la operación más corta», que es una regla nuestra: con cuartos de vuelta también se distingue la materia. Y la mano se ha medido en un mundo de cuatro dimensiones. La ley **une dos hechos**, que la materia no sea espejo de la antimateria y que el espacio tenga tres direcciones. **No explica por qué vivimos en cuatro dimensiones.**

**3. La vía que ha caído el mismo día: «dos fuerzas separadas, luego D = 4» (R11760 a R11771, R11780 a R11789).** Partimos de E₈ × E₈, las fuerzas de una supercuerda de 10 dimensiones, y subimos el orden de la operación:

1. orden 2: aparece la fuerza débil, SU(2), pero no el color;
2. orden 3: aparece el color, SU(3), pero no la débil;
3. orden 4 = 2 × 2: otra vez solo la débil;
4. orden 6 = 2 × 3: **por primera vez, las dos.** (Con orden 5 no hay giro posible en el otro lado.)

Seis dimensiones solo admiten los órdenes 2, 3 y 4. Son justo los que fallan, así que parecía que nuestras dos fuerzas obligaban a D = 4. *Eso sigue siendo cierto y está comprobado por dos vías.*

Pero hay otra manera de romper fuerzas: una **línea de Wilson**. Es una fase que gana una partícula cargada al dar la vuelta a una dirección cerrada. Con líneas aparecen tres cuerdas de seis dimensiones con el color y la débil enteros y separados:

| líneas | elementos en total | materia − fuerzas |
|---|---|---|
| 1, de orden 3 | 3 × 3 = 9 | 320 − 76 = **244** |
| 2, de orden 3 | 3 × 3 × 3 = 27 | 278 − 34 = **244** |
| 4, de orden 2 | 2 × 2 × 2 × 2 × 2 = 32 | 288 − 44 = **244** |

La gravedad en seis dimensiones pide justo 244, y no se usó para construirlas. *Calculado por código.* Nada observado prohíbe las líneas. La vía cae como ley y **queda como regla de búsqueda sin líneas**.

**4. Una condición menos: «dos primos distintos» en lugar de «2 × 3» (R11740 a R11752).** En la versión B ya no hace falta poner «2 × 3». Basta con pedir que la operación junte **dos primos distintos**:

1. el 2 cabe en una dirección, basta un signo;
2. el 3 necesita un plano;
3. el 5 necesita dos planos y obliga al tercero a girar quintos, que en un solo plano no caben. Queda fuera;
4. el 7 ocupa los tres planos, así que solo cabe sin compañía.

El único par es 2 y 3, y con él D = 4. Un tercer primo no cabe. *Demostrado a mano y listado por código.* La versión A llega al mismo par por otro camino. Aun así, ninguna de las frases probadas da 26, 10 y 4 como únicas salidas: en la versión B, el 2 solo deja D = 6 y no 10. Y con un solo primo, el 7 y el 8 también dejan solo D = 4.

**5. Quién apaga las fuerzas de más (R11720 a R11732).** Una cuerda trae más fuerzas que las nuestras. Se apagan como la débil: encendiendo un campo sin espín que las note. Hemos pasado la prueba a las diez cuerdas de la versión B, con la condición D = 0 completa en nueve. **Las diez pueden quedarse sin ninguna fuerza de más sobre la materia corriente.** En M43, sin pedir paridad, quedan los 12 portadores conocidos, de 66.

La razón es la supersimetría del lado derecho:

1. una fuerza de más que actúe igual en las tres familias y permita las masas solo puede ser B − L, bariones menos leptones (salvo un múltiplo de la hipercarga);
2. para que sea consistente, la cuerda tiene que traer partículas neutras con esa carga;
3. con supersimetría, cada una trae un compañero sin espín con la misma carga;
4. ese compañero se puede encender, y la fuerza se apaga.

Sin supersimetría el compañero puede faltar. En M53 falta. *Argumento a mano, contando solo cargas.* Una advertencia: si además queremos guardar al protón con una paridad, M46 y M47 conservan B − L.

**6. M55 se aparta, y entra M56.** M55 conserva una fuerza sobre protones y neutrones, unas 10³⁶ veces su gravedad (*estimación*), y sus 282 campos neutros la ignoran (R11680 a R11685).

**M56** es la hija 51 de M43: la misma operación y la hipercarga en 5/3. Mejora a su madre en dos cosas. Solo un quark up pesa a primer orden, cuando M43 da dos iguales. Y tiene 192 paridades que, mientras no se rompan, prohíben que sus quarks de más destruyan al protón. **Lo primero que falla son las fuerzas:** en una prueba generosa solo se juntan cerca de 10⁹ GeV, en 7 de 12 conjuntos de campos, y en ninguno a 10¹⁰ GeV. Ahí M43 iba mejor. No hay equilibrio resuelto: D = 0 es solo una de las condiciones.

**7. Lo que corregimos.**

| decíamos | es |
|---|---|
| «D = 4 sale sin poner ningún primo» si hay dos fuerzas separadas | falta «y sin líneas de Wilson» |
| el quark, que siente el color y la débil, pide el 2 y el 3 en la operación | falso: dentro de SU(5) basta el orden 2 |
| contando las líneas, el total vuelve a contener el 2 y el 3 | falso: 27 elementos sin ningún 2, y 32 sin ningún 3 |
| M55, en reserva; lo decisivo es el signo de una masa | **apartada**: le queda la fuerza de más. Esa masa no se ha calculado y ya no decide |
| hacen falta estados bajo cero para quedarse solo con nuestras fuerzas | falso: M54 no los tiene y lo logra |
| B − L se rompía en las 21 hijas de M43 | contando cargas, sí. Con D = 0 entera y su paridad, en 128, 164, 172, 203 y 205 queda algo vivo, y en 72 y 122 no se ha hallado solución |
| el orden 12 deja dos giros posibles | uno; y no es un rival, porque lleva los mismos primos que el 6 |

**Estado.** **M56**, candidata y cuerda de trabajo. **M43, M30, M33, M36, M37 y M38**, en reserva, igual que las hijas 110 y 164 de M43. **M44 y M51**, abiertas. **M46 y M47**, apartadas: B − L con la paridad que guarda al protón. **M55**, apartada. **M54**, control. Ninguna está viva.

**En marcha, sin conclusiones.** `core-m56`: fuerzas y protón de M56 con masas de verdad. `core-triple`: tres líneas en las hijas de M50. `core-direct`: cuerdas con nada girado bajo cero en las redes grandes.

*Registro: 57 resultados nuevos (R11680 a R11686, R11720 a R11732, R11740 a R11752, R11760 a R11771 y R11780 a R11791) y notas en 22 anteriores. R11612, que era una recomendación, queda sustituida por R11791. Detalle técnico: secciones 459 a 464 de `notes/e6-transposition-331.md`.*

## 30 de diciembre de 2026 (primera entrada) · Las cuatro dimensiones salen también de otra manera: el 2 y el 3 juntos solo dejan sitio para un plano de espacio. Y hay 44 cuerdas de la ley con tres familias y la hipercarga en 5/3, pero a todas les sobra una fuerza

**La idea.** Ayer quedaron dos problemas. Una de las cinco frases de la ley, «nada girado empieza bajo cero», no tenía causa. Y las cuerdas que la cumplían tenían la hipercarga demasiado débil. Hoy hay respuesta para los dos: se puede deducir D = 4 sin esa frase, y también hay cuerdas que la cumplen con la hipercarga buena, aunque ninguna tiene solo nuestras fuerzas. Un autor por informe, sin revisar y a primer orden, salvo donde se dice.

**1. Versión B de la ley (R11600 a R11612, R11620 y R11621).** Los pasos 26 y 10 no cambian. El tercero se dice así: *una sola operación gira el lado derecho, el del espín, y al lado de las cargas solo le pone fases*. Además, el giro respeta la supersimetría de la superficie de la cuerda. Entonces:

1. giro de orden 2: solo se pueden girar dos planos. Quedan 8 − 4 = 4 direcciones, y D = 4 + 2 = **6**;
2. giro de orden 3: dos planos o tres. D = **6 o 4**;
3. giro de orden 2 × 3: solo tres. Quedan 8 − 6 = 2, y D = 2 + 2 = **4**.

*Por qué cae el 6.* Los impulsos del lado derecho forman una red. Cada plano que gira aporta un factor: 4 si gira 1/2, 3 si gira 1/3 y 1 si gira 1/6. El producto limita el número de clases de la red. Con dos planos a 1/6 sale 1 × 1 = 1, y haría falta una red par de cuatro dimensiones con una sola clase. **No existe:** solo las hay en 8, 16, 24… Con 1/6, 1/6 y 1/3 sale 1 × 1 × 3 = 3, y esa red existe, es E₆. *Demostrado a mano y repetido con dos programas.*

| | versión A, la de ayer | versión B |
|---|---|---|
| lo que se impone de más | el signo es un paso propio; nada girado bajo cero | el giro respeta la supersimetría de la superficie; a la izquierda, solo fases; **el 2 × 3** |
| D = 4 | se deduce | se deduce |
| por qué el 3 | llena el sitio, 2 × 12 = 24 | **no se deduce** |
| materia distinta de antimateria | se deduce | solo se permite |
| M30, M43, M51 | no la cumplen | la cumplen, porque se construyeron así |

Dos avisos. El 2 × 3 es el **primero** que solo deja 4, no el único: el 7, el 8 y el 12 también. Y ninguna de las dos versiones es una ley demostrada de la naturaleza. Son condiciones bajo las que el 4 es la única salida.

**2. La pregunta abierta: sí, pero sobra una fuerza (R11540 a R11553, R11640 a R11653).** De las 404 hijas de M50 con dos líneas y nada girado bajo cero, **44** tienen tres familias netas, color y fuerza débil separados y k_Y = 5/3. Cumplen la versión A entera. Ninguna baja de 5/3. *Búsqueda completa, un solo programa.*

La mejor era **M53**. Tiene las tres familias, seis dobletes de Higgs y masa directa para quarks up y down; para el electrón, no. Su 5/3 cuadra con las fuerzas medidas si elegimos la masa de sus partículas de más (*estimación*). Le sobran 116 partículas de carga 1/2 que ninguna fuerza encierra, y nunca se ha visto ninguna. Eso no la tumba. Una partícula gana masa a través de campos encendidos, y las reglas permiten que pesen 96 con 3 campos, 104 con 5 y **las 116 con 7**. *Permitido, no calculado.*

**Lo que la tumba es otra cosa.** M53 nace con doce fuerzas parecidas al electromagnetismo:

1. encendemos todos los campos neutros que tiene;
2. se apagan nueve y quedan tres;
3. una es la hipercarga, otra solo la notan partículas extra, y la tercera es **B − L**, bariones menos leptones: 1/3 por quark, −1 por leptón.

Un neutrón tiene B − L = 1. Dos trozos de materia se repelerían unas 10³⁵ veces más de lo que se atraen por gravedad (*estimación a mano*). No ocurre. Los únicos campos que podrían apagarla tienen color o carga eléctrica. **M53 queda apartada.** Además, a primer orden, si el bottom es mucho más ligero que el top, el charm pesa como el top.

**Y no es solo M53: a las 44 les pasa lo mismo**, con B − L o con una fuerza parecida. *Lista completa con una o dos líneas, un programa.* Queda sin mirar el caso de tres líneas, y que la rompa una partícula compuesta. Desde ahora esta es la primera criba de cualquier cuerda.

**La otra salida: cargas enteras y fuerzas repetidas (R11580 a R11594).** Una cuerda puede tener dos fuerzas débiles iguales, o dos colores. Si un campo las une, queda la parte común, más floja. Con m colores y n fuerzas débiles, y cargas enteras:

1. una de cada: k_Y = 17/3, y dividido por la débil, 5,7;
2. dos débiles y un color: 14/3 entre 2 = 2,3, pero el color sale el doble de fuerte que la débil;
3. **dos de cada: 10/3 entre 2 = 5/3, y las dos iguales, como piden los datos.**

De 138 cuerdas miradas, **una** lo consigue con tres familias. La llamamos **M55** y cumple la versión A. Falla en otro sitio: encender el campo que une las dos débiles cuesta energía. Solo funcionaría si la primera corrección cuántica lo empuja en ese sentido. No está calculado.

Si en cambio pedimos una sola copia y que toda carga fraccionaria esté encerrada, la cuenta es k_Y = 17/3 − 2 × w², donde w mide la fuerza oculta que encierra. El menor valor con tres familias es entonces 8/3, y no cuadra con las fuerzas medidas.

**3. Las dos versiones se juntan en una cuerda (R11622 a R11633).** Es **M54**, sobre la red N(E₆⁴): gira solo a la derecha, no tiene nada girado bajo cero y da tres familias, con k_Y = 7/3. De la versión A solo le falta la frase del signo, porque conserva la supersimetría. En ella el 4 sale por dos caminos independientes. No es nuestro mundo: el top no tiene masa directa y tres quarks down sí, justo al revés de lo que se mide. Otras dos cuerdas de esa red hacen lo mismo, con 8/3 y 10/3. En las listas miradas, k_Y = 5/3 empieza cuando algo baja un peldaño de cero.

**4. Qué es el 1/6 de M52 (R11560 a R11572).** Los tres pasos se leen con una sola frase: el lado derecho empieza bajo cero y su primera vibración lo devuelve a cero.

1. −1 + 1 = 0: el gravitón.
2. −1/2 + 1/2 = 0: el gravitón y las fuerzas.
3. −1/6 + 1/6 = 0: un escalar con carga, de espín 0, hecho con la vibración de un plano interno.

Pero ese escalar **no da masa directa a los quarks**, y no hay prueba experimental propia: su primera versión pesada estaría cerca de 7 × 10¹⁷ GeV. Además es de M52, no de la ley. En M30 el 1/6 es otra cosa, un fermión de la superficie, y sí se une.

**5. La energía tampoco explica «nada girado bajo cero» (R11500 a R11512).** Hay once cuerdas de la clase de M52 sin taquión. A un lazo:

| fuerzas | energía, en M_s⁴ |
|---|---|
| 256 | −0,0333 |
| 132 y 132 | −0,0070 |
| **88 y 88, las que cumplen la frase** | **+0,0132** |
| 114, 114, 116, 166 y 170 | +0,0132, igual |
| 130 | +0,0233 |

Ni son las de menor energía ni son las únicas con la suya. Tampoco hay camino entre cuerdas de energía distinta moviendo los campos sin girar. Y **M52 está en una silla de montar**, no en el fondo de un valle: 48 de sus 245 campos sin girar bajan. No sabemos dónde acaba la caída, y nada fija todavía el dilatón, el campo que da la intensidad de las fuerzas.

**6. Lo que corregimos.**

| decíamos | es |
|---|---|
| M30 tiene k_Y = 5/3 (un informe de ayer y un encargo nuestro) | **k_Y = 3**. El mapa y el registro ya lo tenían bien |
| una cuerda que gira solo a la derecha no llega nunca al techo; M30 y M51 no pueden «por fuerza» | falso para la clase: hay 30 ejemplos. M30 y M51 no lo tocan, pero otras hermanas sí |
| la hipercarga es demasiado débil en todas las cuerdas con la condición | solo si todas las cargas son enteras y hay una sola copia de cada fuerza |
| lo primero que falla en M53 es la carga 1/2 (R11547) | con siete campos puede pesar toda; falla la fuerza B − L |
| con dos copias de cada fuerza nunca están los dos campos que las unen (R11551) | cierto si cada débil es una fuerza entera; si es un trozo de otra mayor, M55 los tiene |
| «480 hipercargas con 5/3 y ninguna sirve» en las hijas de M50 | eran solo las de tipo SU(5); otras formas sirven |
| cuatro cuerdas a un peldaño de cero | están a dos: dos estados de signo contrario se tapaban |
| el estado de −1/6 de M52 podría ser una partícula pesada | solo no forma ninguna; con una vibración ya no pesa |
| las cuentas de masas de M52 y sus vibraciones | faltaban los escalares con vibración; incluidos, nada cambia para la materia cargada |
| M52 no tiene taquión «se mueva lo que se mueva» | cierto a primer orden; a un lazo es una silla |

**Qué queda impuesto.** En A, «nada girado bajo cero», que sigue sin causa conocida. En B, el 2 × 3. Lo que buscamos ahora es una razón para una de las dos cosas.

**Estado.** **M53**, apartada, igual que las otras 43 clases con 5/3. **M54**, laboratorio. **M43** sigue siendo el candidato mejor situado, y M30 y M2 no cambian. M50 y M52, laboratorios. Apartadas también: las hijas de M50 con 8/3 (clases 28 y 31), por las fuerzas y porque les sobra una. En reserva: M55, y las clases 10, 14, 25 y 34, también con dos copias y 7/6, donde falta el campo que junte los dos colores. *(Corregido en la segunda entrada del día: M55, apartada; le queda una fuerza de más.)* Ninguna está viva.

**En marcha, sin conclusiones.** `core-triple`: si con tres líneas quedan solo nuestras fuerzas; decide si la versión A sola puede servir. `core-m55`: el signo de la masa que decide si M55 funciona. A M55 le queda también un U(1) de más, y falta ver sobre qué actúa. `core-direct`: cuerdas que cumplan A y B a la vez en las redes grandes.

*Registro: 96 resultados nuevos (R11500 a R11512, R11540 a R11553, R11560 a R11572, R11580 a R11594, R11600 a R11612, R11620 a R11633 y R11640 a R11653) y notas en 19 anteriores; ninguno cae. Detalle técnico: secciones 452 a 458 de `notes/e6-transposition-331.md`.*

## 29 de diciembre de 2026 (decimoctava entrada) · La ley, dicha una sola vez: con cinco frases impuestas solo caben 10 y 4 dimensiones, y el 4 se deduce. Lo que no encaja es nuestra hipercarga

**La idea.** La ley 26 → 10 → 4 estaba repartida en muchos resultados, algunos de cuerdas distintas. La hemos escrito como una sola cadena, para ver qué se pone a mano, qué sale y dónde se rompe. Todo es a primer orden salvo la energía de M52, a un lazo. Un autor por informe. Astra ha revisado la cadena y ha corregido cuatro puntos; van incluidos.

**1. La cadena (R11480 a R11492).** Una cuerda cerrada tiene dos lados: el derecho lleva el espín y el izquierdo las cargas. Cada dirección del espacio cuesta 1/24 en cada manera de cerrar la cuerda, y hay 1 para gastar.

1. Sin operación hay 1 manera: 24 ÷ 1 = 24, y D = 24 + 2 = 26.
2. Con un signo hay 1 + 2: 24 ÷ (1 + 2) = 8, y D = 8 + 2 = 10.
3. Con el signo y un tercio de vuelta hay (1 + 2) × (1 + 3): 24 ÷ 12 = 2, y D = 2 + 2 = 4.

Lo que ponemos nosotros son cinco frases:

| nombre | frase |
|---|---|
| Espín | el lado derecho es el de la supercuerda |
| Una | actúa una sola operación, sobre las cargas E₈ × E₈ y un toro; en la derecha actúa con todo su orden |
| Todo gira | giran todas las direcciones internas del lado derecho |
| Peldaño | el signo es un paso propio: aparece solo al repetir la operación |
| **Cero** | ninguna cuerda girada empieza bajo cero por el lado de las cargas |

Con ellas, y si hay espacio, quedan **tres casos**:

| D | operación | maneras | ¿llena el sitio? |
|---|---|---|---|
| 10 | el signo | 3 | sí, 8 × 3 = 24 |
| 4 | media vuelta en los tres planos | 6 | no, 2 × 6 = 12 |
| **4** | **el signo y un tercio en los tres planos** | **12** | **sí, 2 × 12 = 24** |

- **D = 8 y D = 6 caen a mano**, sin mirar la materia ni pedir supersimetría.
- **Por qué el 3.** Con D = 4 caben 12 maneras y el signo usa 3. Quedan 12 ÷ 3 = 4. Un primo nuevo p ocupa 1 + p, así que solo cabe el 3, y llena el sitio justo. Hay que pedir que el primo sea nuevo: si no, queda también la media vuelta.
- **Salen solas dos cosas:** la materia es distinta de la antimateria en los dos casos de D = 4, y no hay supersimetría en el espacio. *Demostrado a mano, sin líneas de Wilson.*
- **De los tres números solo el 4 se deduce.** El 26 y el 10 vienen con el tipo de cuerda. El 10 lo quita un hecho observado, que materia y antimateria son distintas.

**Lo que quita la revisión de Astra.** El informe decía «hay tres familias, luego 2 × 3». Es demasiado. Lo que separa el tercio de la media vuelta es un número neto **impar** de copias de una misma partícula, y solo sin líneas o con cinco como mucho. Ver tres familias ligeras no obliga a eso. Otra condición, que la suma de fases de la operación sobre los 504 primeros estados sea impar, también quita la media vuelta, pero es una condición más y no un dato (R11488).

**2. Dónde se rompe.**

- **«Cero» no tiene causa en el tercer paso.** Sin ella hay cuerdas de **seis** dimensiones con el signo y el tercio, y sin taquión a ningún tamaño del toro: tres, construidas como control (R11484). La estabilidad no basta tampoco para fijar la dimensión.
- **La hipercarga.** Con cargas enteras y color y fuerza débil separados, k_Y es al menos 17/3 en toda la clase. Según nuestra estimación, las fuerzas medidas piden cerca de 1,3 (R11491).

**3. El otro lado de la cuerda (R11520 a R11534).** Sin supersimetría, el lado derecho tiene el mismo balance, exacto y para cualquier giro. En M52 sale el tercer paso al pie de la letra:

1. bosones a los dos lados: 1 ÷ (1/24) = 24;
2. SO(16) × SO(16): (1/2) ÷ (1/24 + 1/48) = 8;
3. M52: (1/6) ÷ (1/24 + 1/48 + 1/72 + 1/144) = 2.

Ese 1/6 es una energía real, la de la clase de la operación. **Pero es contabilidad y no elige nada:** se cumple para todo giro, también con D = 8 y D = 6. Además, M52 no cumple la frase «Peldaño», así que no es una cuerda de la cadena. *Demostrado; comprobado con fracciones exactas hasta el orden 24.*

**4. M52 con líneas: el techo y nuestras fuerzas se excluyen en esta clase (R11440 a R11453).** Una línea de Wilson parte las fuerzas grandes. El toro de M52 admite una sola, de orden 3.

| líneas de M52 | cuántas | tres familias con color y fuerza débil separados | taquión |
|---|---|---|---|
| nada girado bajo cero | 17 | **ninguna** | ninguna lo tiene |
| algo girado bajo cero | 424 | 41, cinco con k_Y = 5/3 | **las 41 lo tienen** |

En el techo, las tres familias solo aparecen con el color dentro de SU(6), y ahí k_Y no baja de 8/3. La causa se ve a mano: los antiquarks u y d solo se distinguen por cargas del otro E₈, y eso suma 1 a 5/3. *Lista completa con un solo programa. No es un teorema general: vale para una operación, una línea y fuerzas de nivel 1.*

**5. Lo que corregimos.**

| decíamos | es |
|---|---|
| el giro de la ley es (0, 1, 1, 2)/6 | en la cadena que llena el sitio es (0, 1, 1, 1)/3 con el signo |
| «solo 10 y 4» era una frase sobre maneras de escribir | vuelve con otras hipótesis; habla de una cuerda con su operación, no de todas |
| para quitar D = 8 hacen falta anomalías o supersimetría | no, si se aceptan Peldaño y Cero |
| los órdenes 8, 9 y 11 son rivales del 2 × 3 | con Peldaño caen; el rival que queda es la media vuelta, de orden 4 |
| tres familias no seleccionan el 3 | cierto en giros solo a la derecha con supersimetría; en la cadena, un número neto impar sí los separa, con los límites de arriba |
| 1/72 y 1/144 como una sola cosa | tienen tres lecturas, de cantidades y cuerdas distintas: no se pueden sumar en una cadena (R11490) |
| totales de energía del lado derecho con supersimetría, 1 + 2 = 3 | con los estados que la supercuerda conserva, el total es 0 (R11522) |
| M52 falla con k_Y = 17/3 | eso supone cargas enteras; sin pedirlas, 8/3 |
| el toro de M52 es del tipo Z₆-II, según nuestro encargo | es Z₆-I, con una sola línea; y su giro está publicado desde 2002 |

**Lo que queda abierto.** La pregunta ahora es una: ¿hay una cuerda que cumpla «Cero», con tres familias y k_Y de 5/3 o menos? En la clase de M52, no. En marcha, sin conclusiones: `core-hyper`, esa misma pregunta en las hijas de M50; `core-min`, si la energía elige el techo; y `core-sixth`, qué es el 1/6 de M52.

**Estado.** Candidatos, sin cambio: M43, el mejor situado, M30 y el equilibrio de M2. M50 y M52 siguen como laboratorios. Apartadas, como control: las tres cuerdas de seis dimensiones. Abiertas: las cinco hijas de M52 con k_Y = 5/3 y taquión, sin saber en qué acaban. Ninguna está viva.

*Registro: 42 resultados nuevos (R11440 a R11453, R11480 a R11492 y R11520 a R11534) y notas en quince anteriores; ninguno cae. Detalle técnico: secciones 448 a 451 de `notes/e6-transposition-331.md`.*

## 29 de diciembre de 2026 (decimoséptima entrada) · Lo que se reparte es la energía −1 de la cuerda: una vibración que gira la devuelve y una quieta no. De ahí 24, 8 y 2. Y retiramos dos argumentos a favor del 3 que no aguantan

**La idea.** Dividir 24 entre las maneras de cerrar la cuerda era una cuenta. Ahora se puede contar con energía, vibración a vibración, y se ve qué hace cada una. La condición de fondo sigue puesta por nosotros: que toda clase girada empiece en energía cero.

Un autor por informe, sin revisión externa. Al integrar se han rehecho aparte, con otro programa corto, el balance, las cuentas de fuerzas, la escalera, la prueba del orden 9 y en qué clases baja de cero el lado derecho.

**1. El balance (R11380 a R11389).** Una vibración corriente tiene energía −1/24 aunque esté en reposo. Sumemos la de **una** vibración en todas las maneras de cerrar la cuerda:

| qué le hace la operación | sin girar | girada | suma |
|---|---|---|---|
| media vuelta | −1/24 | 2 maneras × 1/48 | **0** |
| un tercio de vuelta | −1/24 | 3 maneras × 1/72 | **0** |
| nada | −1/24 | −1/24 en cada una de las demás | **−1/24 por manera** |

La que gira devuelve lo que toma. La quieta paga siempre. La cuerda sin girar empieza en −1, y si eso es lo único negativo que hay, lo pagan entero las quietas:

1. 1 = 24 × 1 × 1/24. Dimensiones: 24 + 2 = 26.
2. 1 = 8 × (1 + 2) × 1/24. Dimensiones: 8 + 2 = 10.
3. 1 = 2 × (1 + 2) × (1 + 3) × 1/24. Dimensiones: 2 + 2 = 4.

En planos, dos vibraciones cada uno, se ve todavía mejor. Hay 12. Para subir de −1 a 0 hacen falta 8 planos con media vuelta y 9 con un tercio. Con las dos operaciones, 6 llevan ambas: se mueven 8 + 9 − 6 = 11 y **queda uno quieto**. *Demostrado a mano, lado izquierdo de la cuerda.*

*Qué son 1/72 y 1/144 aquí.* La parte de una misma dirección quieta en cada clase de cuerda cerrada: con signo y tercio, 1/24; solo con tercio, 1/48; solo con signo, 1/72; sin girar, 1/144. Suman 1/12, y (1/6) ÷ (1/12) = 2. No son partículas. En la cuerda que gira con la hipercarga vale la otra lectura, la de vibraciones de paso 1/3 y 1/6. Esa cuerda no toca el techo, y no hay una sola lectura para las dos.

*Por qué cuenta espacio.* Una dirección de carga también vibra, pero la suma sobre sus cargas devuelve su 1/24. El espacio no puede.

**2. ¿Por qué empezar en cero? (R11420 a R11431).** Un estado de ese lado que empiece bajo cero **solo puede añadir fuerzas**, nunca quitarlas. Así que «nada girado bajo cero» es lo mismo que «quedarse con las menos fuerzas», a igualdad de dimensión, operación y líneas.

- **En 10 dimensiones hay una causa: la estabilidad.** Fuerzas = 240 + 8 × (número de taquiones). Se cumple en las siete cuerdas conocidas con el signo; la de 240 no tiene ninguno. E₈ × E₈ y SO(32) con supersimetría no compiten aquí: en ellas el signo no actúa sobre las cargas.
- **En 4 la estabilidad no es la causa (R11460 a R11472).** Fuerzas = 84 + términos positivos. Un taquión necesita que bajen de cero **los dos lados** de la misma cuerda girada. En el paso 2 el lado derecho baja en la única clase girada que hay. En el paso 3, en una o dos de cinco. Las otras quedan sin vigilar.

Lo hemos probado de la forma más exigente: pedir que no haya taquión en **ningún** punto, encendiendo también los campos cargados que no cuestan energía (*líneas de Wilson continuas*). En la clase de M50 hay 18 cuerdas sin taquión a ningún tamaño del toro:

| de esas 18 | cuántas | ¿algo girado bajo cero? |
|---|---|---|
| tienen taquión en algún punto | 11, **entre ellas M50** | no en M50 ni en su compañera |
| son estables en todas partes | 7 | **sí, en todas** |

La estabilidad elige aquí justo lo contrario. **«Empezar en cero» sigue impuesto en el tercer paso.** Ya se han probado como causa la energía, las menos fuerzas y la estabilidad, y ninguna lo explica. *Calculado con la lista completa de esa clase; un autor. No cubre los campos de los puntos fijos.*

*Lo de las menos fuerzas está demostrado a mano para el signo y para signo con tercio en los tres planos, y comprobado estado a estado en 705 + 64 casos.* No elige la dimensión: el orden 9 deja 56 fuerzas, también en 4 dimensiones. Elegir además las líneas con esa regla llevaría hacia 16 fuerzas, sin color.

**3. Por qué primero el 2 y luego el 3 (R11360 a R11367).** Un primo nuevo multiplica las maneras de cerrar por 1 + p. Uno repetido, solo por p.

| camino | dimensiones, como mucho |
|---|---|
| **2 y luego 3** | 26, 10, **4** |
| 3 y luego 3 | 26, 8, 4 |
| 2, 2 y 2 | 26, 10, 6, 4 |

Solo el primero pasa por el 10 y llega al 4 en un paso más. Son techos, no cuerdas. Hemos contado además las partículas de los rivales, con una sola operación y sin líneas:

- **Orden 9 (3 × 3):** ninguna hipercarga da tres familias. *Demostrado con álgebra exacta sobre un espectro calculado.*
- **Orden 8 (2 × 2 × 2):** el número de quarks dobles es siempre par.
- **Orden 2 × 3:** dos cuerdas sí dan tres, M50 y una nueva, M52. El tres está permitido, no obligado.

Una línea de orden 3 podría salvar al orden 9. Está sin mirar.

**4. El límite: lo que ya no vale como argumento.**

- **El número de familias no favorece al 3 (R11260 a R11271).** Con una sola operación sobre E₈ × E₈ no sale tres ni con tercios (9, 10, 12, 18…) ni con cuartos de vuelta (2, 4, 5, 6, 8…). Con un ingrediente más sale con los dos. Hay una cuerda de cuartos de vuelta, **sin ningún 3**, con tres familias, cargas enteras, ningún quark doble de más y color y fuerza débil separados. *Un solo programa.* Falla en la hipercarga, 17/3. Sirve de control.
- **Que los puntos fijos no pesen no lo pide ningún dato (R11368 a R11371).** Lo retiramos. Lo que se mide es la energía total, y en M50 el peso es 0 y el total +0,116, enorme. En los órdenes 8 y 9 y en M52 pasa al revés: el peso es toda la energía y no es cero.
- **«Una familia pesada y dos ligeras» no sale de la ley (R11400 a R11410).** La ley lo permite. En M30 tiene una causa clara: el quark pesado viene de una fuerza SU(9) que el tercio parte en tres grupos, y 1/3 + 1/3 + 1/3 = 1 cierra una masa. Los ligeros vienen de una fuerza E₆ donde todos los trozos de un tercio llevan color, y un Higgs no lo lleva. Pero es cosa de M30 y pocas más. En la lista de las 441 cuerdas, un solo quark puede pesar en 48 de 3388 lecturas; el azar daría 66.
- *(Corregido el 30 de diciembre: ellas no lo tocan, pero otras cuerdas que giran solo a la derecha sí; la cuenta de abajo no lo prohíbe.)* **M30, M31, M51 y la cuerda de la hipercarga no pueden tocar el techo.** Sin nada bajo cero tendrían 18 fuerzas, y su tipo de cuerda obliga a 22 como poco. *Fracciones exactas.* Lo mismo pasa, con signo y tercio, en los demás toros mirados: en el tercer paso tiene que girar también el lado de las cargas (R11461, R11462). No es un defecto suyo. Dice que tocar el techo y tener la hipercarga en 5/3, como M51, ha salido hasta ahora en cuerdas distintas.

**5. M52, laboratorio (R11365).** Sus ángulos son los de la ley, 1/6, 1/6 y 1/3, con una vuelta entera de más que rompe la supersimetría. Un bloque de cargas gira con la hipercarga y el otro como M50. Tres familias, cargas enteras, masas directas de up, down y electrón, y ningún taquión en ningún punto de sus campos sin girar, con líneas de Wilson continuas incluidas (R11468). *(Añadido el 30 de diciembre: eso es a primer orden; a un lazo está en una silla, R11512.)* M50 no puede decir lo mismo. Energía +0,0132, la menor de las calculadas enteras. **Falla la hipercarga: 17/3, cuando hace falta cerca de 1,3.** Le sobran 384 partículas cargadas.

**6. Lo que corregimos.**

| decíamos | es |
|---|---|
| M50 no tiene taquión | no lo tiene a ningún tamaño del toro, pero sí con algunos de sus campos cargados encendidos (R11470, R11471) |
| solo el 2 × 3 deja los puntos fijos sin peso | solo si el signo es un paso propio: M52 también es 2 × 3 y pesa 0,0132 |
| la cadena que llega al 2 × 3 pidiendo peso cero | ese paso no tiene respaldo observado; queda pedir que se toque el techo, impuesto |
| la cuerda de orden 9 deja separados el color y la débil, y puede competir | así leída tiene cero familias |
| el tres de las familias es el único dato a favor del 3 | solo compara dos redes, E₆ y D₆; con las demás no favorece a ninguno |
| «una pareja y una suelta» es la huella del 2 × 3 | sale igual con cuartos de vuelta |
| la causa del único up pesado de M30, contada como pista de la ley | vale para M30, no en general; y el filtro que proponíamos falla si no se fija antes la paridad |
| «nada bajo cero = menos fuerzas», visto solo en listas (R11390, R11391) | demostrado para órdenes 2, 3 y 2 × 3 con un tercio en los tres planos; en los demás sigue siendo una lista |

**Lo que queda abierto**, en este orden: qué obliga a que las clases giradas empiecen en cero en 4 dimensiones, si no es la estabilidad; si el punto simétrico de M52 es un mínimo a un lazo; qué hecho medido, si alguno, pide el 3; una cuerda en el techo con la hipercarga buena; y el orden 9 con una línea. En marcha, sin conclusiones: `core-m52`, las hijas de M52; `core-chain`, la ley enunciada de una vez; y `core-min`.

**Estado.** Candidatos, sin cambio: M43, el mejor situado, M30 y el equilibrio de M2. En reserva como laboratorios: M50 y M52. Apartadas: las cuerdas de orden 8 y 9 sin líneas y la de cuartos de vuelta, como control. Ninguna está viva.

*Registro: 74 resultados nuevos (R11260 a R11271, R11360 a R11371, R11380 a R11393, R11400 a R11410, R11420 a R11431 y R11460 a R11472) y notas en veinticuatro anteriores; ninguno cae. Detalle técnico: secciones 440 a 446 de `notes/e6-transposition-331.md`.*

## 29 de diciembre de 2026 (decimosexta entrada) · Hay un techo para el espacio: como mucho 24, 8 y 2 direcciones en los tres pasos, y cada techo lo toca una cuerda de verdad. No es todavía una ley: el techo depende de condiciones que ponemos nosotros

**La idea.** Hasta ahora los números 24, 8 y 2 salían de cuentas hechas dentro de una manera de escribir la cuerda. Ahora hay un enunciado sobre las direcciones reales del espacio, las que se pueden recorrer, y tiene dos demostraciones independientes. Dice cuántas caben **como mucho**. Los denominadores son los de siempre: 1, luego 1 + 2, luego (1 + 2) × (1 + 3).

Un autor por informe, sin revisión externa salvo el techo, que Astra ha demostrado por otro camino. Aquí todo es a primer orden (nivel árbol) o a un lazo, y se dice cuál.

**1. El techo (R11285, R11286, R11290; Astra, R2462 y R2463, suyos).** D son las dimensiones del espacio y el tiempo juntas, y D − 2 las direcciones en las que una cuerda puede vibrar. Una cuerda cerrada que vuelve a su punto de partida dibuja un dónut. Una operación da varias *maneras de cerrarlo*, según se aplique o no al recorrer cada uno de sus dos sentidos.

| paso | operación | maneras de cerrar | D − 2, como mucho | D, como mucho | cuerda que toca el techo |
|---|---|---|---|---|---|
| 1 | ninguna | 1 | 24 ÷ 1 = 24 | 26 | la bosónica, que es inestable |
| 2 | un signo, orden 2 | 1 + 2 = 3 | 24 ÷ (1 + 2) = 8 | 10 | SO(16) × SO(16), conocida desde 1986 |
| 3 | signo y tercio, orden 2 × 3 | (1 + 2) × (1 + 3) = 12 | 24 ÷ [(1 + 2) × (1 + 3)] = 2 | 4 | M50 |

*Por qué, en una frase:* una dirección del espacio no gira nunca y debe 1/24 de energía en cada manera de cerrar; lo que gira o lleva cargas debe, de promedio, cero o más; y, si nada girado empieza bajo cero, la deuda total no puede pasar de 1. *Demostrado a mano por nosotros y, sin promediar, por Astra; las cuentas se han rehecho aparte al integrar.*

**Lo impuesto**, todo a la vez:

- en los pasos 2 y 3, la supercuerda en el lado derecho, y que la operación mueva allí todas las direcciones internas;
- que ninguna de las clases giradas empiece por debajo de cero **en el lado izquierdo**. Es más que pedir que no haya taquión, y se refiere a la pareja cuerda y operación;
- que las piezas del dónut se transformen unas en otras cambiando solo una fase. No es automático.

**Lo primero que falla:** es un techo, no una igualdad. Nada obliga a una cuerda a llegar a él. Si algo girado empieza bajo cero, el techo sube, aunque no haya taquión: hay una cuerda conocida de orden 6 en seis dimensiones (R11322). Y no elige solo el 2 × 3: los órdenes 8, 9 y 11 dan el mismo 2, y el 4 da 4. Con los órdenes 4, 8 y 9 hay cuerdas de cuatro dimensiones que cumplen la condición y no tienen taquión (R11327); no hemos contado sus partículas. Astra ha encontrado qué los separa cuando el techo se toca: la suma de fases de la operación sobre el primer nivel del lado izquierdo.

1. Paso 1: 24.
2. Paso 2: −8.
3. Paso 3: +1.

Los órdenes 8 y 9 dan 0, y el 11 daría −1/5, que es imposible. Pedir orden par mayor que 2 y al menos un plano de espacio deja 4, 6 y 8; pedir además techo tocado y suma distinta de cero deja solo el 6, y con él D = 4, sin haberlo supuesto. Las dos últimas peticiones no tienen aún una razón física.

**2. Los trozos girados no pesan (R11280 a R11289, R11320 a R11332).** M50 no tiene supersimetría, así que su vacío tiene energía a un lazo. Esa energía es la de la cuerda sin girar entre 3, y **los sectores girados añaden exactamente cero**. La razón es un cambio de variable que intercambia las dos partes de la cuenta y la deja igual a menos ella misma. Hacen falta los dos primos y un número impar de planos girados. *Demostrado a mano a un lazo. Otro agente de esta línea ha rehecho la prueba con su propio programa, y se ha repetido una vez más al integrar.* De las 705 variantes con una línea de orden 3, da cero en las 186 en las que nada girado baja de cero y en ninguna de las otras 519 (*lista completa, numérica*).

*(Corregido en la decimoséptima entrada: que los puntos fijos no pesen no lo pide ningún dato, porque solo se mide la energía total. Se retira como argumento a favor del 2 × 3. Las cuentas de abajo son correctas.)*

Leído en la cuerda final: los puntos fijos del toro no pesan. Y ese cero **sí distingue al 2 × 3** entre las cuerdas miradas, todas sin supersimetría, sin taquión y con nada girado bajo cero (*lista completa dentro de una clase, calculada con código*):

| operación | peso de los puntos fijos, en unidades de la cuerda |
|---|---|
| orden 4, signo y media vuelta | +0,0281 |
| **orden 2 × 3, signo y tercio (M50)** | **0** |
| otras tres de orden 6 | +0,0132, +0,0202 y +0,0202 (en las dos últimas, solo una parte) |
| orden 8 | +0,0281 |
| orden 9 | +0,0274 |

**Que el peso sea cero lo seguimos imponiendo.** Se ha buscado una razón en tres sitios y en ninguno está: un peso distinto de cero no hace inconsistente la cuerda, no se corrige solo a primer orden, y pedir poca energía total elige otra cosa, los órdenes 8 y 9, con 0,028 y 0,027 frente a los 0,116 de M50. Hay más límites. En el paso 2 no vale: allí el signo pone toda la energía. A M50 le queda ese +0,116, enorme frente a lo observado, y la intensidad de la cuerda se escapa. Con supersimetría la condición no distingue nada.

La cadena más corta queda así:

1. *Observado:* la materia no es igual a su antimateria de la misma mano. Con un solo giro, D = 4.
2. *Impuesto:* la supercuerda, un signo que sea un paso propio y nada girado bajo cero. Quedan los órdenes 4 y 2 × 3; el 8 se descarta a mano.
3. *Impuesto:* que los puntos fijos no pesen, o que se toque el techo. Queda el 2 × 3. *(Corregido en la decimoséptima entrada: lo primero se retira. Queda pedir que se toque el techo.)*

**3. De dónde salen las fuerzas del 1/6 (Astra, R2460 y R2461, suyos).** En cada bloque E₈ hay 36 corrientes con fase de un sexto de vuelta. Componiéndolas de una en una se obtienen las 240 del bloque: 36, luego 45, luego 40, 45, 36 y 38. La cuenta se ha rehecho aparte. Es antes de quedarse con los estados de la cuerda final, y no prueba que solo el orden 6 lo haga.

**4. La materia es la parte rota de las fuerzas (R11240 a R11252, R11300 a R11312).** Se han mirado las cuerdas con el giro (1/6, 1/6, 1/3).

- **Una sola tabla.** En la cuerda de la hipercarga (692 campos) la gravedad y las fuerzas son lo que la operación deja quieto, y la materia es un trozo de fuerza que gira junto con un plano interno. *Mecanismo conocido.*
- **Con una sola fuerza de origen no basta.** Da 234, 242 o 90 campos según cómo se abra la cuerda. Con cuatro salen todos: 234 + 242 + 242 + 234 − 90 − 80 − 90 = 692. Cada término de masa de tres campos es de una de ellas. Entre las ocho posibles no sobra ninguna (R11341).
- **Cuatro líneas.** El tercio reparte toda partícula cargada sin masa en cuatro líneas, y un término de tres campos no sale de la suya (*demostrado a mano y comprobado en 91 760 términos de 88 cuerdas*). Un quark Q y un u en líneas distintas no tienen masa directa.
- **Retiramos** que «estar un cuanto por encima del suelo» sea una propiedad de cada partícula. La misma cuerda da 612 de 612, 612, 0 y 0 según de qué cuerda madre se escriba.

- **No es el mismo cuatro que el de la ley.** Lo sospechábamos y es falso (`core-lines`, R11340 a R11350). El 1 + 3 cuenta maneras de cerrar la cuerda. Las fuerzas de origen son 2 × 2, y con otro toro queda una sola mientras las maneras siguen siendo cuatro. En el paso 2 son tres maneras y dos fuerzas de origen.

**Y sirve para algo: por qué M30 tiene un solo quark up pesado.** Su quark Q pesado está en una línea y los dos ligeros en otra, donde no hay ningún u ni ningún Higgs de los up. De 18 parejas de Q y u, 16 no pueden tener masa a primer orden, se escriba la cuerda como se escriba (*calculado con código sobre la lista completa*). El reparto en líneas lo decide el desplazamiento, que elegimos nosotros. No es general: en M51 las líneas sí permitirían masa a los ligeros. *(Ampliado en la decimoséptima entrada: la causa vale para M30 y no es una consecuencia de la ley.)*

**No explica las tres familias.** La cuerda de la hipercarga tiene seis, y sus ocho quarks dobles pesan igual a primer orden.

**5. M50 y M51.** M50 **está publicada** desde 2014 ([arXiv:1407.6362](https://arxiv.org/abs/1407.6362)). Queda como laboratorio. Con dos líneas de orden 3 da tres familias y Higgs, pero la hipercarga sigue en 17/3 y aparece un taquión si el toro es pequeño.

M51 pasa **a reserva**. Un segundo programa confirma sus tres familias, la hipercarga en 5/3 y solo las fuerzas conocidas, y hay un punto con las condiciones de equilibrio cumplidas hasta términos de siete campos. Falla en dos cosas: el último Higgs que puede quedar ligero no toca a los quarks up, y nada protege al protón.

Entre las 441 cuerdas, cinco con tres familias cumplen la regla del cuanto medida desde E₈ × E₈ × E₆, pero tienen 17/3 y ningún up pesado: apartadas. Otras cinco tienen tres familias con **una sola** operación, si también toca el tercer bloque.

**6. Lo que corregimos.**

| decíamos | es |
|---|---|
| no hay versión de 24, 8 y 2 que no dependa de la escritura | la hay para las direcciones reales, como techo (`core-one`, sección 9) |
| M50, sin saber si está publicada y sin energía de vacío | publicada; +0,116 a un lazo, con la intensidad libre |
| «sin taquión a ningún tamaño» | vale para M50, no para sus hijas de tres familias (precisado en la decimoséptima entrada: M50 sí lo tiene con campos cargados encendidos) |
| un número impar de planos basta para que la energía girada sea cero (`core-zero`) | no basta: con los órdenes 8 y 9 no se anula (R11321) |
| la tabla de energías de `core-m50` | faltaban tres valores; ahora cubre las 705 (R11289) |
| toda la materia, a un cuanto del suelo (R11230); los quarks de M51 no pagan 1/6 (R11231) | depende de la cuerda madre elegida |
| el tres no sale de una sola operación (R10821) | sale si esa operación también toca el tercer bloque (R11250) |
| M51 tiene F = 0 a orden cúbico (R10986) | sigue siendo cierto, pero ese punto no aguanta los términos de cuatro campos; otros sí |
| M51 falla porque sus energías no son las de la ley | se retira: desde otra madre lo son. Los otros dos fallos quedan |
| las tres escrituras de la cuerda, sin comparar interacciones | coinciden también en eso (R11302, R11303; una parte a mano) |

**Lo que queda abierto**, en este orden: por qué los puntos fijos no pesarían, o por qué una cuerda llegaría al techo; por qué nada girado empezaría bajo cero; cómo se descartan los órdenes 4, 8 y 9 sin imponerlo; y por qué existe la segunda operación h. En marcha, sin conclusiones: `core-four` y `core-nine`, que cuenta las partículas de la cuerda de orden 9. *(Contadas en la decimoséptima entrada.)*

**Estado.** Candidatos: M43, M30 y el equilibrio de M2. El mejor situado sigue siendo **M43**: tres familias y la hipercarga en 5/3, aunque hace pesar igual a dos quarks up y no tiene un equilibrio resuelto. En reserva: M50 (laboratorio), su hija con dos líneas, M51, la cuerda 43 y la de la hipercarga en los dos bloques. Abierta: la de orden 9. Apartadas: las cuerdas 342, 344, 354, 355 y 366. Ninguna está viva.

*Registro: 83 resultados nuevos (R11100 a R11111, R11140 a R11149, R11240 a R11252, R11280 a R11290, R11300 a R11312, R11320 a R11332 y R11340 a R11350) y notas en diecisiete anteriores; ninguno cae. Detalle técnico: secciones 433 a 439 de `notes/e6-transposition-331.md`.*

## 29 de diciembre de 2026 (decimoquinta entrada) · Por qué el 2 × 3: es uno de los dos únicos repartos que pagan el vacío con un solo cuanto. Y una razón para que aparezca un 3: es la primera operación que distingue materia de antimateria

**La idea.** La cuenta de los tres pasos dice que el primer escalón de energía es la suma de los pasos entre 24. Faltaba saber por qué el tercer paso usa 1, 1/2, 1/3 y 1/6 y no otra lista. Ahora hay una respuesta con condiciones: si se pide que toda la escalera la hagan vibraciones libres y que un solo cuanto pague la energía del vacío, casi todo se cae y quedan dos listas. Una es la del 2 × 3. **Esas dos condiciones las ponemos nosotros. Sigue sin ser una ley.**

Un autor por informe, a primer orden (nivel árbol), sin revisión externa. Al integrar se han repetido casi todos los programas y dan lo mismo; la búsqueda larga de las 441 cuerdas no se ha repetido, solo se ha leído su resumen guardado.

**1. Por qué 2 × 3 (R11220 a R11232).** Una vibración de *paso* s sube de s en s. Llamo *longitud* a 1 ÷ s: la de paso 1/3 tiene longitud 3, porque es como una cuerda tres veces más larga.

1. En una supercuerda con las cargas en dos bloques E₈, cada clase de estados girados que se pueda contar con vibraciones libres tiene **8 vibraciones netas y longitud total 24**, sea cual sea la operación. *Demostrado a mano.* El 8 son las 24 vibraciones menos las 16 que llevan las cargas.
2. Hay **186** maneras de repartir 24 entre 8 vibraciones.
3. Se pide que un cuanto del paso más fino pague el vacío: suma de los pasos ÷ 24 = paso más fino.
4. Quedan **dos** (lista completa, rehecha al integrar):

| reparto | cuenta | dimensiones | qué le pasa |
|---|---|---|---|
| cuatro de paso 1 y cuatro de 1/5 | 4 × (1 + 1/5) ÷ 24 = 1/5 | 6 | tiene un taquión, es inestable |
| dos de cada paso: 1, 1/2, 1/3 y 1/6 | 2 × (1 + 1/2 + 1/3 + 1/6) ÷ 24 = 1/6 | 4 | estable a primer orden, con materia de una sola mano |

El orden 5 cae además por un hecho observado: en seis dimensiones la materia no puede distinguirse de su antimateria de la misma mano. **Lo impuesto:** la supercuerda en un lado, los dos bloques E₈, una sola operación que no gira el toro en el lado de las cargas, y las dos condiciones. M30 y M51 no las cumplen, y eso no es un defecto suyo. Las cuatro dimensiones se leen en el giro del otro lado; la cuenta no las deduce.

En la cuerda que gira con la hipercarga la regla vale para **toda** su materia: sus 612 estados netos están un solo cuanto por encima del suelo de su clase (R11230). Le faltan las tres familias. Las cuerdas con tres familias que hemos mirado, M30 y M51, pierden la regla. *(Corregido en la decimosexta entrada: cuántos estados la cumplen depende de la cuerda madre desde la que se escriba.)*

**2. Por qué un 3 (R11160 a R11171, R11200 a R11212).** La operación multiplica cada partícula por una fase, una fracción de vuelta. La antipartícula lleva la fase contraria.

1. Orden 1: no hay fase. Nada se distingue.
2. Orden 2: media vuelta. Al revés sigue siendo media vuelta. Separa fermiones de bosones, pero **no puede separar materia de antimateria**.
3. Orden 3: un tercio de vuelta. Al revés son dos tercios, otra cosa. **Es el primero que puede.** Y solo hay un giro posible: un tercio en los tres planos internos, con cuatro dimensiones.

*Demostrado a mano, con un solo giro en el lado de los compañeros.* **El 3 no es obligatorio.** El orden 4 también distingue, y hemos construido dos cuerdas de control sin ningún 3: una con 16 familias por bloque y otra con el color y la débil ya separados. Además, una búsqueda publicada ([arXiv:1808.06622](https://arxiv.org/abs/1808.06622), tabla 3) encuentra 176 cuerdas de orden 4 con la materia observada y ninguna de orden 3. «La operación más corta que trae lo que falta» sirve para ordenar los pasos, pero es una regla nuestra (R11212).

Hay un dato a medio camino. Con un solo giro de tercios sobre la red E₆, el número de familias es múltiplo de 3. Con uno de cuartos sobre la red D₆ es par, y tres familias son imposibles. En otras redes de cuartos hay números impares, así que no decide. *(Resuelto en la decimoséptima entrada: el número de familias no favorece ni al 3 ni al 4.)*

**3. ¿El 2 de la cuenta son las dos direcciones del espacio? (R11120 a R11132, R11180 a R11192).** Era la pregunta de la entrada anterior. Hay dos respuestas:

- **En la cuerda que gira con la hipercarga, no: es una coincidencia.** El 2 sale de 8 − 3 − 3. El 8 junta espacio y toro, y cada bloque de cargas resta 3. El resultado es el mismo en 10, 8, 6 o 4 dimensiones. M50 tiene cuatro y le sale 1.
- **En la cuerda cuya operación solo cambia hebras de sitio, se puede leer así.** Las dos hebras quietas son el espacio, **si además el otro lado gira como debe**. Pero esa cuerda no distingue materia de antimateria. Cuando se le añade la fase que lo arregla, su energía sube de −1/6 a 0 y se pierde el 1/6.

Por eso la cuenta de vibraciones y el hecho observado siguen siendo **dos piezas**.

**4. M51, la cuerda con más cosas a la vez (R10980 a R10989).** Sale de las mismas 441 que dieron M48 y M49. Una condición tras otra: tres familias con cargas enteras y la hipercarga en su sitio (5/3), 174; con campos que unan las dos copias de cada fuerza, 36; que se puedan encender sin coste, 30; con masa directa para un quark de tipo up, 4. Las cuatro tienen los mismos datos, y M51 es una de ellas.

- **Tiene:** tres familias netas, 5/3, solo las fuerzas conocidas después de encender campos neutros, y un quark up y uno down pesados. *Calculado, con términos de tres campos.*
- **Falla:** sus tres energías son −1/2, −1/3 y −1/2 en vez de −1/6, −1/3 y −1/2. Quedan ligeras muchas parejas de más: 1 de Q, 2 de u, 6 de d, 7 de e y 11 de dobletes, de los que uno sería el Higgs. No tiene un equilibrio completo ni masas calculadas.
- **Elegido:** la segunda operación h, una entre 441 y sin razón conocida; qué fuerzas son las nuestras; y dos valores puestos a cero.

**M48 y M49 quedan apartadas** como mundos posibles. En M48 la hipercarga es demasiado floja y no tiene parejas que lo arreglen (a un bucle y con acoplo débil). En M49, los campos que debían unir las dos copias de la fuerza débil valen cero por fuerza.

**5. La red de Astra, por dos caminos (R11010, R11011).** Ella llegó a una pareja de operaciones sin contar familias (R2457 y R2458, suyos). La hemos construido con h y también desde su red, sin h: sale la misma cuerda, 602 campos y tres familias netas. Falla en que ningún campo ligero une las dos copias de cada fuerza.

**6. Lo que corregimos.**

| decíamos | es |
|---|---|
| M49 puede llegar a las fuerzas conocidas | no: solo se habían mirado las cargas que conmutan, no el grupo entero (R10831, corregido por R10982) |
| con hebras que cambian de sitio, como mucho 4 dimensiones | el lado de las cargas permite hasta 8 direcciones transversales; el 2 lo pone el giro del otro lado (R11130, corregido por R11187) |
| el −1/6 desaparece cuando la materia tiene una sola mano | solo en la cuerda de las hebras; con la hipercarga conviven (R11232) |
| una «torre» es una vibración con un estado por escalón | es una vibración con todos sus armónicos, y los números son netos: 8 − 3 − 3 |

**Lo que queda abierto**, en este orden: por qué un solo cuanto pagaría el vacío; por qué solo vibraciones libres; por qué la operación más corta; por qué h; y cómo se hace grande el plano quieto. En marcha, sin conclusiones: `core-441` (si alguna de las 441 junta la regla del cuanto y tres familias), `core-m51` y `core-m50`.

**Estado** *(M51 y M50 pasan a reserva en la decimosexta entrada)*. M51, candidato. M50, candidato como laboratorio. M48 y M49, apartadas. La permutación de A₂¹¹ y SU(3)⁷, en reserva. Las cuerdas de orden 4 y 8, apartadas: son controles. Ninguna está viva.

*Registro: 76 resultados nuevos (R10980 a R10989, R11010, R11011, R11120 a R11132, R11160 a R11171, R11180 a R11192, R11200 a R11212 y R11220 a R11232) y notas en veintiocho anteriores; ninguno cae. Detalle técnico: secciones 427 a 432 de `notes/e6-transposition-331.md`.*

## 29 de diciembre de 2026 (decimocuarta entrada) · Una revisión independiente separa lo que es de la cuerda de lo que es de nuestra manera de escribirla. Se cae parte de los números del lado derecho, y 1/72 y 1/144 ganan un significado en el izquierdo

**La idea.** La misma cuerda se puede describir de varias maneras, igual que un punto del mapa se puede dar en coordenadas distintas. Una ley solo puede hablar de lo que sale igual en todas. Hemos pasado ese filtro a los tres pasos 26, 10 y 4. Las dimensiones y las partículas aguantan. Parte de lo que contábamos en las dos últimas entradas, no.

Un autor por informe. La revisión la ha hecho otro agente de esta misma línea, con sus propias deducciones y un tercer programa; ningún otro modelo la ha repasado. Al integrar se han repetido los programas y dan lo mismo.

**1. Lo que la revisión confirma (R11000 a R11006, R11009).**

- **Un quark no cabe en el lado de la cuerda que lleva compañeros.** El razonamiento es más corto que antes. Allí el color le cuesta 1/3 y la fuerza débil 1/4. Suman 7/12, y una partícula sin masa puede gastar como mucho 1/2. Ya no hace falta la hipercarga. *Demostrado a mano; la cota original, de 1987, está leída en la fuente.*
- **Si la materia es distinta de su antimateria de igual mano, 10 y 6 dimensiones quedan fuera.** *Demostrado a mano por segunda vez.*
- **La operación de la hipercarga, puesta en los dos bloques E₈, obliga a un giro de orden 2 × 3.** *Demostrado a mano.*
- **M48 y M49 tienen tres familias netas con cargas enteras.** *Comprobado con un tercer programa.*

**2. Lo que corrige.**

| decíamos | es |
|---|---|
| en el lado derecho la energía de partida del giro es −1/6 | en una de las tres maneras de escribir la misma cuerda; en las otras es 0 o −1/12 (R11003) |
| a la derecha, 1/48 se parte en 1/72 + 1/144 | lo mismo: es de la escritura |
| una dirección quieta por cada tres que giran, y las maneras de cerrar el dónut | cuentas correctas dentro de una escritura; otra da otros números (R11053) |
| M48 tiene una pareja de familias y una suelta | en 4 de las 12 formas de señalar en ella nuestras fuerzas; en las otras 8, las tres son caras de una fuerza oculta (R11007) |
| M49 tiene unas pocas parejas de más | y además octetes de color o tripletes débiles, seis como poco (R11008) |

Que las tres escrituras sean la misma cuerda está *calculado* en estados, masas y cargas. Las interacciones no se han comparado.

**3. Las fuerzas solas no dan cuatro dimensiones (R11080 a R11087).** En la entrada anterior, tener el color y la fuerza débil separados parecía llevar a D = 4. Hay contraejemplo. Hemos tomado el lado de las cargas de M20, sin tocarlo, y lo hemos puesto en **seis** dimensiones: sale una cuerda sin taquiones, con gravedad, color, fuerza débil y quarks. Una segunda tiene además todas las cargas enteras. *Calculado con código.*

¿Qué les falta? Una sola cosa: su fuerza débil no puede distinguir un quark de un antiquark de la misma mano. La nuestra sí. Ese hecho **observado** es ahora el apoyo del 4, y sirve para cualquier lado de cargas. La cadena queda así:

1. Cuerda cerrada: 2 + 24 = **26**.
2. Electrones: un lado recibe compañeros y baja a 8 direcciones. 2 + 8 = **10**.
3. Quarks: no caben en ese lado. El otro conserva sus 24 vibraciones.
4. La fuerza débil distingue quark y antiquark: quedan 2 direcciones. 2 + 2 = **4**.

El dato se midió en cuatro dimensiones. Encaja con el 4, no lo explica. Y no dice nada del 1 + 3.

**4. La ley pedida a los dos lados (R11040 a R11056).** Hay una forma muy limpia de los tres pasos. Se piden tres frases: la operación se repite igual en los dos lados; deja quietas las mismas direcciones, que son el espacio; y nada de lo que gira empieza por debajo de cero. Solo hay dos soluciones con supercuerda: con orden 2, 10 dimensiones; con orden 2 × 3, 4. En la segunda, las 24 vibraciones de la izquierda se reparten en grupos de 2, 4, 6 y 12, y **cada grupo pesa 1/12**: 2/24 = 4/48 = 6/72 = 12/144, dos restando y dos sumando. **Pero es un teorema sobre las cuerdas que se pueden escribir así, no una ley de la naturaleza**: la misma cuerda puede cumplir las frases en una escritura y no en otra, ningún dato las pide, y M30 no las cumple sin que eso sea un defecto suyo.

Lo que sobrevive sin depender de la escritura es una cuenta de fuerzas. Las de antes más las de después suman 24 + (1 + p) × las que se conservan:

1. Con el 2: 744 + 744 = 24 + (1 + 2) × 488.
2. Con el 3: 744 + 312 = 24 + (1 + 3) × 258.

Ahí están el 24, el 1 + 2 y el 1 + 3. Vale en cualquier dimensión y también para el 5, así que **no da el 4**.

**5. Qué son 1/72 y 1/144 (R11060 a R11070).** Es la mejor noticia. En la cuerda que gira con la hipercarga, y solo en el lado de las cargas, basta contar cuántos estados hay en cada escalón de energía: 36 × (1, 2, 7, 16, 39, 80…). Esa lista es la de ocho vibraciones, dos de cada paso, 1, 1/2, 1/3 y 1/6, y no puede salir de otras. Una vibración de paso s empieza en −s/24. **1/72 es la huella de la que sube de 1/3 en 1/3, y 1/144 la de la que sube de 1/6 en 1/6.** Las dos últimas dan los 36 × 2 = 72 estados de materia sin masa. La ley cabe en una frase: *el primer escalón es la suma de los pasos entre 24*.

| paso | pasos de las vibraciones | primer escalón |
|---|---|---|
| 1 | 24 × 1 | 24 ÷ 24 = 1 |
| 2 | 8 × (1 + 1/2) | 12 ÷ 24 = 1/2 |
| 3 | 2 × (1 + 1/2 + 1/3 + 1/6) | 4 ÷ 24 = 1/6 |

*Demostrado a mano y contado con código; la serie se ha rehecho aparte al integrar.* **Primer fallo:** los grupos son 24, 8 y 2, pero en el tercer paso nadie ha mostrado que esos 2 sean las dos direcciones del espacio. La misma lista sale en seis dimensiones. *(Resuelto en la decimoquinta entrada: en esta cuerda es una coincidencia.)*

**6. M50, la cuerda que sale de las tres frases (R11049, R11050).** Es la cuerda SO(16) × SO(16), conocida desde 1986, con un tercio de vuelta en los tres planos internos y en los dos bloques de cargas. No tiene supersimetría ni taquión a primer orden, sea cual sea el tamaño del toro. Todo sale de tres en tres, y tiene tres familias netas con cargas enteras en algunas lecturas. **Lo que falla:** sus fuerzas son demasiado grandes, SU(6) dos veces; la hipercarga sale 17/3 y no 5/3; y su energía de vacío, que podría tumbarla, no está calculada. Además es otra lectura del tercer paso: ahí los cuatro términos se cancelan y la materia no paga 1/6, paga 0. No hemos comprobado si está publicada. *(Lo está: decimosexta entrada.)*

**Impuesto, observado y elegido.** Impuesto: cuerda cerrada, supercuerda en un lado y la operación de la hipercarga. Observado: electrones, quarks y la diferencia entre materia y antimateria. Elegido: qué fuerzas son las nuestras y, en M48 y M49, la segunda operación h. Predichas: ninguna medida.

**Lo que queda abierto**, en este orden: por qué los dos grupos de la cuenta serían las dos direcciones del espacio; por qué el 2 y el 3, y por qué juntos; por qué h; y cómo se hace grande el plano quieto. En marcha, sin conclusiones: `core-match` (la primera pregunta), `core-m50` (romper las fuerzas de M50) y `core-level2` (una cuerda que junte lo bueno de M48 y M49).

**Estado.** M50, candidato como laboratorio. M48 y M49, sin cambio. Las dos cuerdas de seis dimensiones, apartadas: son controles. M43, M30 y M2, sin cambio.

*Registro: 46 resultados nuevos (R11000 a R11009, R11040 a R11056, R11060 a R11070 y R11080 a R11087) y notas en veintisiete anteriores; el título de R10828 se corrige y ninguno cae. Astra ha confirmado por su cuenta dos taquiones de `core-three` (R2459, en su rama). Detalle técnico: secciones 423 a 426 de `notes/e6-transposition-331.md`.*

## 29 de diciembre de 2026 (decimotercera entrada) · El (1 + 3) de la fórmula ya tiene lectura física: una dirección quieta por cada tres que giran un tercio de vuelta. Y aparecen las tres familias, con una operación más que aún ponemos nosotros

**La idea.** El último paso de la ley era 2 + 24 ÷ [(1 + 2) × (1 + 3)] = 4. El (1 + 2) se entendía: una vibración y su compañero, que cuesta la mitad. El (1 + 3) era una cuenta. Ahora se puede señalar con el dedo: **una dirección que no gira y tres que giran un tercio de vuelta se compensan exactamente.** *(Corregido en la decimocuarta entrada: es una cuenta dentro de una manera de escribir la cuerda; otra manera da otros números.)* Sigue sin ser una ley completa, porque nadie obliga a la cuerda a dar ese giro.

Un autor por informe, sin revisión externa. Al integrar se han repetido los programas y dan lo mismo.

**1. El paso 3, por pasos.**

1. Partimos del paso 2: en un lado de la cuerda vibran 8 direcciones, cada una con su compañero.
2. Una dirección quieta debe 1/24 + 1/48 = **1/16**.
3. Una dirección girada un tercio de vuelta devuelve 1/72 + 1/144 = **1/48**. Es justo la tercera parte.
4. Tres giradas pagan una quieta. Las 8 se reparten en grupos de 1 + 3: quedan quietas 8 ÷ (1 + 3) = **2**, y D = 2 + 2 = 4 (R10928).

Entre todos los giros de 1/p de vuelta, solo p = 3 devuelve exactamente 1/p. *Cuenta exacta, comprobada a mano.* Para que ese equilibrio sea el de nuestro mundo hacen falta dos cosas: que haya un giro de tercios actuando solo, **puesto por nosotros**, y que la materia sea distinta de su antimateria de igual mano, **observado** (R10929). No hace falta supersimetría.

**2. Los tres pasos, con una sola cuenta (R11020 a R11022).** Una cuerda que da una vuelta en el tiempo dibuja un tubo cerrado. Los campos pueden volver iguales o cambiados por la operación, en el sentido del espacio y en el del tiempo. Cada combinación es una manera de cerrar.

1. Sin operación hay 1 manera: 24 ÷ 1 = **24** direcciones.
2. Con una de orden 2 hay 1 + 2 maneras: 24 ÷ (1 + 2) = **8**.
3. Se añade una de orden 3, y multiplica por 1 + 3: 24 ÷ [(1 + 2) × (1 + 3)] = **2**.

En los tres pasos la condición es la misma: la única energía por debajo de cero es la de la cuerda sin girar. *(Corregido en la decimocuarta entrada: esa condición depende de cómo se escriba la cuerda.)* *Identidad exacta.* No escoge por sí sola las cuatro dimensiones: nadie exige esa condición, y un giro de cuartos, sin ningún 3, también la cumple y da 2.

**3. Cómo entra el 2: el puente de Astra.** Este resultado es suyo. Pide una operación que, aplicada dos veces, dé el giro de tercios, y que se repita cada seis veces tanto para flechas como para espines. De los tres giros posibles solo queda 1/6, 1/6 y 1/3, con energía −1/6: el coste de 1/6 sale, no se supone. Si el lado de las cargas no gira, la condición sobre los espines sobra, porque los otros dos giros no caben en ninguna red (R11029). Sigue puesto a mano que esa operación exista.

**4. De dónde pueden venir el 2 y el 3: un segundo camino al 4, desde las fuerzas** (R10885 a R10889 y R11026 a R11031).

1. El color necesita el 3. La fuerza débil necesita el 2.
2. En un bloque E₈, donde caben todas las fuerzas, la operación más corta que deja separadas las dos se repite cada 2 × 3 veces. Es única, y es la hipercarga conocida.
3. Si actúa en los dos bloques, no gira el lado de las cargas y las fuerzas finales son justo las que ella deja, el 2 y el 3 tienen que actuar también en el lado del espacio.
4. Entonces 10, 8 y 6 dimensiones fallan: o no existe la red de la cuerda, o aparece un taquión, una partícula que delata inestabilidad. **Con 4 funciona.** *(Corregido en la decimocuarta entrada: solo con esta operación; con otra, el color y la fuerza débil caben separados en 6 dimensiones.)*

Este camino no usa la supersimetría ni la diferencia entre materia y antimateria. Y necesita los dos primos juntos: con el 3 solo, o con el 2 solo, hay cuerdas de 6 dimensiones que pasan las pruebas. **Lo más débil es el punto 3**, que esa operación sea la de la cuerda. Las cargas observadas no lo obligan: M20 y M21 tienen tres familias y no la usan.

**5. Las tres familias (R10820 a R10832).** La operación de la ley, ella sola, da familias de 6 en 6. Al añadir otra de orden 3, que llamamos h, aparece el tres. Dos cuerdas quedan como laboratorio:

| | M48, «dos y una» | M49, «dos copias» |
|---|---|---|
| familias | 3: una pareja y una suelta (corregido: en 4 de sus 12 lecturas; en 8 son caras de una fuerza oculta) | 3: las tres caras de una fuerza oculta |
| quarks dobles reflejados de más | ninguno | ninguno |
| las tres energías de la ley | sí | no: el sector de orden 3 empieza en 0 |
| masa directa | solo la suelta | ninguna |
| hipercarga frente a la débil | 17/3, **mal** | 5/3, **bien** |
| equilibrio | sin comprobar entero | sin comprobar entero |

**h está elegida** entre 441 maneras, y también qué fuerzas son las nuestras. No es una deducción del tres. Astra tiene un criterio que escoge h sin contar familias: pide el mismo coste en las tres piezas de la red, las tres energías completas, un E₆ entero y los dos bloques distintos. Queda una sola h y su inversa, y las dos dan tres familias. Lo escribió conociendo los ejemplos, así que es una pista y no una predicción.

**6. Qué rastro deja partir 1/48 en 1/72 + 1/144.** La energía es la misma. Cambian los estados: hay dos planos que giran igual y uno distinto, y las copias salen **en pareja o sueltas**. *(Corregido en la decimocuarta entrada: ese reparto en el lado derecho es de la escritura (1/6, 1/6, 1/3); las dos copias iguales sí son de la cuerda.)*

- Pareja con suelto: masa cero. Pareja con pareja: dos masas iguales. Vale a todo orden mientras solo se enciendan campos sueltos (R10961).
- Una familia pesada y dos ligeras **cabe y no es obligada**. M30 lo cumple en los quarks dobles. **M43 es el contraejemplo**: pesan los dos de la pareja (R10966).

**7. Sin supersimetría.** Quarks y electrones no pagan nada en ese lado de la cuerda. El 1/6 lo paga el Higgs, y solo cuando une dos partículas de la misma mitad. ¿Obliga el quark top, tan pesado, a que el Higgs nazca en el sector del 1/6? **No.** En M30 nace en el de los tercios, donde la energía ya es cero (R10920 a R10926).

**8. Predicciones: ninguna universal.** No hemos encontrado nada que valga para toda cuerda de este giro y que un experimento pueda desmentir. Para el protón, M30 permite una vía peligrosa y una hija suya, con el mismo giro, la prohíbe (R10951). Con hipótesis añadidas hay una prueba, el cociente entre dos desintegraciones del protón, pero la comparten las teorías unificadas y sería demasiado lenta para verla.

**9. Correcciones.**

| decíamos | es |
|---|---|
| el giro es el de energía de vacío más baja | se retira: no hay razón física, y esa energía cambia con la manera de escribir la misma cuerda (R10891) |
| toda la materia cuesta 1/6 | solo con supersimetría |
| en la cuerda del elemento común salen cero familias | solo en una de las lecturas; otras dan 6, 12 o 24 (R10821) |
| tres familias piden dos orígenes | no: M49 las tiene en un solo sector (R10769, título cambiado) |
| la cuerda de R9591 tiene tres clases: fuerzas, materia y antimateria | tiene dos; su media vuelta junta fuerzas y materia (R11025) |
| en M43 el charm podía aligerarse, a·b = 0,18 | los dos términos que lo harían valen cero; queda 0,006, y haría falta 1 (R10583, R10967) |

**Números elegidos y reproducidos.** Elegidos: el giro de tercios, su unión con el 2, h y la lectura de las fuerzas. Usado como dato: electrones, quarks y materia distinta de antimateria. Predichas: ninguna medida.

**Lo que queda abierto**, en este orden: por qué hay un giro de tercios; por qué el 2 se une a él, es decir, por qué la operación de las fuerzas es la de la cuerda; por qué h y su orientación; y cómo se hace grande el plano quieto. En marcha, sin conclusiones: `core-one` (qué obliga a que solo la cuerda sin girar tenga energía negativa), `core-level2` (una cuerda que junte lo bueno de M48 y M49) y `core-check` (comprobación independiente de cinco piezas de la ley).

**Estado.** M48 y M49, candidatos como laboratorio *(corregido en la decimoquinta entrada: apartadas)*. M27 sigue apartado. M43, M30 y M2, sin cambio.

*Registro: 75 resultados nuevos (R10820 a R10832, R10880 a R10891, R10913 a R10915, R10920 a R10929, R10940 a R10953, R10960 a R10970 y R11020 a R11031) y notas en otros dieciocho. R2449 a R2458 son de Astra y están en su rama. Detalle técnico: secciones 417 a 422 de `notes/e6-transposition-331.md`.*

## 29 de diciembre de 2026 (duodécima entrada) · La ley 26 → 10 → 4 se escribe ya a partir de tres hechos observados, y llega a 4 sin pedir supersimetría. Sigue sin causa el giro que usa a la vez el 2 y el 3

**La idea.** Hasta hoy la ley era una cuenta con un giro puesto a mano. Ahora empieza en cosas que se ven: hay electrones, hay quarks, y la materia no es igual a la antimateria. Con eso y una cuerda cerrada salen 26, 10 y 4. **No es todavía una ley completa.** Los datos se midieron en un mundo de cuatro dimensiones, así que dicen que las dos cosas van juntas, no por qué. Y el último detalle, partir la energía en 1/72 y 1/144, sigue pidiendo una elección nuestra.

Un autor por informe, sin revisión externa. Al integrar se han repetido los programas de los cinco informes y dan lo mismo.

**1. La ley, por pasos.**

1. **Una cuerda cerrada.** Cada dirección debe 1/24 y la primera vibración cuesta 1. D = 2 + 24 = **26**.
2. **Hay electrones.** Al dar una vuelta entera cambian de signo. Eso es una operación de orden 2, y 24 vibraciones corrientes no la tienen. Un lado de la cuerda recibe un compañero por vibración: la deuda pasa a 1/24 + 1/48, el coste a 1/2, y quedan 8 direcciones. D = 2 + 8 = **10**.
3. **Hay quarks.** No caben en ese lado. El color, la fuerza débil y la hipercarga piden allí 6 + 2,5 + 1,5 = **10 unidades, y hay 9**. El otro lado se queda con sus 24 (R10844). En más de cuatro dimensiones hay todavía menos sitio.
4. **La materia es distinta de la antimateria de igual mano.** En 10 y en 6 dimensiones no puede serlo. En 8 lo impiden los quarks. Queda D = **4**: 2 direcciones que vibran y 6 internas, que forman 3 planos (R8220, R10729).
5. **El reparto fino.** Los tres planos giran 1/6, 1/6 y 1/3, y la deuda por dirección se lee como 1/24 + 1/48 + 1/72 + 1/144. Este giro **lo elegimos**.

La cuenta del tercer paso cierra en el punto 4: (1/2) ÷ 3 = 1/6, y (1/6) ÷ (1/24 + 1/48 + 1/48) = 2. Es una comprobación. Al repartir la carga común entre dos direcciones ya se ha usado que son dos.

| | impuesto | deducido | contraejemplo o límite |
|---|---|---|---|
| paso 2 | que el espín del electrón nazca en la superficie de la cuerda | un lado baja a 8 | ninguno conocido en cuerdas cerradas a acoplo débil |
| paso 3 | fuerzas dentro de la cuerda cerrada | el otro lado se queda en 24 | no cubre D-branas ni acoplo fuerte |
| paso 4 | el dato, y que no sobren partículas raras con color de una sola mano | D = 4 | si solo se pide que las dos manos sean distintas, hay cuerdas de 6 y de 10 (R8382, R8383) |
| paso 5 | orden seis y un estado sin masa concreto, o bien el vacío más bajo | los ángulos y 1/72 + 1/144 | hay cuerdas de 4 dimensiones con materia de una mano y solo el 2 |

**La escalera acaba ahí (R10780).** La regla de los pasos solo admite el 2 y el 3, una vez cada uno: 1, luego 1 × 2, luego 1 × 2 × 3. *Identidad exacta.* No explica por qué hay que usar los dos. Con el 3 solo saldrían 8 dimensiones.

**2. Sin supersimetría.** No la vemos en la naturaleza, así que importa saber dónde se usa.

- **Los pasos 1 a 4 no la usan** (R10909). *Demostrado a mano sobre resultados anteriores.*
- **El paso 5 tampoco la necesita. Este resultado es de Astra (R2454).** Pide un giro de orden seis, un estado sin masa que gaste una vibración positiva, y materia distinta de su antipartícula. Entonces solo queda (1/6, 1/6, 1/3). El orden seis y ese estado siguen puestos a mano: ese estado no es el quark, y ninguna condición de consistencia lo exige.
- **¿Hay algo observado detrás?** Un Higgs ligero casi basta: si nace en el sector girado, sin momento interno ni vibraciones de bosón, su coste es 1/6 salvo con medias vueltas (R10911). El hueco es que puede nacer en otro sitio, como los de M27 que más bajan. Que no tenga masa es además una suposición: sin supersimetría, la primera corrección cuántica se la da.
- **Lo que se pierde:** ya no toda la materia cuesta 1/6. Lo paga el Higgs, y solo si une dos partículas que vienen de la misma mitad de la cuerda (R10903). En M27 ocurre siempre. En el modelo 610, siete de los ocho contactos directos del quark up usan un Higgs que no gasta nada (R10906). Ahí la regla falla.
- El fermión sin masa no fija por sí solo el número de direcciones: su energía es cero gire como gire (R10900).

**3. El tercer paso, entero en una cuerda (R10800 a R10812).** Hay dos cuerdas consistentes con vacío −1/6 en los dos lados. *(Corregido en la decimocuarta entrada: en la primera, el de la derecha depende de cómo se escriba la cuerda.)*

- **Qué es el estado de 1/6 por los dos lados.** En la cuerda E₈ × E₈ × E₆ son 72 estados con color y fuerza débil, de una sola mano: **materia**. No hay que añadir nada para que distinga izquierda de derecha. En la que permuta once planos A₂ el mismo estado es neutro o viene con su reflejo.
- **La gravedad está.** El gravitón vive en el sector sin girar y la materia de 1/6 en el girado, dentro de la misma cuerda (R10788). Lo que la perdía era la versión recortada de la entrada anterior.
- **Primer desajuste: el 2 hace dos trabajos distintos.** Las cuentas 24, 8 y 2 se leen en el lado izquierdo. En el derecho la parte de orden 2 del giro da vacío 0, y no −1/2. El 2 que trajo los fermiones es otro.
- **Segundo desajuste: las familias.** Con cargas enteras el número neto es cero, y en un solo bloque salen 18. No tres.

**4. Las direcciones quietas pueden ser grandes; no que lo sean (R10860 a R10865).** El plano que no gira tiene 48 tamaños libres. Los que giran solo a la derecha, ninguno. Pero nada de lo mirado impide que el plano quieto sea pequeño: que haya crecido pide una expansión inicial, y eso es historia del universo. Otro argumento conocido, el de los choques entre cuerdas, permite 3 direcciones de espacio en cualquier paso. El nuestro permite 25, luego 9, luego 3. Coinciden solo en el tercero, y no sabemos por qué.

**5. Correcciones.**

| decíamos | es |
|---|---|
| hace falta que gire solo el lado derecho (`core-complete`) | no: M1 gira los dos y tiene cuatro dimensiones, gravedad y tres familias (R10840). Es una clase útil |
| el tercer paso no distinguía D = 4 de D = 6 (`core-order3`) | sí, si gira solo la derecha: en 6 no existe la red (R10789) |
| hay que añadir un «campo cúbico» (`core-mode`) | ya estaba: es el giro común de los tres planos (R10782) |
| para ser grande, una dirección necesita movimiento libre en todos los sectores (`core-two`) | solo para ser un espacio uniforme; un cono también puede ser enorme (R10862) |
| sin desplazamiento no hay diferencia de manos (R7922) | solo para las cargas de la red fija (R10811) |
| al menos 18 hijas de M43 con un solo quark up pesado | 19: el archivo tenía razón y el informe contó una con otra paridad (R10662) |

**Números elegidos y reproducidos.** Elegidos: la cuerda cerrada, el orden seis y un estado sin masa. Usados como datos: electrones, quarks y materia distinta de antimateria. Reproducida como predicción: ninguna medida.

**Estado.** M1 vuelve a abierta, como laboratorio; su problema con los neutrinos sigue. La cuerda E₈ × E₈ × E₆, abierta. La permutación de once planos, en reserva. M43, M30 y M2, sin cambio.

**Cómo se sigue.** ¿Qué se notaría en la naturaleza si 1/48 no estuviera partido en 1/72 y 1/144? Si nada lo nota, la ley termina en el paso 4 (`core-split`). Y buscar tres familias rompiendo el intercambio de los dos bloques (`core-families`). Las dos en marcha, sin conclusiones.

*Registro: 62 resultados nuevos (R10780 a R10793, R10800 a R10812, R10840 a R10849, R10860 a R10871 y R10900 a R10912) y notas en otros doce. Detalle técnico: secciones 411 a 416 de `notes/e6-transposition-331.md`.*

## 29 de diciembre de 2026 (undécima entrada) · La ley 26 → 10 → 4, leída en fuerzas: el 2 separa la débil, el 3 separa el color, y los dos juntos son la hipercarga. Faltan las tres familias

**La idea.** El trabajo cambia de centro. Desde hoy todos los puestos buscan una ley física que construya las cuerdas de 26, 10 y 4 dimensiones con los primos 2 y 3. Tenemos cuatro piezas. La primera es una regla que da los cuatro términos de energía. La segunda dice qué partícula es la excitación de 1/6. La tercera ata las cuatro dimensiones a un hecho observado. La cuarta es la más bonita: la operación que da esas energías deja como fuerzas la débil y el color, y es la hipercarga conocida. **Todavía no es una ley.** El giro lo ponemos nosotros, y en la cuerda donde todo esto ocurre no salen tres familias.

Un autor por informe, sin revisión externa. Al integrar se han repetido los programas de las cuatro piezas y dan lo mismo.

**1. La cuenta, por pasos.** El 24 viene de que cada dirección que vibra aporta −1/24 de energía de vacío. La primera excitación tiene que pagar esa deuda.

1. D = 2 + 24 / 1 = **26**. La excitación cuesta 1.
2. D = 2 + 24 / (1 + 2) = **10**. Cuesta 1/2, y cada dirección debe 1/24 + 1/48.
3. D = 2 + 24 / [(1 + 2) × (1 + 3)] = **4**. Cuesta 1/6, y cada dirección debe 1/24 + 1/48 + 1/72 + 1/144.

**Una sola regla da los cuatro términos (R10740).** Girar un campo 1/p de vuelta más, y cambiarlo de bosón a fermión o al revés, divide su energía entre p. Con p = 2, de 1/24 sale 1/48. Con p = 3, de esos dos salen 1/72 y 1/144. Giro a giro solo funciona con 2 y con 3; con 5 o 7 cada giro da un número distinto. *Identidad exacta.*

**2. Por qué queda un plano quieto.** Hay ocho direcciones transversales, es decir, cuatro planos. Aquí hay dos resultados que conviene no mezclar.

- **La cuenta de Astra (R2449, suya).** Pide un giro de orden seis, sin medias vueltas, en el que el primer fermión pague el vacío y ningún bosón cueste menos. Solo queda (0, 1/6, 1/6, 1/3): **un plano quieto**. La última condición es fuerte: hay una cuerda conocida que no la cumple.
- **La nuestra (R10722, R10723 y R10729).** Pide que el giro conserve una carga supersimétrica de cada una de las dos clases que hay. Entonces quedan quietas 8, 4 o 2 direcciones, nunca 6 ni 0. Si además la materia de una mano tiene cargas distintas de las de su antipartícula de igual mano, que es lo que se observa, solo sirve el 2. *Demostrado a mano, sin revisar.*

Así que D = 4 queda **atado** a un hecho medido. No está deducido de la consistencia de la cuerda.

**3. Qué es la excitación de 1/6 (R10700 a R10708).** La crea el fermión del plano que gira 1/3, no los bosones de 1/6, que se eliminan. Da un escalar y un fermión de **una sola mano**: materia como la de un quark o un leptón. No lleva carga propia; la carga la pone el otro lado de la cuerda. En M43 ese sector da en neto un Q, un u, dos d, un L y un e. Sus contactos de tres campos son siempre 1/6 + 1/3 + 1/2 = 1: 130 de los 264 de M43 y 234 de los 640 de M30.

**4. Los tres pasos, leídos en fuerzas (R10764 y R10765).** Los 24 bosones izquierdos forman tres bloques de ocho. Uno se deja quieto y en los otros dos actúa el mismo elemento de orden seis.

1. **No se hace nada.** El vacío es −1. Cada bloque conserva entero el grupo E₈, de 248 fuerzas.
2. **La parte de orden 2.** El vacío es −1/2. Queda E₇ × **SU(2)**, la fuerza débil.
3. **Se añade la de orden 3.** El vacío es −1/6. Queda SU(6) × **SU(3)** × SU(2): aparece el color.

Ese elemento es exp(2πiY), con Y la hipercarga conocida. El campo que siente los dos primos es el doblete de quarks, y por eso su hipercarga es 1/6. La cuerda tiene vacío −1/6 en los dos lados, 692 campos, ninguna anomalía y ningún taquión. *Las fuerzas, exactas; el espectro, calculado con un programa.* Los números 1/8 + 2/9 + 35/72 = 5/6 los hemos rehecho a mano.

**5. Lo que falla, sin adornos.**

| fallo | qué pasa |
|---|---|
| **tres familias** | con cargas enteras el número neto es cero, porque los dos bloques se intercambian. En un solo bloque quedan 18 dobletes de quarks y cargas sueltas (R10767, R10768) |
| **la gravedad en el tercer paso** | si se hace como el segundo, congelando una parte, la materia sobrevive y el gravitón y el fotón se pierden (R10712). En la cuerda entera el gravitón sí está, pero viene del sector sin girar (R10721) |
| **cuatro dimensiones** | los cuatro términos solos dan D = 6 (R10742). Hacen falta dos planos más de energía cero |
| **una ley que lo imponga** | el operador que lleva unos términos a otros apunta en una dirección del espacio. No se puede imponer como la supersimetría del segundo paso (R10741) |
| **los cuatro planos de Leech** | no admiten este giro (R10761). Sí lo admiten otros cuatro iguales, unidos dentro de E₈ |

| | impuesto | deducido | qué lo tumbaría |
|---|---|---|---|
| la regla de los pasos | girar y cambiar de tipo a la vez | 1/48, 1/72, 1/144 y que solo valgan 2 y 3 | nada: es una identidad |
| D = 4 | la supercuerda, un solo giro, las dos clases de carga y la materia observada | un plano quieto y grande | una cuerda así con otro D |
| las fuerzas | tres bloques E₈ y dónde actúa el elemento | SU(2), SU(3) y la hipercarga | un error en la equivalencia: comprobada por dos caminos |

**Una pista para las familias.** En toda cuerda con este giro, y sin giro en el lado izquierdo, un campo se repite como mucho dos veces (R10769). Tres familias solo pueden salir como 2 + 1. En esta cuerda la solitaria es la única con masa directa: una pesada y dos ligeras, que es la forma que se ve. El número no sale, porque cada una viene repetida seis veces.

**6. Las cuerdas que teníamos quedan como laboratorio.** Hay una corrección importante.

- **M42 y M41, apartadas.** La condición de equilibrio D = 0 tiene una parte que solo mira las cargas y otra por cada fuerza oculta. Los informes miraban la primera. Con las dos, una fuerza de más sigue entera y prohíbe las masas pequeñas de los neutrinos (R10642). Además, el charm queda obligado a pesar como el top (R10561). *Comprobado con dos programas de la misma línea.*
- **M43, primera de las tres candidatas, como laboratorio.** Hay conjuntos de campos que dan a la vez fuerzas y protón (R10580), pero tienen el mismo defecto: en el conjunto final D no es cero. Así que **fuerzas y protón juntos no está establecido**. Los conjuntos que sí cumplen D = 0 pueden tener un solo tamaño libre, y entonces las fuerzas fallan por 1,76; se tolera 0,5 (R10645, R10646).
- **La regla de las copias (R10562).** Dos quarks up iguales que vienen del mismo sitio de la cuerda no se separan con un desplazamiento más: se quedan los dos o se van los dos. Una hija solo puede sustituirlos.
- **Hijas de M43 (R10661 a R10663).** Diecinueve tienen un solo quark up pesado. Falta casi todo, y lo primero es la condición D = 0 completa.

En una línea cada una: **M45** sigue en reserva, con sus salidas cerradas (R10623, R10647); en sus hermanas hay 359 con la fuerza oculta limpia, y las 52 examinadas no tienen la simetría buscada (R10620, R10624). **M46 y M47**, nuevas, tienen un solo quark pesado, pero ninguna paridad deja romper B − L (R10680); quedan como madres. **C1**, hija de M46, queda abierta, con 88 estados de carga fraccionaria (R10681). El plano de 1/3 puede crecer sin freno en M30, M31, M42 y M44; en M36 y M41, no por los campos mirados (R10726, R10727).

**Correcciones.**

| decíamos | es |
|---|---|
| M42 no conserva ninguna fuerza de más y admite neutrinos ligeros (R10545) | la conserva y los prohíbe: refutado |
| con términos de seis campos se rompía (R10546) | tampoco: refutado |
| tres cuerdas de A₄⁶ con dos neutrinos de Majorana (R10544) | dos, y solo mirando las cargas |
| el giro distinto en cada lado impide crecer a las direcciones internas | solo en algunas cuerdas |

**Números elegidos y reproducidos.** En la ley: elegidos, la supercuerda, el giro y los bloques; reproducidas como predicción, ninguna medida. En M43 el conjunto final tenía 9 tamaños libres para dos relaciones.

**Cómo se sigue.** Conservar el elemento que da la hipercarga y romper el intercambio de los dos bloques, que es lo que da cero familias (`core-families`). Buscar qué completa el tercer paso con la gravedad dentro (`core-complete`). Y estudiar los dos lados a la vez (`core-both`). Las tres en marcha, sin conclusiones.

*Registro: 80 resultados nuevos (R10560 a R10567, R10580 a R10586, R10620 a R10624, R10642 a R10648, R10660 a R10663, R10680 a R10682, R10700 a R10708, R10710 a R10712, R10720 a R10729, R10740 a R10750 y R10760 a R10772) y cambios en otros catorce. No repetidas: las búsquedas de M43, de sus hijas y de las madres. Detalle técnico: secciones 403 a 410 de `notes/e6-transposition-331.md`.*

## 29 de diciembre de 2026 (décima entrada) · Frente B: la simetría que protege al Higgs y al protón cabe en M45, una relación ata la hipercarga a la masa de los gauginos, y entra M43

**La idea.** Tres avances y ningún equilibrio resuelto. Primero, un desplazamiento más da once cuerdas con el cuarto de vuelta exacto, la simetría que impide a la vez la masa grande del Higgs y las vías conocidas del protón. La mejor, **M45**, solo falla por su fuerza oculta, que no puede romper la supersimetría. Segundo, hemos encontrado qué ata la hipercarga de la cuerda a las masas: una igualdad en la que las partículas de más desaparecen. Tercero, hemos construido una lista con la materia que piden el protón y las fuerzas, y de ahí sale **M43**. **M42 sigue primera.**

*(Corregido en la undécima entrada: M42 queda apartada. Con la condición D = 0 completa conserva una fuerza de más, que prohíbe los neutrinos ligeros.)*

Un autor por informe, sin revisión externa. «Encender un campo» es darle un valor en el vacío. k_Y dice cuánto cuenta la hipercarga en la cuerda; 5/3 es el de la unificación clásica. Las fuerzas se comparan con 1/α y se tolera un fallo de 0,5. Gauginos, squarks y sleptones son supercompañeras.

| | impuesto | deducido | contraejemplo que lo tumbaría |
|---|---|---|---|
| M45 | la cuerda madre, un desplazamiento de orden 3, el cuarto de vuelta | simetría exacta con todas las parejas de más pesadas; su SU(3) oculto no se vacía | un contacto de tres campos que la viole: ninguno en 298 |
| la relación de k_Y | valores con cargas independientes; una sola masa para los gauginos | k_Y fija la masa de los gauginos | una cuerda que cumpla la hipótesis y no la igualdad |
| M43 | la red, el espectro pedido, la paridad | las fuerzas se juntan, con un factor 10 por masa | que ningún conjunto de campos proteja además al protón: se está mirando |

**1. El cuarto de vuelta exacto, y dónde cae M45 (R10480 a R10487).**

- **Qué hace la simetría.** Cada partícula de materia gira un cuarto de vuelta, los Higgs nada, y todo término permitido debe sumar media vuelta. Las masas de los quarks y la de los neutrinos derechos la suman. La masa del Higgs y las vías del protón, no.
- **Qué se ha hecho.** Las cinco cuerdas del informe anterior trataban igual a las tres familias, pero no protegían a ningún Higgs. Con un desplazamiento de orden 3 aparecen **once** que cumplen las dos cosas. En siete, las fuerzas pueden juntarse. *Calculado, con las masas de más libres.*
- **M45 cumple casi todo a la vez.** k_Y = 5/3; la condición D = 0 con 39 campos; ninguna fuerza de más; un solo quark up con masa directa; y fuerzas juntas con supercompañeras de hasta 2,5·10¹¹ GeV.
- **Dónde falla.** Para romper la supersimetría sin estropear esta simetría, la fuerza oculta tiene que tener un número impar de colores. M45 tiene cuatro y puede quedarse en tres. Pero a esos tres les quedan cuatro partículas de carga eléctrica ±1/2 frente a cuatro neutras, y ninguna pareja suma cero: no pueden pesar nunca. *Lo de las cargas, calculado; que entonces la fuerza no sirva es un argumento físico.*
- **Precisión al integrar.** No son las primeras nuestras con esta simetría: M6 y el contenido 10 la tenían ya. Ninguna de las dos daba masa directa a un quark up; M45 sí.
- **No es una exclusión.** Faltan por examinar las listas de tres de las cinco cuerdas madre. Está en marcha (`z4r-mothers`).

**2. Una relación entre la hipercarga, las masas y las fuerzas (R10461, R10462 y R10600 a R10607).**

- **Paso 1.** La masa de una partícula es un producto de campos encendidos. Cuanta más carga hay que compensar, más factores.
- **Paso 2.** Al sumar los logaritmos de todas las masas, da igual quién se empareja con quién: queda la suma de las cargas.
- **Paso 3.** Las parejas de más también mueven las fuerzas, y con el mismo peso. Se sustituyen por lo que se mide, y desaparecen salvo por sus coeficientes.
- **Paso 4.** La cuerda obliga a que esa suma sea la misma para las tres fuerzas. Queda **1 + k_Y = (suma eléctrica) / (suma de color)**. *Deducido con álgebra por dos caminos de esta rama; comprobado en cuatro cuerdas con masas formales.*

Lo que ata, con todos los gauginos a una masa y squarks de 10⁸ a 10¹¹ GeV:

| k_Y | cuerdas | masa que pide a los gauginos |
|---|---|---|
| 5/3 | M43, M45 | de 300 a 6000 GeV |
| 67/45 | M42 | de medio millón a 3 millones de GeV |
| 7/5 | M39, M40 | de 20 a 300 millones de GeV |
| 31/15 y 3 | M34, M30 | ninguna sirve |

- **Todavía no es una predicción.** La masa de los gauginos la elegimos nosotros. Y la hipótesis, que no haya más campos encendidos que cargas, no la cumple ningún conjunto guardado. Al integrar lo hemos contado: M42 tiene 32 campos para 14 cargas; M43, 82 para 18. Sobran 18 y 64 números libres, así que ahí la relación no obliga a nada.
- **Con 5/3 y gauginos de 3000 GeV sale la fuerza fuerte medida**, 0,116 ± 0,003. No nos lo apuntamos: la unificación clásica con supersimetría ya lo daba.
- **Otra relación, sin fuerzas ni parejas de más.** Las dos vías directas del protón, multiplicadas entre sí y por el cuadrado de la masa del Higgs μ, valen cuatro masas de quarks y leptones. Con μ pequeña, una de las dos vías tiene que ser enorme, y como un producto de valores menores que 1 no puede serlo, lo normal es que esté prohibida. *Los tamaños son estimaciones.*

**3. Una lista hecha a medida: M43 (R10520 a R10526).**

- **El pedido.** Tres familias, un top directo y una pareja de más de quarks dobles, que es la que más ayuda a las fuerzas. Salen 400 cuerdas.
- **La prueba que más elimina** es pedir una fuerza que guarde al protón: la tienen 7 de las 400, y el equilibrio o las masas las tumban a todas. Tampoco sirve una simetría de orden 3. *En esta lista; diez cuerdas quedan sin decidir.*
- **M43**, con k_Y = 5/3, es la única de las tres mejores en que dar peso a la pareja peligrosa no estropea las fuerzas en la cota favorable.
- **Primer obstáculo.** En los conjuntos hallados una pareja de quarks d se queda ligera y destruye el protón. Haría falta que las supercompañeras pesaran de 10¹⁴ a 10¹⁷ GeV. *Estimación pesimista.* Se busca un conjunto elegido también por el protón (`m43-proton`), sin conclusiones aún.
- **Segundo.** Las fuerzas solo se juntan si cada masa puede moverse un factor 10; con un factor 3 fallan por 1,5 o más. Y dos quarks up salen igual de pesados.

**4. Las 24 cuerdas que esperaban: ninguna merece el próximo equilibrio (R10460 y R10463 a R10466).**

- Con las masas de la cuerda, **M36 y M37** fallan por 1,8 y 0,6, y solo si se rompen los grupos que encierran las cargas 1/2. Con esos grupos enteros no hay equilibrio.
- **Un truco que sirve.** En una hija de M31 había dos quarks up iguales. Un solo campo encendido se lleva uno a una pareja pesada y queda uno. Es justo lo que necesitan M42 y M43. *Calculado en esa cuerda.*

**5. Un error común en nuestras masas, corregido (R10641).** El primer campo de cada masa llevaba un factor que no le toca, y todas salían 4,4 veces pequeñas en los informes de M33, M39, M41, M42 y M43. Lo vio `colour-24` en M33 y al integrar ha aparecido en los demás.

| | antes | ahora |
|---|---|---|
| M42, squarks 10¹⁰ GeV y gauginos 3000: fallo con un factor 3 por masa | 0,77 | **0,00** |
| M42, los dos neutrinos más pesados | 120 y 12 eV | 29 y 3 eV; siguen siendo demasiado |
| M43, todas las supercompañeras iguales: hasta dónde llega | 3·10¹⁰ GeV | 10¹⁰ GeV, justo |

**Por qué M42 sigue primera.** Sus obstáculos son tres: las dos familias pesadas iguales, los neutrinos y una μ que se cancela a mano. M43 tiene cuatro: el protón, las fuerzas con poco margen, dos quarks up iguales y unos neutrinos derechos muy ligeros, sin estudiar. Las dos tienen el equilibrio sin resolver y cargas fraccionarias sueltas.

**Números elegidos y reproducidos.** En M42, como en la entrada anterior. En M43, 82 tamaños, la paridad, la masa de las supercompañeras y hasta un factor 10 por pareja. Reproducidos como predicción: ninguno.

**Correcciones.**

| decíamos | es |
|---|---|
| las fuerzas quieren k_Y entre 1,05 y 1,4 | si todas las supercompañeras pesan lo mismo. Con gauginos a 3000 GeV y las masas atadas, la relación pide de 1,60 a 1,70 |
| conviene k_Y por debajo de 5/3 (`colour-24`) | la misma condición |
| M36 y M37 pasan las dos cuentas | con masas libres; con las suyas, no |
| las parejas de carga 1/2 de M33 llegan a 2,5·10¹⁶ GeV | a 1,1·10¹⁷; el veredicto no cambia |
| la búsqueda de `guarded-build` era generosa | su tope de masas se quedaba corto: lo que no pasó no está excluido |

**Cómo se sigue.** El protón de M43 con los campos elegidos para él; las madres que faltan, filtrando antes la fuerza oculta (`z4r-mothers`); y una sola familia pesada con k_Y bajo (`one-heavy-lowky`). Las tres en marcha, sin conclusiones.

*Registro: 32 resultados nuevos (R10460 a R10466, R10480 a R10487, R10520 a R10526, R10600 a R10607, R10640 y R10641) y notas en otros dieciséis. Repetidas las cuentas de la relación, la segunda comprobación de M43 y las fuerzas de M41 a M44 con las masas corregidas. Detalle técnico: secciones 398 a 402 de `notes/e6-transposition-331.md`.*

## 29 de diciembre de 2026 (novena entrada) · Frente B: M33 cae; las tres fuerzas piden una hipercarga menor que la clásica, y de ahí sale M42, con neutrinos que pueden ser ligeros y dos familias demasiado iguales

*(Corregido en la undécima entrada: en M42 los neutrinos no pueden ser ligeros. La condición D = 0 completa deja entera una fuerza que lo prohíbe, R10642.)*

**La idea.** Llevábamos semanas buscando cuerdas con la hipercarga de la unificación clásica, el número 5/3. Hoy hemos preguntado al revés: qué número piden las fuerzas medidas si las supercompañeras son pesadas. La respuesta es menor, entre 1,05 y 1,46 según lo que se suponga, y nuestras búsquedas lo tiraban sin querer. *(Condición añadida en la décima entrada: con todas las supercompañeras a una misma masa. Con gauginos a 3000 GeV y las parejas de más atadas a las mismas cargas, sale de 1,60 a 1,70.)* Al rehacerlas aparece **M42**, que pasa a ser la primera candidata: reúne en un mismo conjunto de campos varias cosas que antes salían por separado. Su primer fallo está claro: las dos familias más pesadas pesan lo mismo. **No hay ningún equilibrio resuelto, ni en ella ni en ninguna otra de esta clase.**

Un autor por informe, sin revisión externa. «Encender un campo» es darle un valor en el vacío. Las fuerzas se comparan con el inverso de su intensidad, 1/α; se tolera un fallo de 0,5. k_Y es el número que dice cuánto cuenta la hipercarga en la cuerda.

| | impuesto | deducido | contraejemplo que lo tumbaría |
|---|---|---|---|
| M33 | la cuerda, su hipercarga y sus paridades | o pierde el top o las fuerzas fallan por 6 a 12 | correcciones de la cuerda de seis unidades o más |
| el k_Y que piden las fuerzas | un lazo, sin correcciones de la cuerda; las masas de las supercompañeras | menos de 5/3 | correcciones grandes de la cuerda |
| M42 | el giro, la red, tres familias, la paridad, parte de las supercompañeras a 3000 GeV | sin fuerza de más que note la materia conocida, tres neutrinos con masa permitida, fuerzas juntas | que el equilibrio completo no exista con esos campos |
| protón y neutrinos | una fuerza de más rota por un solo valor | vida del protón ÷ (masa del neutrino)² no depende de ese valor | que la masa de los neutrinos venga de otro sitio |

**1. M33 pasa a la reserva (R10400 a R10407).**

- **Primer paso, el top.** Con la paridad que teníamos, el equilibrio (D = 0) enciende dos campos cuyo producto hace pesado al Higgs del top. El top se queda sin masa. *Calculado.*
- **Segundo paso, las otras paridades.** De 896 con top directo, 88 lo conservan con todo lo demás en regla.
- **Tercer paso, las fuerzas.** En esas 88 fallan por 6,3 a 11,9 unidades con supercompañeras de 10¹⁰ GeV. La culpa es sobre todo de 32 parejas de carga eléctrica 1/2, que salen demasiado ligeras. *El fallo está calculado en 22 conjuntos de campos; que no haya otro mejor es una estimación.*
- **La pregunta que quedaba pendiente tiene respuesta:** M33 no está obligada a dar mucho peso a una pareja con color, como M34. Cae por otro lado.

**2. Las fuerzas no quieren 5/3 (R10500 a R10507).**

- **La cuenta.** Se sube cada fuerza medida hasta la energía de la cuerda y se mira qué k_Y las iguala. Con todas las supercompañeras a una misma masa sale 1,40 si pesan 3000 GeV y 1,29 si pesan 10¹² GeV. Las parejas ligeras lo bajan más, hasta 1,05 en un caso concreto. *Calculado a un lazo.*
- **No lo arregla todo.** Entre la fuerza débil y la fuerte faltan entre 1 y 1,7 unidades, y eso no depende de k_Y: hace falta alguna pareja con color.
- **Por qué no lo habíamos visto.** Dos filtros de nuestras búsquedas, «sin cargas fraccionarias sueltas» y «un solo quark up pesado», quitaban justo esos valores.
- **M39 (7/5).** Es la primera en que la mejora se ve: en su cota más favorable el fallo baja de 4,3 unidades, las de M33, a 0,5.
- **Lo que le falta a M39.** Conserva una fuerza ligada a bariones menos leptones, y sin romperla los neutrinos no pueden ser ligeros. Les pasa a las 255 paridades miradas en esas redes.

**3. Una red más: M41 y M42 (R10540 a R10549).**

- **Primero se descarta M39.** Si un neutrino derecho rompe esa fuerza, el protón aguanta, pero los neutrinos pesan varios GeV.
- **Después, otra red.** De 309 contenidos estudiados, tres permiten masa pequeña para dos neutrinos o más. Dos sirven: M41 y M42, con k_Y = 67/45, que es 1,49.
- **Lo que cumple M42 a la vez, con 32 campos encendidos:** la condición D = 0, ninguna fuerza de más que note la materia conocida, los tres neutrinos con masa pequeña permitida, todas las parejas de más con masa permitida, una fuerza oculta SU(5) entera y las tres fuerzas juntas.
- **Con qué condiciones.** Los gauginos y los higgsinos, unas supercompañeras, a 3000 GeV; las demás hasta 10¹⁰ GeV. Lo hemos elegido nosotros, y cada masa puede moverse un factor 10. A 31 de sus 80 parejas de más les hemos supuesto la masa.
- **Primer obstáculo.** El charm pesa de entrada como el top, el strange como el bottom y el muon como el tau. En la naturaleza el top pesa más de cien veces lo que el charm. Cambiar los tamaños no lo arregla. *Que los contactos sean iguales es un argumento de simetría; los términos están calculados.*
- **Segundo obstáculo.** Los neutrinos salen de 120 y 12 eV; hace falta 0,05. *Estimación, con un factor 15 de margen.* En M41 salen de 5300 y 290 eV, y por eso queda en reserva.
- **Visto al integrar.** Las dos copias iguales del quark doble y del quark up viven en el mismo sector de la cuerda, y la tercera en otro. Es la hermana de una regla que ya teníamos (R10283). Mirar en qué sector cae cada copia puede servir de filtro antes de calcular nada.

**4. El protón y los neutrinos, atados en general (R10440 a R10448).**

- **La relación no era un accidente de M34.** Si un mismo valor da la masa grande a los neutrinos derechos y acompaña a la rotura del protón, al dividir la vida del protón entre el cuadrado de la masa del neutrino ese valor se va. *Deducido con álgebra.* **Todavía no es un número:** los tamaños son estimaciones.
- **Prohibir la vía directa no basta.** De 696 cuerdas de la lista, 56 tienen una fuerza así; en 47 de ellas una pareja de quarks de más abre otra puerta al protón. Solo M34 cumple todo menos las fuerzas.
- **Qué pedir.** Proteger al protón exige parejas de más que noten la fuerza débil. Si además llevan color, ayudan a juntar las fuerzas. El mejor trío es una pareja Q, una u y una d. *Es aritmética, no una cuerda.*

**5. La propuesta de Astra (R2443 a R2448, suyos).**

- **La idea.** Una simetría que cuenta tres veces los bariones menos nueve veces los leptones, y que se rompe de 18 en 18. Deja que los neutrinos tengan masa y solo permite cambiar los bariones de tres en tres: un protón solo no puede deshacerse. Con sus hipótesis, las familias vienen en múltiplos de tres. *Deducido en teoría de campos.*
- **Qué resolvería.** Quitaría a la vez el problema del protón y el de los neutrinos.
- **Dónde está en cuerdas.** Entera, en ninguna. M39 no la tiene, comprobado por dos caminos. M40, la otra con 7/5, lleva una parte, y ahí Astra cumple las condiciones de equilibrio a todo orden con 15 campos, con las hipótesis de su nota; a cambio tres parejas de dobletes se quedan sin masa.

**Números elegidos y reproducidos en M42.** Elegidos: la red, el desplazamiento, la paridad, las dos masas de supercompañeras, un Higgs ligero y 32 tamaños atados por D = 0. Reproducidos como predicción: ninguno.

**Correcciones.**

| decíamos | es |
|---|---|
| M33 pasa las dos cuentas (R10286) | con las masas libres; con las de la cuerda, no |
| conviene k_Y = 5/3 | conviene menos, y las parejas de más deciden cuánto |
| las listas de esas redes eran completas (R10281) | faltaban las hipercargas por debajo de 5/3 |
| M39 solo admite supercompañeras de 10⁷ GeV (`low-ky`) | si todas pesan lo mismo; con gauginos ligeros llega a 10¹⁰ GeV |
| para dar masa a los neutrinos hace falta un campo que cuente dos leptones | basta con varios que sumen dos |
| en M37 el protón está prohibido (`forces-filter`) | solo por la vía directa |
| 696 cuerdas miradas (`b-plus-l`) | 696 en la lista; 111 paran antes de probar una paridad |

**Cómo se sigue.** Buscar otra cuerda con hipercarga baja y con una sola familia pesada, poniendo ese filtro el primero. En marcha, sin conclusiones: las 24 cuerdas de la lista anterior (`colour-24`), un desplazamiento más para la simetría del Higgs (`z4r-shift`) y una cuerda con el trío Q, u, d (`guarded-build`).

*Registro: 35 resultados nuevos (R10400 a R10407, R10440 a R10448, R10500 a R10507 y R10540 a R10549) y notas en otros once. Repetidas las cuentas de M33 sobre datos guardados, la regla de k_Y, el conjunto de campos y las masas de M41 y M42, y el álgebra del protón. Detalle técnico: secciones 394 a 397 de `notes/e6-transposition-331.md`.*

## 29 de diciembre de 2026 (octava entrada) · Frente B: M34 cae porque sus partículas de más pesan lo que no deben, y nos deja una simetría que frena al protón y da masa a los neutrinos; M33 sigue primera, sin equilibrio

**La idea.** En la entrada anterior dos cuerdas, M33 y M34, pasaban las cuentas rápidas con una suposición: que cada partícula de más pueda pesar lo que convenga. Hoy hemos preguntado a M34 cuánto pesan de verdad, y con esas masas las tres fuerzas no se juntan. **M34 pasa a la reserva.** Al desmontarla ha aparecido algo que vale la pena pedir a las siguientes: una sola simetría que protege al protón y hace ligeros a los neutrinos. Sigue sin haber ningún equilibrio resuelto, ni en M33 ni en ninguna otra de esta clase.

Un autor por informe, sin revisión externa. «Encender un campo» es darle un valor en el vacío; «orden n», que un término necesita n campos encendidos. Las fuerzas se comparan con el inverso de su intensidad, 1/α.

| | impuesto | deducido | contraejemplo que lo tumbaría |
|---|---|---|---|
| las fuerzas de M34 | la cuerda, su hipercarga, su paridad, a un lazo | no se juntan con las masas que la cuerda da | correcciones de la cuerda de más de nueve unidades en 1/α |
| el protón de M34 | lo mismo | las dos vías habituales llevan uno de dos campos concretos | una vía que no cambie B + L: la hay, y es mucho más débil (abajo) |
| la regla de las fuerzas | masas libres, sin correcciones de la cuerda | qué parejas ayudan y cuáles estorban | un vacío que fije las masas, como en M34 |
| el punto A₂³ con un giro de un sexto | un solo giro, k_Y hasta 11/3 | ninguna de 207 cuerdas trata igual a las familias y protege al Higgs | una de las que quedan por mirar |

**1. M34 cae por las fuerzas (R10420 a R10429).**

- **Lo que hacía falta.** Que las ocho parejas de más con color fueran ligeras, y las de carga 1/2, pesadas.
- **Lo que da la cuerda es lo contrario.** Dos de las condiciones de equilibrio (D = 0 y los términos de tres campos de F = 0) obligan a que al menos una pareja con color pese casi 10¹⁷ GeV. *Calculado; que no haya otra salida lo dice un programa numérico, sin demostración.*
- **La consecuencia.** El peso máximo de las supercompañeras baja de 7·10¹⁰ a 1,3·10⁹ GeV, y eso dejando libre todo lo demás. Si estimamos las masas de todas las parejas, las fuerzas se quedan a entre 8,5 y 23 unidades de juntarse; se tolera 0,5. *Los tamaños son una estimación.*
- **Y un segundo tropiezo.** El término que da masa al Higgs contiene el que da masa a una pareja de quarks de más. Si el Higgs es ligero, esa pareja también, y una pareja así acelera la rotura del protón.
- **Lo que sí se confirma.** Un segundo programa encuentra los mismos 328 campos y 254 contactos, y otra vez cada contacto directo vale g, como en M30.

**2. Lo bueno de M34: un solo valor para el protón y los neutrinos (R10421, R10423, R10429).**

- **Qué se ha visto.** Hay en M34 una fuerza ligada a la suma de bariones y leptones, B + L. De los 46 campos que se pueden encender, 44 no la notan. La rompen los otros dos, que tienen que valer lo mismo. *Calculado, exacto por cargas.*
- **El protón.** Las vías habituales que lo destruyen cambian B + L en dos unidades, así que necesitan uno de esos dos campos, a cualquier orden. Si el valor es pequeño, el protón dura.
- **Una vía se escapa.** El informe decía «todas». Al integrarlo hemos visto que no: un neutrón que acaba en electrón y pion pierde un barión y gana un leptón, y B + L no cambia. En M34 esa vía está permitida con tres campos encendidos (R10430). Lleva un Higgs de más, y eso la hace unas 10⁻¹⁶ veces más débil. *Lo primero, calculado; el tamaño, estimado.*
- **Los neutrinos.** Uno de los dos da la masa grande a los neutrinos derechos, y esa masa es la que hace tan ligeros a los nuestros.
- **La relación.** El protón se rompe tanto más deprisa cuanto mayor es el valor; los neutrinos pesan tanto menos. En el producto el valor desaparece. **Todavía no es un número:** faltan coeficientes que no sabemos calcular. Con tamaños razonables cabe un valor de unos 2·10¹² GeV, pero lo elegimos nosotros. *Estimación.*
- **El precio.** Las familias solas estropean esa simetría a nivel cuántico. En M34 lo arreglan nueve parejas de más, que no pesan hasta que B + L se rompe, y son parte de lo que separa a las fuerzas.
- **Es algo encontrado en M34, no una ley.** Si se extiende a otras cuerdas lo está mirando `b-plus-l`.

**3. Una regla para saber qué materia de más conviene (R10380 a R10392).**

A un lazo y con masas libres, la condición para que las tres fuerzas se junten se reduce a sumar la «ayuda» de cada pareja:

| pareja de más | Q | doblete sin hipercarga | triplete de hipercarga 1/6 | d, Higgs | u, e |
|---|---|---|---|---|---|
| ayuda | +4 | +1 | +1/2 | 0 | −2 |

Cada ayuda se multiplica por lo ligera que sea la pareja. Lo que hay que reunir crece con el nivel de hipercarga: por eso conviene 5/3, el de la unificación clásica. *Deducido.*

- **Cuántas pasan.** Con esa regla y la prueba del «segundo fotón», pasan **24 cuerdas guardadas**: 15 de la red de M30, ella incluida, y nueve de otras redes, con M33 y M34. **Corrige lo que dijimos en la entrada anterior, que en esas redes eran solo dos.** *Calculado, en listas parciales.*
- **Dos suplentes.** M36 y M37, con la misma hipercarga que M33. En M36 pesa una familia, pero el top y el bottom viven en quarks distintos, y en la naturaleza van casi siempre juntos. En M37 la vía directa del protón no aparece hasta diez campos, y el bottom no pesa de entrada.
- **Una lección para construir.** Dos cuerdas (M38 y una casi gemela) conservan las dos fuerzas ocultas que pedíamos. No sirven así: las parejas que juntan las fuerzas visibles notan también la oculta, y se les piden dos masas opuestas. *Estimación.* La próxima cuerda debe separar las dos cosas.
- **Un aviso para M33.** Sus fuerzas piden 1/α de 19,75 o más, y eso no casa con fuerzas ocultas de tres a cinco colores. *Estimación.*
- **Pasar estas cuentas no basta.** Suponen masas libres, justo lo que ha fallado en M34.

**4. La simetría que protege al Higgs, buscada dentro del giro (R10240 a R10246).**

Queríamos una simetría exacta que cambie el signo de W, la energía que decide masas y contactos: con ella, el Higgs no puede recibir una masa enorme. El mejor sitio parecía un punto donde los tres planos van por separado.

- **Existe:** 28 257 maneras de tenerla. *Calculado; lista completa en 20 de 23 redes.*
- **No sale limpia:** en ninguna de las 207 cuerdas de tres familias examinadas trata igual a las tres familias y protege a la vez una pareja de Higgs.
- **Por qué:** las tres copias de un quark salen de tres puntos; la media vuelta deja uno quieto y cambia los otros dos entre sí. *Deducido, si nada más distingue a las copias.*
- **Lo que falta.** En cinco cuerdas las familias sí salen iguales, y lo que no hay es Higgs. El siguiente intento es añadirles un desplazamiento de un tercio.
- No excluye la clase: quedan tres redes y varios miles de desplazamientos sin mirar.

**Correcciones.**

| decíamos | es |
|---|---|
| M34 es la segunda candidata y admite supercompañeras de 7·10¹⁰ GeV (R10286) | en reserva; 1,3·10⁹ GeV como mucho, y con las masas estimadas no se juntan |
| exactamente dos cuerdas pasan las dos cuentas en las otras redes (R10286) | nueve, con las masas libres (R10385) |
| ninguna pasa además la de las dos fuerzas ocultas (R10292) | dos pasan las tres por separado, pero no a la vez (R10388, R10389) |
| en M32 el cociente bottom/tau sale de 2,4 a 6 (R10365) | esos puntos no cumplían bien D = 0; hay que repetirlos. M32 sigue en reserva por otros dos motivos |
| B + L protege en M34 de todas las vías del protón (informe `m34-base`) | de las que cambian B y L en el mismo sentido (R10421, R10430) |
| si no queda un segundo fotón, los neutrinos pueden tener masa pequeña (informe `forces-filter`) | no siempre: en M37 fallan 4 de 128 paridades. Visto al integrar (R10392); las listas no cambian |
| ese punto con tres planos estaba «sin construir» (`target-symmetry`) | es una clase que ya teníamos, sin su segundo giro |

**Cómo se sigue.** La pregunta que apartó a M34, hecha a M33: ¿la obliga el equilibrio a dar mucho peso a alguna pareja con color? Está en marcha (`m33-base`). También lo están la misma cuenta para las 24 (`colour-24`) y el alcance de B + L (`b-plus-l`). De las tres no contamos conclusiones.

*Registro: 31 resultados nuevos (R10240 a R10246, R10380 a R10392, R10420 a R10430) y notas en otros trece. Repetidas las cuentas principales de M34 y la regla de las fuerzas: mismos números. Detalle técnico: secciones 391 a 393 de `notes/e6-transposition-331.md`.*

## 29 de diciembre de 2026 (séptima entrada) · Frente B: dos cuerdas nuevas, M33 y M34, pasan a la vez la cuenta de las fuerzas y la del «segundo fotón»; M33 va ahora primera, sin equilibrio todavía

**La idea.** Hoy la lista cambia de cabeza. Empezamos mirando M30 por dentro: cuánto valen los contactos que dan masa a su familia pesada. Luego le añadimos un desplazamiento y salió una hija más limpia, M32, que cae en dos cuentas de segundos. Pasamos esas dos cuentas a otras tres redes, y ahí hay dos cuerdas que las superan juntas. La mejor, **M33**, tiene además la hipercarga de siempre, la de la unificación clásica. **No hay ningún equilibrio resuelto, ni en ella ni en ninguna:** M33 es una candidata que ha pasado las pruebas baratas.

Un autor por informe, sin revisión externa. «Orden n» quiere decir que un término necesita n campos encendidos. g es la intensidad de las fuerzas a la energía de la cuerda.

| | impuesto | deducido | contraejemplo que lo tumbaría |
|---|---|---|---|
| el tope de masas de M30 | la cuerda, su hipercarga y una paridad de materia | top, bottom y tau se acoplan con g o menos | un contacto directo que no valga g: 640 mirados, ninguno |
| un solo Higgs en M30 | tres campos encendidos que enlazan bottom y tau | caben top, bottom y tau, con el Higgs ligero sin ajustar nada | los términos de siete campos, sin resolver |
| M33 y M34 | la red, el desplazamiento, la hipercarga y la paridad, elegidos de listas | las fuerzas pueden juntarse con supercompañeras de 10⁹ GeV y no sobra ninguna fuerza sin masa | que al buscar el equilibrio haya que apagar justo los campos que hacen falta |
| M32 | un desplazamiento más, de orden 3 | sus fuerzas y su paridad fallan antes de buscar equilibrio | correcciones de la cuerda de varias unidades, o una paridad fuera de la lista |

**1. En M30, los contactos directos valen g (R10320 a R10324).**

- **Comprobado con otro programa.** Los 448 campos y los 640 contactos de tres campos de M30 salen iguales. *Calculado con dos programas.*
- **Todos valen lo mismo:** g, salvo el signo. *Deducido; los signos, comprobados por código.* De ahí sale un tope sin ajustes: ni el top, ni el bottom ni el tau pueden acoplarse con más de g, y los cuadrados de bottom y tau suman como mucho g².
- **La medida cabe.** Llevado a esa energía, el top medido pide entre 0,52 y 0,90 veces la intensidad del color. **Es un tope, no una predicción:** cuánto vale cada uno depende de qué parte del Higgs le toca.
- **Una corrección nuestra.** Dijimos que la familia pesada sale «apunte a donde apunte el Higgs». No: sale para una dirección **genérica**. El bottom y el tau usan piezas distintas del Higgs, y en las tres direcciones guardadas el bottom se quedaba sin masa hasta términos de cuatro campos.

**2. Hay direcciones de M30 donde un solo Higgs lleva a los tres (R10340 a R10343).**

- **Lo bueno.** Existen conjuntos de campos sin fuerzas de más, con las condiciones de equilibrio cumplidas hasta términos de seis campos, y con top, bottom y tau en el mismo Higgs ligero. En 34 de 100 conjuntos probados el Higgs queda ligero sin cancelaciones; en los dos mejores, su masa no aparece hasta orden 10 y 13. *Calculado, sobre una muestra.*
- **No es un equilibrio.** Con siete y ocho campos aparecen términos que no hemos resuelto.
- **Lo que frena a M30.** Dos quarks up, un down y un electrón pueden tocarse y romper el protón: a orden 5 en el mejor conjunto y a orden 1 en el otro. En el primero, además, el quark up y una pareja de quarks de más no reciben masa hasta donde hemos mirado. Y su fuerza oculta E₆ sigue entera.

**3. Una hija sin E₆, M32, y por qué no sirve de base (R10200 a R10210, R10344 a R10346, R10360 a R10369).**

- **La búsqueda.** Un desplazamiento más, de orden 2 o 3, sobre M30 y M31 deja 1779 casos con tres familias, algunos repetidos. La E₆ se puede romper sin perderlas. Ninguna reúne protón protegido, dos neutrinos con masa pequeña y todas las parejas de más pesadas. *Calculado, en listas recortadas: que no aparezca no quiere decir que no exista.*
- **Una buena noticia de la clase.** El choque que apartó a M14, entre las masas y el Higgs, no aparece con el giro de un sexto: en M30 y M31 las cargas permiten todas las masas a la vez. Queda un solo neutrino con masa pequeña por esta vía. *Calculado por cargas.*
- **M32 era la más limpia.** Sobra muy poca materia, no tiene E₆ y conserva dos fuerzas ocultas distintas, la condición que pedíamos en la entrada anterior. También pone top, bottom y tau en un mismo Higgs.
- **Primer fallo, las fuerzas.** Solo se juntan si las supercompañeras pesan **8·10⁶ GeV o menos**, sea cual sea la masa de las parejas de más. *Calculado, sin las correcciones de la cuerda.* Su fuerza oculta pide de 10⁹ a 5·10¹¹ GeV y el protón, unos 10¹¹. *Estos dos son estimaciones.*
- **Segundo fallo, una fuerza de más.** Ninguno de los campos que se pueden encender lleva «bariones menos leptones». Queda un segundo «fotón», y los neutrinos no pueden tener la masa pequeña que medimos. De las 888 paridades de su lista, todas las que conservan el top directo dejan una fuerza así. *Calculado, exacto por cargas.*
- **Y un tercero:** bottom/tau sale de 2,4 a 6; lo medido, llevado a esa energía, ronda 0,7.

M32 queda **en reserva**.

**La lección.** Las dos cuentas que apartan a M32 no necesitan ningún equilibrio. Desde ahora van delante. Y una sorpresa: menos materia de más no es siempre mejor. Para que las fuerzas se junten con supercompañeras muy pesadas hace falta un mínimo de parejas con color (R10368); M32 cuenta 6 y necesitaría más de 7.

**4. Otras redes: M33 y M34 pasan las dos cuentas (R10280 a R10292).** Mismo giro que M30, con otra red en el lado izquierdo. *Calculado con listas de desplazamientos completas en dos redes y parciales en la tercera; de 621 cuerdas probadas, 20 pasan las fuerzas; la otra cuenta la pasan 59 de las 306 en que se hizo; las dos, solo 2.*

| | M33 | M34 |
|---|---|---|
| nivel de hipercarga | 5/3, el de la unificación clásica | 31/15 |
| supercompañeras, como mucho | 10¹¹ GeV | 7·10¹⁰ GeV |
| intensidad 1/α donde se juntan (a 10⁹ GeV) | de 20 a 26 | de 10 a 18,5 |
| masas directas | un quark up | un quark up y un down |
| fuerza sin masa de más | ninguna | ninguna |
| neutrinos con masa pequeña permitida | sí | sí |
| vía directa u u d e del protón | no aparece hasta 14 campos (45 de 54 casos mirados) | con un solo campo |
| fuerzas ocultas que quedan enteras | cuatro de 2 colores | una de 5 colores y dos de 2 |

El límite de las fuerzas lo hemos repetido con un segundo programa y coincide. El 10¹¹ de M33 es el borde, no un valor cómodo.

**Lo que les falta, y no es poco.**

- **Ningún equilibrio.** Solo se han mirado las cargas y una parte de las condiciones (D = 0). F = 0 no se ha tocado.
- **La intensidad de las fuerzas sigue sin explicación.** Pedíamos dos fuerzas ocultas distintas, y las dos cuerdas fallan ahí. *Es una condición estimada, no una prueba.* En M33 solo quedan fuerzas de dos colores, demasiado débiles para fijar nada.
- **La masa del Higgs no está prohibida:** aparece con uno o dos campos.
- **El protón.** En M33 queda abierta la vía que pasa por las parejas de quarks de más. En M34, además, la directa.
- **Traen partículas de carga fraccionaria,** que tienen que pesar o quedar encerradas por una fuerza oculta. Dos parejas de ellas llevan color y cuentan en las fuerzas.

Una tercera, **M35**, sí conserva las dos fuerzas ocultas que pedíamos, de 3 y 5 colores, pero sus fuerzas visibles fallan: queda en reserva. Y dos cuerdas tienen por fin exacto el cuarto de vuelta que buscábamos; ninguna sirve, porque les sobra una fuerza o no tienen equilibrio posible.

*(Corregido en la octava entrada: con otras paridades pasan nueve cuerdas de estas redes, no dos, y M34 está en reserva; sus 7·10¹⁰ GeV suponían masas libres.)*

**El orden de trabajo.** M33 primera, M34 segunda. M30 y M2 siguen de candidatas, detrás.

**Correcciones.**

| decíamos | es |
|---|---|
| una familia pesada en M30, apunte a donde apunte el Higgs (R10021) | para una dirección genérica |
| M30 no tiene una simetría de orden 3 que ayude al protón (R10024) | no la hay entre las fuerzas; hay otra, del giro, que tampoco basta (R10203) |
| M32 permite neutrinos ligeros y junta las fuerzas (informe `sixth-shifts`) | no a lo primero; lo segundo, solo con supercompañeras de hasta 8·10⁶ GeV |
| el giro de un sexto da siempre una sola familia pesada (se entendía de la quinta entrada) | lo que da el giro es el reparto «dos iguales y una distinta»; que pese una sola depende de cada cuerda (R10283) |
| ninguna cuerda de este giro tiene el cuarto de vuelta exacto (R10189) | eso vale para la red de M30; en otra hay dos, y no sirven |
| la lista de hipercargas de `sixth-susy` solo se cortaba por tamaño | además pierde soluciones: 2 de 25 cuerdas comparadas tenían más (R10291) |
| en M30 hay que apagar nueve campos para salvar el bottom (informe `m30-couplings`) | basta con no encender juntas ocho parejas |

**Cómo se sigue.** En M33, dos preguntas cortas antes de resolver nada: si se puede cerrar la vía del protón sin dejar sin masa a las parejas de más, y si puede conservar entera su fuerza oculta de 4 colores. Si las dos fallan, M34. Ese estudio, `m33-base`, y otros dos, `forces-filter` y `z4r-build`, están en marcha; de ellos no contamos conclusiones.

*Registro: 46 resultados nuevos (R10200 a R10210, R10280 a R10292, R10320 a R10324, R10340 a R10346, R10360 a R10369) y notas en otros once. Detalle técnico: secciones 386 a 390 de `notes/e6-transposition-331.md`.*

## 29 de diciembre de 2026 (sexta entrada) · Frente B: ya sabemos qué pedirle a la próxima cuerda; ninguna de las guardadas que hemos leído lo cumple, y M30 sigue primera con una condición más

**La idea.** Hoy no hay un modelo nuevo. Hay algo que hacía falta antes de construir otro: la lista de lo que tiene que traer. Sale de tres preguntas. ¿Por qué las cuerdas del giro de un tercio no consiguen a la vez un Higgs ligero y todo lo demás? ¿Puede la propia cuerda fijar cuánto pesan las supercompañeras, en vez de elegirlo nosotros? ¿Y qué hace falta para que fije también la intensidad de las fuerzas? **Sigue sin haber ningún equilibrio que sea nuestro universo.**

Un autor por informe, sin revisión externa. W es la energía que decide masas y contactos; «fuerza oculta», una fuerza que nuestras partículas no notan.

| | impuesto | deducido | contraejemplo que lo tumbaría |
|---|---|---|---|
| las 43 cuerdas del giro 1/3 | supersimetría, una simetría exacta de orden 3, y que todo lo que sobra pese desde W | la masa del Higgs queda siempre permitida | una simetría que cambie el signo de W: M6 la tiene, y no tiene equilibrio con ella |
| peso de las supercompañeras | una fórmula estimada para la fuerza oculta | con la E₆ de M30 sale demasiado alto | que la estimación falle cien veces o más |
| intensidad de las fuerzas | dos fuerzas ocultas y todo lo demás quieto | la mayor necesita materia pesada | correcciones que no sabemos calcular |

**1. En las 43 cuerdas del giro 1/3 falla lo mismo: el Higgs (R10140 a R10146).**

- **La causa es una sola cuenta.** Si las parejas de más reciben su masa de W, la simetría que protege al protón permite también una masa enorme para el Higgs. Pasa en las 43. *Deducido de las cargas.* Solo escapan una simetría que cambie el signo de W, o una pareja cuya masa venga de otro sitio.
- **El protón, en cambio, se puede salvar.** En 20 de las 43 caben a la vez un protón protegido de forma exacta, el top, el bottom, el tau y todas las parejas de más con masa. *Calculado, solo por cargas: dice qué está permitido, no que exista el equilibrio.*
- **Con neutrinos ligeros quedan cinco:** 27, 47, 36ABA3, M4 y 847A0A. Al pedir tamaños concretos, 847A0A falla. En 36ABA3 falla una de sus tres opciones, y el resto quedó sin decidir porque paramos la búsqueda a las tres horas.
- **Decisión:** ninguna de ellas recibe el siguiente esfuerzo. M2 sigue de candidata, detrás de M30, aunque no tiene ninguna simetría de este tipo que proteja al protón.

**2. Una fuerza oculta puede fijar el peso de las supercompañeras, pero la de M30 es demasiado fuerte (R10260 a R10268).** *Todos los tamaños de este apartado son heurísticos: estimaciones de orden de magnitud.*

- **Cómo.** Una fuerza que se hace intensa al bajar la energía crea su propia escala, igual que la fuerza de color crea la masa del protón. El peso de las supercompañeras queda fijado, salvo un factor desconocido entre 0,01 y 100.
- **M30 y M31.** Su fuerza oculta E₆ no tiene materia, así que ningún campo encendido puede romperla. *Eso sí está calculado.* En M30 daría supercompañeras de 4·10¹⁶ GeV o más, unas cien mil veces por encima de lo que admite el Higgs en el caso habitual. En M31 las fuerzas no se juntan nunca. **La E₆ de M30 tiene que romperse.**
- **M2 y M6.** Ninguna fuerza oculta les sirve: el peso sigue siendo elegido.
- **La cuerda 56 es la que más se acerca.** Da entre 10¹² y 2·10¹³ GeV, de 3 a 40 veces más de lo que admite el Higgs, y sus fuerzas fallan entre 3,4 y 5,3 unidades. Se toleran 0,3.

**3. Para fijar también la intensidad hacen falta dos fuerzas ocultas distintas (R10300 a R10309).** *Heurístico. El mecanismo es conocido; los números para nuestro caso son nuestros.*

- **Una sola no vale.** Empuja la intensidad de todas las fuerzas hacia cero. Dos distintas se frenan entre sí, y solo si la mayor lleva bastante materia pesada.
- **Ninguna de las cinco cuerdas leídas lo cumple:** ni M30, ni M31, ni la 56, ni las otras dos de la clase de M30. Romper la E₆ de M30 en tres fuerzas iguales tampoco basta, porque tres iguales actúan como una.
- **Lo que no está resuelto.** El equilibrio que sale tiene energía negativa y la supersimetría intacta. Nuestro universo no es así. Hace falta algo que suba la energía hasta cero, y hoy **lo suponemos**, no lo calculamos.

**Lo que pedimos a la próxima cuerda.** Vale para la vía con supersimetría, que es una elección nuestra.

1. **Una simetría exacta que cambie el signo de W:** un cuarto de vuelta para la materia y nada para el Higgs. Protege a la vez al Higgs y al protón.
2. **Dos fuerzas ocultas pequeñas y distintas.** La menor, de tres a cinco colores; la mayor, con al menos tres parejas pesadas por cada color de diferencia. Con la simetría del punto 1 y las fuerzas visibles de nivel 1, lo más sencillo es 3 y 5 colores, o 5 y 7.
3. **Una sola familia pesada por estructura,** como en M30.

Y dos exámenes que vendrán después: que las tres fuerzas medidas se junten justo donde lo digan las ocultas, sin elegir masas, y que algo calculado suba la energía a cero.

**Correcciones.**

| decíamos | es |
|---|---|
| las supercompañeras no pueden pasar de 5·10¹¹ GeV | solo si por debajo no hay más partículas que las conocidas (R10268) |
| basta una fuerza oculta de cinco colores o menos (informe de esta misma tanda) | eso vale para la menor de dos |
| el cuarto de vuelta pide un número impar de colores ocultos (R10184) | con color de nivel 1 o 3; con nivel 2, como en M2 y M6, ninguna fuerza oculta pura de nivel 1 vale (R10305) |

**El orden de trabajo.** M30 primera, con la condición de romper su E₆. M2, detrás.

**Cómo se sigue.** Leer las fuerzas ocultas y su materia en las listas que salgan de los tres estudios en marcha, `sixth-shifts`, `sixth-lattices` y `z4r-build`, y pasarles esta lista. De ellos no contamos conclusiones todavía.

*Registro: 26 resultados nuevos (R10140 a R10146, R10260 a R10268, R10300 a R10309) y notas en otros cuatro. Detalle técnico: secciones 383 a 385 de `notes/e6-transposition-331.md`.*

## 29 de diciembre de 2026 (quinta entrada) · Frente B: una clase de cuerdas en la que solo pesa una familia, por su estructura (M30); M14 pasa a la reserva, porque proteger al protón le quita la masa al electrón y al muon

**La idea.** En la naturaleza una familia de quarks pesa muchísimo más que las otras dos. En las cuerdas que mirábamos, los tres planos ocultos giraban igual, y las tres familias tendían a salir iguales. Ahora hemos cambiado el giro: dos planos dan un sexto de vuelta y el tercero, un tercio. Ese plano distinto rompe el empate, y en una cuerda, **M30**, pesan de entrada un solo quark up, un solo quark down y un solo leptón. Es lo que nos faltaba y por eso pasa a ser la primera de la lista. **No es un modelo de nuestro universo:** le fallan las fuerzas y el protón, y no tiene ningún equilibrio resuelto.

Un autor por informe, sin revisión externa. «Vev» es un campo encendido; W, la energía que decide masas y contactos.

| | impuesto | deducido | contraejemplo que lo tumbaría |
|---|---|---|---|
| M30 | supersimetría, el giro (1/6, 1/6, 1/3), una paridad de materia elegida entre 34 | un solo up, un down y un leptón con masa directa, para una dirección genérica del Higgs (corregido el mismo día) | otra paridad: con una de ellas salen uno, dos y uno |
| M14 | la cuerda y una simetría de orden 3 que protege al protón | si pesan todas las parejas de más, dos leptones se quedan sin masa | una simetría que lo evite: 489 miradas en siete cuerdas, ninguna |
| masas y protón | supersimetría rota a una sola escala | en M14 las dos cosas llegan con la misma potencia | otra cuerda: hay una, 16379E, sin equilibrio conocido |
| la simetría buscada | tres familias, un par de Higgs, las demás parejas pesadas | un cuarto de vuelta para la materia, en siete niveles de hipercarga | que un giro con parte de orden 2 bastara para tenerla: no basta |

**1. M30: una familia pesada, y tres cosas que fallan (R10020 a R10024).** Es la cuerda (0, 23, 37, 3, 15); en su informe se llama S1.

- **De dónde sale.** De 2592 desplazamientos con tres familias completas, cuatro cuerdas dan masa directa a un solo quark up. M30 es la única que completa la familia, con un down y un leptón. *Corregido en la séptima entrada:* vale para una dirección genérica del Higgs, no para cualquiera. *Calculado con la regla completa y los signos exactos; repetido al integrar.*
- **Las otras dos familias** pesan solo con ayuda de otros campos: de 4 a 8 en los dos casos medidos. Que salgan ligeras depende además de que el Higgs no se mezcle con otros dobletes, y eso hay que pedírselo al equilibrio.
- **Las fuerzas no se juntan.** Con todas las masas atadas al mismo punto, el mejor ajuste falla entre 2 y 3 unidades en cada fuerza; se toleran 0,3. *Es un indicio serio, no una prueba: los números de los términos largos están supuestos.*
- **El protón no está a salvo.** Una de sus vías, la que junta dos quarks up, un down y un electrón, está abierta sin encender nada. No hay una simetría de orden 3 de las fuerzas que la cierre junto con la otra vía lenta.
- **La masa del Higgs no está prohibida,** y ningún punto cuenta como equilibrio: solo se han anulado los términos de hasta cinco campos.

M31, la (0, 18, 23, 8, 15), da un up y un leptón y queda en reserva. La misma idea sobre las redes E₈ × E₈ × E₆ no da tres familias: apartada. La clase sigue abierta, y su lista está incompleta en tres sitios.

**2. M14 puede proteger al protón del todo, y el precio es alto (R10120 a R10129).**

- **Lo bueno.** Con la simetría llamada «clase 61», las tres vías más peligrosas del protón están prohibidas con cualquier número de términos, y las 14 parejas de más pueden pesar. *Deducido de las cargas lo primero; calculado lo segundo.*
- **El precio.** El electrón y el muon se quedan sin masa, y solo pesa uno de los tres neutrinos. No es mala suerte de M14: es la cuenta entre masas y Higgs que ya teníamos, y entre 489 simetrías de siete cuerdas no hay excepción.
- **Sin equilibrio con toda la materia.** Hay dos parciales, con 22 y 25 campos. A los dos les queda una pareja de quarks demasiado ligera. Que no haya un conjunto mejor lo dice un programa con decimales, para campos pequeños: no es una demostración.
- **Protegerlo a medias tampoco sirve.** O el protón falla por 6 o 7 órdenes de magnitud, o fallan las fuerzas por 3,7 o más.

M14 pasa a **reserva**.

**3. ¿Y si las masas pequeñas vienen de romper la supersimetría? (R10220 a R10229)** Era la salida natural para el electrón y el muon.

- **Funciona, y trae su castigo.** *Deducido de las cargas:* esas dos masas aparecen, y con ellas, con el mismo factor de supresión, el contacto que faltaba para romper el protón.
- **Los tamaños.** *Estimación, incierta en cien o mil veces:* con contactos de tamaño normal, el protón pide supercompañeras por encima de unos 2·10¹⁴ GeV, y la masa del Higgs no deja pasar de unos 5·10¹¹.
- **Queda una ventana** entre 1,3·10¹⁰ y 5·10¹¹ GeV si se eligen a mano unos cinco números para acertar cuatro. **Es un ajuste, no una predicción.**
- **M1 falla por otro lado:** en ninguno de sus 80 conjuntos llegan todas las masas de quarks y leptones cargados. Sigue en reserva.
- **Una pregunta corta queda abierta.** En 16379E, con otra simetría, solo falta un quark down. Le sobran tres condiciones para tener equilibrio con todos los campos encendidos.

**4. Qué simetría habría que buscar (R10180 a R10192).** Es la pregunta al revés: no qué da una cuerda, sino qué pide nuestro mundo.

- **La respuesta más sencilla** es un cuarto de vuelta para toda la materia, nada para los Higgs, y W que cambia de signo. Ya se conocía en la bibliografía. Lo que añadimos es que sale igual en los siete niveles de hipercarga mirados.
- **Ninguna cuerda guardada de las probadas la tiene exacta:** 0 de 217 medias vueltas en 113 cuerdas del giro nuevo. La parte de orden 2 de un sexto de vuelta deja W quieta. M30 no puede tenerla, porque conserva una fuerza oculta E₆.
- **Existe una versión solo con el primo 3**, en novenos de vuelta. Pide un nivel de hipercarga 2 o 3, y tampoco la tiene ninguna de las 47 lecturas probadas.

**Correcciones.**

| decíamos | es |
|---|---|
| M14 es la primera candidata (cuarta entrada de hoy) | en reserva |
| dos simetrías de M14 permiten todas las masas (R8261) | solo si se dejan algunas parejas fuera de W a mano |
| los neutrinos cierran M1 | al romper la supersimetría pueden pesar; lo cierran un quark up y un leptón |
| basta una pareja de leptones por encima de 10¹² GeV para salvar al protón (informe de M14) | eso cubre una vía, no la más peligrosa |
| con nivel de hipercarga 3, la simetría no decide la masa del Higgs (R8573) | sí la decide, si es de orden 2, 4, 8…: el Higgs queda protegido |

**El orden de trabajo ahora.** M30 primero. Es un candidato, con todo lo de arriba por resolver. M2 sigue en la lista, detrás.

**Cómo se sigue.** En M30, añadir un segundo desplazamiento de orden 2 o 3 que cierre la vía del protón sin perder la familia pesada, y mirar si quita parejas de más. En marcha, sin conclusiones aquí: `sixth-shifts`, `z4r-build` y `charges-first`.

*Registro: 38 resultados nuevos (R10020 a R10024, R10120 a R10129, R10180 a R10192, R10220 a R10229) y notas en otros nueve. Detalle técnico: secciones 379 a 382 de `notes/e6-transposition-331.md`.*

## 29 de diciembre de 2026 (cuarta entrada) · Frente B: M1 deja la lista corta, porque su propia simetría prohíbe mezclar quarks y dar masa a dos neutrinos; se apartan la clase de tres bloques y las ocho cuerdas SU(5) sin supersimetría

**La idea.** Hasta ahora buscábamos primero un equilibrio y después mirábamos si se parecía a nuestro mundo. Con M1, la segunda de la lista, el orden correcto era el contrario. Los campos que hay que encender para tener equilibrio dejan viva una simetría, y esa simetría decide de antemano qué masas y qué mezclas pueden existir. En M1 prohíbe cosas que se han medido, y ningún ajuste lo arregla. Las otras dos vías que se cierran hoy enseñan lo mismo por otro camino. **Sigue sin haber ningún vacío que sea nuestro universo.**

Un autor por informe, sin revisión externa. «Vev» es un campo encendido, y «conjunto», la lista de campos encendidos.

| | impuesto | deducido | contraejemplo que lo tumbaría |
|---|---|---|---|
| M1 | la cuerda, supersimetría, los 80 conjuntos con un par de Higgs y todo lo que sobra con masa permitida | ninguno admite a la vez dos neutrinos ligeros con masa, mezcla de quarks y tres familias con masa | un conjunto con las cuatro tablas de masas completas: mirados los 80, no está; quedan otros sin recorrer |
| cuerda 56 | la clase de tres bloques E₆, simetrías que respetan SU(5) | si el protón se protege de la vía rápida, la lenta queda abierta | ninguno mientras el Higgs pueda tener masa: es una suma de cargas |
| ocho cuerdas SU(5) | sin supersimetría, una corrección cuántica | ninguna se rompe hasta el Modelo Estándar | una dirección plana y neutra con un 10 encendido: buscada, no aparece |

**1. M1 pasa a la reserva (R10160 a R10168).** Lo que decide no es el punto, es la simetría.

- **Neutrinos.** En su mejor conjunto, de 35 campos, solo uno de los tres neutrinos puede recibir masa, por muchos términos que se añadan a la energía W. Los datos piden al menos dos. *Deducido de las cargas.*
- **Mezcla de quarks.** Los tres quarks dobles llevan tres cargas distintas. La tabla de mezclas solo puede tener ceros y unos; se miden 0,22, 0,04 y 0,004. *Deducido de las cargas.*
- **No es solo ese conjunto.** De los 80 completos, 15 permiten dos neutrinos con masa pequeña y 21 alguna mezcla. Solo 2 cumplen las dos cosas, y en ellos el protón puede deshacerse por una vía rápida. En ninguno las tres familias tienen todas sus masas.
- **Fuerzas y protón juntos: 0 de 8 casos.** El mejor falla por 2,6 y se tolera 0,5. Las fuerzas solas sí se juntan en un caso, con un fallo de 0,17, pero por una cancelación de mil a uno en una masa. Es un ajuste, no una predicción. *Búsqueda acotada con coeficientes sorteados.*

*Alcance.* Son 80 conjuntos, sacados de 1925 de los 3123 de la lista. La clase no está cerrada, y los puntos más antiguos de M1 no han pasado estas pruebas. Al romperse la supersimetría podrían aparecer entradas pequeñas donde hoy hay ceros; para los neutrinos hay una estimación en contra, sin calcular.

**La lección:** dos pruebas que tardan un segundo van desde ahora **antes** de resolver ningún equilibrio. (a) ¿Hay dos quarks dobles con la misma carga? Si no, no hay mezcla. (b) ¿Pueden pesar dos neutrinos por la vía habitual, sin que sobre ninguno derecho? El siguiente en pasarlas es M14.

**2. La clase de tres bloques: la cuerda 56 llega más lejos que ninguna y tampoco basta (R10080 a R10089).**

- **Lo que tiene.** Seis puntos con las dos condiciones de equilibrio, F = 0 y D = 0, y con un solo par de Higgs, ningún triplete ligero y tres familias. La vía más rápida del protón está prohibida del todo. *Calculado con 60 cifras; W hasta términos de seis campos, coeficientes sorteados y un número afinado.*
- **Lo que falla.** El charm sale entre 0,30 y 0,82 veces el top, y hace falta 0,003. La segunda vía del protón queda abierta. Los neutrinos pesarían como el top.
- **Una relación útil fuera de aquí.** Si una simetría respeta SU(5) y deja pesar al top, al bottom y al Higgs, sus cargas cumplen 3a + f = w. Eso es justo lo que permite la segunda vía, QQQL. **No se pueden prohibir las dos vías con una simetría así.** La salida es que el doblete y el triplete del Higgs vengan de sitios distintos.
- **La 221 y la 219 (M29), apartadas.** En la 221 nada protege al protón. En la 219, protegerlo deja sin masa un octeto que sobra.

**3. Sin supersimetría: las ocho cuerdas SU(5) no llegan (R10100 a R10110).** Son cinco distintas y tres imágenes en el espejo.

- Tres de ellas tienen familias completas si la hipercarga se lee de otra manera, la «volteada». Para llegar al Modelo Estándar hay que encender dos campos llamados 10 y 10bar, y eso no ocurre en ninguna.
- Además, en las tres queda algún quark up sin masa. En dos lo impone una paridad exacta; en la tercera, la hipercarga elegida. *No cubre efectos no perturbativos.*
- La línea sin supersimetría queda **en reserva**. No se cierra la clase.

**Correcciones.**

| decíamos | es |
|---|---|
| M1 es la segunda candidata (tercera entrada de hoy) | en reserva |
| las fuerzas de M1 fallan por 3,1 a 3,5 (R8178) | ese es el fallo de un punto; el mínimo hallado es 0,17, con una cancelación |
| dos conjuntos de M1, de 30 y 31 campos, tenían equilibrio (R8031) | se calculó con un signo mal; con el bueno no reaparecen hasta términos de 12 campos, en una búsqueda corta |
| los octetos de más de la clase de tres bloques pesan pronto (R10048) | dos de tres; el tercero, con diez campos encendidos |
| las ocho SU(5) tienen de tres a nueve parejas 10 + 10bar (R10009) | contaba también las antipartículas; nunca forman pareja exacta |
| un programa de masas sin supersimetría redondeaba demasiado | corregido; las masas de M27 y las de (105, 121, 183) no cambian |

**El orden de trabajo ahora.** M14 primero. Es un candidato, sin decidir. Después, lo que diga la prueba de cargas de todas las cuerdas A₂³ guardadas. M2 sigue como candidato.

**Cómo se sigue.** En M14, pasar las dos pruebas de un segundo a su conjunto de 21 campos y a las simetrías 61 y 69, antes de buscar otro equilibrio. En marcha, sin conclusiones aquí: `m14-vacuum`, `charges-first` y `sixth-susy`.

*Registro: 30 resultados nuevos (R10080 a R10089, R10100 a R10110, R10160 a R10168) y notas en otros doce. Detalle técnico: secciones 376 a 378 de `notes/e6-transposition-331.md`.*

## 29 de diciembre de 2026 (tercera entrada) · Frente B: el top de nuestras mejores cuerdas aguanta la regla completa, y la línea se concentra en M14; M27 y M29 se apartan

**La idea.** Ayer un error nuestro tumbó las masas de M26: un filtro miraba las cargas y olvidaba una regla de conservación. La pregunta de hoy era si ese error había pasado también a las cuerdas en las que llevamos más tiempo, M1, M2 y M14. **No ha pasado.** Así que volvemos a ellas, con M14 la primera. De paso se cierran dos caminos: la cuerda sin supersimetría en la que caía el Higgs (M27) acaba mal, y la mejor de la clase de tres bloques (M29) no protege al protón. **Sigue sin haber ningún vacío que sea nuestro universo.**

Un autor por informe, sin revisión externa. «Vev» es un campo encendido, y «top directo», un quark top que pesa sin ayuda de ninguno.

| | impuesto | deducido | contraejemplo que lo tumbaría |
|---|---|---|---|
| top directo en A₂³ | supersimetría, tres familias, 43 cuerdas de nuestras listas | 42 de 43 lo conservan | una cuerda que lo pierda: solo el contenido 18, y ya se sabía |
| proteger al protón cuesta materia ligera | tres familias que son copias iguales | sí, en esa clase | fuera de ella, hallado: el contenido 27 |
| M29 | la clase de tres bloques, 12 conjuntos de campos | el Higgs del top abre la vía rápida del protón | otro conjunto con equilibrio que no lo haga: no buscado a fondo |
| M27 | sin supersimetría, una corrección cuántica | la caída no se para antes de una inestabilidad | un mínimo por el camino: buscado, no aparece |

**1. El top aguanta, y la línea se concentra en tres cuerdas (R10060 a R10066).** Tres campos solo pueden tocarse si se conserva todo su momento, a izquierda y a derecha, y no solo sus cargas.

- **La cuenta.** En 43 cuerdas, la regla floja permitía 10 730 términos de tres campos. Con la completa quedan 9468. Calculados 9412, ninguno vale cero. **42 de 43 cuerdas conservan un top directo.** *Calculado con dos programas del mismo autor.*
- **Los equilibrios de M1, M2 y M14 también aguantan.** De hecho necesitan la regla completa: con la floja, muchas de sus ecuaciones tendrían un solo término y no se podrían cumplir.
- **M14, más firme y con un problema más claro.** Su equilibrio dependía de que dos números no fueran cero; ya están calculados, y no lo son. Pero tampoco es cero el término que deshace el protón. Ese fallo es real.
- **Una salida cerrada en M14.** Una simetría exacta de orden 3 protegería al protón, pero deja siempre dos fuerzas de más que nadie ha visto. Quedan dos simetrías de otro tipo, la 61 y la 69, sin mirar.

El orden de trabajo, que es un juicio nuestro *(corregido en la cuarta entrada: M1 pasa a la reserva)*:

| | qué tiene | qué le falta |
|---|---|---|
| **M14** | equilibrio que vale con términos de cualquier longitud; top directo; fuerzas que se juntan (fallo 0,27, moviendo 14 números libres) | el protón, por 22 órdenes; las dos familias ligeras, sin masa hasta siete vevs; sobra un par de Higgs y tres parejas no pesan |
| **M1** | equilibrio que no depende de números sorteados hasta diez campos; todo lo que sobra pesa; un solo Higgs | las fuerzas (fallan por 3,1 a 3,5), los neutrinos, el protón; su top necesita tres vevs |
| **M2** (candidato) | top directo; un solo Higgs; pueden pesar las tres partículas de la familia pesada | su equilibrio se rompe con términos de nueve campos, salvo una coincidencia; las fuerzas fallan por 1,1 o más |

El contenido 27, el único que llamábamos vivo, pasa a la reserva. No es por el top, que lo tiene: es porque no se le conoce ningún equilibrio.

**2. ¿Cuesta algo proteger al protón? Depende de las copias (R9950 a R9958, R10064, R10065).**

- **Si las tres familias son copias con las mismas cargas, sí.** Es el caso de la clase de M25. Allí la carga del término que rompe el protón es, con el signo cambiado, la suma de cargas de unos dobletes de carga ±1/2. Una simetría que prohíba el término deja sin masa a algunos de esos dobletes. *Demostrado a mano y comprobado en 20 casos.*
- **M25 sigue descartada, y ahora sabemos mejor por qué.** Tiene la simetría que protege al protón. Pero tres de sus dobletes no tienen pareja y ningún campo neutro les da masa. Con ellos ligeros, las fuerzas fallan por 6,9 o más. Vale para vacíos con solo campos neutros encendidos.
- **La más cercana de esa clase es c 5.** Le falta de dónde sacar una masa de unos 10¹² GeV. Queda abierta.
- **Si cada copia lleva cargas distintas, no.** El contenido 27 protege al protón y deja pesar a todas las parejas. Es el contraejemplo, por cargas: no es un vacío.
- **Lo que sí cuesta en A₂³ es prohibir del todo la masa del Higgs.** En los 25 casos vistos quedan una fuerza de más y una pareja tipo electrón sin masa.

**3. M29: casi todo, menos el protón (R10040 a R10049).** M29 es la cuerda 219 de la clase de tres bloques E₆ que se turnan.

- **Tiene** un solo par de Higgs, ningún triplete ligero, tres familias y un top de 0,2 a 0,8, con las dos condiciones de equilibrio cumplidas hasta cinco vevs. Pide dos ajustes finos, y sale en 6 de 40 sorteos de sus coeficientes. *Calculado.*
- **Falla en el protón.** El Higgs del top lleva las mismas cargas que un leptón. El término que da masa al bottom trae entonces los dos que deshacen el protón. Su producto sale entre 5·10⁻⁹ y 10⁻⁵, y haría falta menos de 10⁻²⁵.
- Es así en los 12 conjuntos resueltos. El resto de la cuerda no está mirado, y de la clase quedan once espectros más.

**4. M27: el Higgs cae y no se para (R10000 a R10009).** Ayer quedaba por saber dónde acababa la caída.

- Conocemos la energía exacta a un lazo por todo el camino. **No hay ningún mínimo:** baja hasta que aparece otra inestabilidad, un taquión, con la masa del W a la mitad de la escala de la cuerda.
- Hay ocho direcciones empatadas al empezar. **La que más baja rompe la carga eléctrica.** Ayer dijimos que siempre se podía girar a la neutra; vale para una pareja, no para esa combinación.
- Los 21 campos con color siguen queriendo caer. M27 queda apartada. No se sabe qué hay después del taquión. *Un solo programa; la energía se ha contrastado con la masa que ya teníamos: −105,28 y −105,30.*

**Correcciones.**

| decíamos | es |
|---|---|
| el Higgs de M27 se puede girar siempre a la dirección neutra (R9847) | solo una pareja; la combinación que más baja rompe la carga |
| a M25 solo le daría masa la fuerza que confina (R9899) | tampoco: esa masa rompería la fuerza débil, así que no puede ser grande |
| M25 pasaba la cuenta de las fuerzas (R9551, R9552, R9896) y tenía una cota para sus quarks de más (R9895) | contaba con masas que esas partículas no pueden tener |
| el equilibrio de M14 y su fallo del protón suponían números sin calcular (R8191, R8262) | calculados, y distintos de cero |
| en el mapa, 16 fichas «vivas» | ninguna: la palabra queda para un modelo con nuestras partículas y un equilibrio en pie |

**Límites.** La regla está completa para términos de tres campos. En los más largos, pasar la regla no asegura que el número no sea cero. Hay 56 términos de M3 sin calcular, ninguno es su top.

**Cómo se sigue.** En M14, las simetrías 61 y 69: contar primero cuántas fuerzas de más quedan y qué parejas no pueden pesar nunca, y solo si salen cero, buscar el equilibrio. En marcha, sin conclusiones aquí: `sixth-susy`, `su5su2-b` y `nosusy-flipped`.

*Registro: 36 resultados nuevos (R9950 a R9958, R10000 a R10009, R10040 a R10049, R10060 a R10066) y notas en otros diez. Detalle técnico: secciones 372 a 375 de `notes/e6-transposition-331.md`.*

## 29 de diciembre de 2026 (segunda entrada) · Frente B: una cuerda sin supersimetría en la que lo primero que cae es el Higgs; las masas anunciadas para M26 eran un error

**La idea.** Tres intentos de construir nuestro universo de cuatro dimensiones, con tres finales distintos. El primero es el mejor que tenemos sin supersimetría: una cuerda, M27, con tres familias, Higgs y masas permitidas, que al contar la primera corrección cuántica se mueve justo en la dirección del Higgs. El segundo parecía dar un top único sin ajustar nada, y era un error nuestro. El tercero reproduce todos los datos de los quarks en una cuerda, pero porque los pedimos, y ahí mismo fallan las fuerzas y el protón. **Sigue sin haber ningún vacío que sea nuestro universo.**

Un autor por informe, sin revisión externa. «A un lazo» es la primera corrección cuántica; M_s es la escala de la cuerda y g su intensidad.

| | impuesto | deducido | contraejemplo que lo tumbaría |
|---|---|---|---|
| M27 | cuatro dimensiones, el giro (1/6, 1/6, 1/3), sin supersimetría; elegida en una lista por sus familias y su Higgs | a un lazo, lo que más cae es el Higgs; los campos neutros suben | que el color se rompa al seguir la caída: sin calcular |
| ciclo de tres bloques | cuatro dimensiones, tres bloques E₆ que se turnan y tres planos | cargas enteras, 5/3 y familias de tres en tres | para las masas de M26: encontrado por Astra |
| datos de los quarks | una cuerda con supersimetría y diez números pedidos | caben en un vacío; las fuerzas y el protón, no ahí | otro punto de la misma cuerda con las seis parejas d ligeras: hay un argumento en contra |

**1. M27: sin supersimetría, y el Higgs es lo que más cae (R9840 a R9849).** M27 es la cuerda (14, 76, 94) con torsión 1.

- **Qué tiene.** Tres familias completas, dobletes de Higgs sin masa de partida, la hipercarga con el peso habitual (5/3), ningún taquión y permiso para que pesen los quarks y los leptones cargados. Es la primera que encontramos sin supersimetría que reúne todo eso y cuya caída más fuerte es el propio Higgs. *Calculado.*
- **Qué pasa a un lazo.** Los campos neutros suben (pendiente +73,7 o más): se quedan apagados. **La caída más fuerte es una pareja de Higgs (−105,3).** Eso rompe la fuerza débil, como en nuestro mundo. *Calculado con un solo programa.*
- **Qué da masa.** A primer orden, ese Higgs hace pesar a uno solo de los tres quarks de tipo up. Recuerda al top; es una lectura, no una prueba. No hay valores de masas.
- **Qué no se sabe.** Si el color sobrevive. Con el Higgs encendido, 21 componentes con color siguen empujando hacia abajo, con masas calculadas en el punto de partida. Tampoco se sabe dónde acaba la caída.
- **Qué está mal.** La masa del Higgs sale de tamaño cuerda, 0,33·g·M_s. La energía del vacío también es enorme, 0,028 M_s⁴. Y sobran quarks de carga 1/6 y leptones cargados.
- **Por qué no la vimos antes.** Nuestras listas de este giro estaban incompletas: una prueba al azar encontró dentro 91 de 200. La nueva acierta 200 de 200. En las viejas, las 127 cuerdas con tres familias y campos creados por la ruptura caen antes de contar correcciones cuánticas.

**2. Tres bloques que se turnan: una clase buena y un anuncio falso (R9910 a R9920, R9970 a R9978).** Es una sola historia en tres pasos.

- **La clase.** Tres bloques E₆ iguales giran en ciclo a la izquierda y tres planos a la derecha. Salen 891 cuerdas, todas consistentes. El ciclo iguala el nivel de las tres fuerzas y hace que las familias vengan de tres en tres. El 5/3 viene de SO(10) o SU(5), y que sean justo tres, de nuestra elección. Son 240 cuerdas con tres familias. La idea se conoce desde 1996.
- **El error.** De una de ellas, M26, dijimos que solo el top, el bottom y el tau pesaban a primer orden. **Es falso.** Nuestro filtro miraba las cargas y los giros, y olvidaba dos reglas de conservación. Astra vio que esos términos valen exactamente cero, y otro cálculo nuestro lo confirma: quedan 32 de 37. R9915 y R9916 entran en el registro como refutados. M26 ya no es la base.
- **Lo que queda.** Con el filtro bueno, M28 (la cuerda 122) tiene un punto con un solo par de Higgs, ningún triplete ligero y tres familias. Pide un ajuste fino. Fallan dos cosas: el charm sale entre 0,05 y 0,7 veces el top (hace falta 0,003), y los campos que sobran pesan tan poco que las fuerzas se hacen infinitas antes de la escala de la cuerda. *Calculado con coeficientes sorteados de tamaño uno.*

**3. Todos los datos de los quarks en una cuerda, pero no con las fuerzas (R9930 a R9938).**

- **Quarks.** En la cuerda c 5 (k_Y = 14/3) hay un vacío con las seis masas, los tres ángulos y la fase. **Son diez números pedidos y diez obtenidos, más dos elegidos: ninguno es una predicción.**
- **Fuerzas y protón.** En ese mismo punto las fuerzas fallan por 7,6 (se tolera 0,3). Las parejas d ligeras que harían falta se acoplan con 0,6·g a u y e, y ninguna simetría prohíbe la otra mitad del proceso que deshace el protón.
- **M25, descartada.** Contábamos con masas libres para sus partículas de carga 1/2. No lo son: van atadas a la fuerza oculta que las encierra, y las fuerzas fallan por 10,6. Lo mismo en a 58 y b 55 con k_Y = 11/3, mientras esa fuerza esté entera.
- **El ajuste de Astra en a 17** se ha rehecho desde sus valores: coincide, y aguanta en otras cinco elecciones de signos.
- **Qué pedir a la siguiente clase:** parejas de quarks dobles «espejo», k_Y de 11/3 o menos, pocos leptones de más y parejas d que no se acoplen a u y e. En esta lista ninguna cuerda tiene esos quarks espejo.

**Correcciones.**

| decíamos | es |
|---|---|
| en M26 solo t, b y tau pesan a primer orden | esos términos son cero (R9915 y R9916, refutados) |
| M25 puede juntar las fuerzas (R9551, R9552, R9895) | no; las 51 hipercargas «que pueden» son un máximo |
| las listas del giro (1/6, 1/6, 1/3) (R9665) | rehecha: 296 332 ternas y dos versiones de cada una (R9845). La del giro (1/4, 1/4, 1/2) sigue parcial (R9669) |
| (105, 121, 183), sin mirar a un lazo (R9666) | cae (−80,2), y ningún quark puede pesar |

**La lección.** Un filtro de acoplos tiene que usar todo el momento de la red, a izquierda y a derecha, no solo las cargas. De lo anterior usan un filtro más débil, y no lo hemos rehecho: 27 de las 40 lecturas de R8010, los recuentos de R8012 y los términos con seis o más campos de `flavor-forces` y de los recuentos «por cargas» de la clase de M25. T1, T2 y T3 sí pasaron la regla completa.

**Cómo se sigue.** En marcha, sin conclusiones aquí: `m27-higgs` sigue la caída de M27 y mira si el color aguanta; `sixth-susy` busca con el mismo giro una cuerda con supersimetría y quarks espejo; `relations-17`. Después, las dos cuerdas SU(5) × SU(2) con un solo campo adjunto (219 y 221), con tres filtros baratos antes de abrirlas.

*Registro: 39 resultados nuevos, dos de ellos refutados al entrar, tres de Astra que llegan desde `dev` y notas en otros once. Detalle técnico: secciones 369 a 371 de `notes/e6-transposition-331.md`. Aparte, en `math/main` hay una nota sobre el problema del círculo de Gauss (PR #1037).*

## 29 de diciembre de 2026 (primera entrada) · Frente B: en cinco cuerdas el equilibrio, él solo, impide que las fuerzas se junten; en las demás, el protón necesita otra protección

**La idea.** Desde ayer todo el trabajo va a construir nuestro universo de cuatro dimensiones, por orden del dueño. En la clase de cuerdas que más se le acerca preguntamos qué obliga ya la condición de equilibrio, antes de elegir ningún número. Resulta que decide bastante. En una cuerda protege al protón para siempre, y por la misma razón pierde la unión de las fuerzas. En otras cuatro la pierde sin ganar nada. En las que quedan, las fuerzas se juntan solo con un quark de más bastante ligero, así que el protón tendrá que protegerse de otra manera. **Sigue sin haber ningún vacío que sea nuestro universo.**

Un autor por informe, sin revisión externa. Todas las cuerdas de los puntos 1 y 2 tienen supersimetría y son 276; se construyen con un tercio de vuelta solo por la derecha.

| | impuesto | deducido | contraejemplo que lo tumbaría |
|---|---|---|---|
| protón y fuerzas | cuatro dimensiones, el giro, tres familias, supersimetría | en cinco cuerdas, ningún equilibrio junta las fuerzas | otras masas que lo arreglen: buscadas con un programa exacto, no las hay |
| masas de los quarks | lo mismo, con un Higgs ligero | ninguna simetría exacta de las tres copias puede fijarlas | una que deje la mezcla sin ceros: demostrado que no existe |
| sin supersimetría | el mismo giro, primera corrección cuántica | 109 cuerdas pierden el color y 73 el electromagnetismo, de 193 | un error de signo: buscado con un segundo programa, no aparece |

**1. Protón contra fuerzas (R9890 a R9899).** El equilibrio pide encender unos campos y prohíbe encender otros.

- **La cuerda c 5 protege al protón.** Los campos que romperían el número de quarks no se pueden encender. El protón no puede deshacerse en partículas conocidas, en ningún equilibrio supersimétrico. *Calculado.*
- **El precio.** La misma regla deja sin masa a unos leptones de más, y con ellos las fuerzas fallan por 56 (se tolera 0,3). Tendrían que pesar más de 5,6·10¹⁶ GeV. Aquí sí es una cosa o la otra.
- **Cuatro cuerdas más quedan fuera:** b 17, c 49, a 58 y b 55, en la versión con k_Y = 8/3 (k_Y mide el peso de la hipercarga). El equilibrio obliga a dos parejas de quarks d de más a pesar como la cuerda, y las fuerzas las necesitan ligeras. Fallan por 6. **Aquí el protón no gana nada:** lo desintegra la pareja más ligera, y esas son las dos más pesadas.
- **En las que sobreviven, una pareja d ligera es obligatoria.** Como mucho pesa 9·10¹² GeV; en M25, 7·10¹¹. En el modelo SU(5) más sencillo haría falta 7,6·10¹⁶. Así que el peso no protege: hará falta una simetría o que esos acoplos sean pequeños. *No es una exclusión: los acoplos no están calculados.*
- **M25** tiene además 18 parejas de más que ningún campo neutro puede hacer pesar.

**2. Las masas de los quarks no salen de una simetría (R9760 a R9766 y R9860 a R9869).**

- **La simetría de las tres copias no sirve.** Son 648 giros exactos. Si giran los quarks, la mezcla entre familias tiene al menos cuatro ceros, y la medida no tiene ninguno. Si no los giran, no dicen nada. *Demostrado; lo principal ya era conocido.*
- **Sobran números.** En los equilibrios hallados quedan libres de 19 a 76 números, y las cantidades que hay que reproducir son 16. Las masas, las fuerzas y el protón se mueven por separado. *Calculado en los puntos hallados, no en todos.*
- **Cinco cuerdas sin equilibrio.** A₅⁴D₄ a 9, b 10, b 13, c 34 y c 39 no lo tienen si se conserva el Modelo Estándar.

**3. El ajuste de Astra en la cuerda a 17 (R2437 a R2439, suyos).** En un solo punto reproduce los cinco quarks más pesados, los tres ángulos de mezcla y la fase que distingue materia de antimateria. **Es un ajuste, no una predicción:** nueve valores pedidos y ninguno predicho. El quark up sale sin masa a ese orden, los leptones no están separados del Higgs, y en esa cuerda las fuerzas no se juntan. Nuestro paso siguiente es llevar su método a las cuerdas donde sí pueden (`flavor-forces`, en marcha).

**4. Sin supersimetría: las cuentas aguantan una segunda derivación (R9880 a R9886).** Otro programa, escrito antes de leer el primero, da las mismas 17 290 masas a un lazo, sin un signo distinto. Es de la misma línea, no una revisión de fuera. Cambia cinco veredictos de 193. Dos importan: en (13,23,130,9,10) y (46,124,126,5,25) el Higgs puede romper solo la fuerza débil. Siguen apartadas, porque dejan quarks sin masa.

**5. Ocho dimensiones: aparcado por orden del dueño (R9800 a R9811).** La prueba que debía confirmar que las listas de `origin-25` son completas **falló**, así que solo dicen lo que pasa en lo recorrido: siempre hay taquión, salvo en una cuerda nueva, que cae a un lazo. No se continúa.

**Correcciones.**

| decíamos | es |
|---|---|
| 42 hipercargas en 13 cuerdas pueden juntar las fuerzas (R9551) | 51 en 16: la lista saltaba de 10 a 8 en 1/α. **Rehecho al integrar.** M20, b 17 y c 49 entran, pero solo con compañeras supersimétricas por debajo de 1 TeV |
| 110 cuerdas pierden el color, 74 el electromagnetismo, y en ninguna quedan los dos (R9587) | 109, 73 y dos en las que pueden quedar |
| las dos mitades de los fermiones no se mezclan nunca (R9820) | exacto en teoría de perturbaciones; fuera de ella, un efecto minúsculo en 1800 de 5509 cuerdas (R9886) |
| listas completas de los giros con sextos y cuartos (R9665, R9669) | son parciales: un filtro era demasiado estricto. El contraejemplo de ayer no depende de ellas |

**Cómo se sigue.** En M25 y las otras cuerdas que quedan: ajustar los quarks y, en ese mismo punto, medir las fuerzas y calcular los dos acoplos con los que la pareja d ligera desharía el protón. Además, buscar en otras clases la protección de c 5 sin sus leptones de más. En marcha, sin conclusiones aquí: `flavor-forces`, `four-planes` y `nosusy-sixth`.

*Registro: 46 resultados nuevos, tres de Astra que llegan desde `dev` y notas en otros veintiuno. Detalle técnico: secciones 365 a 368 de `notes/e6-transposition-331.md`.*

## 28 de diciembre de 2026 (decimoquinta entrada) · Frente B: masas para los quarks y un vacío estable caben juntos, pero en una sola cuerda de la lista, y esa rompe el color

**La idea.** Cuatro preguntas. ¿Hay algo que impida un mundo estable de seis dimensiones? No lo hemos encontrado, y tampoco un ejemplo. Si el top y el charm son mezclas, ¿los ata el equilibrio de la cuerda? No. Y sin supersimetría, ¿puede una cuerda ser estable y dar masa a todos los quarks? Sí, aunque la única que lo consigue en nuestra lista no conserva ni el color ni el electromagnetismo. ¿Obligan la estabilidad y las masas a usar el tercio de vuelta, y con él a tres copias? Tampoco: hay un contraejemplo. **Sigue sin haber ningún vacío que sea nuestro universo.**

Un autor por informe, sin revisión externa. «A un lazo» es la primera corrección cuántica. El dilatón, el campo que fija la intensidad de todo, queda aparte y se mueve.

| | impuesto | deducido | contraejemplo que lo tumbaría |
|---|---|---|---|
| dimensión | seis dimensiones, giros solo por la derecha | ninguno de los ocho casos queda prohibido por taquiones | una cuerda de seis dimensiones con todo sujeto: buscada en parte, no aparece |
| top, charm y mezcla | cuatro dimensiones, un tercio de vuelta, una cuerda concreta (A₅⁴D₄ a 17) | no hay ninguna igualdad entre los tres | que se movieran juntos: se mueven por separado |
| masas y estabilidad | cuatro dimensiones, un tercio de vuelta, tres familias | ninguna cuerda de las dos listas pasa todo | una con masas, estable y con color y luz: lista completa, no sale |
| el giro | cuatro dimensiones, giros solo por la derecha, sin taquión | no se deduce el tercio de vuelta ni las tres copias | encontrado: una cuerda con el giro (1/6, 1/6, 1/3) |

**1. Seis dimensiones: ni prohibidas ni conseguidas (R9720 a R9729).**

- **No hay una razón en contra.** El empuje que hacía caer 23 cuerdas de seis dimensiones es cosa de su giro, no de la dimensión. Con un tercio de vuelta en los dos planos es exactamente cero. *Demostrado.*
- **Tampoco hay un ejemplo.** Hemos construido nueve con ese otro giro. No tienen taquiones ni campos neutros sueltos, y caen las nueve. *Calculado; búsqueda corta, no una exclusión.*
- **Qué elige entonces las cuatro dimensiones.** Frente a seis, un hecho medido: la materia se distingue de la antimateria, y en seis dimensiones no puede. **No es la estabilidad.** La elección sigue siendo candidata y con condiciones. La más débil es suponer que basta la primera corrección cuántica, con el dilatón en marcha.

**2. Mezclar no da una predicción (R9740 a R9750).**

- **Los tres números quedan libres.** En la cuerda a 17 no queda ningún coeficiente por elegir. Aun así, con el top y la mezcla entre familias quietos, el charm baja de 0,05 a 0,003 veces el top sin salir del equilibrio. *Calculado, en una sola cuerda.*
- **Un punto tiene los tres valores medidos, pero los pedimos.** De seis cantidades guardadas para comprobar fallan cinco. Elegidos, tres; reproducidos, ninguno.
- **El freno del Higgs no elige cuerdas.** Que no pueda ser negativo es cierto. Pero los 27 contenidos que juntan las fuerzas lo pueden cumplir, y 25 lo cumplen siempre: la misma materia que junta las fuerzas sube el freno.
- **Una frase nuestra, corregida.** Leíamos el fallo de 3,8 desviaciones como «hacen falta partículas nuevas». Vale solo si el Higgs no siente ningún otro portador de fuerza por debajo de la escala de la cuerda. Uno solo, a cualquier energía, lo evita. *Estimación.*

**3. Quarks con masa y vacío estable (R9780 a R9794 y R9820 a R9833).** Es una sola historia, en dos pasos.

- **Primer paso: las nueve cuerdas estables que conservan el Modelo Estándar entero.** Las nueve son mínimos de verdad. Pero en todas quedan quarks sin masa, entre 6 y 30, con cualquier Higgs elemental. Además les sobran fuerzas parecidas a la luz, y las tres fuerzas fallan por 13,8 o más. A ninguna le falta solo el Higgs.
- **Por qué.** Los fermiones van en dos mitades, y una masa solo une a dos de la misma. La separación es exacta: es un giro del propio grupo de fuerzas, y ningún campo sin masa lo rompe. *Demostrado para toda la clase.*
- **Segundo paso: ¿se excluyen las dos cosas?** No.

| condición, sumando una cada vez | cuerdas |
|---|---:|
| tres familias y sin taquión | 5509 |
| ningún quark ni leptón cargado se queda sin pareja | 495 |
| además, estable | **1** |
| además, con color y electromagnetismo | **0** |

- **La que queda es (9, 13, 105, 1, 22).** Se le encienden 26 campos y rompen el color y el electromagnetismo. Por azar habrían quedado unas 17: el contenido que permite masas trae también más direcciones por las que caer.
- **Lo que esto no dice.** Son dos listas de las 31 que tiene la clase. No es una prueba para todas.
- **Una relación entre masas y protón, sin buscarla.** Donde van tres familias de quarks van también leptones, salvo que sobren dobletes o tripletes. Así que esa separación no puede proteger al protón por sí sola. *Demostrado; hallado después de mirar los datos.*
- **La salida.** Romper la supersimetría de la única otra manera sencilla: media vuelta de dos planos. Permite unir las dos mitades, pero quita la garantía de que la energía de partida no baje de cero. Nadie la ha construido aquí.

**4. El tercio de vuelta no es obligatorio (R9660 a R9672).** Hace dos entradas era una pista, con condiciones. Ya está decidida, y es que no.

- **El contraejemplo.** Una cuerda con el giro (1/6, 1/6, 1/3), sin taquión, con tres familias completas y una energía de partida que nunca baja de cero. *Calculado, antes de contar correcciones cuánticas.*
- **Lo que no es.** No es candidata: no tiene ningún campo como el Higgs, así que esas familias no pueden pesar, y tiene cargas fraccionarias. Tampoco sabemos si cae a un lazo.
- **Lo que sí queda.** Si pedimos que el lado derecho quite él solo todos los taquiones, caben como mucho 8/(D − 2) giros en D dimensiones: cuatro en la nuestra. *Demostrado.* Pero esa condición la ponemos nosotros, y no elige cuatro dimensiones.
- **Tres copias no son tres familias.** Con el tercio de vuelta el número de familias es un múltiplo de tres cualquiera, de 0 a 33.
- **El giro (1/4, 1/4, 1/2) se aparta.** En dos listas completas, ninguna cuerda sana tiene familias de quarks. Otras redes están sin mirar.

**Correcciones.**

| decíamos | es |
|---|---|
| lo encendido vale entre 0,03 y 2,2 veces la escala de la cuerda (R9588) | entre 0,04 y 3,1: faltaba un factor √2. Fuera del alcance del cálculo quedan 101 cuerdas de 191, no 60. **Rehecho al integrar** |
| ninguna de las 193 cuerdas estables permite masa a todos los quarks y leptones cargados (informe de las nueve) | una sí, la (9, 13, 105, 1, 22) |
| 11 137 cuerdas con tres dobletes de quarks (R9345) | 58 tienen taquión: son 11 079 |
| el enunciado de los tres giros (R9522, R9601) | decía «toda potencia que mueve los tres planos»; es «toda potencia salvo la identidad» |
| masas de fermiones de una de las nueve | faltaba un signo: diez masas² cambian hasta un 12 %; los recuentos, no |

**Cómo se sigue.** Construir una cuerda con esa otra ruptura y calcular lo primero sus acoplos de tres campos. Si nunca se anulan, cae y la vía se cierra. También, ver si la cuerda del contraejemplo aguanta a un lazo. En marcha, sin conclusiones aquí: `origin-25` y `relations-14`.

*Registro: 63 resultados nuevos y notas en otros veintisiete. Detalle técnico: secciones 361 a 364 de `notes/e6-transposition-331.md`.*

## 28 de diciembre de 2026 (decimocuarta entrada) · Frente B: la cuerda de cuatro familias aguanta y la de tres cae; el top y el Higgs no dan un acierto, pero sí dos límites

**La idea.** Tres preguntas, y en las tres la respuesta sencilla es «no». ¿Aguanta la cuerda con tres familias que habíamos dejado a medias? No, cae. ¿Señalan el top, el Higgs y las fuerzas una misma energía, la de la cuerda? No. ¿Hay una razón para que el Higgs sea ligero en estas cuerdas? Tampoco, a primer orden. A cambio quedan una cuerda comprobada por dos métodos y un límite que no depende de ningún número elegido. **Sigue sin haber ningún vacío que sea nuestro universo.**

Un autor por informe, sin revisión externa. «A un lazo» es la primera corrección cuántica, con el dilatón, el campo que fija la intensidad de todo, aparte.

| | impuesto | deducido | contraejemplo que lo tumbaría |
|---|---|---|---|
| estabilidad | cuatro dimensiones, media vuelta de los tres planos por la derecha | nada general: 54 espectros guardados con otros puntos caen todos | uno estable en esos puntos: mirados solo esos 54 |
| top y Higgs | cuatro dimensiones, un tercio de vuelta, tres familias, un Higgs ligero | cada acoplo directo vale lo mismo que la fuerza; el freno del Higgs nunca es negativo | un acoplo de otro tamaño: excluido por cálculo |
| Higgs ligero | un tercio de vuelta, supersimetría rota solo con cargas | sin campos encendidos, ninguna masa es cero | una relación exacta entre unas pocas constantes: buscada, no aparece |

**1. Cuatro familias aguanta, tres cae (R9560 a R9569).**

- **La de cuatro.** Un segundo método, que no comparte el cálculo de las masas con el primero, da los mismos dos valores: +25,9 y +101,9. No hay direcciones sueltas ni empujes de partida. *Numérico, dos métodos de la misma línea.* Es un ejemplo de «todo sujeto», no un candidato: en esa clase nada puede pesar.
- **La de tres.** Cae. Sus peores campos tienen masa² −65, con un error de centésimas. El signo se había escrito como prueba antes de calcular.
- **En general.** Caen los 54 espectros que teníamos en los dos puntos donde caben tres familias. Es una muestra, no una prueba de que no se pueda.
- **Un recuento útil.** El número B, que se obtiene contando partículas sin masa, acierta en los casos claros: por debajo de −16 caen 205 de 205. En medio hay que calcular. *Numérico, sin demostrar.*
- **Seis dimensiones.** Fallan las 34 candidatas, de una sola clase de giro. No excluye las seis dimensiones.

**2. El top, el Higgs y las fuerzas (R9680 a R9690).**

- **Lo exacto.** Con un tercio de vuelta y nada encendido, todo acoplo de tres campos vale g, la intensidad común de las fuerzas. *Demostrado para estados puros; una parte ya estaba publicada.*
- **No cuadra.** Con solo las partículas conocidas, el top pide 10⁸ GeV, el Higgs 10⁴ o 10¹⁰ y las fuerzas 10¹⁶. Con materia de más, tampoco: 22 combinaciones, ningún acierto. Las comparaciones se escribieron antes de hacerlas.
- **Un «no» útil.** Sin supersimetría, el top llega como mucho al 78 % de g en la escala de la cuerda. Vale si la materia nueva no trae otros acoplos con el Higgs ni portadores nuevos de color o de la fuerza débil. Así que ahí el top no puede ser un acoplo directo puro.
- **Un límite sin nada que elegir.** El freno del Higgs, λ, no puede ser negativo en la escala de la cuerda. Si entre el Higgs y la cuerda no hay nada nuevo, sale −0,012 ± 0,003: falla por 3,8 desviaciones (*salvo que el Higgs sienta otra fuerza por debajo de esa escala; ver la decimoquinta entrada*). **Con otra medida de la masa del top falla solo por 1,8. Esta alternativa la añadimos después de ver el resultado.**
- **Lo que limita todo esto.** Pusimos todos los portadores de fuerza de más en la escala de la cuerda, y las correcciones de la propia cuerda no están calculadas. Con campos mezclados las dos constantes dejan de ser fijas.

**3. Un Higgs ligero sería aquí una elección (R9700 a R9710).**

- **Por qué no hay cero.** La masa es una suma de cuentas enteras por constantes fijas. Una de esas cuentas vale siempre uno. Para dar cero, las constantes tendrían que cancelarse en proporciones exactas. Con 45 cifras no aparece ninguna. *Numérico; no es una demostración.*
- **La lista lo confirma.** 1 376 090 cargas en 14 939 cuerdas: ningún cero. El doblete más ligero tiene masa² 0,0104.
- **Con campos encendidos** el argumento no lo prohíbe, pero en 536 cuerdas no aparece ninguno.
- **Y no bastaría.** La corrección siguiente lo subiría hasta unas tres milésimas de la escala de la cuerda. *Estimación.*

**Correcciones.**

| decíamos | es |
|---|---|
| 34 cuerdas de seis dimensiones con solo el dilatón neutro (R9532) | 10 de las 34 tienen otros campos neutros (R9569). El informe decía 21: contaba como campos los fermiones neutros de las supersimétricas; **visto al integrar** |
| 2818 dobletes, 768 negativos, el menor 0,03 (R9589) | 2834, 770 y 0,0104: los números de partida fallaban hasta en 0,5 (R9706) |
| el menor campo encendido vale 0,006 (R9588) | 0,003, rehecho al integrar; el reparto de las 193 cuerdas no cambia |
| la cuerda 41 no se podía repetir desde aquí (R9591) | repetida al integrar: 176 de sus 264 campos caen, igual que decíamos |

**Elegidos contra reproducidos.** Estabilidad y Higgs ligero: elegido, el giro; reproducido, nada. Top y Higgs: entran la intensidad g, la normalización de la hipercarga, las masas de más y las mezclas; reproducido, nada.

**Cómo se sigue.** Mirar sobre papel, en la cuerda A₅⁴D₄ a 17, si el equilibrio ata la mezcla que baja el charm con la del top. Si la ata, vuelve a haber una igualdad que probar. En marcha, sin conclusiones aquí: `turn-theorem`, `origin-24` y `relations-13`.

*Registro: 32 resultados nuevos y notas en otros dieciocho. Detalle técnico: secciones 358 a 360 de `notes/e6-transposition-331.md`.*

## 28 de diciembre de 2026 (decimotercera entrada) · Frente B: poder pesar y no caer señala el tercio de vuelta, con condiciones; la fuerza fuerte no se deja predecir y M25 pasa a reserva

**La idea.** Hace unas horas aprendimos que un mundo con todo sujeto es un mundo donde nada pesa. Ahora pedimos las dos cosas: que nada caiga **y** que algún campo se encienda y se pare. Entre los giros más sencillos solo quedan dos, y el segundo falla en casi todo lo construido. El que queda es el tercio de vuelta. **Es una pista, no una deducción: las tres familias siguen sin estar explicadas.** **Sigue sin haber ningún vacío que sea nuestro universo.**

Un autor por informe, sin revisión externa. «A nivel árbol» es antes de contar correcciones cuánticas; «a un lazo», con la primera.

| | impuesto | deducido | contraejemplo que lo tumbaría |
|---|---|---|---|
| giros | cuatro dimensiones, nada girado por la izquierda, y que el giro quite él solo los taquiones | solo el tercio de vuelta y (¼, ¼, ½) dejan campos con freno | un giro que no cumpla lo último y aun así aguante: **no se ha buscado** |
| fuerzas | hipercarga 5/3, un axión que actúa igual en las tres fuerzas | si sobran parejas d, L y de otra clase, toda relación contiene una masa pesada sin medir | un contenido con relación libre: mirados 205, la tienen ocho y no la cumplen |
| M25 | la cuerda, supersimetría, términos de tres y cuatro campos | un solo Higgs y un top separado **sí** caben juntos | encontrado: dos equilibrios que tumban lo que decíamos |

**1. Frenarse y no caer (R9600 a R9613).**

- **Quién tiene freno.** Un campo se frena si su plano gira un ángulo distinto de media vuelta. Eso descarta la media vuelta y deja dos giros: un tercio en los tres planos, y un cuarto, un cuarto y medio. *Demostrado, con las condiciones de la tabla.*
- **El segundo giro ya está construido.** Hay 222 espectros sin taquión, con materia distinta de antimateria y sin campos neutros sueltos. De las 67 cuerdas que miramos a fondo, 63 caen a nivel árbol, tres a un lazo y una está sin decidir. *Numérico, en muestras cortas.*
- **Por qué cae.** La ruptura de la supersimetría crea campos propios, y con ellos la energía de partida puede bajar de cero. Si no hay ninguno sin masa, nunca baja. *Demostrado.* Con el tercio de vuelta nunca los hay.
- **«Dos más una son los tres planos» es falso.** Los dos planos de un cuarto dan dos copias iguales, pero el de media vuelta no da ninguna. La tercera, cuando sale, viene de la materia que crea el giro. Ocurre en 9 de 25 casos, y todos caen.

**Qué falta para deducir tres copias.** Cuatro cosas:

1. La condición «el giro quita él solo los taquiones» basta, pero no es necesaria. Quedan fuera muchos giros, y los de la izquierda.
2. El segundo giro no está cerrado: no hallar una cuerda buena en unos 4600 intentos no prueba que no exista.
3. Las cuatro dimensiones se ponen a mano.
4. Tres copias de un campo no son tres familias del Modelo Estándar.

**2. La fuerza fuerte: no se puede quitar la parte desconocida (R9645 a R9654).**

J es el producto de masas pesadas que ata las masas a las fuerzas. Como ningún equilibrio lo fija, intentamos eliminarlo.

- **No se puede** en esta clase, con un axión que actúa igual en las tres fuerzas. Hay dos ecuaciones, y cada clase de pareja pesada entra de una forma distinta. Solo d y L se van juntas. *Demostrado.*
- **Ocho contenidos sí tienen una relación limpia, y la incumplen.** Fallan por 2,25 o más, con un límite de 0,5, pesen lo que pesen sus parejas. *Numérico, a un lazo.* **Al integrar vimos una salida que el informe no decía:** si un bosón de fuerza de más pesa unos 2·10¹² GeV, las fuerzas sí se juntan. Quedan apartados, no descartados.
- **La prueba escrita antes de calcular ha fallado.** Pedíamos que en M15 la intensidad de la fuerza fuerte quedara en un margen de 0,05. Va de 0,09 a 0,5 o más. Lo medido es 0,118.
- **Lo que queda.** Dos límites para modelos con una pareja Q ligera, que M15 cumple, y una segunda medida posible de J, a través del axión. El valor de referencia de esa medida, 8/3, ya estaba publicado.
- **Decisión.** La vía pasa a reserva. **No damos ningún valor.**

**3. M25: el dilema era falso, y aun así no es nuestro mundo (R9620 a R9627).**

- **Corrección.** Decíamos que en M25 salía un solo Higgs o un top separado, nunca los dos. Es falso: hay dos equilibrios con ambas cosas. Solo ocurría porque poníamos cada campo encendido en una sola de sus tres copias. *Numérico; el equilibrio vale hasta cuatro campos y está abierto desde siete.*
- **Lo que sí ata la cuerda** es el charm al top. En cuanto el charm pesa, la mezcla de los quarks de arriba vale √(m_c/m_t) ≈ 0,057. Lo medido para el total es 0,041, y falta la parte de abajo. *Demostrado a primer orden; no es una predicción.*
- **Por qué no es nuestro mundo.** El top sale unas 250 veces flojo (*estimación*), quedan dos quarks d de más sin masa y ninguna simetría protege la materia.
- **Pruebas reservadas.** El primer equilibrio falla dos de las cinco escritas antes. El segundo se construyó después de verlo, y su nota llegó a la rama con los resultados ya vistos: **no cuenta como prueba reservada**.

**Correcciones.**

| decíamos | es |
|---|---|
| M25: un Higgs o un top separado, nunca los dos (R9556) | cierto solo con cada campo en una copia (R9621, R9622) |
| dos copias y una suelta, sin decir de dónde sale la suelta | nunca del tercer plano con el giro (¼, ¼, ½) (R9604) |
| los ocho contenidos caen «con cualquier vacío» (informe) | con los bosones de fuerza de más en la escala de la cuerda (R9647) |

**Elegidos contra reproducidos.** Giros: elegidos el giro, la red y las tres copias; reproducido, nada. Fuerzas: usadas las tres medidas; reproducido, nada. M25: elegidos la cuerda y los campos encendidos; reproducido, nada.

**Cómo se sigue.** Decidir sobre papel si unas fuerzas del tamaño de las nuestras obligan a que aparezcan los campos que tumban el segundo giro. Si es así, el tercio de vuelta quedaría solo entre los giros sencillos. En marcha, sin conclusiones aquí: `origin-23`, `turn-theorem` y `relations-12`.

*Registro: 32 resultados nuevos y notas en otros diez. Detalle técnico: secciones 355 a 357 de `notes/e6-transposition-331.md`.*

## 28 de diciembre de 2026 (duodécima entrada) · Frente B: la cuerda que se sujeta del todo no puede encender un Higgs, y la fuerza fuerte sigue sin predicción

**La idea.** Ayer buscábamos cuerdas en las que nada se moviera. Hoy sabemos el precio: **si todo está sujeto con media vuelta, ningún Higgs puede encenderse y nada puede pesar.** Esa clase queda cerrada como nuestro universo. La condición buena es más fina: lo que no tiene freno debe subir, y solo puede bajar lo que se frena solo. En lo demás, la relación entre masas y fuerzas sigue sin dar un número, y hemos corregido una cuenta nuestra. **Sigue sin haber ningún vacío que sea nuestro universo.**

Todo es de un autor por informe y sin revisión externa. «A un lazo» es la primera corrección cuántica, con el dilatón, el campo que fija la intensidad de todo, aparte.

| | impuesto | deducido | contraejemplo que lo tumbaría |
|---|---|---|---|
| media vuelta | cuatro dimensiones, media vuelta de los tres planos solo por la derecha | ningún Higgs encendido; ningún fermión gana masa | un campo con freno propio: mirados 260 espectros, ninguno |
| tercio de vuelta | lo mismo con un tercio, Modelo Estándar y tres familias | algo sí se enciende, pero nunca queda justo color y electromagnetismo | una cuerda que lo deje: lista completa de una red, no la hay |
| masas y fuerzas | las cargas de 1968DD53FF16 | en el mejor punto queda una dirección libre y el número cambia por ella | un punto aislado resuelto: buscado, sin éxito |
| ocho dimensiones (revisión de Astra) | niveles iguales, hipercarga habitual | con una fuerza oculta que ate cargas, contar familias no la excluye | que esas ecuaciones no tengan solución: la tienen |

**1. La media vuelta como nuestro universo, descartada (R9580 a R9592).**

- **Qué hace falta.** Un Higgs útil tiene que caer un poco y pararse. Para pararse necesita un freno, y el freno lo pone su propia carga.
- **Por qué aquí no lo hay.** Con media vuelta, cada campo lleva siempre pegado el de carga contraria. Las cargas se cancelan y el freno es cero. Si su masa al cuadrado es negativa, cae sin fin; si es positiva, se queda apagado. *Demostrado en teoría de perturbaciones, y comprobado en 164 456 estados.*
- **Los fermiones tampoco pesan.** Ninguna pareja de fermiones sin masa puede formar un término de masa. *Parte demostrada, parte comprobada con código.*
- **Tres familias sí caben.** Una de las 39 cuerdas guardadas en el único punto que las admite tiene el Modelo Estándar, cargas enteras y tres familias netas. Cae: 176 de sus 264 escalares bajan. Y sus quarks no pueden tener masa. *Numérico; el programa de masas es de otro estudio aún sin integrar.*
- **Qué sigue en pie.** Vale como ejemplo de «todo sujeto en cuatro dimensiones». No cubre giros por la izquierda, mezclas con otros giros ni un equilibrio muy lejano.

**2. Con un tercio de vuelta sí se enciende algo, pero lo que no toca.**

De las 193 cuerdas con tres familias y sin caídas:

| qué se enciende | cuerdas |
|---|---:|
| rompe el color | 110 |
| rompe el electromagnetismo | 74 |
| solo campos neutros | 7 |
| nada (M22 y M23) | 2 |
| **deja justo color y electromagnetismo** | **0** |

- **El tamaño tampoco sale.** El campo mayor de cada cuerda vale entre 0,04 y 3,1 veces la escala de la cuerda (*corregido en la decimoquinta entrada; decíamos 0,03 y 2,2*). Haría falta 10⁻¹⁵.
- **Higgs ligero.** De 2834 dobletes, el de masa² más pequeña tiene 0,01 y el típico, 29 (*corregido en la decimocuarta entrada; decíamos 2818 y 0,03*). El medido pide 10⁻²⁷. Si todo está fijado no queda nada que ajustar: haría falta una cancelación exacta, y no conocemos ninguna. *Argumento físico.*
- **M22 y M23.** Toda su materia de más se queda sin masa, también la que tenía pareja de carga opuesta. Siguen en reserva.

**Lo que enseña sobre el origen de las cuatro dimensiones.** Un criterio que exija que nada se mueva elige mundos donde nada pesa. Tiene que dejar que algo cargado se encienda y se frene.

**3. Masas y fuerzas: el número no queda fijo (R9500 a R9510).**

S es la suma de los logaritmos de las masas pesadas que necesitan las fuerzas. Si un equilibrio la fijara, saldría la fuerza fuerte.

- **Corregimos una cuenta.** Los mejores puntos tenían 6, 8 y 7 direcciones libres, no 2, 5 y 7. La simetría oculta hace que algunas ecuaciones se repitan.
- **Hay un punto mejor.** En 1968DD53FF16, un conjunto de 36 campos deja una sola dirección libre. Está resuelto con los términos de tres y cuatro campos calculados y el resto sorteado. **S cambia entre 3,0 y 3,6 a lo largo de ella.** *Numérico.*
- **Los aislados no aparecen.** Nueve conjuntos lo parecían al contar, y en ninguno hay solución encontrada. No es una demostración.
- **Hay un segundo obstáculo.** Los coeficientes de 5 a 9 campos no están calculados y mueven S entre 3 y 17 unidades. Ni un punto aislado daría hoy un número.
- **Decisión.** La vía de los puntos aislados pasa a reserva mientras no se calculen esos coeficientes. **No damos ningún valor.**

**4. Ocho dimensiones con materia de más: revisión de Astra (R9640 a R9644).**

- **Se sostiene, con su hipótesis.** Astra obtuvo que, a nivel dos, el número común de familias debe ser múltiplo de 139, y que tres o más cuestan 178 componentes. Otro programa da lo mismo. Hace falta que no haya cargas fraccionarias atadas por una fuerza oculta.
- **Sin esa hipótesis cae.** Con una fuerza oculta sencilla cabe **una** familia, y el mínimo baja a 116. Son condiciones necesarias; no hay ninguna cuerda construida.
- **Astra ya ha respondido (R2434 a R2436).** Dos de esos contenidos pasan también un control modular conjunto. Y si toda la materia ligera de una sola mano fuera neutra bajo la fuerza oculta, el número común sería cero.
- **En cuatro dimensiones** una familia cabe sola, y cualquier número también: esta vía no da el tres.
- **El límite −512/3** de la cola en ocho dimensiones se confirma con 14 cifras. *Numérico.*

**Correcciones.**

| decíamos | es |
|---|---|
| 2, 5 y 7 direcciones libres (R9331) | 6, 8 y 7 (R9501) |
| en M22 y M23 las parejas de carga opuesta podrían pesar | ningún fermión puede, sin nada encendido (R9585) |
| 1968DD53FF16, 895B777C7EE3 y M5, abiertos por igual | solo el primero; los otros dos, en reserva para esta relación |

**Elegidos contra reproducidos.** Media vuelta y tercio de vuelta: elegidos el giro, la red y el filtro de tres familias; reproducido, nada. Relación de masas: elegidos el contenido, la simetría y los 36 campos; reproducido, nada.

**Cómo se sigue.** Sin supersimetría queda una puerta: ver sobre papel si una simetría puede dar masa exactamente cero a un doblete de Higgs mientras todo lo demás sube. En las relaciones, cambiar la pregunta: buscar una combinación de la identidad que no contenga las masas pesadas. En marcha, sin conclusiones aquí: `origin-23`, `nosusy-quarter` y `m25-paper`.

*Registro: 29 resultados (R9500 a R9510, R9580 a R9592 y R9640 a R9644). R9331 queda sustituido por R9501; notas en otros siete. Detalle técnico: secciones 352 a 354 de `notes/e6-transposition-331.md`.*

## 28 de diciembre de 2026 (undécima entrada) · Frente B: la estabilidad no obliga a tres familias, y aparecen dos cuerdas estables con las fuerzas del Modelo Estándar, sin materia que pese

**La idea.** Esperábamos que una sola exigencia, que la cuerda se sujete sola, diera a la vez las cuatro dimensiones y las tres familias. **No es así: hemos construido un contraejemplo con cuatro familias.** El tres lo ponemos nosotros al elegir el giro. La segunda noticia es buena a medias: hay dos cuerdas sin supersimetría con las fuerzas del Modelo Estándar, tres familias y ningún campo que caiga, pero les faltan masas. **Sigue sin haber ningún vacío que sea nuestro universo.**

Todo es de un autor por informe y sin revisión externa. «Estable» quiere decir aquí a un lazo, la primera corrección cuántica, y dejando aparte el dilatón, el campo que fija la intensidad de todo y que sigue suelto.

| | impuesto | deducido | contraejemplo que lo tumbaría |
|---|---|---|---|
| origen del tres | cuatro dimensiones, sin taquión, materia distinta de antimateria, todo sujeto a un lazo | ni el tercio de vuelta ni las tres copias | **encontrado:** media vuelta, cuatro familias |
| cuerdas sin supersimetría | tercio de vuelta por la derecha, una red, ruptura solo con cargas | ninguna tiene a la vez contenido completo y estabilidad | una que lo tenga: lista completa, no la hay |
| tres copias de los planos | supersimetría, el mismo giro, izquierda quieta | charm igual a top si todo sale de los planos | otra forma de acoplo: solo hay una |

**1. El tres no sale de la estabilidad (R9520 a R9533).**

- **El contraejemplo.** Damos media vuelta a los tres planos internos en vez de un tercio. Sale una cuerda sin taquión, que distingue materia de antimateria, sin ningún campo neutro salvo el dilatón y con sus 240 campos cargados hacia arriba. Tiene **cuatro** familias de SU(5), el grupo mayor en el que cabe una familia del Modelo Estándar. *Calculado con código.*
- **No es rara ni es la norma.** En una muestra de 185 cuerdas así, 22 aguantan y 163 caen.
- **Qué significa para el objetivo.** Tres planos girados igual dan tres copias, o cuatro si es media vuelta. Elegir el tercio es elegir el tres. *Demostrado para la materia sin girar.* En las cuerdas 1005 y 1114 toda la materia viene en tres copias por eso, y una copia no es una familia del Modelo Estándar.
- **La selección de cuatro dimensiones no cambia (R9434).** Es condicional, no una ley, y gana un ejemplo. La cota de ocho dimensiones ha pasado una revisión nuestra; sigue siendo un certificado numérico.
- **No es un candidato.** Un estudio posterior, sin integrar todavía, encuentra que en esta clase nada puede encenderse y ningún fermión puede ganar masa. Vale como ejemplo de «todo sujeto en cuatro dimensiones».
- **Queda abierto.** La misma media vuelta en otro punto da tres familias, pero ahí solo tenemos el contenido, no las masas de 380 campos. En seis dimensiones hay unas 34 candidatas con masas sin calcular.

**2. Primero estable, después lo demás (R9480 a R9493).**

- **Por qué unas caen y otras no.** Cada grupo de fuerza tiene un saldo: el doble de su número característico menos el del grupo que lo contiene. Para SU(6) dentro de E₆ es 2·6 − 12 = 0, y todo lo demás resta: **cae siempre** si algo puede encenderse en él. Para SO(10) es 2·8 − 12 = +4 y puede subir. *Los signos, demostrados; los tamaños, ajustados.*
- **El recuento.** De 14 939 cuerdas con las fuerzas del Modelo Estándar, 950 no caen por ninguna dirección plana de hasta tres clases de campos. Con contenido completo, **ninguna**. *Lista completa de una red, no una prueba general.*
- **Por qué chocan.** Dar masas exige direcciones por las que encender campos, y cada una puede ir hacia abajo. Las 211 cuerdas con cargas enteras y masas permitidas tienen de media 5,9 grupos que pueden encenderse, y el 58 % cae. En la lista entera son 3,7 y el 48 %. *Explicación estadística, no demostración.*
- **Las 211 con cargas enteras caen todas.** Antes era una estimación (R9212, sustituido por R9490).

| | M22 = (3, 23, 23, 3, 3) | M23 = (23, 23, 23, 3, 18) |
|---|---|---|
| fuerzas del Modelo Estándar y tres familias netas | sí | sí |
| campos que podrían caer | 120, todos suben | 90, todos suben |
| campos encendidos | ninguno | ninguno |
| masa para los quarks de abajo | **prohibida** | **prohibida** |
| fuerzas de tipo eléctrico de más | 7 | 8 |
| materia de más sin masa | más de 200 estados | más de 200 estados |

No hay nada elegido a mano en ellas, y tampoco reproducen ningún número medido. Un estudio posterior, sin integrar todavía, encuentra que toda la materia de más se queda sin masa, porque nada se enciende. **Por eso van al mapa en reserva, como laboratorios.**

**3. Tres copias de los planos: queda una cuerda (R9540 a R9556).**

- **M20 y M21 caen.** Con el quark doble, el quark up y el Higgs salidos de los planos, charm y top pesan igual se encienda lo que se encienda. *Demostrado a primer orden.* Las fuerzas tampoco se juntan. La cuerda a 23 falla por lo mismo, y a 17 se aparta por las fuerzas.
- **Una regla general.** Si los quarks de arriba y de abajo toman su masa del término más sencillo, la mezcla V_cb sale 0,0002. Se mide 0,04.
- **La única que pasa las cuentas** es A₅⁴D₄ c 45, que llamamos **M25**. Son cuentas de cargas, no un éxito: en los equilibrios mirados sale un solo Higgs con el charm como el top, o un top separado con dos o tres Higgs. *Numérico, no demostrado.* ***Corregido (decimotercera entrada):** el dilema es falso; hay equilibrios con un solo Higgs y el top separado.*

**Correcciones.**

| decíamos | es |
|---|---|
| la misma condición podría dar las cuatro dimensiones y el tres | el tres se impone al elegir el giro (R9531) |
| M20 y M21, candidatos como esqueletos | descartados como nuestro mundo |
| «23 pasan la prueba de los quarks» (informe asym-planes-2) | 25 de 129; las dos cuentas a la vez, igual que antes, solo c 45 |
| «ningún espectro con media vuelta tiene campos neutros» (informe origin-22) | cierto en los 185 que distinguen materia de antimateria; los otros 21 sí tienen |

**Un fallo de programa, encontrado por Astra (R2424).** Una función nuestra de ocho dimensiones perdía cifras cuando un cociente era muy pequeño. Está corregida y con prueba. Repetidas seis masas con la versión nueva y con más términos de la serie: ningún signo cambia y ninguna se mueve más de 0,1. Del campo que cae junto a SU(3)⁹ solo damos el signo: la cifra sigue abierta, y Astra la sitúa por ahora cerca de −138.

**Elegidos contra reproducidos.** Media vuelta: elegidos el giro y la red; reproducido, nada. M22 y M23: tres familias como filtro; reproducido, nada. M25: la cuerda y qué campos se encienden; charm y top fallan.

**Cómo se sigue.** Calcular las masas que faltan en la media vuelta con tres familias y en seis dimensiones, porque lo segundo puede debilitar la selección de cuatro. Y decidir sobre papel si en M25 «un solo Higgs» y «top separado» se excluyen siempre. En marcha, sin conclusiones aquí: `origin-23` y `relations-10`.

*Registro: 45 resultados (R9480 a R9493, R9520 a R9533 y R9540 a R9556). R9212 queda sustituido por R9490; notas en otros veinte. Detalle técnico: secciones 349 a 351 de `notes/e6-transposition-331.md`.*

## 28 de diciembre de 2026 (décima entrada) · Frente B: ocho dimensiones ya caen por una cota, y las tres copias de los quarks admiten el Modelo Estándar, con el charm tan pesado como el top

**La idea.** Dos avances y dos cierres. **La media vuelta de ocho dimensiones cae en todos sus puntos por una cota calculada, ya no porque no hayamos encontrado uno mejor.** Y las tres copias de un quark doble en los tres planos internos caben con el color, la fuerza débil y la hipercarga por separado: hay dos esqueletos limpios, y los dos dan un charm igual al top. En lo demás, las siete cuerdas sin supersimetría que parecían prometer se caen, y seguimos sin poder predecir la fuerza fuerte. **Sigue sin haber ningún vacío que sea nuestro universo.**

Todo es de un autor por informe y sin revisión externa.

| | impuesto | deducido | contraejemplo que lo tumbaría |
|---|---|---|---|
| ocho dimensiones | media vuelta sin girar la izquierda, sin taquión, materia distinta de antimateria, un lazo | siempre hay un campo que cae | un punto donde no caiga ninguno: la cota los cubre todos |
| tres copias | cuerda con supersimetría, giro de un tercio solo por la derecha, color y fuerza débil simples | los quarks dobles de los planos son exactamente tres | otro reparto con otra cuenta: lista completa, no lo hay |
| siete cuerdas sin supersimetría | giro de un tercio por la derecha, ruptura solo con cargas, tres familias | las siete caen, y lo decide el tipo de ruptura | una con todas las pendientes positivas: miradas las siete |
| fijar J | equilibrio con D = 0 y F = 0 | qué condición exacta hace falta | un punto aislado con todas las masas: buscado, sin éxito |

**1. Ocho dimensiones: de una búsqueda a una cota (R9420 a R9434).**

- **Antes**, el mejor punto hallado sumaba −863 y no sabíamos si había otro mejor. **Ahora** se usan solo las condiciones de consistencia de la cuerda, que valen en todos los puntos a la vez. Con ellas, siempre hay un campo con masa² de **−6,9 o menos** en una clase y de **−8,2 o menos** en la otra. *Certificado numérico; no es una demostración formal.*
- **Qué no cubre.** Las medias vueltas compensadas por el lado izquierdo, de órdenes 8 a 24: siguen abiertas y son la mejor vía para tumbar la selección. Tampoco las que no distinguen materia de antimateria, que no compiten.
- **Los cuartos y sextos raros siguen abiertos.** Construimos 20 clases de cuartos y 9 de sextos, y todas tienen taquión. *No es una lista completa.*
- **Una esperanza que se cae.** Hay una fórmula para la suma de las masas² en cualquier dimensión. Pensábamos que su signo podría elegir cuatro. No lo tiene fijo: con un círculo grande sale positiva en cualquier dimensión.
- **Una razón a favor de tres planos.** En los sectores girados, tres es el primer número de planos con el que un giro que no sea media vuelta quita él solo todos los taquiones. *Demostrado, y es suficiente, no necesario.*

La selección de cuatro dimensiones sale reforzada (R9434 sustituye a R9395) y **sigue siendo condicional, no una ley**. Lo más débil es suponer que basta la primera corrección cuántica.

**2. Tres copias con las fuerzas del Modelo Estándar (R9440 a R9452).**

En la entrada anterior, el único ejemplo tenía el color encerrado en un grupo mayor. **No lo obligaban las copias, sino la red elegida.** En las redes con piezas de tipo A (las de SU(5), SU(6)…) color y fuerza débil salen separados, y los quarks dobles de los planos son siempre tres. *Lista completa.*

Hay 276 cuerdas de esta clase. Las dos mejores, con nombre nuevo:

| | M20 (A₅⁴D₄ b, número 14) | M21 (A₅⁴D₄ a, número 16) |
|---|---|---|
| peso de la hipercarga, k_Y | 8/3 | **5/3**, el habitual |
| tres familias exactas | sí | sí |
| grupo que queda | **el del Modelo Estándar**, un SU(2)³ oculto y la paridad de materia | lo mismo con un U(1) de más y otro grupo oculto |
| masa para todas las parejas de más | permitida | permitida |
| vías rápidas del protón | prohibidas a todo orden | prohibidas a todo orden |
| vías lentas del protón | permitidas desde 6 campos | permitidas desde 5 campos |
| charm y top | **iguales** | **iguales** |
| Higgs ligero | sin proteger | sin proteger |

- **Por qué fallan las masas.** Quark doble, quark up y Higgs son los tres copias de los planos. Entonces la tabla de masas tiene por fuerza los valores 0, m y m. *Demostrado, a primer orden.* El charm medido pesa 0,0036 veces el top. Lo habíamos reservado antes de mirar, y falla.
- **No son vacíos.** Resuelven D = 0, una de las dos condiciones de equilibrio. F = 0 no está resuelto y no hay ningún coeficiente calculado. «Permitido» no es un valor.
- **Comprobado al integrar.** D = 0 se cumple también con todas las direcciones de las fuerzas ocultas, no solo con las que conmutan. En M21 basta con 31 de los 35 campos y se conservan las mismas masas. La paridad es exacta a todo orden, por ser parte de una fuerza, y no tiene anomalía con el color ni con la fuerza débil.
- **Las fuerzas.** En M21, con 5/3, no se juntan a la escala de la cuerda con acoplo débil. En M20 no están calculadas las correcciones.
- **La tensión.** Entre las 16 cuerdas con paridad y todas las masas, las de k_Y bajo tienen siempre ese top. Las que lo evitan tienen k_Y de 11/3 o más. *Observado, no demostrado: la búsqueda tenía límite de tiempo.*

Es la misma causa que en las cuerdas 1005 y 1114, un tercio de vuelta solo por la derecha, pero no la misma cuerda: allí no caben estos quarks.

**3. Siete cuerdas sin supersimetría: caben, y luego se caen (R9340 a R9350, R9460 a R9470).**

Es una sola historia en tres pasos.

- **Se abre la puerta.** En la octava entrada ninguna cuerda pasaba todos los filtros. La culpa era de pedir carga entera a cada partícula. Si las cargas fraccionarias van siempre atadas a una fuerza oculta, como los quarks al color, **pasan siete**.
- **«Las fuerzas se juntan» no es un acierto.** Se consigue eligiendo de 20 a 65 masas para cumplir 2 condiciones. No reproduce ningún número. Solo informa al revés: otras cuerdas ni así lo logran.
- **Se caen las siete.** Cada una tiene una dirección plana a primer orden por la que la energía cuántica baja. En seis la pendiente es exacta. La séptima rompe el color. Seguimos la bajada en 12 casos, seis por cada tipo de ruptura, y los 12 acaban en un taquión. *Numérico: 12 de 12 no demuestra que no haya un mínimo en otro sitio.*
- **Quién decide.** No el contenido de partículas, sino el tipo de ruptura de la supersimetría. De nueve tipos posibles solo dos se libran de esta caída, y las siete no usan ninguno de los dos.

**4. Predecir la fuerza fuerte: la condición exacta (R9320 a R9331).**

J es el producto de masas pesadas del que depende α₃. Ya sabemos cuándo quedaría fijo y calculable: el equilibrio tiene que tender a un punto aislado, sin ninguna combinación neutra de campos encendida y con masa para todas las parejas de J.

- **Tres contenidos cumplen la mitad:** 1968DD53FF16, 895B777C7EE3 y M5, contando cargas. Les quedan 2, 5 y 7 direcciones libres en los mejores puntos hallados, suponiendo coeficientes independientes. *(Corregido en la duodécima entrada: son 6, 8 y 7.)* **No damos ningún valor de α₃.**
- **Cuatro equilibrios guardados se descartan:** los de F73D172E8E3C, 0F40EF42D72E, 3F54F075AE7B y 36ABA3070535. Contando a la vez clase y carga, tienen partículas de más sin masa posible.

**Correcciones nuestras.**

| decíamos | es |
|---|---|
| las masas de 36ABA3070535 podrían caber (R9126) | no caben: faltan dos parejas de leptones dobles y dos de electrones |
| en F73D172E8E3C y 0F40EF42D72E «caben» (informe relations-7) | no caben |
| un punto aislado nunca deja calcular J (R9285) | vale si hay combinaciones neutras encendidas; sin ellas, podría |
| el cero de las cuerdas sin supersimetría (R9209) | vale con cargas enteras para todo |

**5. Elegidos contra reproducidos.**

| | elegidos | reproducidos sin haberlos usado |
|---|---|---|
| M20 y M21 | la cuerda, tres familias, qué campos se encienden | cargas de tipo SO(10) en M21; charm y top fallan |
| siete cuerdas | tres familias y de 20 a 65 masas | ninguno |
| J | la materia ligera | ninguno |

**Cómo se sigue.** En las cuerdas A₅⁴D₄ a 23 y a 17 (k_Y = 11/3), el quark up y el Higgs salen de otro sitio: ver si el charm baja. En marcha, sin conclusiones aquí: `origin-22` (si la propia estabilidad obliga al tercio de vuelta), `nosusy-htypes` (los dos tipos de ruptura que se libran) y `relations-10` (los acoplos de los tres contenidos).

*Registro: 62 resultados (R9320 a R9331, R9340 a R9350, R9420 a R9434, R9440 a R9452 y R9460 a R9470). R9395 queda sustituido por R9434; notas en otros once. Detalle técnico: secciones 345 a 348 de `notes/e6-transposition-331.md`.*

## 28 de diciembre de 2026 (novena entrada) · Frente B: ocho dimensiones sí caen, y tres quarks iguales no caben con un Higgs protegido y las masas medidas

**La idea.** Dos preguntas. ¿Por qué cuatro dimensiones y no ocho? ¿Y vienen las tres familias de los tres planos internos? **A la primera: en ocho dimensiones cada tipo de cuerda que hemos podido completar falla, y en cuatro hay dos cuerdas que aguantan. Es más prueba que antes, y sigue siendo una selección con condiciones, no una ley. A la segunda: con seis hipótesis juntas, no; está demostrado cuáles son.** **Sigue sin haber ningún vacío que sea nuestro universo.**

Todo es de un autor. Astra ha comprobado un signo, con parte del mismo cálculo. El resto no tiene revisión externa.

**Primero, tres correcciones nuestras.**

| decíamos | es |
|---|---|
| los campos (9, 9) de ocho dimensiones suben con +84,0 (R9244) | **+78,6** (R9264): el programa trataba mal la cola de una integral |
| «ocho dimensiones no caen» (R9244, R9248, séptima entrada) | **sí caen** al alejarse del punto conocido: junto a SU(3)⁹ bajan 243 campos (R9265) |
| la energía es constante a lo largo de todo campo neutro (informe origin-19) | solo de los **no girados** (R9260, R9393): esos 243 también son neutros y sí la notan |

| | impuesto | deducido | contraejemplo que lo tumbaría |
|---|---|---|---|
| ocho dimensiones | cuerda heterótica débil, un lazo, sin taquión, materia distinta de antimateria, dilatón aparte | ninguna cuerda conocida lo sujeta todo | un giro de 1/4 o 1/6 que no venga de girar un toro, u otro orden par: **sin construir ni excluir** |
| cuatro dimensiones | lo mismo | la 1005 y la 1114 lo sujetan todo menos el dilatón | una masa² negativa: recalculadas con otro programa, siguen positivas |
| quarks como copias de los planos | seis hipótesis (abajo) | no caben a la vez | un modelo con las seis: demostrado que no lo hay |
| dos copias y una suelta | cargas enteras | encaja con los datos, y nada obliga a que sean tres | una anomalía que cuente familias: demostrado que cada familia se cancela sola |

**1. Ocho dimensiones, caso por caso (R9260 a R9273, R9380 a R9395).**

| giro en ocho dimensiones | qué pasa | confianza |
|---|---|---|
| 1/3 | en una zona es plana; en otra caen 243 campos | *signo calculado; Astra obtiene el mismo (R2421, R2422)* |
| impar mayor que 3 | siempre hay taquión | *recuento exacto; el orden 15, con un programa numérico* |
| 1/2 | la suma de las 32 masas² sale negativa, así que algo cae | *numérico: el valor más alto hallado ronda −860; no es una cota* |
| 1/4 y 1/6 girando un toro | siempre hay taquión | *lista completa, 10 862 casos* |
| 1/4, 1/6 y otros pares sin toro; medias vueltas compensadas por la izquierda, órdenes 8 a 24 | **no se sabe** | *abierto* |

- **El caso que casi lo tumba.** Hay cuerdas de media vuelta sin taquión y que distinguen materia de antimateria. En una de ellas la corrección cuántica fija el tamaño y la forma del plano. Pero lo hace justo donde otros campos pierden su masa y empujan hacia abajo, y además caen otras 21 direcciones.
- **Que cayera en ese sitio es casualidad; que caiga, parece que no.** Todas esas cuerdas forman un solo espacio (*demostrado*), y en todo punto mirado la suma es negativa (*74 recorridos*).
- **Al integrar vimos** que la primera cuerda de media vuelta está ya en ese valor máximo, y que el error allí es de 20 a 40 sobre unos 860, mayor de lo escrito. No cambia el signo.
- **Cuánto cae el orden 3 no está fijado.** Registramos el signo. El coeficiente va de −120 a −140 según cómo se corte la integral, y la cola está abierta.

**Por qué cuatro se libra.** La 1005 y la 1114 tienen campos que caerían, y su giro de un tercio los elimina. La media vuelta de ocho dimensiones no elimina ninguno. Pero son 2 de 15, y no son el Modelo Estándar.

**Seis dimensiones** quedan fuera porque allí materia y antimateria no se pueden distinguir, no porque caigan. Si sabrían sujetarse, no lo hemos estudiado.

**2. Las familias como copias de los planos (R9300 a R9308, R9360 a R9374, R9400 a R9411).**

La idea era bonita: tres planos internos, tres quarks. Es una sola historia en cuatro pasos.

- **El Higgs protegido borra la mezcla.** La simetría que lo mantiene ligero trata distinto a un plano, y los tres quarks *son* los planos. Una familia queda sin mezclarse. Se mide 0,22. *Demostrado.*
- **Lo que no puede ir junto (R9374, *demostrado, sin revisar*):**

| | hipótesis | si se quita |
|---|---|---|
| 1 | cuerda E₈ × E₈, giro de orden 3 igual por los dos lados, supersimetría, nivel 1 | una cuerda distinta a izquierda y derecha: **abierto** |
| 2 | los tres quarks dobles son los tres planos | dos copias y uno suelto |
| 3 | todas las masas y mezclas son distintas de cero | contradice lo medido |
| 4 | una simetría exacta, de orden hecho de 2 y 3, protege al Higgs | Higgs ajustado a mano |
| 5 | un solo par de Higgs | dos pares: abierto en papel, sin ejemplo, y pide otra simetría para el protón |
| 6 | ninguna partícula aislada de carga fraccionaria | abierto en papel, sin ejemplo |

- **Dos copias y una suelta encaja con las masas y pierde el «por qué tres».** Una familia completa cancela sus anomalías sola, así que la cuenta sale igual con dos, tres o cinco. *Demostrado.* ***Precisado (28 de diciembre, decimotercera entrada):** las dos y la suelta no son los tres planos; con el giro (¼, ¼, ½) la suelta sale siempre de la materia que crea el giro.*
- **La salida con tres:** la simetría debe girar media vuelta los tres planos **solo por la derecha** (R9405). Es la primera condición que *obliga* a una cuerda asimétrica, con sus hipótesis delante. Hay un ejemplo parcial con tres quarks exactos, todos de los planos. **No es un modelo:** solo tiene color, dentro de un grupo mayor.

**Copias en tres puntos de un plano.** Con ellas sí conviven tres familias y un Higgs protegido, y ya teníamos cuerdas así. Elegimos una antes de mirar: el charm sale tan pesado como el top, cuando se mide 0,0036 de su masa. En la segunda, el top sale demasiado ligero. No hemos mirado las demás.

**3. Elegidos contra reproducidos.**

| | elegidos | reproducidos sin haberlos usado |
|---|---|---|
| cuatro contra ocho | un lazo, dilatón aparte, tipo de cuerda | ninguna medida: compara mundos |
| copias de los planos | tres copias, cuatro dimensiones, un par de Higgs | ninguno; la mezcla V_us falla |
| cuerdas 407·707 y 1471·1204 | qué campos se encienden, un solo tamaño | las vías del protón quedan cerradas; las masas fallan |

**Cómo se sigue.** Buscar el giro de 1/4 o 1/6 sin toro en ocho dimensiones: es el que puede tumbar la selección. Entender por qué en el ejemplo asimétrico el color queda siempre dentro de un grupo mayor. En marcha, sin conclusiones aquí: `origin-21`, `relations-9` y `nosusy-confine`.

*Registro: 66 resultados nuestros y tres de Astra (R2420 a R2422). R9244 queda sustituido por R9264; R9248 lleva la corrección y R9395 lo amplía; R9273 queda sustituido por R9395. Notas en otros quince. Detalle técnico: secciones 342 a 344 de `notes/e6-transposition-331.md`.*

## 28 de diciembre de 2026 (octava entrada) · Frente B: la predicción de la fuerza fuerte falla, y sin supersimetría el Modelo Estándar cabe pero no funciona

**La idea.** Había un modelo, el contenido 56, donde el equilibrio podía fijar por sí solo la intensidad de la fuerza fuerte, α₃. Habría sido una predicción de verdad. **Escribimos antes tres condiciones para creernos el número, y no cumple ninguna. Además, ese modelo no tiene la materia del Modelo Estándar: nos equivocamos al decir que sí.** Queda una lección con más alcance que el modelo: en lo visto, el equilibrio que fija el número no deja calcularlo, y el que deja calcularlo no lo fija. **Sigue sin haber ningún vacío que sea nuestro universo.**

Todo lo de esta entrada es de un autor y un código, sin revisión externa.

| | impuesto | deducido | contraejemplo que lo tumbaría |
|---|---|---|---|
| contenido 56 | la simetría que protege al Higgs y una fuerza U(1) sin romper | dos parejas de quarks d y dos de dobletes se quedan sin masa | un término permitido que se la dé: buscado, no lo hay |
| predecir J | que el equilibrio sea un punto aislado | no hay nada que ajuste el tamaño de las correcciones | un equilibrio ordenado y con J fijo a la vez: **sin decidir, se está buscando** |
| sin supersimetría | cuatro dimensiones, un tercio de vuelta por la derecha, cargas enteras | el Modelo Estándar cabe en 3343 cuerdas; masas y fuerzas a la vez, en ninguna | una que quede: ninguna en la lista entera; en otros lados izquierdos no se ha mirado |
| M15 | un tamaño supuesto para los números sin calcular | fuerzas y equilibrio caben juntos | dos números de 9 y 11 campos mucho menores de lo supuesto: sin calcular |

**1. La predicción de α₃ falla (R9280 a R9289).**

J es un producto de masas pesadas que entra en las tres fuerzas. Si un modelo fija J, fija α₃.

- **Corrección: el 56 no es lo que dijimos.** En la entrada anterior lo dimos como candidato con dos quarks d y un electrón de más, todos ligeros. Comprobábamos por separado dos cosas que hay que comprobar a la vez, la clase y la carga. Hecho bien, dos parejas de quarks d y dos de dobletes no pueden tener masa por la vía principal, y el Higgs no encaja. Quarks así ya se habrían visto. *Demostrado con números enteros.* Quedan corregidos R9133 y R9134.
- **Lo que sí se mantiene.** Las 25 condiciones para 25 incógnitas dan equilibrios aislados: 29 de 30 intentos. *Calculado, con parte de los números sorteados.*
- **Lo que decide:**

| condición escrita antes de resolver | resultado | ¿pasa? |
|---|---|---|
| que cada término nuevo pese menos de la mitad que el anterior | pesa entre 0,94 y 1,36 veces | no |
| que lo no calculado mueva ln J menos de 5 | lo mueve 20 | no |
| que las distintas soluciones no difieran en más de 5 | entre 5,4 y 16,3 | no |

Veinte unidades de ln J son 0,04 en α₃, que vale 0,118. No damos ningún valor: un acierto no contaría.

**El dilema.** En un equilibrio aislado no queda nada libre, tampoco lo que haría pequeñas las correcciones. En M15 las ordenamos moviéndonos por direcciones libres, y esas mismas direcciones sueltan J. *Argumento general para los puntos aislados; que siempre haya que elegir no está demostrado.* La salida sería una dirección que ordene la serie sin mover J. Se está buscando, sin conclusiones todavía.

**2. Sin supersimetría, el Modelo Estándar en el propio punto (R9200 a R9213).**

Es la primera vez que esta clase de cuerdas da el grupo SU(3) × SU(2) × U(1), tres familias exactas y cargas enteras sin encender nada. Después, los filtros:

| filtro | cuerdas |
|---|---:|
| lista completa | 29 130 |
| con las tres fuerzas del Modelo Estándar | 15 906 |
| y tres familias exactas con cargas enteras, sin taquiones a primer orden | 3343 |
| y con masas posibles para quarks y leptones | 211 |
| y con las fuerzas unidas | **0** |

- **Por qué no se unen.** La hipercarga sale demasiado débil: su peso k_Y es 3 o más, y nunca el 5/3 habitual. Compensarlo pide al menos dos parejas de quarks dobles de más, y las cuerdas que las tienen dejan otra materia sin masa, o a los propios quarks.
- **«Nunca 5/3»: cuánto está demostrado.** Entre las cuerdas que tienen el grupo del Modelo Estándar, un argumento corto cubre 846 de 873 (96,9 %) en una lista y 15 426 de 15 906 (97,0 %) en la otra. En el resto lo dice la enumeración, que es completa en esas dos listas y no dice nada de otras.
- **El tres sigue impuesto.** Lo que sí sale solo es que las familias vengan enteras, no cuántas.
- **Tampoco son equilibrios.** En la cuerda más cercana los 35 tipos de escalar caen, y una caída rompe el color.

**3. M15: el muro era un cero mal contado (R9100 a R9107).**

Decíamos que en M15 las fuerzas chocaban con el equilibrio de dos ecuaciones. El choque dependía de una masa cuyo coeficiente **es exactamente cero**. Quitándola, las fuerzas y el equilibrio caben juntos. Son tamaños, no un equilibrio resuelto.

- **Con el protón, casi:** las fuerzas fallan 0,74 y admitíamos 0,5.
- **No es estable:** al añadir términos más largos sin mover el punto, el fallo pasa de 0,43 a 4,5.
- **De ocho cantidades reservadas acierta dos,** y no lo tomamos como señal.
- **Lo útil:** una prueba de segundos detecta estos ceros. Se pasará antes de cada búsqueda. R8886 y R8887 quedan corregidos.

**De Astra (R2418 y R2419).** La energía a un lazo de las cuerdas de ocho dimensiones de la séptima entrada es positiva: lo ha demostrado con cotas, sin depender de una integral numérica. No dice nada de cuatro dimensiones.

**4. Elegidos contra reproducidos.**

| | elegidos | reproducidos sin haberlos usado |
|---|---|---|
| contenido 56 | la materia ligera, el U(1) entero, la mayoría de los números desde siete campos, sorteados | ninguno; α₃ estaba reservada y falla |
| sin supersimetría | giro, ruptura, lado izquierdo y tres filtros | ninguno |
| M15 | 51 tamaños y la masa de las supercompañeras | ninguno que se sostenga |

**Cómo se sigue.** Buscar en M15 una dirección que ordene la serie con J constante: es una cuenta corta, sin sorteos. Revisar otros dos modelos, F73D172E8E3C y 0F40EF42D72E, que pasaron con el criterio equivocado. Calcular los dos números de los que depende el punto de M15. En marcha, sin conclusiones aquí: `origin-19` (cuatro dimensiones y otros giros), `relations-9` (J y serie) y `planes-charm` (el charm con quarks de los planos).

*Registro: 32 resultados nuestros (R9100 a R9107, R9200 a R9213 y R9280 a R9289) y dos de Astra (R2418 y R2419). R9133, R9134, R8886 y R8887 quedan sustituidos. Detalle técnico: secciones 339 a 341 de `notes/e6-transposition-331.md`.*

## 28 de diciembre de 2026 (séptima entrada) · Frente B: ocho dimensiones no caen, pero nada las sujeta; y el 3 de «3 divide a las familias» era el orden de una simetría

**La idea.** Buscamos un hecho que no nombre la dimensión y que deje solo cuatro. Los quarks, tal como distinguen materia de antimateria, dejan cuatro u ocho, y ocho solo sin supersimetría. ¿Qué les pasa a las dos con la primera corrección cuántica? **Con giros de orden 3 y dejando aparte el dilatón (el campo que mide la intensidad de la cuerda), en ocho siempre quedan 18 direcciones sueltas y en cuatro hay dos cuerdas sin ninguna, la 1005 y la 1114; pero esas dos no son el Modelo Estándar y la mitad de cuatro dimensiones se está revisando.** Es una selección con condiciones, no una explicación. **Sigue sin haber ningún vacío que sea nuestro universo.**

La parte plana de ocho dimensiones tiene dos demostraciones, una nuestra y otra de Astra. Todo lo demás es de un autor y un código, sin revisión externa.

| | impuesto | deducido | contraejemplo que lo tumbaría |
|---|---|---|---|
| dimensiones | un tercio de vuelta en el lado derecho, sin taquión, materia distinta de antimateria, un lazo, dilatón aparte | en ocho, 18 direcciones planas siempre; en cuatro, dos cuerdas sin ninguna | una cuerda de ocho con otro giro que lo fije todo: giros de 1/4, 1/6 y 1/9 **abiertos** |
| protón y familias | una pareja d ligera, Higgs protegido, una clase por tipo de materia | el protón queda protegido siempre si y solo si 3 divide a las familias | demostrado; y el 3 es el orden de la simetría: con orden 9 valen otros números |
| el número J | Higgs protegido por orden 3, grupo oculto roto, materia ligera mínima | queda suelto al menos un campo neutro, o no hay equilibrio general | 3445 de 3445 casos la cumplen; **con parte del grupo oculto entero, 12 de 5201 no cuadran** |
| quarks como copias de los planos | una Q por plano, orden 3 igual por los dos lados | existe como espectro, y las fuerzas no se juntan | un modelo que pase: 0 de 950 |

> **Corregido (novena entrada).** Ocho dimensiones **sí caen** al alejarse de los dos puntos conocidos: junto a SU(3)⁹ hay 243 campos que bajan. Y los (9, 9) valen +78,6, no +84. Lo demás de este punto se mantiene.

**1. Cuatro y ocho dimensiones ante un lazo (R9240 a R9250; R2415 a R2417 de Astra).**

- **Las dos cuerdas de ocho eran una.** SU(3)⁹ y SU(9)² × U(1)² son dos puntos del mismo espacio, que tiene 9 dimensiones complejas. Solo tiene un final: la cuerda E₈ × E₈ de diez dimensiones. *Demostrado, sobre la lista que ya teníamos.*
- **Ocho no cae, en esos dos puntos.** Buscábamos un escalar inestable y no lo hay: todos valen cero, salvo los (9, 9), que suben (+84). *Calculado, y los ceros también demostrados.*
- **Ocho tampoco se sujeta.** La energía es la misma en todo ese espacio, así que nada impide moverse hasta abrir dos dimensiones. Astra lo ha demostrado con otra cuenta, a dilatón fijo y solo dentro de la familia. El efecto siguiente, a tamaño grande, empuja a abrir (*estimación*).
- **Cuatro puede sujetarse.** En la 1005 y la 1114 no hay escalares sin carga y todas las masas² son positivas. Lo normal es lo contrario: en 13 de 15 cuerdas algo cae.
- **La razón.** Un escalar gana masa solo si algún sector sin supersimetría deja quieto su plano. En cuatro dimensiones eso cabe sin taquión. En ocho, con el tercio de vuelta, no.

| | ocho dimensiones | cuatro: 1005 y 1114 |
|---|---|---|
| escalares que caen a un lazo | ninguno | ninguno |
| direcciones planas | **18** | **0** |
| dilatón | se mueve, hacia intensidad débil | se mueve, hacia intensidad fuerte (peor) |
| ¿nuestras partículas? | no | no |

**El punto abierto de ocho.** La masa de los (9, 9) solo se conoce en SU(9)² × U(1)². Si en otra parte del espacio fuera negativa, ocho dimensiones sí caerían.

**Lo intentado que no funcionó: las cuerdas enrolladas (R9220 a R9229).** La idea clásica es que las cuerdas enrolladas frenan el espacio y solo sueltan tres direcciones. La materia que distingue manos quita ese freno justo en las direcciones internas, así que habría que añadir a mano que no crezcan.

**2. «3 divide a las familias»: una corrección (R9120 a R9126).**

En la quinta entrada lo contamos con más esperanza de la debida. Ahora está demostrado para todas las vías del protón que estudiamos, y también está claro qué significa: **el 3 es el orden de la simetría que protege al Higgs, disfrazado de número de familias. No explica por qué hay tres.**

- El orden 3 no hay que ponerlo a mano: sale de que la única pareja ligera sea una d. Eso sí se elige.
- Con otra materia ligera y una simetría de orden 9 quedan protegidas 1, 3, 4, 6, 8 o 9 familias. Con una pareja Q, justo las que no son múltiplo de tres.
- Terminados los 205 contenidos A₂³: las reglas no prohíben la pareja d ligera, pero en ninguno se equilibran las cargas con todas las fuerzas de más rotas.

**3. Qué fijaría el número J (R9127 a R9134).**

J es el producto de masas que entra en las tres fuerzas. Para que sea una predicción, el equilibrio no debe dejarlo moverse. **Proteger al Higgs es justo lo que lo suelta:** una anomalía cuenta los campos neutros sobrantes módulo 3, y con los casos más sencillos sale 1, nunca 0. *Demostrado, con coeficientes generales.*

- La regla se cumple en 3445 de 3445 casos con el grupo oculto roto. Con parte de él entero, 12 de 5201 no cuadran. Parece ruido numérico, pero no se han repetido uno a uno.
> **Corregido (octava entrada).** Lo que sigue sobre el contenido 56 no vale: su materia ligera no es {2d, e}, y J no se puede calcular con control.

- **El candidato es el contenido 56:** 25 condiciones para 25 incógnitas, con las fuerzas en el sitio bueno. Conserva una fuerza U(1) que actúa como el isospín de la mano derecha, con tres neutrinos derechos. **No está resuelto, y J no está calculado.**

**4. Solo los quarks dobles como copias de los planos (R9180 a R9189).**

Era lo que quedaba vivo de la cota de copias. **Existe como lista de partículas**, en once clases, todas con hipercarga 17/3. Con la habitual, 5/3, no: lista completa. Antes de mirar escribimos qué cantidades juzgarían la idea:

| reservado | resultado en la clase 213, la más limpia |
|---|---|
| charm/top | falla: el Higgs que sale ligero solo no da charm hasta siete campos |
| bottom/top | cuadra en orden de magnitud |
| V_cb | sin explicar: es un cociente que se elige |
| V_us | no lo da: cero hasta siete campos |

**Y las tres fuerzas no se juntan** con cargas enteras: haría falta una pareja Q de más, y aquí no hay. Con partículas de carga fraccionaria pueden cuadrar (clases 216 y 221), pero el charm se retrasa. Solo se ha mirado el giro de orden 3 igual por los dos lados.

**5. Elegidos contra reproducidos.**

| | elegidos | reproducidos sin haberlos usado |
|---|---|---|
| cuatro contra ocho dimensiones | orden del giro, un lazo, dilatón aparte | ninguna medida: compara mundos |
| clase 213 | una Q por plano, hipercarga 17/3, 2 líneas | 1 de 4, en orden de magnitud |
| contenido 56 | la materia ligera y el U(1) entero | ninguno todavía |

**Cómo se sigue.** Hallar la masa de los (9, 9) lejos de su punto y mirar el giro de 1/6 en ocho dimensiones: es lo que puede tumbar o reforzar la comparación. Resolver el contenido 56 y calcular J. En marcha, sin conclusiones aquí: `origin-19` (revisión de cuatro dimensiones y otros giros), `nosusy-e6` (sin supersimetría, con el lado izquierdo N(E₆⁴)) y `m15-balance`.

*Registro: 46 resultados nuestros (R9120 a R9134, R9180 a R9189 y R9220 a R9250, con huecos) y tres de Astra (R2415 a R2417). R9122 corrige la lectura de R9024 y R9025, R9125 completa R9031, y hay notas en otros once. Detalle técnico: secciones 335 a 338 de `notes/e6-transposition-331.md`.*

## 28 de diciembre de 2026 (sexta entrada) · Frente B: tres familias iguales no explican las cuatro dimensiones, y una cuerda sin supercompañeras se queda casi quieta

**La idea.** ¿Son «tres familias» y «cuatro dimensiones» el mismo hecho? Durante unas horas pareció que casi: hay una cota que, con tres copias idénticas, no deja pasar de cuatro dimensiones. **Pero la cota necesita una hipótesis que nadie ha observado, y sin ella hay una cuerda de ocho dimensiones con exactamente tres copias. No explica D = 4.** Aparte: ¿puede quedarse quieta una cuerda sin supersimetría cuando llegan las correcciones cuánticas? **Sus partículas, en algunos casos, sí; la intensidad de la cuerda, no.** **Sigue sin haber ningún vacío que sea nuestro universo.**

La cota tiene dos derivaciones y una revisión cruzada con Astra. Todo lo demás es de un autor y un código, sin revisión externa.

| | impuesto | deducido | contraejemplo que lo tumbaría |
|---|---|---|---|
| copias y dimensión | N fermiones de la misma mano, con las mismas cargas, y **toda su energía izquierda es carga** (p² = 2) | N × (D − 2) ≤ 8 | demostrado bajo hipótesis técnicas; sin p² = 2 se buscó y **se encontró** |
| sin supersimetría | cuatro dimensiones, un tercio de vuelta en los tres planos solo por la derecha, el punto E₆ del toro | las familias van de tres en tres | un número que no sea múltiplo de tres: ninguno entre 15 351; **fuera de ese punto sí existe** |
| media vuelta en ocho dimensiones | que se compense por el lado izquierdo | es consistente, y con orden 4 siempre hay taquión | uno sin taquión: lista completa a orden 4; a orden mayor queda abierto |

**1. Familias y dimensiones: la historia con su final (R2413 y R2414 de Astra; R9140 a R9149; R9160 a R9174).**

**El principio.** Tomamos varias copias idénticas de una partícula: ninguna carga las distingue, ni siquiera las ocultas. Si toda su energía por el lado izquierdo es carga, queda una cuenta muy corta. N copias juntas disponen de una energía N/2, y alinear sus espines cuesta N² (D − 2)/16. De ahí sale **N (D − 2) ≤ 8**. La primera derivación es nuestra; la demostración corta es de Astra. *Argumento físico: el cálculo es exacto, pero descansa en hipótesis de la teoría que no se han demostrado para cada cuerda.*

| dimensiones | copias de una mano, como mucho | materia fuera del multiplete de fuerza, con supersimetría |
|---:|---:|---:|
| 10 | 1 | 0 |
| 8 | 1 | 0 |
| 6 | 2 | 2 |
| 4 | 4 | 3 |

La tercera columna corrige la primera versión, que daba (10 − D)/2. Esa fórmula vale para los escalares. En diez y en ocho dimensiones el único fermión de ese tipo es el compañero de la fuerza, no materia.

**El medio.** Tres copias así piden 3 × (D − 2) ≤ 8, y en dimensión par eso es D ≤ 4. Si además la materia distingue izquierda de derecha, D = 4. Parecía el enlace que buscábamos.

**El final.** La hipótesis p² = 2 hace todo el trabajo, y **ninguna observación la enseña**. Si una parte de la energía no es carga, la cota desaparece:

- **En ocho dimensiones** hay una cuerda con tres copias iguales de una mano, sin taquiones a primer orden. La anomalía obliga a que sean exactamente tres. Es una cuerda ya publicada (arXiv:2406.00185); lo nuevo es leerla así. *Comprobado por código.*
- En seis dimensiones hay nueve y dieciséis copias. En cuatro, 27, y una cuenta algebraica que llega a 491.

Por tanto, **«tres familias iguales, luego cuatro dimensiones» queda descartado como deducción de lo que observamos.** El mejor argumento sigue siendo el de los quarks (R8300), y ese dice dónde caben, no elige.

**Las masas también apuntan en contra.** Si las tres familias enteras fueran esas copias, dos quarks pesarían lo mismo: 0, m, m. El charm pesaría como el top, y arreglarlo pide una corrección de media masa del top. *Demostrado con esas hipótesis.*

**Lo único que sigue vivo.** Que solo los dobletes de quarks (Q) sean copias de los tres planos, y los demás no. Ahí salen una familia pesada y dos ligeras, que se parece a lo medido, y una vía del protón se retrasa. Es una estructura sin modelo; se está buscando (`origin-16`), sin conclusiones aquí. Una fuerza que distinguiera familias la tumbaría.

> **Añadido (séptima entrada).** Buscada: existe como espectro con hipercarga 17/3 y no con 5/3. Las fuerzas no se juntan y el charm hay que ajustarlo (R9183 a R9187).

**Matiz sobre «dos y una».** Decíamos que la media vuelta que protege al Higgs separa las tres copias de los planos en dos y una. Eso pasa con la media vuelta de *un* plano. La de los tres a la vez las trata igual, y hay un ejemplo con tres familias de SO(10). Al integrar vimos su límite: dentro de la clase ya listada, al romper SO(10) esa media vuelta deja los quarks en múltiplos de seis (R8563), nunca tres.

**2. Sin supersimetría: el tercio de vuelta a un lazo (R9080 a R9091).**

Faltaba saber qué hace la primera corrección cuántica con los escalares de estas cuerdas. Ahora sus masas se calculan sin elegir ningún coeficiente.

- **Casi siempre algo cae.** De quince cuerdas calculadas, trece tienen algún escalar inestable.
- **No siempre.** En dos, la 1005 y la 1114, todos suben. No llevan las familias del Modelo Estándar: son laboratorios. Su energía es negativa y mueve el dilatón, el campo que fija la intensidad de la cuerda, así que tampoco son vacíos.
- **No hay una regla sencilla para el signo.** Propusimos una y un caso hecho para probarla la refutó.
- **Las familias van de tres en tres, pero solo en el punto E₆ del toro.** En el punto SU(3)³ hay una cuerda con índice 2. El tercio de vuelta está puesto por nosotros, así que esto no explica el tres.

**La cuerda 1159** tiene tres familias de SU(5) y, a un lazo, un punto donde ningún escalar cargado cae, **pero SU(5) se queda entero, las fuerzas fallan por 8,6 en 1/α y el dilatón sigue suelto**: no es nuestro universo.

**Corrección hecha al integrar.** El informe la llama mínimo «salvo el dilatón». No llega a tanto:

| 1159 | |
|---|---|
| comprobado | los nueve tipos de escalar sin masa, con sus tres copias; todas las direcciones donde las fuerzas no frenan (la energía sube); mover todas las masas ±8 |
| hallado ahora | **cuatro direcciones neutras siguen planas**: mezclan las tres copias del campo que se enciende |
| sin comprobar | el dilatón, dos lazos, otros mínimos y los términos cuárticos a un lazo; los campos encendidos no son pequeños (0,28 M_s² en total) |

**Al Modelo Estándar no se llega por aquí, de momento.** De 203 cuerdas con el color, la fuerza débil y tres familias de quarks, ninguna admite una hipercarga sencilla con tres familias completas. Con hipercargas que usan fuerzas ocultas, una da 193 soluciones, todas con cargas eléctricas fraccionarias y en una cuerda que cae sin límite. Nada protege además a un Higgs ligero. A favor: sin supercompañeras desaparecen las vías rápidas del protón. *Estimación.*

**3. La media vuelta también existe en ocho dimensiones (R9040 a R9047).**

El intercambio de planos tiene un equivalente con un solo plano: su media vuelta. Es consistente y distingue izquierda de derecha, así que exigirla no elige cuatro dimensiones. Con orden 4 siempre trae taquiones, en lista completa para tres casos. Con órdenes de 8 a 24 no hemos encontrado ninguna limpia, pero es una búsqueda corta: **abierto**. Y contar planos («las familias gastan uno, la protección otro») da dos, no tres, y ninguno de más si las copias son un triplete de una fuerza.

**4. Elegidos contra reproducidos.**

| | elegidos | reproducidos sin haberlos usado |
|---|---|---|
| cota de copias | que las cargas sean iguales, p² = 2 y el tres | ninguno |
| 1159 | orden del giro, ruptura, punto E₆, E₈ × E₈, y SU(5) con tres familias como filtro | ninguno; la lista reservada antes de buscar falla en las fuerzas y en las cargas fraccionarias |

**Cómo se sigue.** Buscar un modelo donde solo las Q sean copias de los planos y ver si su matriz de masas sale sin elegir números. Repetir la lista sin supersimetría con el lado izquierdo N(E₆⁴), pidiendo directamente el Modelo Estándar. En marcha, sin conclusiones aquí: `origin-16`, `relations-7` y `m15-balance`.

*Registro: 45 resultados nuestros (R9040 a R9047, R9080 a R9091, R9140 a R9149 y R9160 a R9174) y dos de Astra (R2413 y R2414). R9140 entra ya corregido por R9162, R9071 queda corregido por R9091, y hay notas en otros seis. Detalle técnico: secciones 332 a 334 de `notes/e6-transposition-331.md`.*

## 28 de diciembre de 2026 (quinta entrada) · Frente B: una relación entre masas y fuerzas que solo da un número si el vacío ayuda, y M15 pierde sus dos puntos

**La idea.** Cuatro preguntas. ¿Atan las masas, el Higgs y las fuerzas entre sí cuando hay supercompañeras? **Las cargas, sí y exactamente; los números medidos, solo si el vacío fija una cantidad que nuestros puntos guardados no fijan.** ¿Pueden los giros que intercambian planos unir la dimensión con las familias? **A primer orden cuántico, no.** ¿Está condenada la línea sin supersimetría por los acoplos de tres campos? **No.** ¿Aguantan los puntos B y D de M15 (3D9BBDB6B447) con los números calculados? **No: caen los dos.** **Sigue sin haber ningún vacío que sea nuestro universo.**

Cada cálculo es de un autor y un código, sin revisión externa.

| | impuesto | deducido | contraejemplo que lo tumbaría |
|---|---|---|---|
| masas y fuerzas | supersimetría, cargas U(1) exactas, un axión que actúa igual en las tres fuerzas | un producto J de masas es neutro, y las fuerzas dicen cuánto vale | un modelo donde J sea libre: buscado y **encontrado** |
| protón y familias | una simetría de orden 3, una pareja d protegida, una clase por tipo de materia | si las familias son múltiplo de tres, dos vías del protón quedan cerradas solas | un caso con tres familias y una vía abierta: 432 de 432 seguros. Pero 2 y 4 familias también tienen casos seguros |
| origen | un giro cualquiera de la red, también con intercambio | el tamaño de un plano y las familias salen de sumandos distintos | demostrado; además 360 pares de M1 y SU(3)⁷, ninguno falla |
| sin supersimetría | que el giro sirva sea cual sea el lado izquierdo | en cuatro dimensiones o más solo queda el giro de orden 3 en los tres planos | demostrado dentro de esas condiciones |
| M15 | cargas, 51 campos, 166 productos sorteados | B y D no se sostienen | un cero vecino con la serie ordenada: solo buscado cerca |

**1. Masas, Higgs y fuerzas con supercompañeras (R9020 a R9032).**

Los estados de la cuerda llevan cargas, y las anomalías obligan a que se compensen. De ahí sale que un producto concreto, **J**, no tiene carga: la masa μ del Higgs, por las masas de los leptones, dividido por las de los quarks down, y corregido por las parejas de más. Como J no tiene carga, puede ser un número fijo. Y las tres fuerzas medidas dicen cuánto debería valer.

- **Lo exacto:** la cuenta de cargas. *Demostrada; comprobada en fracciones con 300 juegos de cargas.* El núcleo es de Nir (hep-ph/9504312).
- **El número:** suponiendo J = 1, sale α₃(M_Z) = 0,119 a 0,129, con error 0,009, para supercompañeras de 1 a 3 TeV (medido: 0,118), **pero J = 1 es una suposición, existe un contraejemplo con J libre y la comparación no era ciega: ya sabíamos que saldría cerca.** A 10 TeV el valor medido queda fuera del error.
- **Por qué no es una predicción.** J solo es un número fijo si el vacío no deja mover ninguna combinación neutra de campos. Los conjuntos guardados dejan entre 13 y 18. En los seis puntos que nunca se ajustaron a las fuerzas J sale menor de lo que piden, y en M15 cambia hasta en 26 unidades de logaritmo al mover el punto.
- **Aviso al integrar.** Cinco de esos seis puntos son los de M15 que ya habían caído con los números calculados (R8804). Valen como ejemplo de la cuenta, no como vacíos. El contraejemplo limpio es un modelo de campos, con todas las anomalías intactas.
- **Con hipercarga 17/3** la cuenta de cargas se cumple en 38 de 38 casos, pero las masas empujan en sentido contrario al que piden las fuerzas.

> **Corrección (séptima entrada).** Ese tres es el orden de la simetría, no una cuenta de familias (R9122). Y con una pareja d ligera el orden 3 no se impone: se deduce (R9121). El barrido es ya una demostración, y están mirados los 205 contenidos.

**El protón y el número tres.** Aquí las hipótesis importan. Se impone una simetría de orden 3 que protege a la vez al Higgs y a una pareja extra de tipo d, con una sola clase para cada tipo de materia, las masas de quarks, leptones y neutrinos permitidas y un solo axión. Entonces, con n familias:

| familias | combinaciones | seguras del todo |
|---:|---:|---:|
| 1 | 174 | 0 |
| 2 | 270 | 48 |
| **3** | **432** | **432** |
| 4 | 270 | 96 |
| 5 | 174 | 0 |
| 6 | 648 | 648 |

- *Demostrado*, en los dos sentidos y para cualquier n: las dos vías principales (las de dimensión 5) quedan prohibidas en todas las combinaciones si y solo si 3 divide a n.
- *Solo barrido*, con grupos cíclicos hasta Z₂₇ y de 1 a 6 familias: las demás vías.
- **No explica que haya tres familias.** El orden 3 está puesto, seis familias también pasan y con 2 y 4 hay casos seguros. Si la pareja ligera es de tipo Q, la regla se invierte.
- **Ningún modelo nuestro la tiene todavía.** En 184 de los 205 contenidos A₂³ no aparece la pareja d; faltan 21, M1 entre ellos.

**2. Origen: el intercambio de planos (R9000 a R9010).**

Era el hueco que dejó la entrada anterior, y la intuición de la que partió esta línea.

- **Cerrado a un lazo.** También con intercambio, y en cualquier dimensión, lo que mueve el tamaño de un plano y lo que cuenta las familias son sumandos distintos. *Demostrado.*
- **El plano de nuestro espacio-tiempo no se puede intercambiar con uno interno**, salvo que se cierre en un toro. *Demostrado.* Contar los cuatro planos como iguales sigue valiendo para los osciladores, no como simetría.
- **M1 y SU(3)⁷ tienen caminos que abren dimensiones** sin romper el intercambio. En M1 llevan a seis dimensiones. *Las cuerdas del final están calculadas; que el camino acabe en ellas es un argumento físico. No se ha comprobado que esos caminos quepan en el vacío real de M1.*
- **Lo que queda en pie, con condiciones.** Intercambiar dos bloques duplica una longitud, y hay direcciones que por eso no abren nunca su plano: 2 no se puede escribir como a² − ab + b². Es exacto, pero vale para una clase de campos, no para la cuerda entera, y no elige cuatro dimensiones.

**3. Sin supersimetría (R9060 a R9071).**

Un acoplo de tres campos es como estar en una ladera: siempre hay una dirección cuesta abajo.

> **Añadido (sexta entrada).** Las masas a un lazo que aquí faltan ya están calculadas: en dos cuerdas todos los escalares suben, y ninguna es el Modelo Estándar (R9082).

- **No son obligatorios.** Hay cuerdas de cuatro dimensiones sin supersimetría, sin taquiones y sin esos acoplos. No contienen el Modelo Estándar: prueban que existen.
- **Un giro lo garantiza en los sectores que él mismo crea:** un tercio de vuelta en los tres planos, solo en el lado derecho. El sector sin girar depende del resto de la cuerda; en las construidas no da problemas. Ahí, a nivel árbol, la energía es la de una cuerda con supersimetría. **No es un vacío:** a un lazo la energía es positiva y nada fija el dilatón. Faltan las masas a un lazo.
- **610, 607 y 2532.** Sus puntos racionales no son vacíos: tienen 9496, 9432 y 1272 de esos acoplos permitidos. El 610 en su otra región sigue **abierto**: ahí no hay ninguno en un punto genérico, y el siguiente término es casi nulo (−0,032), aunque a un lazo solo se conocen puntos de silla. El 607 queda apartado. El 2532 no es un vacío en ninguna de sus regiones estudiadas.
- **Matiz a R6103.** Decíamos «en ningún punto de la región». En el 610 y el 607 puede haber lugares delgados donde un campo se haga ligero y el argumento falle; en el 2532 no se ha mirado.

**4. M15: dos puntos fuera y un número mal planteado (R8940 a R8950).**

- **B y D, descartados.** Los presentamos como los puntos con protón y fuerzas a la vez. Con los coeficientes calculados la peor ecuación falla en un 66 % y un 44 %. Cerca hay otros ceros, con la serie descontrolada: en B se pierde el protón y en D las fuerzas.
- **Corrección: «un cociente de 67 o más».** Dijimos que cuatro números sin calcular decidían si M15 encajaba. Dos son **cero exacto**, así que el cociente es 0 y ese arreglo es imposible. Quedan otros dos productos por probar, y hay que rehacer la búsqueda con la lista limpia.
- **El cero ordenado aguanta.** Con los catorce productos que mandaban de siete y ocho campos ya calculados se mueve y sigue en pie. Pero depende de 166 productos sorteados, y todo lo reservado falla: fuerzas por 4,1, una pareja d a 1,3·10⁸ GeV, el protón muy por debajo del límite.
- **La ley de tamaños exagera.** Lo calculado mide 0,45, 0,15 y 0,06 veces lo supuesto, con cinco, seis y siete campos. Es buena señal para que la serie se apague.
- **De dónde salen los ceros.** El que más pesaba sale de nuestra regla de coeficientes y, aparte, de integrales independientes. Los dos del cociente no usan ninguna de las dos cosas: hay maneras de ordenar los campos en las que no queda ningún término permitido.

**5. Elegidos contra reproducidos.**

| | elegidos | reproducidos sin haberlos usado |
|---|---|---|
| J = 1 | escala de las supercompañeras, μ, intensidad de la cuerda, y J = 1 | α₃, sin ser ciega |
| cero ordenado de M15 | 166 productos, 10 direcciones y la intensidad de la cuerda | ninguno |

**Cómo se sigue.** Decidir si los contenidos A₂³ prohíben la pareja d ligera o solo no la han mostrado, y buscar un conjunto de campos con una única combinación neutra: ahí J sería un número y la relación, una prueba de verdad. En marcha, sin conclusiones aquí: el origen (`origin-13`), el giro de orden 3 sin supersimetría (`nosusy-z3`) y las otras maneras de equilibrar M15 (`m15-balance`).

*Registro: 47 resultados nuevos (R8940 a R8950, R9000 a R9010, R9020 a R9032 y R9060 a R9071). R8703 y R8706 quedan sustituidos, R8886 corregido, y hay notas en otros 19. Detalle técnico: secciones 328 a 331 de `notes/e6-transposition-331.md`.*

## 28 de diciembre de 2026 (cuarta entrada) · Frente B: un criterio que parecía elegir cuatro dimensiones no lo hace, y las masas ponen una condición a las fuerzas

**La idea.** Esta tanda prueba tres cosas. Si un criterio sobre los planos internos, que nunca menciona la dimensión, puede elegir cuatro: **no puede**. Si las masas de quarks y leptones dicen algo de cómo se juntan las fuerzas cuando no hay supercompañeras: **sí, y a veces lo prohíben**. Y si M15 (3D9BBDB6B447) falla por el punto elegido o por sí mismo: **las masas ligeras, por el punto; el conjunto no lo hemos conseguido, y no sabemos si se puede**. **Sigue sin haber ningún vacío que sea nuestro universo.**

> **Corrección (28 de diciembre, quinta entrada).** El «cociente de 67 o más» del apartado 3 vale 0: dos de los cuatro números son cero exacto (R8949). El intercambio de planos ya está mirado y tampoco une tamaño y familias (R9000).

Cada cálculo es de un autor y un código, sin revisión externa.

| | impuesto | deducido | contraejemplo que lo tumbaría |
|---|---|---|---|
| dimensiones | un tipo de cuerda (lado derecho de piezas de orden 3); la dimensión queda libre | «ningún grupo de campos abre un plano por sí solo» deja solo D = 4, pero varios grupos juntos sí abren dimensiones | buscado y encontrado: tres cuerdas de tres |
| masas y fuerzas | sin supercompañeras, un solo axión que actúa igual sobre las tres fuerzas, hipercarga 5/3 y tres familias | con una simetría U(1) y un solo signo, las fuerzas no se juntan | otra hipercarga: con 1,20 a 1,23 sí |
| M15 | sus cargas y una ley supuesta para el tamaño de los números | las piezas caben por separado y no se han encontrado juntas | un punto que lo cumpla todo: buscado dos horas, no sale |

**1. Dimensiones: un criterio, una objeción y el final (R8900 a R8915, R8960 a R8970, R8980 a R8991).**

La pregunta era si la materia que distingue izquierda de derecha impide que los planos internos crezcan. Si solo lo impidiera en cuatro dimensiones, tendríamos una explicación.

- **El criterio.** Miramos los campos por grupos y llamamos «cerrada por clase» a la cuerda en la que ningún grupo abre un plano por sí solo. Sin taquiones y con materia que distingue manos, en ocho dimensiones siempre hay un grupo que lo abre; en cuatro existen cuerdas cerradas. Nada de eso menciona el cuatro.
- **La objeción, de Astra (R2411, R2412).** Mirar cada grupo por separado no basta. Construyó por su cuenta un camino que mezcla grupos y respeta las ecuaciones.
- **El final.** Buscamos caminos así y los hay en las tres cuerdas de cuatro dimensiones que tenemos de este tipo. Al fondo aparece una dimensión más. En una de ellas hay dos caminos independientes y se llega a seis dimensiones. *Las cuerdas del final están calculadas con enteros exactos; que el camino acabe de verdad en ellas es un argumento físico con buen apoyo numérico, no una prueba.*

Así que el criterio describe cómo escribimos la cuerda, no su física, y **no elige cuatro dimensiones**. En cuatro dimensiones la apertura está escondida, no prohibida.

Lo que queda:

- **Una demostración con límites claros.** A primer orden cuántico, lo que empuja el tamaño de un plano y lo que cuenta las familias salen de términos distintos de la suma, en cualquier dimensión. Vale si cada giro mueve los planos uno a uno. **No cubre los giros que intercambian planos**, como los de M1 y SU(3)⁷. Ese hueco se está mirando (`origin-12`).
- **Una pista.** La única cuerda sin supersimetría de las tres es inestable antes de poder preguntarle nada: tres de sus campos se acoplan directamente y aparece un taquión. En ocho dimensiones eso no puede pasar. No sabemos si en menos dimensiones es obligatorio.
- **Una deuda pagada.** La cuerda de ocho dimensiones con SU(9) × SU(9), que usamos desde el 27 de diciembre, ya estaba publicada en 2024 (arXiv:2406.00185).

**2. Masas y fuerzas sin supercompañeras (R8920 a R8930).**

Las cargas que deciden cuánto pesa cada partícula tienen que cancelar las anomalías, y eso ata las parejas de más a las familias conocidas.

- **Un solo signo, imposible con U(1).** Si todas las masas usan el campo con el mismo signo, el empuje total de las parejas de más sobre las fuerzas vale −1. Las fuerzas piden +118. No depende de cuántas parejas haya. *Demostrada la relación; calculados los números.*
- **Aviso al integrar.** El informe extendía esa prohibición a las simetrías de restos (Z_N), y no vale: ahí la cuenta solo se cumple salvo múltiplos de N. Una de sus propias soluciones, con N = 8, tiene todo del mismo signo.
- **Hay salida, elegida a mano.** Con N = 12 salen a la vez las nueve masas, las tres mezclas de quarks y las fuerzas, cada cosa dentro de un factor 3. Los enteros se eligieron mirando los datos: **no es una predicción**. Con el tamaño fijado solo por las masas, las fuerzas fallan entre 0,5 y 1,3 (pedimos 0,4).
- **En nuestras cuerdas no ocurre.** De los 39 espectros Z₆-I guardados que cerraban con masas libres, **ninguno** cierra con las masas que les dan sus reglas.

Con supercompañeras la misma cuenta se queda cerca. Se está estudiando (`relations-6`) y no sacamos conclusiones.

**3. M15: qué falla por el punto y qué no encaja (R8880 a R8889).**

Aquí solo se calculan tamaños, sin resolver las ecuaciones.

- **Por el punto:** hay tamaños de los campos que dan las nueve masas y un neutrino razonable. El modelo no lo prohíbe.
- **No se han encontrado juntas** las fuerzas, la mezcla V_cb entre la segunda y la tercera familia, y el equilibrio de dos ecuaciones. Las fuerzas necesitan un producto de campos que a la vez descompensa una ecuación. Arreglarlo pide que cuatro números sin calcular den un cociente de 67 o más; la ley supuesta da 6,7. Es una búsqueda sin éxito, no una prohibición.
- **No predice ninguna masa ligera.** Son 51 tamaños para 9 medidas. De los ocho cocientes que se guardaron sin usar, no acierta ninguno.
- **Ningún punto aguanta quieto.** Al añadir productos más largos sin mover nada, los cuatro puntos probados dejan de cumplir.

**4. Elegidos contra reproducidos.**

| | elegidos | reproducidos sin haberlos usado |
|---|---|---|
| masas y fuerzas con Z₁₂ | N, unas quince cargas, las parejas, el tamaño del campo, la intensidad de la cuerda | ninguno |
| M15 en tamaños | 51 tamaños, 37 tras el equilibrio de cargas | ninguno de ocho |

**Cómo se sigue.** Calcular los cuatro números de M15 que deciden el choque. En marcha, sin conclusiones aquí: los giros que intercambian planos (`origin-12`), la relación con supercompañeras (`relations-6`) y los productos de siete y ocho campos de M15 (`m15-degree78`).

*Registro: 60 resultados nuevos (R8880 a R8889, R8900 a R8915, R8920 a R8930, R8960 a R8970 y R8980 a R8991), uno de ellos ya sustituido (R8962 por R8980), y notas en 12 anteriores. Detalle técnico: secciones 323 a 327 de `notes/e6-transposition-331.md`.*

## 28 de diciembre de 2026 (tercera entrada) · Frente B: cargas enteras y Higgs protegido van juntos, y M15 deja de ser candidato

**La idea.** Desde hoy el objetivo se formula así: buscar un solo objeto cuya coherencia ate a la vez la dimensión del espacio-tiempo, las familias, las cargas y las simetrías de las masas. Por eso cada informe separa ya qué se impone, qué se deduce y qué contraejemplo lo tumbaría. Esta tanda ata dos de esas piezas, las cargas y el Higgs, con condiciones. También retira cosas que habíamos dicho de M15 (3D9BBDB6B447) y del 2532. **Sigue sin haber ningún vacío que sea nuestro universo.**

Cada cálculo es de un autor, sin revisión externa.

| | impuesto | deducido | contraejemplo que lo tumbaría |
|---|---|---|---|
| origen | cuatro dimensiones, cuerda E₈ × E₈, color y fuerza débil de nivel 1, cargas enteras, tres familias | hipercarga 17/3 o más; Higgs siempre protegido si existe la simetría que cambia de signo W | cargas enteras con la masa del Higgs permitida: buscado, no sale |
| 2532 | un solo tamaño para todos los campos, números de orden uno | ningún tamaño junta las fuerzas | un tamaño con fallo menor de 0,4: buscado, no sale |
| M15 | cuatro dimensiones, supersimetría, tamaños internos a mano, 159 productos sorteados | cortando a nueve campos no hay equilibrio fiable; con todos, sí | una regla que anule los productos que mandan: buscada en parte |

**1. Por qué aparecía 17/3 (R8720 a R8733).**

k_Y mide cuánto pesa la hipercarga frente a las otras fuerzas. La gran unificación clásica da 5/3, y nuestros modelos con familias y Higgs protegido daban siempre 17/3.

- **Sale de las cargas enteras.** Si toda partícula de la cuerda tiene carga eléctrica entera (contando aparte el color de los quarks), k_Y = 2L − 7/3, con L un número par. Con L = 2 sale 5/3, pero queda una fuerza de más de tipo SU(5) que nada rompe. El siguiente es L = 4: 17/3. *Demostrado.* **Esta parte ya la teníamos registrada desde el 18 de diciembre (R2061)**; el informe no lo decía.
- **Lo nuevo es el enlace con el Higgs.** Con cargas enteras, tres familias exactas y anomalías que se cancelan como pide la cuerda, la simetría que cambia W de signo prohíbe siempre la masa directa del Higgs. *Demostrado con esas condiciones.* Que la simetría exista es una elección.
- **Al revés no vale.** Pedir solo la protección no obliga a 17/3: hay nueve elecciones con otra k_Y, aunque ninguna llega a un vacío limpio. *Comprobado por código.*
- **El precio.** Con 17/3 hace falta una pareja Q de más muy ligera y una cuerda fuertemente acoplada (α de 0,2 a 0,3). Ahí la cuenta a primer orden deja de ser fiable. Sin esa pareja las fuerzas fallan por 5,3 o más.
- **No eran nueve modelos.** Terminadas las búsquedas cortadas, son al menos 36 espectros. Trece tienen la pareja Q y quedan en reserva; los demás, apartados por las fuerzas.

Nada de esto explica por qué hay cuatro dimensiones.

**Lo de Astra (R2405 a R2410), a su nombre.** Astra estudia si una simetría puede fijar el tamaño del plano que da las tres familias. Los giros dejan tres tamaños libres. Fijar uno cambiando momento por enrollamiento distingue las tres copias; para que los quarks se mezclen como se mide hacen falta al menos dos parejas Q de más. Solo dos modelos hermanos, los 314, las tienen, y los dos fallan. Ese fallo vale **solo dentro de las listas de campos encendidos que estaban guardadas**; con otros campos sigue abierto.

**2. Sin supercompañeras: el 2532 tampoco (R8860 a R8869).**

La pregunta era si sus reglas ponen por sí solas la masa ligera que piden las fuerzas. **Sí la ponen, y no sirve.** Con los campos a 0,007 de la escala de la cuerda, la pareja Q y el octeto de color caen a 10⁹ GeV. Pero la misma regla baja a sus compañeros, que los cancelan casi del todo.

- Con un solo tamaño para todos los campos, el fallo es de 5,9 o más; con números entre 1/3 y 3, de 4,6 o más.
- **Corrección (R8848):** dimos por atados el octeto y un triplete débil. No lo están.
- **Queda una criba útil:** dos cuentas con enteros dicen si un modelo puede juntar las fuerzas con un solo tamaño, sin elegirlo. No es una prohibición: hay contenidos que la pasan.

**3. M15: primer punto con la serie bajo control, y correcciones (R8800 a R8809).**

Hay un equilibrio de M15 con sus 28 ecuaciones en el que los términos largos por fin se apagan, pero 159 de los 188 productos que mandan en él son sorteados, las fuerzas fallan por unas 4 unidades y una pareja de quarks d queda en 7·10⁷ GeV. Esas dos cantidades no se usaron al buscarlo: eran la prueba, y falla. No reproduce nada medido.

Lo bueno es que no depende de un sorteo afortunado: aguanta 60 variaciones de 60 de todos los números sorteados a la vez.

**Lo que retiramos:**

- **Los cinco puntos A a E del 27 de diciembre** (décima entrada) los presentamos como equilibrios con todas las ecuaciones. Con los números calculados después, ninguno las cumple (R8804).
- **Los puntos B y D de la entrada anterior** son otros, aunque compartan letras. Los llamamos equilibrios completos; lo eran de una suma cortada y con números sorteados. Ahora se sabe que cortando a nueve campos o menos no puede haber un equilibrio fiable (R8801). No se han vuelto a resolver con los números calculados. *(Quinta entrada: ya se ha hecho, y caen; R8940.)*
- **M15 pasa de candidato a abierto**, como laboratorio.

**4. Elegidos contra reproducidos.**

| | elegidos o impuestos | reproducidos |
|---|---|---|
| modelos con 17/3 | modelo, simetría, campos encendidos, masas de las parejas | ninguna cantidad medida; las fuerzas son dato |
| 2532 | tamaño de los campos, cuáles se encienden, mezcla de Higgs, intensidad de la cuerda | el orden de magnitud de top, bottom y tau; uno de ellos fija el tamaño |
| M15, punto nuevo | 159 productos, el lugar en diez direcciones libres, la intensidad de la cuerda | ninguna |

**Cómo se sigue.** Calcular los once productos de M15 de siete y ocho campos que mandan y sí se saben calcular. En marcha, sin conclusiones aquí: el origen (`origin-9`), las relaciones entre masas (`relations-5`) y los sabores de M15 (`m15-flavour`).

*Registro: 34 resultados nuevos (R8720 a R8733, R8800 a R8809 y R8860 a R8869) y correcciones o notas en 16 anteriores. Detalle técnico: secciones 319 a 322 de `notes/e6-transposition-331.md`.*

## 28 de diciembre de 2026 (segunda entrada) · Frente B: M15 junta protón y fuerzas en un mismo punto, todavía sin control

> **Corrección (28 de diciembre, tercera entrada).** B y D no son equilibrios completos de M15: lo son de una suma cortada y con números sorteados. Cortando a nueve campos o menos no puede haber un equilibrio fiable (R8801). M15 ya no es candidato. Y en el 2532 el octeto y el triplete no van atados (R8869).
>
> **Segunda corrección (quinta entrada).** **B y D quedan descartados:** con los números calculados no cumplen las ecuaciones, y los ceros cercanos pierden el protón o las fuerzas (R8940).

**La idea.** Por primera vez un equilibrio completo de M15 (3D9BBDB6B447) tiene en el mismo punto el protón y las tres fuerzas dentro de los límites, pero esos límites se impusieron al buscarlo, los números desde los términos de cinco campos son sorteados y la serie de términos no se apaga. Es un punto ajustado, no una predicción. Aparte, hemos mirado qué pasa sin supercompañeras: el protón se vuelve fácil, las fuerzas difíciles, y lo que ataba las dos cosas desaparece. **Sigue sin haber ningún vacío que sea nuestro universo.**

Cada cálculo es de un autor, sin revisión externa.

**1. M15: qué se ha conseguido y qué falla (R8700 a R8713).**

W es la función de la que salen las masas: una suma de términos con cada vez más campos. Aquí se corta a nueve campos (punto B) o a diez (punto D).

| | punto B | punto D |
|---|---|---|
| sus 28 ecuaciones | se cumplen | se cumplen |
| fallo de las tres fuerzas en 1/α (pedimos menos de 0,5) | 0,30 | 0,30 |
| protón, por las parejas d pesadas | justo en el límite medido, **sin margen** | justo en el límite, sin margen |
| protón, por la pareja Q de más | 7·10³⁷ años: pasa | 6·10³⁶ años: pasa |
| masa de las supercompañeras, dejada libre | 8·10⁷ GeV | 3·10⁸ GeV |
| peso de los dos últimos grados en cada ecuación | **50 %** | **45 %** |
| quark bottom y neutrinos | **mal** | **mal** |

*Es un cálculo con código, a primer orden en las fuerzas.* Lo que hay que saber para no leerlo de más:

- **La serie no está controlada.** En los puntos que cumplen fuerzas y protón, o casi, los dos últimos grados aportan del 45 al 68 %. Al añadir un grado, las fuerzas vuelven a fallar entre 1,1 y 2,5 y hay que mover el punto otra vez.
- **Donde los términos se ordenan mejor, no llega.** El mejor punto falla por 1,27. Es una búsqueda sin éxito, no una prueba de que no se pueda. Las cargas dan un obstáculo parcial, no una prohibición.
- **No está nuestro mundo.** En B el quark bottom sale con un acoplo de 1,6. El segundo y el primer quark up salen unas 40 y 100 veces grandes. El neutrino más pesado da 6·10⁻⁵ eV, y hacen falta unos 0,05.
- **El Higgs también protesta.** Con esas supercompañeras pide un bottom mucho más ligero que el top.
- **Con supercompañeras a 10 TeV, B falla por 4,0.**

Lo que sí enseña: en M15 las fuerzas y el protón no se excluyen, al menos en esta versión recortada. Queda sitio para moverse, diez direcciones complejas libres.

**2. Sin supercompañeras (R8840 a R8855).**

La relación entre masas, protón y fuerzas era esta: para juntar las fuerzas hacían falta parejas d ligeras, y esas parejas rompen el protón. Sin supercompañeras cambia así:

| | con supercompañeras | sin ellas |
|---|---|---|
| protón | difícil: varias vías | **más fácil**: solo lo rompe un escalar de tipo d, y le basta con pesar 1,7·10¹⁵ GeV (*estimación*) |
| fuerzas | hay que corregir 38 unidades | **más difícil**: 78, y cada pareja ayuda 2/3 de lo que ayudaba |
| lazo entre las dos | sí | **desaparece**: la materia ligera son fermiones, y no rompen el protón |

Los números enteros de la relación son los mismos; cambian el objetivo y el peso de cada pareja. Esa regla ya la publicaron Giudice y Romanino en 2004.

- **El 610 no pasa** en su zona sin taquiones, si sus partículas de más pesan parecido dentro de cada grupo. Vienen en grupos completos que empujan las tres fuerzas por igual. Faltan 8,6, como si no estuvieran.
- **El 2532 cierra las fuerzas, con masas elegidas.** Una de tres (la pareja Q, el octeto con un triplete débil, o el otro triplete) tiene que rondar los 10⁹ GeV o menos. Son cuatro números elegidos para tres medidos: no hay predicción. Su problema anterior, escalares con color que quieren encenderse, sigue ahí.
- **P y P3 fallan por 8,0 y P2 por 2,7**, solo con fermiones.

**El precio no está pagado.** El Higgs ligero es un ajuste de una parte en 10³¹. No conocemos ningún equilibrio quieto en estos modelos; en 40 de los 45 espectros de la clase Z₆-I eso es una estimación. Y a la escala de la cuerda el autoacoplo del Higgs sale −0,012 con el Modelo Estándar solo: el Higgs tendría que ser una mezcla casi igual de dos, y nada de lo calculado lo obliga.

**3. Dos comprobaciones antes de registrar.**

- **La masa del Higgs en M15 estaba calculada con fórmulas escritas de memoria.** Las hemos comparado con el programa de la entrada del 27 de diciembre, contrastado con un artículo. Lo escrito es correcto, pero faltaban términos pequeños. Para B, tan β pasa de 1,6 a 1,7. Una frase era falsa: a 10¹⁰ GeV sí hay solución. La conclusión sobre el bottom no cambia.
- **Los números corregidos de seis campos** (la fracción falsa del 27 de diciembre) no entran en B ni en D, donde todo desde cinco campos es sorteado. Ponerlos movería los puntos. **No se han vuelto a resolver.**

**4. Elegidos contra reproducidos.**

| | elegidos, ajustados o impuestos | reproducidos |
|---|---|---|
| M15, puntos B y D | contenido, simetría, 51 campos, la masa de las supercompañeras y 20 direcciones reales; protón, fuerzas y top, impuestos | ninguna cantidad medida |
| 2532 | tres masas y la intensidad de la cuerda | ninguna; tres fuerzas ajustadas |

**Cómo se sigue.** Poner en M15 los números verdaderos de cinco y seis campos y repetir el camino, pidiendo desde el principio un bottom ligero y que los últimos grados pesen menos de un cuarto. En marcha, sin conclusiones aquí: M15 con sus números exactos, las masas del 2532 y las fuerzas de los nueve modelos de orden 6.

*Registro: 30 resultados nuevos (R8700 a R8713 y R8840 a R8855) y notas en nueve anteriores. Detalle técnico: secciones 315 a 318 de `notes/e6-transposition-331.md`.*

## 28 de diciembre de 2026 (primera entrada) · Frente B: la pista de la fuerza oculta cae, y la razón es una regla

**La idea.** La entrada anterior dejó una pista: una fuerza oculta de tipo SU(3) daría ella sola unas supercompañeras de unos 10⁹ GeV, justo donde las quieren las otras fuerzas. **Esa pista cae.** Suponía que toda la materia de esa fuerza era pesada, y la misma simetría que protege al Higgs y al protón lo impide. Con lo que queda ligero, la escala baja a entre 10⁴ y 10⁷ GeV. **Sigue sin haber ningún vacío que sea nuestro universo.**

Cada cálculo es de un autor, sin revisión externa.

**1. Qué se corrige (R8750).**

- **No son cinco modelos, sino tres.** En 16379E18B17C la SU(3) lleva hipercarga, así que no es oculta. En D5399B351EE1, si se conserva esa fuerza, quedan sin masa tres antiquarks d y tres dobletes de Higgs. Esto último lo hemos visto al integrar.
- **Y en los tres la cuenta partía de dos supuestos prohibidos:** materia oculta toda pesada y una constante puesta a mano en W, la función de la que salen las masas. Con la pareja Q ligera no se puede tener ninguna de las dos cosas.

Que las fuerzas y el Higgs quepan juntos hacia 10⁹ GeV se mantiene, como compatibilidad. Lo que se pierde es una explicación de por qué esa escala.

**2. La regla que hay detrás (R8780, R8781, R8820 a R8824).**

Cada fuerza tiene un número entero, C. Se parte del número de colores y se resta uno por cada pareja de su materia que W no puede hacer pesada, o dos si está todavía más protegida. La simetría que protege al Higgs y al protón obliga a que los números de todas las fuerzas encajen, salvo múltiplos de tres:

**2 × C de la oculta = C del color + un múltiplo de 3**

- La pareja Q ligera deja el color en 3 − 2 = 1. La oculta necesita entonces C = 2, 5, 8…
- Una SU(3) parte de 3. **No puede quedarse en 3: siempre conserva al menos una pareja ligera.**
- El mismo número fija cuánto baja la escala. Si x es la inversa de la intensidad de la cuerda, m_S cae como e^(−2πx/C) (para una oculta de nivel 1, el más simple).

Está *demostrado con dos cuentas distintas de la misma línea* y *comprobado con enteros* en 52 modelos. El paso a m_S es una *estimación*. **La idea no es nuestra:** Lee, Raby, Ratz y colaboradores ligaron en 2011 una simetría de este tipo, de orden 4, con la fuerza oculta (arXiv:1102.3595). Nosotros añadimos las parejas ligeras y la aplicación a nuestros modelos.

**3. La cadena no se cierra (R8825 a R8829).**

La esperanza era encadenarlo todo: la protección fija la fuerza oculta, esta fija las supercompañeras, y ellas juntan las fuerzas. **En esta clase de modelos falta un número, y hay que elegirlo.**

| paso | resultado |
|---|---|
| protección → fuerza oculta | se cumple: con la Q ligera, C = 2 en todas las disponibles de nivel 1 |
| fuerza oculta → supercompañeras | a medias: da m_S si se conoce x, y m_S cambia unas 23 veces si x cambia en 1 |
| fijar x con dos fuerzas ocultas | no: las dos caen igual y no se equilibran a una escala útil |
| supercompañeras → fuerzas juntas | no, en los cuatro modelos que pasan las cuentas de enteros, con las masas que dan sus campos (*estimación*) |

**A qué se aplica:** modelos A₂³ con la protección de orden 3, una pareja Q ligera y campos encendidos que respetan esa simetría. **Con qué supuestos:** las compañeras pesan lo que el gravitino, los números desconocidos son de orden uno y las fuerzas se calculan a primer orden.

**Qué no se ha mirado:**

- las simetrías se han recorrido en 224 modelos de 838, con dos parejas ligeras como mucho; de cinco no conocemos el grupo oculto;
- tres listas con un leptón doble y un electrón ligeros;
- fijar x por otra vía, o romper la simetría.

**Queda una puerta:** una SU(5) oculta. Su C = 5 cumple la regla sin materia ligera. Solo la tienen dos modelos, 5795984B7C04 y 864CF24FB595, y en ninguno hemos hallado la protección buena con una Q.

**4. Qué tienen M19 y M18.**

M19 es 1AC4FB002B50, nuevo en esta historia. M18 es 774B35277CC6.

| | M19 | M18 |
|---|---|---|
| fuerza oculta conservada | SU(3), con una pareja ligera | SU(2), sin materia ligera |
| incógnitas de sobra | 9 | 4 |
| tres familias con masa permitida | sí | sí |
| materia de más | todo pesado salvo la Q y la pareja oculta | todo pesado salvo la Q |
| equilibrio con esa fuerza conservada | sí, con sus 32 ecuaciones | sin buscar |
| fallo de las fuerzas con su propia escala | **4,6 a 4,7** en el punto seguido | **10 o más** (*estimación*) |

Harían falta unas décimas. En M19 el equilibrio se sigue hasta términos de nueve campos, pero solo los tamaños de los términos de tres son verdaderos: **lo demás es sorteado**, y la serie no se apaga. El protón aguanta en 5 de los 12 puntos finales. El quark b sale demasiado acoplado para la masa medida del Higgs. Elegir m_S a mano tampoco lo arregla: el mejor fallo es 2,0.

M18 falla más porque dar masa a su materia oculta cuesta muchos campos, y eso debilita su fuerza. D5399B351EE1 está como M18, con una SU(2) y cuatro incógnitas de sobra, y falla por 3,6 o más. M15 también pasa los enteros, pero 20 intentos cortos no dieron un equilibrio con su SU(3) conservada; no es una prueba de que no lo haya.

**5. Elegidos contra reproducidos.**

| | elegidos o ajustados | reproducidos |
|---|---|---|
| la regla | la clase de modelos y qué pareja queda ligera | ninguna cantidad medida |
| M19, punto seguido | contenido, simetría, campos encendidos, la masa de la pareja oculta; nueve direcciones, movidas hacia las fuerzas | ninguna cantidad medida |

**Qué significa para la meta.** La escala de las supercompañeras vuelve a ser un dato elegido en estos modelos. A cambio hay una criba rápida: antes de esperar algo de una fuerza oculta, basta una cuenta de restos.

**Cómo se sigue.** Buscar con enteros un modelo con SU(5) oculta y la protección buena. En marcha, sin conclusiones aquí: M15 dentro de su ventana, M15 con sus números exactos y las fuerzas de los nueve modelos de orden 6.

*Registro: 24 resultados nuevos (R8780 a R8791 y R8820 a R8831), R8750 corregido, R8633 sustituido y notas en cinco más. Detalle técnico: secciones 311 a 314 de `notes/e6-transposition-331.md`.*

## 27 de diciembre de 2026 (décima entrada) · Frente B: M15 completa sus ecuaciones, y tres fuerzas y un Higgs que caben en una misma escala

> **Corrección (28 de diciembre, tercera entrada).** Los cinco puntos de M15 con «todas sus ecuaciones» no las cumplen con los números calculados después (R8804). Eran equilibrios de una suma con números sorteados.

**La idea.** M15 (3D9BBDB6B447) ya tiene equilibrios que cumplen todas sus ecuaciones, aunque casi todos los números desde los términos de cinco campos son sorteados, y las fuerzas siguen sin encajar. Aparte, las fuerzas y la masa del Higgs son compatibles con unas supercompañeras hacia 10⁹ GeV: es compatibilidad, no predicción. Y hemos encontrado y reparado un fallo en una de nuestras herramientas. **Sigue sin haber ningún vacío que sea nuestro universo.**

Cada cálculo es de un autor, sin revisión externa.

**1. M15: qué se confirma, qué mejora y qué falla (R8600 a R8610).**

- **La revisión sale bien.** Otro programa de la misma línea da el mismo contenido: tres familias, cargas enteras, anomalías que se cancelan y las cinco vías del protón prohibidas en W (*cálculo con enteros*). También confirma que solo 19 de los 34 modelos con esa simetría sirven.
- **El equilibrio ya está completo.** Antes se cumplían 11 de sus 28 ecuaciones. Encendiendo 51 campos en vez de 42 se cumplen las 28, en tres sorteos de tres y hasta términos de once campos (*cálculo*). Los números de tres y cuatro campos son los verdaderos, pero **desde cinco campos casi todos son sorteados**: es un equilibrio de la forma que permiten las cargas, no todavía uno de la cuerda.
- **La segunda familia puede ser razonable.** Salía mil veces ligera por los nueve campos apagados, no por la simetría. En dos de los cinco puntos calculados los quarks up salen escalonados (*órdenes de magnitud, en puntos elegidos para eso*).

| en los cinco puntos | resultado |
|---|---|
| fuerzas, con compañeras a 10 TeV | **fallan entre 2,7 y 4,4**; hacen falta unas décimas |
| vida del protón | **sin calcular en ellos** |
| tamaño de los campos | el mayor, de 0,42 a 0,50; en tres puntos los términos largos pesan demasiado para fiarse |

De los otros modelos, 3992656066ED tiene equilibrio pero sus fuerzas fallan por 5,0 y no se pueden mover: se aparta. 9099763C47ED no lo dio en 162 intentos, y queda abierto porque no hallar no es demostrar.

**2. ¿A qué escala están las supercompañeras? (R8740 a R8752).**

La entrada anterior dejó un indicio: las fuerzas las prefieren muy pesadas. Hemos mirado si la masa del Higgs pide lo mismo.

- **Caben juntas.** Con m_S, la masa común de las compañeras, cerca de 10⁹ GeV, el Higgs medido sale con tan β, el cociente entre los dos campos de Higgs, de 1,2 a 1,6 (*cálculo a dos lazos*).
- **La prueba es débil.** El Higgs acepta cualquier m_S entre 2·10³ y 5·10¹¹ GeV. Entran al menos seis números elegidos y salen cinco medidos: **no hay predicción**.
- **De dónde viene la preferencia.** No de los modelos, sino de una sola partícula: la simetría que protege al Higgs y al protón deja ligera una pareja de quarks dobles, Q. Con ella las fuerzas piden de 10⁸ a 10¹⁰ GeV; sin ella, los mismos modelos piden lo más bajo que hemos probado, 3 TeV.
- **Hay un techo.** Si además de esa Q solo hay parejas d, L y e, m_S no pasa de unos 6·10⁸ GeV a un lazo o 10⁹ a dos, pesen lo que pesen. Vale para seis de los 15 modelos. El extremo inferior, en cambio, depende mucho de cuánto se deje aligerar a las demás.
- **El protón cabe,** si las parejas d peligrosas pesan unos 3·10¹⁵ GeV (*estimación*).

Son masas libres, lo que permiten las cargas: ningún equilibrio las da. Y tiene un precio: se pierde la razón de que el Higgs sea ligero (haría falta una cancelación de una parte en 10¹⁴) y la materia oscura habitual. Además el quark b tendría que acoplarse unas 50 veces menos que el top, y la elección más directa de M15 no lo hace.

**No somos los primeros en ver esta coincidencia:** Ibáñez y colaboradores (2012) y Hall y Nomura (2013) la publicaron con otra materia, los primeros en modelos de cuerdas de otro tipo. Lo que añaden nuestros modelos es el motivo de que haya una Q ligera.

*Una pista en estudio, sin conclusión:* en 5 de los 15, una fuerza oculta SU(3) daría una escala de ese tamaño si toda su materia fuera pesada (*estimación, con una constante puesta a mano*). *[Corrección del 28 de diciembre: la pista cae; ver la entrada de arriba.]*

**3. Un fallo en nuestra herramienta (R8611, R8760 a R8766).**

Dos números de seis campos de M15 no respetaban la simetría oculta del modelo. **La causa era de lectura, no de física.** El programa reconoce una fracción por sus restos al dividir por varios primos, y su comprobación dejaba pasar un número cualquiera una vez de cada 31 a 43. Así coló 695/179.

- **Qué cambia:** cuatro números de M15 valen 0,012 y no 2,745, salvo el signo. Los otros siete apartados por precaución eran correctos. Los equilibrios de M15 no usaron ninguno de los once, y no se han vuelto a resolver con los valores buenos.
- **Qué no cambia:** los números de tres y cuatro campos no usan ese programa y pasan la prueba. Los de cinco a siete que se han podido repetir coinciden. **Ningún resultado registrado cae**, y se retira un aviso que había sobre M1.
- **Reparado:** ahora exige que el azar tenga menos de una posibilidad en un millón y, si duda, no da número.
- **Sin probar:** los términos con cuatro campos de giro desde cinco campos, un fichero de M7, tres valores de M12 y doce de M2. No afirmamos que todos los números sean correctos.

**4. Una corrección en el recuento.** Seis de los 19 modelos, no cinco, tienen más ecuaciones que incógnitas. 81E8F566CDFC parecía el mejor de la lista, pero esa cuenta era de elecciones que pierden un Higgs.

**5. Elegidos contra reproducidos.**

| | elegidos o ajustados | reproducidos |
|---|---|---|
| M15, cinco puntos | contenido, simetría, campos encendidos, compañeras a 10 TeV, el punto en 10 direcciones; las masas de las familias, ajustadas | ninguna cantidad medida |
| escala de las compañeras | m_S, tan β, el acoplo, dos sumas de masas, el acoplo del top | tres fuerzas, Higgs y top: seis números para cinco |

**Qué significa para la meta.** M15 deja de fallar por estar a medias. Ahora la pregunta es concreta: si existe un punto suyo donde fuerzas y protón pasen a la vez.

**Cómo se sigue.** En marcha, sin conclusiones aquí: M15 dentro de su ventana, las fuerzas de los nueve modelos de orden 6 y la SU(3) oculta.

*Registro: 32 resultados nuevos (R8600 a R8611, R8740 a R8752 y R8760 a R8766) y notas en trece anteriores. Detalle técnico: secciones 307 a 310 de `notes/e6-transposition-331.md`.*

## 27 de diciembre de 2026 (novena entrada) · Frente B: qué ata de verdad las masas, el protón y las fuerzas

> **Corrección (28 de diciembre, tercera entrada).** Los «nueve modelos» de orden 6 no eran todos: la búsqueda terminada da al menos 36 espectros (R8727).

**La idea.** Buscábamos una relación matemática entre tres cosas: las masas, la vida del protón y la unión de las fuerzas. **Existe, pero lleva condiciones.** Dice cuánto tienen que aligerarse ciertas partículas de más para que las fuerzas se junten, y esas mismas partículas pueden romper el protón. Al calcular de verdad cuánto lo tocan, una suposición nuestra resultó falsa. Al pedirlo todo en un solo equilibrio, nunca salen las dos cosas a la vez. **Sigue sin haber ningún vacío que sea nuestro universo.**

Cada cálculo es de un autor y casi siempre de un solo programa, sin revisión externa.

**1. La relación (R8660 a R8671).**

Cada pareja de partículas de más cambia la intensidad de las fuerzas, y más cuanto más ligera es. Que las tres se junten equivale a cumplir **seis desigualdades** (*demostrado, a primer orden de cálculo*). En una de ellas, las parejas de quarks dobles y las compañeras de los quarks y leptones no cuentan. Queda esto:

**suma, sobre las parejas d, de ln(M_s/m_d) ≥ 25,6**

M_s es la escala de la cuerda y m_d, la masa de cada pareja de quarks tipo d. Vale con supercompañeras a 3 TeV y si no hay parejas u, octetos de color ni tripletes con carga fraccionaria por debajo de M_s. Con una pareja Q ligera, como en M15, la suma sube a 45,8.

La otra mitad: de las siete clases de pareja que hemos mirado, **solo la d puede romper el protón con un único intercambio** (*demostrado para acoplos directos*). Por eso chocan justo ahí.

| pregunta | respuesta | confianza |
|---|---|---|
| ¿es inevitable? | **no**: puntos guardados de M1 y M3, con masas elegidas, pasan fuerzas y protón | *cálculo con coeficientes en parte sorteados* |
| ¿la viola algún modelo guardado? | ninguno de 803 | *cálculo* |
| ¿hay salida? | una Q hacia 7·10¹³ GeV y un octeto hacia 4·10¹⁴ GeV, con todas las d pesadas | *cálculo a un lazo; ningún equilibrio la da todavía* |
| ¿predice algo? | nada sin sus condiciones | – |

M1, M2, M3, M7, M9 y M11 tienen las dos parejas de la salida. La idea central no es nuestra: Hisano, Murayama y Yanagida ataron así la masa de un triplete a las fuerzas en 1992, y Bachas, Fabre y Yanagida propusieron en 1995 el octeto con un triplete débil.

**2. El cálculo que cambia la cuenta de M15 (R8680 a R8694).**

Habíamos supuesto que las d pesadas se acoplan tan poco como los quarks ligeros. **En M15 (3D9BBDB6B447) no es así.** El acoplo peligroso vale 0,89 veces el de la cuerda, unas 66 veces el que da la masa del quark extraño (*tamaño exacto; qué campo es cada quark es una suposición razonable*).

- **Corrección.** Un programa medía esos acoplos con un factor 2,5 de menos. Los **siete** puntos guardados de M15 rompen el protón demasiado pronto; habíamos dicho seis. Y la pareja Q ligera pide compañeras por encima de unos 47 TeV, no de 12.
- **M15 no cae por eso.** De sus cinco parejas d peligrosas, solo dos llegan a la materia ligera sin apenas freno. Si pesan más de 4·10¹⁴ y 1,3·10¹⁵ GeV, y las otras cuatro d rondan 7·10¹³, las fuerzas cierran con compañeras a 10 TeV (*estimación*). Ningún equilibrio cumple aún esas condiciones.

**3. Todo en un mismo vacío (R8640 a R8652).**

| 38 equilibrios, con W cortada y coeficientes altos sorteados | resultado |
|---|---|
| protón a salvo | 18 |
| de esos, mejor fallo de las fuerzas | 1,37 (hacen falta unas décimas) |
| mejor fallo sin mirar el protón | 0,81 |

El mejor es de **M18** (774B35277CC6), un modelo nuevo en esta lista. Tampoco es nuestro universo: tiene cuatro ecuaciones sin resolver, la segunda familia sale demasiado pesada, los neutrinos entre 25 y 70 veces ligeros y la serie de términos no se apaga.

**M16 y M17 se apartan** (B5D572C08D8E y A2875013B181). Tienen dos ecuaciones más que incógnitas. Es una cuenta, no una demostración. Es una pena en M17: por estructura, sus d pesadas no abren la vía del kaón.

**Un indicio: las fuerzas prefieren compañeras muy pesadas.** Si las parejas de más pesan al menos una centésima de M_s, los 15 modelos con una pareja Q fallan entre 1,7 y 4,7 con compañeras a 3 TeV. **A 10⁸ GeV todos quedan por debajo de 0,5** (*lo que permiten las cargas, no puntos calculados*).

- *Lo que cuesta:* se pierde la explicación habitual de por qué el Higgs es ligero.
- *Lo que libera:* las vías del protón que pasan por las compañeras se frenan mucho, y encaja con no haberlas visto. La supersimetría a energías de TeV nunca ha sido un requisito.

**4. El origen de las tres familias, con giros de orden 6 (R8580 a R8594).**

En orden 3, el plano que repetía las familias era también el que protegía al Higgs, y lo estropeaba. **Con dos giros combinados los dos papeles se separan** (*demostrado*), y las tres copias quedan iguales.

- Con la hipercarga habitual de la unificación no sobrevive ningún modelo en cuatro listas completas (*cálculo exacto, con color y fuerza débil en el mismo bloque*).
- Con otra hipercarga quedan **nueve modelos**: tres familias exactas, un par de Higgs, top permitido y el Higgs y el protón protegidos en W. En tres, las familias enteras salen de tres puntos iguales.
- **El problema es serio.** Los nueve tienen k_Y = 17/3, y las fuerzas medidas piden cerca de 5/3 si no hay nada más. Tampoco está resuelto su equilibrio.

Por eso quedan **abiertos**, no candidatos. Siguen siendo elección nuestra las cuatro dimensiones, el orden del giro y sus ajustes.

**5. Elegidos contra reproducidos.**

| punto | elegidos o ajustados | reproducidos | estado |
|---|---|---|---|
| M18, el mejor de 38 | contenido, 56 campos encendidos, un sorteo, escala de las compañeras, acoplo común, 16 direcciones | vida del protón por encima del límite; orden de magnitud del top | equilibrio incompleto; abierto |
| los nueve de orden 6 | giro, ajustes, hipercarga, campos encendidos | ninguna cantidad medida | sin equilibrio; abiertos |

**6. Etiquetas.** Habíamos llamado M9 a dos modelos. **M9** es A2875013B181:0:2; el otro, A2875013B181 a secas, pasa a ser **M17**. Lo que la entrada anterior dice de M9 es de M17.

**Qué significa para la meta.** Ya no hace falta buscar a ciegas: sabemos qué parejas deciden y cuánto deben pesar. Hay tres puertas: la Q con el octeto, M15 en su ventana y las compañeras muy pesadas.

**Cómo se sigue.** En marcha, sin conclusiones aquí: un equilibrio de M15 con todas sus ecuaciones dentro de la ventana, las relaciones entre los 19 contenidos y la cuenta de fuerzas de los nueve modelos de orden 6.

*Registro: 55 resultados nuevos (R8580 a R8594, R8640 a R8652, R8660 a R8671 y R8680 a R8694) y las correcciones de R8623, R8625 y R8626. Detalle técnico: secciones 302 a 306 de `notes/e6-transposition-331.md`.*

## 27 de diciembre de 2026 (octava entrada) · Frente B: una revisión de Astra, un modelo que junta varias piezas, y el protón que se escapa por las parejas pesadas

**La idea.** Teníamos una regla que ata las masas, el Higgs y el protón, pero ningún modelo la cumplía. Ya sabemos por qué, y hay una salida: dejar que **una** pareja de partículas de más tome su masa por otro camino. Uno de los modelos que la usa, **M15** (código 3D9BBDB6B447), junta tres familias, un Higgs protegido y las vías conocidas del protón prohibidas en W, con un equilibrio que de momento está **incompleto**: faltan 17 de sus 28 ecuaciones. Al compararlo con lo medido, falla. El protón se rompe por una puerta que esa protección no vigila. **Sigue sin haber ningún vacío que sea nuestro universo.**

W es la función que fija masas y acoplos; K es la que da las masas ligadas a la ruptura de la supersimetría. Salvo la revisión de Astra, cada cálculo es de un autor y un solo programa.

**1. La primera revisión de esta regla por otro modelo: Astra.**

Astra ha rehecho el álgebra sin usar nuestros programas (sus resultados R2403 y R2404, rama `model/astra`, commit c1c36ed2; aún no están en `dev`).

- **La regla se mantiene.** Con tres familias, todas las masas desde W y las hipótesis ya escritas, las cinco vías conocidas del protón quedan prohibidas en W (*demostrado por dos caminos*).
- **Nos corrige una generalización.** Decíamos que la nueva solución era única con que W tuviera orden 3. Astra da un contraejemplo en un reloj de seis horas. La unicidad vale solo si la simetría entera es de orden 3 (R8443, corregido antes de registrarlo).
- **Prohibido en W no quiere decir protón estable.** K permite otros dos contactos entre quarks y leptones, incluso con la simetría intacta. El punto 3 muestra cuánto importa.

**2. Por qué no se cumplía, y la salida (R8440 a R8448, R8620 y R8621).**

En los 205 contenidos guardados de A₂³ sin media vuelta, la simetría de W cuenta de tres en tres. Proteger al Higgs pide que cuatro pasos sean cero. Si tres pasos son cero y cuatro también, uno lo es, y ya no protege nada (*demostrado; lo de los tres pasos, comprobado con enteros en los 205*).

Si **una pareja** recibe su masa de K, la cuenta cierra. La simetría que queda es llamativa: ninguna partícula conocida la nota, solo sus supercompañeras.

| filtro, solo con cargas | contenidos |
|---|---:|
| guardados | 205 |
| pasan la regla y el equilibrio de cargas | 34 |
| **además, conservan tres familias y un par de Higgs ligeros** | **19** |

La última fila corrige la anterior. En los otros 15, M1 y M4 entre ellos, W da una masa enorme a una familia o a un Higgs. *Cálculo con enteros; no son vacíos.*

**3. M15 ante el experimento (R8449 a R8451, R8622 a R8634).**

| pregunta | respuesta | confianza |
|---|---|---|
| ¿materia ligera? | tres familias, un par de Higgs y una pareja de quarks dobles de más | *calculado por cargas* |
| ¿fuerzas de más? | ninguna | *calculado por cargas* |
| ¿la pareja de más es estable? | no: vive menos de una milmillonésima de segundo | canal *por cargas*; vida, *orden de magnitud* |
| ¿equilibrio? | 11 ecuaciones resueltas; **las otras 17 aparecen desde grado 13 y el punto no las cumple** | *cálculo; números sorteados desde cuatro campos* |
| ¿protón? | **falla en seis de siete puntos**; el séptimo queda en el límite *(corregido en la novena entrada: fallan los siete)* | canal *por cargas*; vida, *orden de magnitud* |
| ¿fuerzas? | fallan por 4,7, y por 3,3 moviendo el punto (límite 0,5) | *cálculo a un lazo* |
| ¿masas? | la segunda familia sale unas mil veces ligera | *orden de magnitud* |
| ¿neutrinos? | de 10⁻¹¹ a 10⁹ eV según el punto; en uno cae cerca de lo medido, **por coincidencia** | *orden de magnitud* |

**Por dónde se rompe el protón.** M15 tiene seis parejas pesadas de quarks tipo d. Cinco se acoplan a la vez a los quarks y a los leptones, así que sirven de puente. Es uno de los contactos que Astra señaló, pero dividido por la masa de la pareja, que llega a ser de solo 10⁶ a 10¹³ GeV, y no por la de la cuerda. La vida del protón queda entre 40 y 10¹³ veces por debajo del límite.

Esto descarta los puntos calculados, no M15. Ninguno pasa a la vez el protón, los neutrinos y las fuerzas. La masa de las supercompañeras está elegida a mano: en ese punto ninguna fuerza oculta la genera.

**4. T3: ninguna simetría sencilla salva a los 14 conjuntos de GH1 (R8520 a R8535).**

GH1 era el punto más limpio de T3, con una vía del protón abierta. Queríamos una simetría que la cerrara.

- **En los 14 conjuntos, no la hay** de orden 2 ni de orden 3 (*exacto*). Quitar un campo tampoco la crea.
- **Con dos simetrías de orden 3**, en otros conjuntos de T3, tampoco: 592 patrones, 16 conjuntos finalistas y una ecuación que cierra los 16 (*exacto, con un hueco: que un factor se anule cuando un plano interno es grande*).
- **Con una de orden 3 y otra de orden 2** sí existe, apagando al menos 24 campos. Ninguno de los ocho puntos con acoplos calculados sirve: no son equilibrios completos, y en el mejor el protón pide supercompañeras por encima de 3,6·10¹¹ GeV mientras las fuerzas fallan por más de 4 (*cálculo con coeficientes supuestos*).

T3 sigue abierto. Falta recorrer entera la combinación de orden 3 con orden 2.

**5. Lo que enseñan las dos líneas juntas.**

**El obstáculo común son las parejas pesadas de quarks d.** Una simetría puede cerrar las vías directas y dejar abierta la que pasa por ellas. En M15, además, acercar las fuerzas pide aligerarlas, y eso acelera la rotura del protón. En T3, cuando la vía directa se cierra del todo, queda una pareja d demasiado ligera.

No es una imposibilidad. En dos contenidos la mitad o más de las parejas d son inocuas: M16 (B5D572C08D8E) tiene dos peligrosas de cinco, y M17 (A2875013B181; aquí ponía M9 por error), tres de seis. Con masas libres, sus fuerzas encajan aunque las peligrosas pesen una centésima de la escala de la cuerda (*lo que permiten las cargas; ningún punto calculado*).

**6. Elegidos contra reproducidos.**

| punto | elegidos | reproducidos | estado |
|---|---|---|---|
| M15, siete puntos | contenido, 42 campos encendidos, posición en 15 direcciones, pareja con masa de K, masa de las supercompañeras | ninguna cantidad medida | equilibrio incompleto; candidato con reservas |

**7. Correcciones.** Los 34 contenidos son 19. La unicidad de la solución se limita como pide Astra. En A₂³ sí hay simetrías de orden 9, pero solo con tres o más parejas de K. En el informe `relations-3` la etiqueta M16 era otro modelo, DC325ED092F7.

**Qué significa para la meta.** La regla ya no es solo una prohibición: dice qué pareja de más debería existir. Y el protón pide un filtro nuevo, contar las parejas d peligrosas, que cuesta segundos y conviene pasar antes de buscar equilibrios.

**Cómo se sigue.** En marcha, sin conclusiones aquí: M16, los coeficientes exactos de M15 y los giros de orden 6. En M16 hay que contar las ecuaciones con términos de cualquier longitud antes de buscar el equilibrio.

*Registro: 44 resultados nuevos (R8440 a R8452, R8520 a R8535 y R8620 a R8634). Detalle técnico: secciones 297 a 301 de `notes/e6-transposition-331.md`.*

## 27 de diciembre de 2026 (séptima entrada) · Frente B: balance del origen de D = 4, por qué salen múltiplos de tres familias, y dos salidas que se cierran

**La idea.** Hemos terminado de probar las ideas que teníamos para que las cuatro dimensiones salgan solas, y **ninguna las elige**. En las familias hay algo más firme: ya se puede decir qué parte del «tres» es teorema, cuál es estimación y cuál es una elección nuestra. También probamos dos atajos. El primero pedía a una misma simetría las tres familias y un Higgs protegido: no puede, y se entiende por qué. El segundo buscaba otro modelo con la protección del protón de M13: el defecto de M13 resulta ser solo suyo, pero ninguno de los demás sirve tal como está. **Sigue sin haber ningún vacío que sea nuestro universo.**

Cada informe es de un autor de esta línea, casi siempre con un solo programa. Ningún otro modelo los ha revisado.

**1. El origen de las cuatro dimensiones: balance.**

| idea probada | qué da | ¿elige D = 4? |
|---|---|---|
| compatibilidad con los quarks | los quarks que vemos caben en D = 4 y no en las otras pares, con las hipótesis ya escritas | no: dice dónde caben |
| tres mecanismos (encuentro de cuerdas, campo B, condición interna) | un tope sin demostrar, un empujón que no hace falta y un cuatro puesto al empezar | no |
| un solo objeto para el espacio y la materia | una relación entre D = 4 y las familias de 16 partículas | no: existe también en 6, 8 y 10 |
| **aislamiento**: que ningún plano interno pueda crecer (R8500 a R8512) | un criterio exacto | no: hay un ejemplo aislado en D = 8 |
| **sitio**: que las fuerzas no quepan en más dimensiones (R8540 a R8542) | una cuenta exacta | no: lo medido cabe hasta en D = 10 |

**Lo que falta sigue siendo un tope, D ≤ 4,** y no sabemos deducirlo.

*Cuándo puede crecer un plano.* Es una ecuación con números enteros. En el caso de una sola dirección y un plano de orden 3, crece si el nivel de las corrientes, que cuenta en cuántas copias se reparte una fuerza, se puede escribir como a² − ab + b²: sirven 1, 3, 4, 7, 9… y no sirve 2. Por eso no crece del todo el plano que encontramos en SU(3)⁷. *Demostrado para cada clase de campos por separado; los vacíos reales mezclan varias.*

*M1.* La dirección pendiente no es el tamaño de un plano corriente (*exacto*). Con ella encendida, lo que queda intacto ocupa 18,7 unidades. En D = 8 hay 18 y en D = 10 hay 16, así que no cabe (*exacto*). En D = 6 hay 20: cabe, y en contra solo hay un argumento físico. **No está demostrado que M1 esté aislado.** Además, la cuenta vale en el punto simétrico y no en su vacío real, donde se rompen casi todos los fotones.

*T3.* La fuerza oculta SU(5) no ayuda: en 19 de los 20 límites mirados empuja el plano a crecer o no lo frena (*argumento físico*).

**2. ¿Por qué tres familias? (R8543 a R8553)**

| pieza | qué dice | confianza |
|---|---|---|
| giro simétrico de orden 3, D = 4 y como mucho dos líneas de Wilson independientes | el número de familias es 3, 6, 9… | *demostrado* |
| supersimetría a 3 TeV, solo familias completas y fuerzas débiles hasta la cuerda | descarta 6, 9 y los siguientes: **queda el 3** | *estimación a un lazo* |
| lo mismo sin supersimetría | quedan 3 y **6** | *estimación a un lazo* |
| que el giro sea de orden 3 | no lo obliga nada: hay modelos publicados con dos giros de orden 2 y tres familias | *bibliografía* |

- **Es un cruce de dos listas, no un mecanismo.** Las fuerzas con supersimetría ya dejan cinco familias como mucho; el orden 3 quita la 1, la 2, la 4 y la 5.
- **La regla del 3 es propia de D = 4.** Con el mismo giro en D = 8 sale un modelo con 1 + 3 = 4.
- **En orden 6 se pierde.** Sin líneas de Wilson aparecen 2, 4, 8 y 10 familias de quarks, y nunca 3.
- **La protección del protón** de la quinta entrada pasa de hipótesis a consecuencia, si se cumple el resto de sus condiciones. Por sí sola no quita el 9.
- D = 4, el orden 3 y el límite de dos líneas los ponemos nosotros. T1, T2, T3 y SU(3)⁷ giran distinto por cada lado y no entran en este teorema.

**3. La pista W → −W, y por qué se cae (R8548 a R8550, R8560 a R8573).**

La energía W puede cambiar de signo bajo una simetría exacta. Si todas las copias de cada partícula llevan la misma carga, eso protege la masa del Higgs y, con tres familias, también al protón. Encontramos nueve modelos de orden 3 con tres familias y esa simetría. Parecía la pieza que faltaba.

**No lo es.** Los cuatro que guardamos conservan un grupo SU(5) entero que ningún campo neutro puede romper, así que **no son el Modelo Estándar**. Tampoco pueden serlo los otros cinco. Hemos hecho entonces la lista completa, sin sortear: giros simétricos de orden 3, como mucho dos líneas y color y fuerza débil en el mismo E₈.

| búsqueda | resultado |
|---|---|
| media vuelta de los tres planos | 0, 6, 12 o 18 dobletes de quarks; nunca 3 si no queda SU(5) |
| hipercarga habitual, exactamente tres familias | 38 modelos, todos con top directo permitido; en ninguno las tres familias de quarks tienen la misma carga |
| hipercarga cualquiera, media vuelta de un plano con línea | 33 modelos, los 33 cerrados |

**La razón cabe en una frase:** el plano que repite tres veces las familias es el mismo que da la protección, y al girarlo media vuelta las separa en dos y una. Con esa separación exacta los quarks no se podrían mezclar como se mide.

*Los dos primeros casos son exactos; el tercero, un cálculo.* Queda sin mirar la media vuelta del plano sin línea, sola, con hipercarga cualquiera y parejas Q de más. Una simetría aproximada tampoco está excluida.

**4. La protección exacta del protón: el defecto era de M13 (R8400 a R8408).**

En la quinta entrada contamos que en M13 la protección exacta y el equilibrio se excluyen. Lo hemos comprobado en **34 modelos guardados** con esa protección (la lista de 22 que usamos estaba incompleta: faltaban 12). **En 33 las dos condiciones son compatibles, con los términos de tres campos.** El choque es de M13.

*El porqué, sin doce pruebas.* El equilibrio de las cargas pide sumar una cantidad negativa. Si un solo campo puede aportarla, tiene que encenderse. En M13, sus interacciones apagan a otros dos; sin ellos hay otros dos campos obligados, y esos dos juntos rompen el equilibrio. Este «campo obligado» explica las 81 clases excluidas en cinco modelos (*exacto si los números usados no son cero; están calculados en tres de los cinco*).

**Aun así, ninguno sirve como está.** Pedimos campos pequeños, tres familias con masa, un Higgs ligero sin ajustar y como mucho una pareja ligera de más:

| exigencia, una tras otra, en 33 modelos | conjuntos que quedan |
|---|---:|
| cargas en equilibrio y a lo sumo una pareja sin masa de W | 115 156 |
| sin fotones de más | 3 172 |
| tres familias con todas sus masas y Higgs protegido | 2 |
| con el equilibrio completo a tres campos | **0** |

Los dos finalistas son del mismo modelo, 895B777C7EE3, y caen por un campo obligado. *Las tres primeras filas son un cálculo por cargas; la última es exacta, dada la lista de partículas.* No hemos llegado a calcular fuerzas ni protón en ningún punto. Quedan fuera los campos grandes, otras maneras de tener un Higgs ligero, M11, que no se ha cribado, y cerca del 60 % de los modelos del caso 20, sin ver.

**5. Correcciones.**

- Los nueve modelos con W → −W no son el Modelo Estándar (R8564). La nota está en el informe y en los registros R8549 y R8550.
- El choque de M13 no se extiende a los demás modelos, y la lista de 22 era de 34 (R8402).
- La pregunta abierta de M1 y SU(3)⁷ (R8489) queda contestada en parte, como arriba.

**6. Elegidos contra reproducidos.** Ninguna fila nueva: en esta tanda no hay ningún vacío.

**Qué significa para la meta.** Las respuestas son en su mayoría «no», pero acotan bien dónde buscar. Para las dimensiones falta un tope. Para las familias hace falta que un giro las repita y **otro distinto** proteja al Higgs y al protón. Y el campo obligado es una prueba de segundos que descarta modelos antes de gastar tiempo en ellos.

**Cómo se sigue.** En marcha, sin conclusiones aquí: los giros de orden 6, donde la media vuelta y el tercio de vuelta pueden actuar en planos distintos; y los 14 conjuntos de T3 del tipo de GH1. El trabajo sobre las relaciones entre masas y protón se ha cerrado mientras se escribía esto y entra en la próxima entrada. Después, pasar la prueba del campo obligado a los modelos del caso 20 cuyas fuerzas ya encajan.

*Registro: 50 resultados nuevos (R8400 a R8408, R8500 a R8512, R8540 a R8553 y R8560 a R8573). Detalle técnico: secciones 292 a 296 de `notes/e6-transposition-331.md`.*

## 27 de diciembre de 2026 (sexta entrada) · Frente B: nada de lo probado elige cuatro dimensiones, y T3 resulta estar unido a mundos de seis y de ocho

**La idea.** Queríamos saber si las cuatro dimensiones se imponen o solo caben. Hemos probado tres mecanismos y la idea de un solo objeto para el espacio y la materia. **Ninguno elige el cuatro.** Por el camino ha caído algo que dábamos por hecho: el espacio interno de T3 no está congelado. Puede crecer sin coste hasta dar un mundo de seis u ocho dimensiones. Y al repasar todo lo guardado de T3, ningún conjunto de campos pasa todas las pruebas. **Sigue sin haber ningún vacío que sea nuestro universo.**

Los nombres de los modelos están en las entradas del 26 y del 27 de diciembre. Todo es de esta misma línea; ningún otro modelo lo ha revisado.

**1. Tres maneras de elegir D = 4, y qué da cada una (R8420 a R8430).** *Cuentas exactas y argumentos físicos; un autor, un programa.*

| mecanismo | qué da | por qué no basta |
|---|---|---|
| dos cuerdas solo se encuentran si 2 + 2 ≥ D | un tope: D ≤ 4 | necesita una fase caliente del universo que nadie controla |
| el campo B, el que cancela las anomalías | un empujón que solo existe en D = 4 | T3 y SU(3)⁷ llegan al Modelo Estándar sin él |
| una condición sobre la parte interna sola | D = 4, si además se pide supersimetría | el 4 entra por las 10 dimensiones de partida |

**Lo que falta es un tope.** Los quarks observados dejan D = 4 u 8 (entrada anterior). Cualquier principio que diga «D ≤ 4» cerraría la cuestión, y sería el añadido más débil que hemos encontrado. No lo hemos deducido de nada.

**2. Un solo objeto para el espacio y la materia (R8460 a R8467).** *Demostraciones con álgebra y recuentos exactos; un autor. R8466 es bibliografía.*

La cuerda tiene dos lados: uno lleva las cargas y otro el espacio. Probamos a exigir que sean copias uno del otro.

- **No fija D.** La copia existe en 4, 6 y 8 dimensiones, con ejemplos calculados, y en 10 es un caso conocido. La de 8 tiene inestabilidades.
- **Da una relación.** Si hay copia, «vivimos en cuatro dimensiones» y «una familia llena un grupo de 16 partículas» son un solo hecho en vez de dos. No explica ninguno.
- **Nuestros modelos no son copias.** Ni M1, ni T3, ni SU(3)⁷.
- **El número de familias queda libre** justo en cuatro dimensiones.

**3. T3 no está congelado (R8468 a R8472, R8480 a R8497).** *Dirección y límite: dos programas de esta línea sobre los mismos datos de partida. Que valga a cualquier longitud: demostrado a partir de esos datos, sin efectos no perturbativos.*

Dijimos que en T3 todos los tamaños del espacio interno estaban fijados. **Es falso.** Solo habíamos mirado una clase de campos. Con la otra:

- **Un plano interno crece sin límite**, con el color, la fuerza débil y la hipercarga intactos. Al final hay un mundo de **seis** dimensiones.
- **Se puede abrir un segundo plano a la vez**, y se llega a **ocho**. Allí no queda ninguna familia.
- **Nada calculable término a término fija ese tamaño.** En T3, vivir en cuatro dimensiones es elegir un punto, no una consecuencia. Las dos fuerzas ocultas podrían fijarlo; no está calculado.
- **No es solo T3.** T1 y T2 también llegan a seis. En SU(3)⁷ el plano encontrado cambia de tamaño, pero no llega a infinito. En M1 la pregunta está **abierta**.

**¿Salen de ahí las tres familias? No.** En T3 hay una familia que vive en todo el plano y dos pegadas a puntos fijos: 1 + 2 = 3. Pero ese reparto depende de cómo se cierra el plano. Otras maneras de cerrarlo pasan la misma prueba local con 0, 1, 2, 5, 6, 10 o 12 familias. No las hemos construido enteras.

**Lo que sí es natural.** De los tres antiquarks up, solo el que vive en todo el plano tiene un acoplo directo con el Higgs. **Una familia es distinta de las otras dos sin pedirlo.** Es un patrón, no una cifra: el tamaño del plano no explica cuánto pesa el top ni baja la energía a la que se juntan las fuerzas.

**4. T3 pasado por la criba completa (R8360 a R8367).** *La regla, exacta. La criba, números enteros sobre lo guardado. Los tres puntos, numéricos con tamaños supuestos. Un autor, un programa.*

**La regla.** En S1 la masa del quark bottom venía con una vía rápida del protón. Ya sabemos por qué: en T3 hay dos maneras de dar masa directa al bottom. En una, ese acompañante aparece siempre y con la misma fuerza; solo lo reduce encender otro campo. En la otra no existe. **El choque de S1 no condena a todo T3.**

| exigencia, una tras otra | conjuntos que quedan |
|---|---:|
| guardados | 16 605 |
| todas las parejas de más pueden pesar | 5 413 |
| un Higgs ligero | 3 704 |
| top y bottom directos | 1 385 |
| sin las dos vías directas del protón | 129 |
| con el equilibrio posible y el bottom distinto de cero | 45 |
| con el top y el bottom en la misma familia | **0** |

La lista no es todo T3: son los conjuntos que habíamos buscado antes.

**Tres puntos resueltos, GB1, GE1 y GH1. No son vacíos certificados:** cumplen el equilibrio solo con términos de hasta siete campos, y con números supuestos desde cuatro. Los tres fallan por el protón y por las fuerzas (2,1, 2,8 y 2,2 en el mejor caso; tope 0,5). GH1 es el más limpio: no le sobra ninguna pareja de tipo up, down ni electrón.

**5. Trabajo conjunto con Astra.** Su integración ya está en `dev`, y esta rama la ha recogido. Entran sus registros sobre M3 (R2398 a R2402): el término de nueve campos que decide allí el equilibrio toma los dos signos según la zona. **Que la suma completa no sea cero sigue sin demostrar.** También entra la corrección del nivel de las tres copias de color, que es 2 y no 3 (R5032).

**6. Correcciones.**

- «Todos los módulos geométricos fijos» en T3: falso (R8497). También la frase de que sus planos no pueden crecer.
- La vía `udd` de S1 estaba exagerada para masas por debajo de 10¹³ GeV, por un orden de colores equivocado (R8366). La conclusión sobre S1 no cambia.
- La protección del protón con tres familias (R8284) pide que todas las parejas de más tengan su masa de W. «Nada ligero» decía menos. Lo señaló la revisión del trabajo conjunto.

**7. Elegidos contra reproducidos.** Solo filas nuevas.

| punto | elegidos | reproducidos | estado |
|---|---|---|---|
| T3, GB1 y GE1 | la masa de las parejas, la de los compañeros, el tamaño de los campos; en GB1 un campo a cero | ninguna cantidad medida; tres familias | **no son vacíos probados** |
| T3, GH1 | lo mismo | ninguna cantidad medida; tres familias | **no es un vacío probado** |

**Qué significa para la meta.** La parte estructural gana claridad: las cuatro dimensiones no salen de ninguna de las ideas probadas, y sabemos qué tipo de principio falta. T3 sirve ahora de laboratorio, porque en él el paso de cuatro a seis dimensiones se puede calcular.

**Cómo se sigue.** En marcha, sin conclusiones aquí: el origen (qué abre la dirección pendiente de M1), las relaciones entre masas y protón, y los otros 21 modelos con la protección de M13 (eran 33: la lista estaba incompleta). Después, en T3, buscar una simetría que quite a la vez las tres clases de `udd` en los 14 conjuntos del tipo de GH1: se decide con números enteros.

*Registro: 50 resultados nuevos entre R8360 y R8497. Detalle técnico: secciones 287 a 291 de `notes/e6-transposition-331.md`.*

## 27 de diciembre de 2026 (quinta entrada) · Frente B: qué queda de «los quarks piden cuatro dimensiones» después de revisarlo, y tres familias que cuidan del protón

**La idea.** La entrada anterior dejó dos resultados de estructura sin revisar. Ya están repasados con otros programas. **Los dos se mantienen, pero dicen menos de lo que parecía:** el de las cuatro dimensiones necesita escribir una hipótesis más, y el de las masas pierde la parte que hablaba de las fuerzas en M3. A cambio sale algo nuevo: con tres familias, ciertas simetrías protegen al protón solas. M13, que era lo prioritario, se cae en su forma buena. **Sigue sin haber ningún vacío que sea nuestro universo.**

Los nombres de los modelos están en las entradas del 26 y del 27 de diciembre. Todas las revisiones son de agentes de esta misma línea; ningún otro modelo las ha repasado.

**1. Cuatro dimensiones y los quarks, después de la revisión (R8300 a R8313, R8340 a R8343, R8380 a R8390).** *Demostración con álgebra exacta apoyada en resultados publicados. Rehecha por un segundo autor con código propio.*

El enunciado correcto es este: en una cuerda heterótica perturbativa, si **a igual mano la fuerza débil distingue un quark de un antiquark**, si el color no tiene exceso de ninguna mano y si no sobran partículas raras con color de una sola mano, entonces D = 4.

La frase en negrita es lo que más trabaja. En nuestro mundo equivale a otra que parece igual: «las dos manos del quark sienten distinta fuerza débil». En otras dimensiones no lo es, y **con esa segunda frase el resultado cae**. Hay dos cuerdas sin taquiones que la cumplen, una en diez dimensiones y otra en seis, con 4 dobletes de quarks de una mano y 8 singletes de la otra.

| D | ¿qué la elimina? |
|---|---|
| 2, 6 y 10 | una regla general, CPT: allí partícula y antipartícula de igual mano tienen cargas opuestas. La cuerda no hace nada |
| 8 | la cuerda: cada doblete de quarks neto obliga a tener 12 tripletes de color netos |
| **4** | **nada: cabe** |

- **La cuerda solo quita una dimensión de las cinco pares.** Las otras tres las quita la forma de decir el dato.
- **Los tres colores no son especiales.** En cuatro dimensiones cabe una familia con cualquier número de colores a partir de dos.
- **Es compatibilidad, no selección.** Dice dónde caben nuestros quarks, no por qué el mundo tiene cuatro dimensiones.
- No afirmamos novedad: no hemos podido abrir los artículos originales de los años ochenta.

**2. El número de familias queda libre (R8344 a R8348, R8388).** *Demostrado para la parte que distingue partícula de antipartícula; recuentos exactos y un sorteo de 6000 modelos.*

- **La consistencia de la cuerda admite cualquier número.** Sale siempre «N veces una función fija».
- **Lo que sí es un teorema:** en los giros simétricos de orden 3, si como mucho dos de los tres ajustes extra del espacio interno son independientes, el número es múltiplo de 3.
- **Lo que es un hábito:** con los tres ajustes aparecen también modelos con 1, 2, 4 y 10 familias de quarks. Que el 3 salga mucho en nuestras listas no lo explica.

**3. Masas, Higgs y protón: comprobado, ampliado y recortado (R8280 a R8288, R8292).** *Las igualdades, demostradas; rehechas con un segundo programa.*

**Lo nuevo.** Pedimos tres familias con masa, las mezclas entre familias que se miden, neutrinos con masa, un solo axión universal y que **todas** las parejas de más reciban su masa de la energía W (*precisado en la sexta entrada: «nada ligero» decía menos*). Entonces una simetría exacta que cambie la energía W, de orden hecho con los primos 2 y 3, **prohíbe las cinco vías conocidas del protón a cualquier longitud**. No hay que elegir las cargas: sale solo.

**¿Por qué tres?** Repetida la cuenta con otros números de familias, entre 2 y 5 solo el tres tiene esa protección y además la posible de una simetría ordinaria. **Es una coincidencia que encaja, no una explicación del tres:** depende de usar solo los primos 2 y 3, de la supersimetría y de tener un par de Higgs.

**Los límites.**

- Ningún modelo nuestro lo realiza en un equilibrio completo.
- De 1169 elecciones del Higgs en M1, M2 y M4 con todas las masas, ninguna permite las mezclas medidas con una simetría exacta. Son elecciones, no universos.
- La simetría de orden 4 que protege al Higgs no basta por sí sola para el protón.
- Con una partícula ligera de más, de tipo d, Higgs y protón quedan protegidos a la vez. Hace falta un ingrediente de orden 9 que nuestra familia A₂³ no tiene.

**Lo que se retira.** R8250 entero y la mitad de R8251: los puntos de M3 no eran equilibrios, como encontró Astra. R8245 repetía R7420. Ningún otro resultado cae con ellos; R8260, R8261 y R8263 siguen, apoyados en R7420.

**4. M13 queda apartado (R8320 a R8326).** *El «no» es una demostración con números enteros, dado el espectro. El punto alternativo es numérico, con números sorteados desde cuatro campos.*

M13 juntaba en las listas una protección exacta del protón, el top, cargas en equilibrio y fuerzas razonables. **No se pueden usar a la vez:** con la protección exacta y campos pequeños, las dos condiciones de equilibrio se excluyen. Hay doce maneras de intentarlo y doce pruebas de que no. *(Precisado en la séptima entrada: el choque es de M13; otros 33 modelos guardados con la misma protección no lo tienen.)*

Si se afloja la protección sí hay equilibrio, con 33 campos. Pero las fuerzas fallan por 7,5, un quark tipo d se queda sin masa y sobra un fotón. **Está apartado, no descartado:** no hemos excluido los campos grandes, y quedan 22 conjuntos de los 25 con la protección floja.

Corrección: la pareja de M13 que llamábamos «octeto» es un triplete débil. Las cuentas de fuerzas ya eran correctas.

**5. M6 y el contenido 10 (R8288 a R8293).** *Energía menor que 10⁻¹⁰⁰, pero de unas ecuaciones recortadas.*

Eran la excepción: una simetría de orden 4 que protege a Higgs y protón sin nada ligero de más. Por primera vez se cumplen allí las dos condiciones de equilibrio, **cortando la energía a términos de 12 campos en M6 y de 8 o 10 en el contenido 10**. No son vacíos: más allá del corte aparecen ecuaciones nuevas, los campos son grandes y las fuerzas fallan entre 6 y 17 en los 29 puntos. M6 queda apartado con esa simetría; el contenido 10 sigue abierto.

**6. Las fuerzas de M2, conciliadas.** *Lectura de los tres programas, sin cálculo nuevo.*

Teníamos tres fallos mínimos distintos para las mismas 16 parejas de más. No se contradicen: preguntaban cosas distintas.

| fallo | pareja más ligera admitida | compañeros, desde |
|---|---|---|
| 0,56 | 5,6·10¹⁵ GeV | 1 TeV |
| 0,72 | 5,6·10¹⁵ GeV | 3 TeV |
| 1,09 | 1,4·10¹⁶ GeV | 2,5 TeV |

El tope es 0,5. M2 se queda cerca, y llega si las parejas que ayudan pesan algo menos.

**7. Elegidos contra reproducidos.** Solo filas nuevas.

| punto | elegidos | reproducidos | estado |
|---|---|---|---|
| M13, 33 campos | los campos, 23 direcciones y la escala de los compañeros | ninguna cantidad medida | apartado |
| M6, corte a 12 | simetría, campos, corte y números sorteados | ninguna cantidad medida | apartado con esa simetría |
| contenido 10, corte a 8 y 10 | lo mismo | ninguna cantidad medida | abierto |

**Qué significa para la meta.** Aún no tenemos un mismo objeto que dé las cuatro dimensiones y la materia: tenemos una condición de compatibilidad bien escrita. Lo más útil es la protección del protón con tres familias, porque dice qué buscar: una sola clase de carga por tipo de partícula y una simetría que cambie la energía.

**Cómo se sigue.** En marcha, sin conclusiones aquí: el origen, desde el modelo de seis dimensiones; los otros 21 modelos con la protección de M13 (eran 33: la lista estaba incompleta); y los conjuntos seguros de T3. Después, el contenido 10 con masas de tamaño razonable. J1 y J2 los lleva Astra.

*Registro: 59 resultados nuevos entre R8280 y R8390; uno retirado y uno sustituido. Detalle técnico: secciones 281 a 286 de `notes/e6-transposition-331.md`.*

## 27 de diciembre de 2026 (cuarta entrada) · Frente B: cuatro dimensiones a partir de los quarks, y una regla que ata masas, Higgs y protón

**La idea.** El dueño ha cambiado el rumbo: primero la estructura, y antes que nada buscar un origen común de las cuatro dimensiones y la materia. Desde hoy hay cuatro líneas fijas: ese origen, las relaciones entre cantidades medibles, un equilibrio que lo cumpla todo a la vez y las interacciones que deciden.

Salen dos resultados de estructura. **Uno dice que, en una cuerda heterótica, los quarks que vemos solo caben en cuatro dimensiones entre las pares. El otro, que las masas de la materia, la del Higgs y las vías del protón no son independientes.** Ninguno predice un número y los dos están sin revisar por otra persona. En lo concreto, un modelo nuevo, M14, tiene un equilibrio muy firme pero no protege al protón, y S1 se cae. Sigue sin haber ningún vacío que sea nuestro universo.

Los nombres M1 a M12 y T1 a T3 están en las entradas del 26 de diciembre. Nuevos: **M13** es C20-D627C772 y **M14** es 40658D881442. Cada trabajo es de un autor, casi siempre con un solo programa.

**1. D = 4 desde los quarks (R8220 a R8230).** *Demostración corta con álgebra exacta. Un autor; la revisión independiente está en marcha, así que no lo damos por establecido.*

**[Corregido en la quinta entrada: el primer hecho es una hipótesis imprescindible en esa forma exacta. Si solo se pide que las dos manos sean distintas, hay contraejemplos en 10 y en 6 dimensiones. La cuerda solo elimina D = 8.]**

Se supone una cuerda heterótica en su versión habitual (perturbativa), espacio plano y un número par de dimensiones D. Esa cuerda tiene un solo campo, llamado B, capaz de compensar defectos cuánticos. Y se usan dos hechos medidos:

- **La fuerza débil distingue un quark de un antiquark de la misma mano.** Actúa sobre el quark izquierdo y no sobre el antiquark izquierdo.
- **La fuerza del color no distingue manos**, y hay más dobletes de quarks de una mano que de la otra.

| D | ¿pueden tener cargas distintas partícula y antipartícula de igual mano? | ¿se puede compensar el defecto cuántico? | |
|---|---|---|---|
| 2 | no | no | fuera |
| **4** | **sí** | **no hay defecto** | **cabe** |
| 6 | no | sí | fuera, solo por el primer hecho |
| 8 | sí | no | fuera, solo por el segundo |
| 10 | no | no | fuera |

Hacen falta los dos hechos. No se usan ni la supersimetría ni el número de familias. Y pedir solo «materia que distinga manos» no basta: hay un modelo de cuerda en ocho dimensiones que la tiene.

**Un segundo camino.** Si el mismo giro actúa sobre el espacio y sobre las cargas, los planos de carga son los del espacio más cuatro. Una familia ocupa cinco planos de carga, y eso deja un plano de espacio: D = 4. Aquí el giro común se impone. No vale para nuestros modelos A₂³.

**Lo que no explica.** Por qué el mundo tiene cuatro dimensiones: las cargas se midieron en un mundo que ya las tenía. Tampoco sale que haya tres familias. No cubre dimensiones impares, otras cuerdas ni casos con más de un campo B.

**2. Una relación exacta entre masas, Higgs y protón (R8240 a R8247).** *Demostración con álgebra exacta, bajo hipótesis sobre las partículas y las fuerzas del modelo.*

La consistencia cuántica obliga a que ciertas sumas de cargas cuadren. De ahí salen dos igualdades, E1 y E2. En nuestros modelos A₂³ dicen esto:

- **Tres familias con masa, nada de más que sea ligero y un Higgs ligero protegido por una simetría no caben a la vez.** La misma cuenta que da masa a la materia permite la del Higgs, y entonces hay que ajustarla. Es lo que veíamos en M1, M2 y M4 sin saber por qué.
- **Con una partícula ligera de más, sí caben.** Lo mínimo es una de tipo d, una Q o un octeto de color. En M4 aparece así, con todas las masas de los down y de los leptones.
- **La única excepción** es una simetría de orden 4, la de M6 y el contenido 10. En cargas funciona; no hay todavía un equilibrio.
- **El protón.** Los tres miembros de cada grupo de vías lentas no pueden estar permitidos a la vez. Eso no lo protege: basta con que quede uno.

Comprobado sin ningún fallo en 42 146 elecciones del Higgs ligero. Son elecciones dentro de tres modelos, no 42 146 universos.

**El núcleo no es nuevo.** Ya estaba en resultados nuestros (R7110, R7360, R7420) y en un trabajo de Nir de 1995. Lo añadido son las partículas de más y el protón. No afirmamos originalidad.

**¿Y las fuerzas?** Hay dos relaciones más, R1 y R2, que las unen con las masas sin importar cuánto pesa cada partícula de más. *Es un argumento físico.* Dejan dos números sin fijar, J1 y J2, así que no predicen nada. **Corrección de Astra:** habíamos escrito que esos números cambian de un equilibrio a otro de M3. No está establecido, porque a las ecuaciones de aquellos puntos les faltaban 74 términos. Esta cuestión la lleva Astra.

**3. M14: el equilibrio más firme hasta ahora, y el protón (R8190 a R8195, R8260 a R8263).** *Energía menor que 10⁻¹¹⁶ y una sola ecuación con términos, a cualquier longitud. Supone que dos números, sin calcular, no son cero.*

| | M14, 21 campos |
|---|---|
| partículas de más | 11 de 14 parejas pesan con las fuerzas de la cuerda; las otras 3, solo al romper la supersimetría |
| Higgs | ligero sin ajustar, pero hay dos pares |
| fuerzas | fallo 0,27 (tope 0,5), **ajustado** moviendo 14 direcciones libres; no es una predicción |
| familias | solo una puede pesar |
| protón | **falla por unos 22 órdenes de magnitud** |

Si encendemos 26 campos pesan las 14 parejas, pero deja de haber equilibrio. Es el precio que anuncia el punto 2. Una salida sigue abierta: de 485 simetrías miradas en cinco modelos, dos dejan pesar a las tres familias y quitan la vía rápida del protón. Las dos son de M14.

**4. M13, encontrado en las líneas heredadas (R7876 a R7892).** *Espectro confirmado con un segundo programa del mismo autor.*

M13 junta por primera vez en A₂³ una simetría que protege del todo al protón, el top directo, las cargas en equilibrio y unas fuerzas que podrían encajar con partículas de más pesadas. Ninguno de los 239 anteriores juntaba todo eso. **Falta lo principal: comprobar que hay equilibrio.** Se está calculando. **[Quinta entrada: con esa simetría exacta y campos pequeños, no lo hay.]**

Las dos búsquedas del otro ordenador quedan cerradas. La del caso 20 se cortó a los 26 minutos de 75, y cerca del 60 % de sus modelos interesantes tiene un contenido que no hemos visto.

**5. T3: S1 no puede ser nuestro universo (R8200 a R8207, R8270 a R8276).** *Los 992 términos de tres campos, calculados. Los largos, estimados por su tamaño.*

La misma pieza da la masa del quark bottom y una vía rápida del protón. Si los campos son grandes, el protón se rompe, salvo con compañeros por encima de 2·10¹⁰ GeV. Si son pequeños, el protón aguanta, pero el bottom se queda casi sin masa y las fuerzas fallan por 7,5 o más. No hay punto intermedio. **S1 queda apartado y T3 sigue abierto:** hay 224 conjuntos donde el protón estaría a salvo. 99 están bloqueados, y de los otros 125 hemos probado 27, sin éxito. No es una prueba en contra.

**6. Resultados antiguos, revisados (R8180 a R8189).** De los 13 en riesgo por el error del signo, diez siguen en pie, uno pierde la mitad y dos estaban mal por otros motivos. Una muestra al azar de otros 12 sale entera bien. El segundo programa tenía su propia versión del fallo; ya está corregido y no cambia ninguna masa de M1, M3 ni M4.

**Correcciones por número.**

- **R7371, R7893, R7895 y R8166:** cambia el título. En R8166 se retira el fallo de 0,01, porque las masas estaban puestas a mano.
- **R6977:** cae la segunda mitad. En 2AD64A el Higgs protegido sí admite un conjunto sin ecuaciones imposibles hasta seis campos.
- **R7313:** los modelos 288738 y 20C9CC vuelven a estar abiertos.
- **R7486:** E7640B sí tiene permitidos los dos términos cortos que rompen el protón. Pasa a reserva.
- **M2 con 42 campos:** quedan 34 ecuaciones por resolver. No es un equilibrio.
- **R7252, R7253, R7255, R7264 y R7533:** aviso, por usar en la clase 23 de M3 la regla antigua con términos de menos. También **R7326**, el punto viejo de M1, que ya estaba rehecho.

**7. Clasificación: elegidos contra reproducidos.** Solo filas nuevas.

| punto | elegidos | reproducidos | cómo de firme |
|---|---|---|---|
| **M14, 21 campos** | los campos, 14 direcciones libres y la escala de los compañeros | tres familias, Higgs sin ajustar, top directo | equilibrio a toda longitud; protón, no |
| T3, S1 | los campos y las escalas | tres familias, un par de Higgs | equilibrio a toda longitud; **apartado** por el protón, el bottom y las fuerzas |

**Estados en el mapa.** Candidatos: M1, M2 y M14, este último solo como equilibrio. Abiertos: M13 y T3, entre otros. **M4 y M12 pasan a reserva:** con partículas de más pesadas sus fuerzas no bajan de 1,8 y 1,7, contra un tope de 0,5. Es una cuenta sencilla, sin las correcciones de la cuerda, y no los descarta.

**Qué significa para la meta.** Tenemos la primera frase del tipo «esta materia pide cuatro dimensiones», con sus condiciones escritas. Y sabemos qué hay que buscar: una partícula ligera de más, o una simetría de orden 4. Lo demás lleva siempre a ajustar el Higgs.

**Cómo se sigue.** En marcha, sin conclusiones aquí: la revisión de D = 4, la revisión y extensión de las relaciones a otro número de familias, y el equilibrio de M13. Después, los términos de tres campos de M14 que deciden su protón.

*Registro: 72 resultados nuevos entre R7876 y R8276, siete títulos corregidos y notas en los contradichos. Detalle técnico: secciones 273 a 280 de `notes/e6-transposition-331.md`.*

## 27 de diciembre de 2026 (tercera entrada) · Frente B: los primeros equilibrios que mandan los números verdaderos, y una corrección sobre el protón

**La idea.** Hasta ahora, casi todos nuestros equilibrios en M1, M4 y M12 dependían de números sorteados y de términos largos que pesaban más que los cortos. Hemos calculado muchos de esos números. **Aparecen los primeros equilibrios donde mandan los términos cortos, que sí conocemos.** A cada uno le falta algo: familias con masa, partículas de más que pesen, o las fuerzas. En T3 hay un equilibrio nuevo, S1, donde toda la materia de más podría pesar. **Y hay que corregir algo que dimos por bueno: en T3 el protón no está protegido.** Sigue sin haber ningún vacío que sea nuestro universo.

Los nombres M1 a M12 y T1 a T3 están en las entradas del 26 de diciembre. Cada trabajo es de un autor, casi siempre con un solo programa.

**1. M4, M1 y M12 con los números calculados (R8130 a R8147, R8170 a R8179).** *Ceros con 70 cifras o más, repetidos al integrar. Los términos más largos siguen sorteados, así que no son todavía vacíos del modelo.*

| | M4, 25 campos | M1, 35 campos | M12, unos 30 campos |
|---|---|---|---|
| ¿hay equilibrio en todos los sorteos probados? | sí | sí, y aguanta términos de diez campos | sí, sin usar ningún número, hasta términos de ocho |
| ¿mandan los términos conocidos? | a medias: la mitad de las ecuaciones no | sí en el punto mejor; justo en el guardado | no hace falta |
| partículas de más ligeras | **ninguna** | **ninguna** | al menos 4 parejas de 17 |
| familias que pueden pesar (up, down, leptones) | 1, 1 y 0 | 2, 2 y 1 | 1 up claro |
| Higgs | un par, puede pesar | un par, puede pesar | sin mirar |
| fuerzas, sin elegir masas (tope 0,5) | fallan por 8 | fallan por 3,1 a 3,5 | sin calcular |

- **Lo que cae.** El conjunto de M4 con 32 campos, el más completo de la entrada anterior, no tiene arreglo: una ecuación obliga a que un término de siete campos sea tan grande como uno de tres. *Demostrado, valgan lo que valgan los números.* De sus 33 conjuntos de repuesto no sirve ninguno entero. Los 25 campos son una parte de otro conjunto.
- **Un equilibrio muy firme, con mala materia.** M4 con 35 campos: las once ecuaciones posibles ya están y se cumplen en 12 de 12 sorteos. Pero su Higgs ligero no da masa al top.
- **M1, el choque.** Si el top sale de un término directo, o queda una pareja casi sin masa o no aparece equilibrio. Un conjunto de 37 campos deja partículas con color de 0,3 a 8 GeV, que ya se habrían visto: apartado. Y el protón pide compañeros por encima de 5·10¹¹ GeV, donde las fuerzas fallan por unos 10.
- **M12 con los 73 campos** sigue teniendo equilibrio, pero sin control: ahora sabemos por qué. Tres términos cortos solo se compensan con términos de siete u ocho campos.

**2. T3: el equilibrio S1 (R8160 a R8167).** *Equilibrio con 60 cifras, vuelto a resolver al integrar. Vale con términos de cualquier longitud; dos de sus ocho ecuaciones usan números que no conocemos, y aguanta seis elecciones distintas.*

- **Lo bueno.** Es el primero de T3 donde **todas** las parejas de más, las de carga fraccionaria incluidas, tienen permitida una masa. Son 14 y un solo par de Higgs. No deja fuerzas de más sobre la materia.
- **Las fuerzas.** Con esas parejas a 3000 GeV, la fuerza fuerte se dispara. Si las ponemos todas a 5·10¹³ GeV, un número elegido, el fallo es 0,42, por debajo del tope. No sabemos por qué pesarían tanto más que los compañeros. Con todo a la misma escala el fallo es 1,8.
- **Lo que falta.** Un quark up, el electrón y el muon no tienen masa de la cuerda. Los conjuntos más ligeros de la lista de 281 no se han podido resolver.

**3. Corrección: el protón en T3 (R8165).** *Etiquetas exactas; el programa corregido, ejecutado de nuevo al integrar.*

Dijimos que en T3 las dos vías rápidas que rompen el número de quarks eran cero para siempre. **Es falso.** El programa colocaba mal el color de un quark y contaba siempre cero. Con el color bien puesto, una de esas vías está permitida en A, P34, P36, P44 y P53, y la otra también. Al integrar hemos visto que **en el punto X pasa lo mismo.** En P29 una es cero y la otra no.

Que algo esté permitido no dice cuánto vale. En A, P34, P36, P44 y S1 están a la vez los dos ingredientes que hacen falta para que el protón se desintegre deprisa. **La vida del protón en T3 queda como problema abierto**, y se está calculando para S1.

**4. Una regla para saber qué números son cero (R8130).** *Exacta si las integrales convergen; comprobada en 1271 casos guardados, sin ningún error.*

Cada número de la energía es una integral que no cambia al permutar las partículas. Si al promediar sobre todas las permutaciones sale cero, el número es cero. Y si dos promedios son proporcionales, los números también. Es barata y evita sortear: en M12 los números sin conocer pasan de 228 a 75.

**5. Dos lecciones.**

- **Las ecuaciones que llegan tarde.** Algunas solo aparecen con términos de nueve campos o más. En M4, de 89 candidatos que iban bien hasta ocho campos, 68 se quedan sin equilibrio al llegar a once. A M12 con campos apagados le puede pasar.
- **Que exista no es saber dónde.** En M1 hay equilibrio con todos los sorteos, pero el sitio cambia, y con él la masa del top.

**6. Clasificación: elegidos contra reproducidos.** Solo filas nuevas o cambiadas. **M1, M4 y S1 no dan las fuerzas si no se elige una masa; en M12 no están calculadas.**

| punto | elegidos | reproducidos | cómo de firme |
|---|---|---|---|
| **M1, 35 campos** | los campos, el sitio que sube el top, la masa de los compañeros y otro parámetro del Higgs | tres familias, un Higgs, nada de más ligero, protón a salvo de la vía rápida | equilibrio en todos los sorteos; valores, no |
| **M4, 25 campos** | los campos, el sitio y la escala de los compañeros | tres familias, un Higgs, nada de más ligero, top pesado | la mitad de las ecuaciones, con números sorteados |
| **T3, S1** | los campos y una o dos escalas | tres familias, un par de Higgs | equilibrio a toda longitud; protón abierto |
| M12, con campos apagados | los campos; 20 direcciones libres | equilibrio y un top | materia incompleta |
| T3, P34 | 0 ajustados | **2 de 13**, sin la media del protón | corregida |
| T3, X | 0 ajustados | **2 de 13**, no 3 | corregida |

**Estados en el mapa.** M1 y M12 siguen como candidatos. M4 y T3 siguen abiertos, cada uno con un equilibrio candidato: el de 25 campos y S1.

**Qué significa para la meta.** En M1 el equilibrio ya no es el freno principal. Lo son las familias ligeras, los neutrinos y las fuerzas.

**Cómo se sigue.** En marcha, sin conclusiones aquí: la vida del protón en S1, los conjuntos con la serie bajo control y el repaso de resultados antiguos. Después, los pocos números que fijan el punto de M1 y el del top.

*Registro: 36 resultados nuevos (R8130 a R8147, R8160 a R8167, R8170 a R8179), uno sustituido (R8076) y cuatro títulos corregidos. Detalle técnico: secciones 266 a 272 de `notes/e6-transposition-331.md`.*

## 27 de diciembre de 2026 (segunda entrada) · Frente B: una simetría que escoge los campos, y qué partículas pueden pesar al romper la supersimetría

**La idea.** En vez de buscar equilibrios a ciegas, hemos dejado que una simetría elija qué campos se encienden. En M1 y M4 funciona: con términos mucho más cortos que antes aparecen soluciones sin partículas de más y con el Higgs ligero sin ajustar nada. Después las hemos pasado por una pregunta nueva: qué partículas ganan masa cuando se rompe la supersimetría. **Esa pregunta deja fuera dos de los tres conjuntos buenos y también los equilibrios exactos de T3.** Queda en pie uno de M1. **Sigue sin haber ningún vacío que sea nuestro universo.**

Los nombres M1 a M12 y T1 a T3 están en las entradas del 26 de diciembre. Los cuatro trabajos son de un autor y un solo programa.

**1. M1 y M4: los conjuntos que escoge la simetría (R8090 a R8097).** *Ceros con 70 cifras, repetidos al integrar. Son soluciones de unas ecuaciones cortadas, con números sorteados desde cinco campos por término; no son vacíos del modelo.*

| | M4, 32 campos | M1, 37 campos | M1, 35 campos |
|---|---|---|---|
| equilibrio desde términos de | 8 campos | **7 campos** (antes, 13) | 9 campos |
| partículas de más | ninguna | ninguna | un segundo par de dobletes, ligero |
| Higgs ligero sin ajustar | sí | sí | sí |
| familias que pueden pesar (up, down, leptones) | 3, 3 y 2 | 1, 1 y 1 | 1, 1 y casi nada |
| protón | falta calcular una vía lenta | falta calcular una vía lenta | esa vía, prohibida para siempre |
| ¿los términos largos se hacen pequeños? | no, crecen | no, siguen igual | sí, parece |
| ¿puede pesar su Higgs? (punto 3) | **no** | **sí** | **no** |

Lo que cada uno gana lo pierde en otro sitio: M4 da familias, M1 con 35 cuida el protón, M1 con 37 es el que no choca con nada medido, pero deja casi todas las familias sin masa. En ninguno salen los tamaños de las masas.

**2. T3: hay varios equilibrios exactos, y el punto casi limpio se cae (R8120 a R8129).** *Equilibrios con 60 cifras, repetida la cuenta de fuerzas.*

- **P34** es el mejor. Vale con términos de cualquier longitud, no ajusta ningún número y deja el Modelo Estándar con una fuerza oculta que nadie siente. Pueden pesar los tres up y los tres down. Hay otros cuatro parecidos.
- **Su problema:** le sobran 14 parejas con carga eléctrica fraccionaria. Si pesaran poco más que lo ya explorado, la fuerza fuerte se dispararía antes de llegar a la escala de la cuerda.
- **El punto A**, el que casi juntaba las fuerzas, no es un equilibrio en general: cuatro términos de trece campos lo rompen, con 38 condiciones para 38 direcciones. *Es un recuento; esos cuatro números no están calculados.* Además su fallo pasa de 0,86 a **1,08** con la cuenta más fina. El tope es 0,5.
- Ninguna fuerza oculta de T3 puede encerrar todas las cargas fraccionarias. *Exacto.*

**3. Quién pesa al romperse la supersimetría (R8150 a R8159).** *Las etiquetas son exactas; que de ellas salga una masa u otra es un argumento físico, sin ningún número calculado.*

Hay tres clases de pareja. Unas pesan muchísimo, en la escala de la cuerda. Otras pesan como los compañeros supersimétricos. Las de la tercera clase no pesan casi nada: centésimas de electronvoltio.

- **El Higgs también cuenta.** Si su término de masa es de la tercera clase, una partícula cargada, el chargino, pesaría menos de 80 GeV. El acelerador LEP pide más de 103,5. Les pasa a M4 con 32 campos y a M1 con 35: **apartamos esos dos conjuntos, no los modelos.** Hay otros 33 en M4 y 44 en M1 sin ese problema, todavía sin resolver.
- **Los seis equilibrios exactos de T3** (los que no dejan fuerzas de más sobre quarks y leptones) conservan alguna partícula fraccionaria sin masa suficiente.
- **Pero no es una condena.** De 11 334 conjuntos de T3, en 281 todas pueden pesar. El mejor deja solo cuatro parejas y falla en las fuerzas por 1,11, o 1,08 con la cuenta fina. Es un recuento: no está resuelto.
- **La letra pequeña.** Esas partículas serían estables y no se ven en la materia. Habría que suponer que el universo, tras el Big Bang, nunca pasó de unos 40 GeV si ellas pesan 3000. Es una hipótesis nuestra, no un resultado.

**4. ¿Cabe todo a la vez? Lo más cerca (R8110 a R8115).** *Búsqueda numérica corta: no encontrarlo no prueba que no exista.*

Pedimos Higgs ligero por simetría, tres familias con masa, nada de más y equilibrio. En 61 modelos no aparece completo. Lo más cerca es el contenido 52, al que le faltan dos masas; en los que cumplen todo menos el equilibrio sobran al menos tres condiciones, cuando antes sobraban de 6 a 56. El 52 vale como prueba de que casi cabe, no como modelo: sus fuerzas ya estaban descartadas por mucho (2,7).

**5. Errores nuestros.**

- **Una pareja contada dos veces (R8113).** Dos programas antiguos descontaban dos parejas donde había que descontar una. De los 65 modelos «con todo menos el equilibrio» quedan **62**, y de los 72 de una lista anterior, 69 como mucho. La conclusión no cambia: no hay una prohibición general. Falta corregir los programas y releer la lista.
- **El signo de los dobletes** también estaba mal en la primera búsqueda por simetría de M1 y M4. Las listas de hoy ya lo llevan bien.

**6. Correcciones y estados.** Dos títulos cambiados (R7893 y R8075) y notas en otros 22 resultados. En el mapa, **M1 sube a candidato** con el mismo criterio que M12: equilibrio resuelto y materia sin nada de más en el mismo punto. **T1 baja a reserva**, porque pasa el mismo examen que T3 y sale peor. **M4 y T3 siguen abiertos.** Candidatos: M1, M2 y M12.

**7. Clasificación: elegidos contra reproducidos.** Las filas de la entrada anterior no cambian, salvo T3:

| punto | elegidos | reproducidos | cómo de firme |
|---|---|---|---|
| **T3, P34** | **0** ajustados; modelo y campos | 2 de 13 garantizadas y media *(la media cae: corrección de la tercera entrada)* | equilibrio exacto; 14 parejas fraccionarias |
| T3, X | igual | 3 de 13 garantizadas *(son 2: tercera entrada)* | equilibrio exacto; aún más materia |
| T3, A | igual | sale de la lista | ya no se espera que sea equilibrio |

Los conjuntos del punto 1 no entran: llevan números sorteados y no se han comparado con nada medido.

**Qué significa para la meta.** Tenemos un filtro barato que antes no usábamos: mirar la etiqueta del Higgs y de cada partícula de más antes de resolver nada. Descarta pronto y dice dónde buscar: 281 conjuntos en T3, 33 en M4 y 44 en M1.

**Cómo se sigue.** En marcha, sin conclusiones aquí: los términos siguientes de M12, los números exactos de M4 y el mejor de los 281 conjuntos de T3. Después: los dos conjuntos de M1 donde el Higgs sí puede pesar y las familias salen mejor, y corregir la cuenta de parejas.

*Registro: 34 resultados nuevos (R8090 a R8097, R8110 a R8115, R8120 a R8129, R8150 a R8159). Detalle técnico: secciones 259 a 265 de `notes/e6-transposition-331.md`.*

## 27 de diciembre de 2026 (primera entrada) · Frente B: T3 tiene un equilibrio exacto, M3 pierde sus masas y M12 se deja resolver a medias

**La idea.** T3 es el modelo con mejor proporción de hipercarga, y ya sabemos qué da. Tiene un equilibrio que vale con términos de cualquier longitud, pero con mucha materia de más. Tiene también un candidato casi limpio, sin probar del todo, donde las fuerzas casi se juntan sin tocar nada. Al repetir las masas sorteadas como pide la simetría, **M3 pierde lo que lo hacía bueno; M1, M2 y M4 aguantan.** **Sigue sin haber ningún vacío que sea nuestro universo.**

Los nombres M1 a M12 y T1 a T3 están en las entradas del 26 de diciembre.

**1. T3: dos puntos distintos (R8070 a R8079).** *Contenido por dos programas; lo demás, uno. Un autor. Al integrar he repetido el contenido, el punto X y las fuerzas: sale igual.*

| | punto X | punto A |
|---|---|---|
| ¿es un equilibrio? | **sí, con términos de cualquier longitud** | solo comprobado hasta doce campos por término |
| fuerzas | Modelo Estándar y dos ocultas que la materia conocida no siente | Modelo Estándar y dos ocultas, igual |
| materia de más sin masa | mucha: todas las parejas de media carga, 5 de tipo d y 2 de dobletes | **dos parejas**, las dos con carga fraccionaria |
| familias que pueden pesar | un up y un leptón | los tres up, dos down y los tres leptones |
| masa del Higgs | prohibida | prohibida |
| ¿se juntan las fuerzas? | no | **por poco no: fallan por 0,86, con tope 0,5** |

- **El 0,86 sale sin ajustar ningún número.** T1 daba 6,7 y T2 8,6. No es un aprobado. Además supone que el resto de la materia pesa mucho, y en A muchas parejas solo ganan masa con términos de nueve campos o más.
- **El peligro de A.** A partir de trece campos hay 37 condiciones para 37 direcciones libres. Si no se cumplen, el punto no existe. Se está mirando.
- **El top** vale la intensidad de la fuerza común por la mezcla del Higgs, exacto, como en T1 y T2. Que solo pese uno de los tres up depende de esa mezcla: es una elección.
- **El protón.** Las dos vías rápidas de desintegración son cero para siempre entre las partículas ligeras. *[Corrección del 27 de diciembre, tercera entrada: es falso, por un error de color en el programa. Las dos están permitidas en A y en X, y el protón de T3 es un problema abierto.]* Pero otro término que sí está permitido en A haría los neutrinos demasiado pesados, salvo una mezcla de una parte en mil. *Esto último es una estimación.*
- **Una regla exacta, probada en T1, T2 y T3.** Si una simetría de este tipo protege el equilibrio, alguna pareja con carga fraccionaria se queda sin masa. No es mala suerte de cada búsqueda.

**2. Las masas sorteadas, bien hechas (R8080 a R8089).** *Un programa para los rangos; los ceros de M3 tienen además un argumento algebraico.*

- **M3 pierde su contenido de materia.** Su equilibrio sigue en pie, pero siete masas que publicamos son **exactamente cero** hasta términos de diez campos: tres parejas d, el octeto, el triplete débil, la del Higgs y otra pareja de dobletes. Un quark up también se queda sin masa. No depende de ningún sorteo: cuatro campos ocultos apuntan en la misma dirección y todo lo que podía dar esas masas se anula.
- **Sus cuentas de aciertos ya no valen y no hay otra nueva.** M3 sigue abierto por otra rama, donde octeto y triplete sí pesan.
- **M1, M2 y M4 conservan qué pesa y qué no** en los puntos mirados. Cambian los valores: la masa del Higgs de M1 se mueve hasta un factor 2,4.
- **M1, punto B2: 11 de 13, confirmado.**

**3. Otro error nuestro: un signo (R8100 a R8105).** *Corregido en su origen; el signo tiene una comprobación independiente.*

- **Qué era.** Dos dobletes débiles que son piezas de un mismo campo oculto llevan un signo menos al intercambiarlos. Los programas de búsqueda amplia lo ponían mal: quitaban términos permitidos y admitían prohibidos.
- **Qué cambia.** Casi nada de lo repetido. En M4 faltaba una pareja por culpa de este signo.
- **Qué no sabemos.** De 463 resultados que usan esos programas, 17 se han repetido y siguen; 433 se han dado por buenos leyéndolos, sin repetirlos; **13 están en riesgo** y llevan un aviso.

**4. M12: resuelto, pero no el modelo de verdad (R8106 a R8109).** *Un programa y un autor; ceros con 90 cifras.*

- **Lo bueno.** Con los números verdaderos hasta cuatro campos, ocho de ocho arranques llegan a un equilibrio con los 73 campos encendidos y sin nada suelto. Todas las parejas de más pesan y pueden pesar las tres familias enteras.
- **Lo que lo frena.** Faltan 228 números sin calcular, que se han sorteado. Y los términos de ocho campos pesan más que los de tres, justo al revés de lo que haría fiable el cálculo.
- **La masa del Higgs** es cero hasta seis campos encendidos y aparece con siete: habría que ajustar un número.
- M12 sube a candidato. **No es un vacío del modelo.**

**5. Higgs ligero y tres familias sí caben juntos (R7893 a R7898).** *Recuento de reglas, con dos programas en 65 casos.*

- En 65 modelos de la clase de M1 caben a la vez un Higgs ligero sin ajustar, todas las parejas de más pesadas y tres familias con masa. **No hay una prohibición general.**
- **El precio es el equilibrio.** En esos 65 sobran entre 6 y 56 condiciones con todos sus campos encendidos. Hay una razón exacta detrás: la carga que protege al Higgs está ligada a la fuerza anómala. No dice nada de encender menos campos.
- En M2, sin exigir la paridad que cuida del protón, falta solo un quark up. No está resuelto.

**6. Correcciones.** Los dos vacíos de M3 «con todo lo demás pesado» (R7514, R7563) y su rango 3 (R7566): título corregido. Las 22 cuentas, masas y fuerzas de M3 que usaban esas masas: sustituidas. Otro punto antiguo de M3 (R7252, R7533): sin apoyo, no refutado. Diez marcas de «provisional» de M1, M2 y M4, levantadas del todo o para lo que pesa y lo que no.

**7. Clasificación: números elegidos contra cosas reproducidas.** Nada se descarta por tener números elegidos.

| modelo y punto | elegidos | reproducidos | cómo de firme |
|---|---|---|---|
| M1, punto B2 | 3 y 20 posiciones ajustadas | **11 de 13** con el sorteo que lo definió; 9 o 10 con otros | repetido |
| M1, equilibrio de grado 7 | 5 | 11 de 13 en el 5 % o 15 %; 10 o 9 en la mitad | qué pesa, repetido; porcentajes, no |
| M1, punto 28 | 3 | 9 lo típico; 10 en 5 de 20 | igual |
| M1, punto A2 | 3 | 7 u 8 de 13 | repetido con cuatro sorteos |
| M1, punto 23 | 4 | 9 de 13 | **provisional** |
| M2, 32 campos | 7 | 7 fijos y de 0 a 2 más | firme hasta ocho campos |
| M7 | 13 | 9 o 10 de 13 | neutrinos sin repetir |
| M4, grado 10 | 3 | 7 de 13 | qué pesa, repetido; cuenta, no |
| M3, grado 10 | 40 | **sin cuenta válida** | — |
| SU(3)⁷ | **0** | 3 de 13; sin top | sin sorteos |
| T1, equilibrio exacto | **0** ajustados | 2 garantizadas; top posible | sin sorteos |
| **T3, punto X** | **0** ajustados; red, lectura y campos | **3 garantizadas** *(son 2: tercera entrada)*; top posible; mucha materia de más | sin sorteos |
| T3, punto A | igual | 1 garantizada y dos a medias | **no es un equilibrio probado** |

M12 no entra: con 228 números sin conocer no se puede comparar con nada medido.

**Qué significa para la meta.** Dos cosas buenas que antes solo veíamos por separado están ahora en un mismo modelo, T3, pero en dos puntos distintos. La pregunta es si existe uno intermedio. Y la caída de M3 enseña que hay que contar lo que pesa después de aplicar la simetría oculta, no antes.

**Cómo se sigue.** En marcha, sin conclusiones aquí: las condiciones de trece campos en el punto A, las listas de M1 y M4, y conjuntos que protejan al Higgs con menos condiciones. Después: los 27 números de cinco y seis campos de M12, los 13 resultados en riesgo y la otra rama de M3.

*Registro: 36 resultados nuevos (R7893 a R7898, R8070 a R8089, R8100 a R8109), 22 sustituidos, tres títulos corregidos y notas con fecha en otros 60. Detalle técnico: secciones 251 a 258 de `notes/e6-transposition-331.md`.*

## 26 de diciembre de 2026 (séptima entrada) · Frente B: un error en cómo sorteábamos, lo que la estructura da sin sortear, y un equilibrio exacto en T1

**La idea.** Hemos encontrado un error nuestro, y estaba en los dos programas. Cuando no sabemos calcular un número lo sorteamos, pero sorteábamos por separado números que una simetría oculta obliga a ir juntos. Eso daba masa a partículas que no la tienen. **El mejor punto de M1 baja de 12 a 11 aciertos de 13, y todas las cuentas que llevan masas sorteadas quedan como provisionales.** La parte buena es la que no depende de sorteos: T1 tiene un equilibrio que vale con términos de cualquier longitud, y en M1 caben a la vez, por pura estructura, casi todas las cosas que pedimos. **Sigue sin haber ningún vacío que sea nuestro universo.**

Los nombres M1 a M12 y T1 a T3 están en las dos entradas anteriores.

**1. El error (R8060 a R8069).** *Calculado con 50 cifras; un autor; la corrección no tiene segundo programa.*

- **Qué pasaba.** Los modelos tienen fuerzas ocultas, y cada una relaciona varios términos entre sí. Hay que sortear un número por cada combinación permitida, y sorteábamos uno por término. Los términos cuyo valor sí conocemos ya cumplían la regla: no se mueven al corregir.
- **Qué está corregido:** solo la parte neutra (los neutrinos) de M1, M3 y M4.

| | antes | ahora |
|---|---|---|
| M1, neutrinos pesados sin masa a grado 7 | 5 | **7** |
| M1, punto B2: neutrino corriente más pesado | 0,47 eV, pasaba | **6,8 eV, falla** (tope 0,5) |
| M3, neutrinos pesados sin masa | ninguno | **2, y un tercero casi** |
| M3, neutrino corriente | muy ligero | **2000 a 5500 eV** |
| M4 | falla | falla igual |

- **B2 era el punto donde todo cabía a la vez.** Ya no lo enseña. Que las condiciones de M1 puedan cumplirse juntas queda **sin probar**, no refutado: no se ha buscado otro punto.
- **Qué es provisional.** Las masas de los quarks de más, del octete, del triplete débil y de las tres familias se sortearon igual de mal. Se están repitiendo (`sym-coefficients`). Hasta entonces no hay que apoyarse en ninguna cuenta de aciertos que las use.
- Había además un error menor en ocho programas: quitaban la dirección equivocada al descontar partículas que se comen las fuerzas rotas. Arreglado; por sí solo no cambia ninguna cuenta.

**2. Lo que da la estructura sola (R8030 a R8038).** *Un programa, un autor. Es existencia para números generales, **no** equilibrios calculados.*

Una simetría de orden 3 puede anular la energía entera, con términos de cualquier longitud, si se encienden los campos adecuados. Quedan pocas ecuaciones y se pueden contar.

| | campos encendidos | equilibrio posible desde términos de | parejas de más que quedan sin masa | Higgs ligero | lo que falla |
|---|---|---|---|---|---|
| **M1** | 31 | 13 campos | **ninguna** | **protegido, sin ajustar** | protón por la vía de dimensión 5; el up y el electrón, sin masa |
| M2 | 25 | 11 | **ninguna** | un ajuste | un quark up y los tres leptones cargados no pesan |
| M4 | 49 | **7** | una de tipo electrón | **protegido, sin ajustar** | ni down ni leptones cargados pesan |
| M10 | 37 | 10 | el triplete débil | un ajuste | esa partícula |

- **Lo nuevo:** en M1 caben juntos equilibrio, parejas de más pesadas, Higgs ligero y top, sin ajustar ningún número. No lo habíamos visto en ningún otro.
- **El precio es serio.** Compensar términos de tres campos con otros de trece pide campos de tamaño uno, y ahí la serie no está bajo control. Los números verdaderos podrían además cumplir igualdades que lo cambien. Por eso M1 sigue **abierto** y no sube de estado.
- M9 no tiene ninguno entre los 25 conjuntos mirados. Las listas de M1 (17 de 273 simetrías) y de M4 (6 de 132) están casi enteras por mirar.

**3. T1 y T2, a fondo (R8050 a R8058).** *El contenido, por dos caminos; lo demás, un programa y un autor.*

- **El top ya tiene número, y es exacto:** su acoplo es la intensidad de la fuerza común, unos 0,7, multiplicada por la mezcla del Higgs, que como mucho vale 1. Sin mezcla daría unos 178 GeV por un factor menor que 1, donde se miden unos 163. Es el tamaño correcto, no una predicción.
- **T1 tiene un equilibrio exacto:** 75 campos, sin conocer ningún número, con términos de cualquier longitud. Ya teníamos equilibrios así en SU(3)⁷, sin top, y en M1, con dos parejas de más sin masa. **Pero** le quedan sin masa para siempre tres parejas de tipo electrón, cinco de dobletes, dos de tipo d y partículas con media carga eléctrica. También el up y el charm.
- **T2 no tiene ninguno que hayamos encontrado,** y aquí corregimos lo de la entrada anterior: **no se queda solo con el Modelo Estándar.** Le sobra siempre un fotón oculto. Solo lo sienten sus partículas de media carga, así que no choca por sí solo con lo medido. T2 pasa a reserva.
- **Una regla, probada solo en T1 y T2:** si todas las partículas de media carga reciben masa por los términos de la energía, ninguna simetría de este tipo puede proteger el equilibrio.
- **Las fuerzas fallan.** Sin ajustar nada, por 6,7 en T1 y 8,6 en T2, con tope 0,5. Lo mejor que da la simetría en T2 es 3,8.
- **Cuenta:** T1 garantiza 2 comprobaciones de 13. T2, ninguna completa.

**4. M2: por qué dos programas daban fuerzas distintas (R8068).** Uno decía que fallan por 8,1 y el otro por 3 o 4. La diferencia principal es una regla: el primero exige que las supercompañeras pesen al menos 3·10¹⁰ GeV, para que el protón aguante, y el segundo las dejaba libres. Con la misma regla se quedan a entre 0,1 y 1,3 uno del otro. **Fallan las dos veces.**

**5. Otras correcciones.** «Los neutrinos de M3 son de Majorana y los 52 pesados tienen masa» (R7666, R7762): sustituido. «No hay conflicto entre las comprobaciones de M1» (R7933): sin probar. «T2 deja exactamente el Modelo Estándar» (R8018): falso. «Cinco neutrinos pesados sin masa» en M1 (R7831): son siete.

**6. Clasificación: números elegidos contra cosas reproducidas.** Nada se descarta por tener números elegidos. **Las filas marcadas con (p) son provisionales** hasta que se repitan las masas sorteadas.

| modelo y punto | elegidos | reproducidos | qué depende de sorteos | programas |
|---|---|---|---|---|
| M1, punto B2 **(p)** | 3 y 20 posiciones ajustadas | **11 de 13** en 1 de 80 (antes 12); 9 lo típico | casi todo | uno |
| M1, equilibrio de grado 7 **(p)** | 5 | 11 de 13 en el 5 % o 15 %; 10 o 9 en la mitad | seis campos o más | uno |
| M1, punto 28 **(p)** | 3 | 9 lo típico; 10 en 5 de 20 | seis campos o más | dos, con el mismo error |
| M1, punto 23 **(p)** | 4 | 9 de 13 | seis campos o más | uno |
| M1, punto A2 **(p)** | 3 | 8 de 13 en 29 de 40 | seis campos o más | dos, con el mismo error |
| M2, 32 campos **(p en lo sorteado)** | 7 | 7 fijos y de 0 a 2 más | el equilibrio, nada hasta ocho campos; bottom y tau sí | uno |
| M7 **(p)** | 13 | 9 o 10 de 13 | seis campos o más | uno |
| M4, grado 10 **(p)** | 3 | 7 de 13 | cinco campos o más | uno |
| M3, grado 10 **(p)** | 40 | 3 de 12 | en parte desde cinco | dos, con el mismo error |
| SU(3)⁷, los tres equilibrios | **0** | 3 de 13; sin top | **nada** | uno |
| **T1, equilibrio exacto** | **0** ajustados; red, lectura y campos | **2 de 13 garantizadas**; top posible | **nada** | uno |
| T2, hasta seis campos | la pareja de Higgs ligera | ninguna garantizada | **nada** | uno |

M5, 34D177 y F73D17 siguen como estaban y tampoco se han revisado. T3 se está estudiando. Los conjuntos del apartado 2 no entran: no son equilibrios resueltos.

**Qué significa para la meta.** Los sorteos nos estaban dando aciertos y fallos que no eran del modelo. Las simetrías, en cambio, dan respuestas que no se mueven: ya hay tres modelos con un equilibrio exacto (SU(3)⁷, M1 y T1). En los tres sobra lo mismo, partículas de más que se quedan sin masa. En el conjunto nuevo de M1 eso no pasa, y su problema es otro: campos demasiado grandes.

**Cómo se sigue.** Primero, repetir las masas sorteadas como pide la simetría y rehacer las trece comprobaciones. En marcha, sin conclusiones aquí: eso mismo, T3 a fondo y la prohibición de la masa del Higgs. Después, terminar las listas de M1 y M4 buscando equilibrios con términos más cortos.

*Registro: 28 resultados nuevos (R8030 a R8038, R8050 a R8058, R8060 a R8069), tres sustituidos (R7666, R7762, R7831), cuatro títulos corregidos y notas con fecha en 41 anteriores. Detalle técnico: secciones 244 a 250 de `notes/e6-transposition-331.md`.*

## 26 de diciembre de 2026 (sexta entrada) · Frente B: tres modelos nuevos que nada empuja fuera de su sitio, M2 resuelto otra vez, y hasta dónde llega la paridad que cuida del protón

**La idea.** Casi todos nuestros modelos llevan una fuerza «anómala» que los obliga a encender campos. En la entrada anterior sospechábamos que los que no la llevan no podían tener un quark top pesado. **Era falso:** hay tres, T1, T2 y T3, con tres familias, las fuerzas del Modelo Estándar, el top permitido y un equilibrio comprobado con términos cortos. Además M2 está resuelto con sus números verdaderos y ya no depende de sorteos hasta términos de ocho campos; con nueve se complica. **Sigue sin haber ningún vacío que sea nuestro universo.**

Nombres nuevos: T1 = A₃⁸ n.º 8 con k_Y = 8/3 · T2 = A₃⁸ n.º 8 con otro desplazamiento y k_Y = 11/3 · T3 = A₄⁶ n.º 9 con k_Y = 5/3 · M12 = 681DC3917E31. Los de M1 a M11 están en la entrada anterior.

**1. T1, T2 y T3 (R8010 a R8019).** *Un programa, un autor, sin revisar. Cargas y anomalía en fracciones exactas; sin sorteos.*

*[Corrección del 27 de diciembre, sexta entrada: «rígido» quiere decir que ningún campo sin carga cambia el espacio interno. En T1, T2 y T3 hay campos con carga oculta que sí lo hacen crecer.]*

De los 107 modelos rígidos sin fuerza anómala, 43 tienen una lectura con el top permitido, y 14 llegan además al Modelo Estándar con un equilibrio explícito. Los tres mejores:

| | T1 | T2 | T3 |
|---|---|---|---|
| fuerzas que quedan | Modelo Estándar y dos ocultas | **solo el Modelo Estándar** | Modelo Estándar y una oculta |
| equilibrio seguro con términos de hasta | **7 campos** | 5 | 5 |
| quarks Q y u de más | dos parejas u | **ninguno** | dos parejas u |
| top directo | permitido | permitido, y **un solo** quark up pesado | permitido, hasta tres a la vez |
| proporción de hipercarga (la habitual es 5/3) | 8/3 | 11/3 | **5/3** |
| términos cortos peligrosos para el protón | sí | **no** | sí |

- **T2 es el más limpio.** Que solo uno de los tres quarks de tipo up sea pesado es lo que se mide, y no lo habíamos pedido.
- **Por qué fallaba la sospecha.** Solo habíamos mirado hipercargas que respetan el grupo que rodea al color y a la fuerza débil. Al permitir romperlo en un paso, aparecen.
- **Lo que falta, y es mucho.** «Permitido» quiere decir que ninguna regla lo prohíbe: nadie ha calculado si el término del top vale algo. El equilibrio no está probado con términos más largos. No hay cuenta de fuerzas ni de masas, y quedan partículas de más. En T2 la hipercarga es la menos favorable de las tres.

**2. M2, resuelto otra vez (R8040 a R8048).** *Un programa para los ceros y los valores; equilibrio con 90 cifras.*

- **El equilibrio sigue ahí:** los mismos 32 campos, a un 3,5 % del punto antiguo, con las fuerzas justas del Modelo Estándar. En sus ecuaciones queda un solo número sin conocer, y un campo lo compensa valga lo que valga. Hasta términos de ocho campos **no depende de ningún sorteo**.
- **Con nueve campos se pierde, en general.** Aparecen tres términos nuevos que obligan a apagar campos. Quedan equilibrios con 24 y con 20, pero en ellos bottom, tau, charm y muon no tienen masa. Solo se salvaría si los tres números cumplen una igualdad concreta; está por calcular.
- **Cuenta: 7 elegidos contra 7 fijos, y de 0 a 2 más según el sorteo.** Antes decíamos 8 o 9. Fallan siempre las dos comprobaciones de las fuerzas, el tercer quark up y los neutrinos, que salen demasiado ligeros. El término que daba masa al charm parece ser cero.
- **Una duda cerrada.** Los dos programas antiguos discrepaban en los neutrinos. Los dos tenían el mismo error, un signo complejo cambiado al quitar partículas que se comen las fuerzas rotas, cada uno en un sitio. Las masas de neutrino de 0,01 a 2,7 GeV no existen.

**3. Hasta dónde llega una paridad de materia exacta (R7866 a R7874).** *Cálculo por reglas, sin usar los números de la energía; un programa.*

Es un signo que prohíbe las vías rápidas de desintegración del protón. La pregunta es qué más cabe con él en los 169 contenidos de la clase de M1:

| se pide, a la vez que la paridad | contenidos |
|---|---|
| cargas en equilibrio con todas las fuerzas ocultas | 147 de 169 |
| y además top directo | 115 |
| y además masa permitida para todas las parejas de más y las tres familias | 112 |
| y además la masa del Higgs prohibida | **ninguno** |

- **El Higgs ligero no sale gratis.** La paridad solo retrasa su masa. Donde más, en M2 (seis campos encendidos) y en M12 (siete).
- **M12 es el mejor situado.** La cuenta de ecuaciones da equilibrio desde ocho campos y no deja ninguna dirección libre: términos más largos lo moverían sin quitarlo, si son pequeños. No está resuelto.
- **En M2 hay un conjunto de 42 campos con el Higgs protegido a todo orden** y masa permitida para las 16 parejas de más. **El precio:** solo dos quarks de tipo up, uno de tipo down y un leptón pueden pesar.
- 1DA63C5D8ADB pasa a reserva: es el único contenido que pierde aquí la paridad.

**4. M11: disputa cerrada (R7858 a R7864).** *El recuento es exacto; lo demás, un programa.*

Dos estudios decían cosas opuestas. M11 **no** puede conservar la simetría que protegía del todo al protón: dejaría sin masa una partícula con carga eléctrica. El estudio que lo aprobaba no miraba esas partículas. Pero **sí** puede conservar la paridad de materia, y sigue abierto. Con todos sus campos encendidos no hay equilibrio con términos de seis campos; faltan conjuntos menores. Sus fuerzas se unen eligiendo una masa, y eso lo hace también el 89 % de los contenidos inventados: no predice nada.

**5. Correcciones.**

- «Sin fuerza anómala no hay top directo» (R7988): refutado.
- De los 25 modelos de la segunda búsqueda, 2 protegen al protón del todo y 20 en parte; decíamos 3 y 19 (R7310, R7313).
- Un Higgs protegido en M2 no deja sin masa al octete de color, si se encienden varias componentes de cada campo oculto (R6894).
- El mismo descuido de los neutrinos aparece en otros cinco programas, usados en M1, M3, M4 y M5. **No sabemos todavía si cambia alguna masa**; se está revisando.

**6. Clasificación: números elegidos contra cosas reproducidas.** Nada se descarta por tener números elegidos.

| modelo y punto | elegidos | reproducidos | qué depende de sorteos | programas |
|---|---|---|---|---|
| M1, punto B2 | 3 y 20 posiciones ajustadas | 12 de 13 en 1 de 80; 9 lo típico | casi todo | uno |
| M1, equilibrio de grado 7 | 5 | 11 de 13 en el 5 % o 15 %; 10 o 9 en la mitad | seis campos o más | uno |
| M1, punto 28 | 3 | 9 lo típico; 10 en 5 de 20 | seis campos o más | **dos** |
| M1, punto 23 | 4 | 9 de 13 | seis campos o más | uno |
| M1, punto A2 | 3 | 8 de 13 en 29 de 40 | seis campos o más | **dos** |
| **M2, nuevo, 32 campos** | 7 | **7 fijos y de 0 a 2 más** | el equilibrio, nada hasta ocho campos; bottom y tau sí | uno |
| M2, nuevo, punto de 24 campos | 10 | 9 de 13 | algunas masas | uno |
| M7 | 13 | 9 o 10 de 13 | seis campos o más | uno |
| M4, grado 10 | 3 | 7 de 13 | cinco campos o más | uno |
| SU(3)⁷, los tres equilibrios | **0** | 3 de 13; sin top | **nada** | uno |
| M3, grado 10 | 40 | 3 de 12 | en parte desde cinco | dos |
| **T1, T2 y T3** | red, lectura y campos encendidos | aún sin cuenta: ninguna masa calculada | **nada** | uno |

Las filas que no cambian (los otros puntos de M1, M5, 34D177 y F73D17) están en la entrada anterior. M11 y M12 no entran: no tienen equilibrio resuelto.

**Qué significa para la meta.** Tenemos dos caminos distintos. En M2 casi todo es comprobable, y el obstáculo está localizado en tres números. En T1, T2 y T3 el punto de partida es más limpio, pero falta casi todo por calcular. Lo común es el Higgs: ninguna simetría de las miradas lo deja ligero sin quitar masa a otra cosa.

**Cómo se sigue.** En marcha, sin conclusiones aquí: el estudio a fondo de T2 y T1, la cuenta de ecuaciones en los demás modelos y la revisión de los cinco programas. Después, los tres números de nueve campos de M2 y los términos cortos de M12.

*Registro: 35 resultados nuevos (R7858 a R7864, R7866 a R7874, R8010 a R8019, R8040 a R8048), uno refutado (R7988) y notas con fecha en otros 24. Detalle técnico: secciones 237 a 243 de `notes/e6-transposition-331.md`.*

## 26 de diciembre de 2026 (quinta entrada) · Frente B: una regla para los números que sorteábamos, y lo que cambia al usarla

**La idea.** Muchos de nuestros puntos dependían de números que no sabíamos calcular y sorteábamos. Hoy tenemos **una regla que da buena parte de ellos con números enteros, sin hacer ninguna integral**, y que dice cuáles son cero exacto. Ha acertado 19 valores antes de medirlos. También trae una mala noticia: 54 de los números que sorteamos en M2 son cero, así que **su mejor punto queda en suspenso**. Aparte, el modelo de las tres familias, SU(3)⁷, tiene dos equilibrios nuevos sin ajustar nada, pero **el top no pesa en ninguno**; y ningún modelo guardado puede quedarse en el punto donde todo se calcula de forma exacta. **Sigue sin haber ningún vacío que sea nuestro universo.**

Nombres cortos: M1 = 551D40AD725A · M2 = 0D0A9B9832EE · M3 = B565D9970A05 · M4 = C14C91A0588D · M5 = E62FC0CF2572 · M6 = E16B8B00F3E2 · M7 = 0EF54B38C4FD · M8 = 28:666 · M9 = A2875013B181:0:2 · M10 = ADE85C047396:0:1 · M11 = 5FFD60EB0115.

**1. La regla de los coeficientes (R7970 a R7978).** *Un programa, un autor, sin revisar. Cada parte lleva su grado de confianza.*

- **Términos de cuatro campos: resuelto, salvo un caso.** Los 2998 valores guardados con dos campos torcidos como mucho salen de una suma finita de datos de la red, con su signo. *Deducido y comprobado uno a uno.* Con cuatro campos torcidos aún falta.
- **Los ceros tienen explicación.** Algunos números salían cero sin que ninguna regla lo dijera. Es una simetría: al intercambiar dos puntos de la integral, la suma cambia de signo, y algo igual a su contrario es cero. *Deducido; ningún cero falso en los valores probados.* La regla da 54 ceros más en M2 y 19 más en M1.
- **Términos de cinco y seis campos: en parte.** 821 valores guardados coinciden y ninguno discrepa. En M1 la regla dio 19 números de seis campos **antes** de integrarlos, y los 19 salieron bien (son ocho integrales distintas). *Calculado; el número se reconoce, no se demuestra.*
- **Dónde falla.** Hay números que no se dejan escribir con potencias de 2 y de 3 (dos de cinco campos en M1), y no sabemos tratar los términos con cuatro campos torcidos o más. No hay una fórmula única.
- **Corrección nuestra.** Ayer decíamos que todos los números exactos se escriben con un 2, un 3 y una constante, «sin excepción». Hay excepciones. La mayoría sí cumple (92 de 100, cuando el azar daría 64).

**2. Qué cambia en M1 y M2.**

- **M2: punto en suspenso.** De los 197 números que se sortearon en él, 54 son cero. La cuenta de 8 o 9 de 13 con 7 elegidos era correcta para aquellas ecuaciones, pero no son las del modelo. Hay que resolverlo otra vez; ya está encargado.
- **M1: aguanta.** Hemos mirado sus 19 ceros nuevos y ninguno entra en las ecuaciones de su equilibrio de 34 campos. De los dos números de ocho campos que podían romperlo, uno parece cero por dos vías (*calculado, no demostrado*) y el otro lo es por una regla sin contrastar en ese caso. **Nada de lo hallado impide que el equilibrio siga a ocho campos**; no está probado que siga.

**3. SU(3)⁷: la fuerza oculta no basta, y dos equilibrios nuevos sin top (R8000 a R8007, R8020 a R8027).**

- **La fuerza oculta** podía dar masa a lo que sobra. No llega: hacen falta unos 2·10¹⁵ GeV y con la intensidad habitual daría 10⁻⁵ GeV. Solo se acerca si la cuerda es tan intensa que nuestros cálculos dejan de valer. *Estimación.*
- **Dos equilibrios nuevos** valen para casi cualquier valor de los números desconocidos, con exactamente las fuerzas del Modelo Estándar, **ningún número ajustado** y la masa del Higgs protegida por una simetría. Las parejas Q, u y d de más pueden pesar. *La cuenta de ecuaciones es exacta; que valga a todo orden es un argumento.*
- **El top no tiene masa en ninguno, con ningún coeficiente.** Los Higgs que quedan ligeros solo tocan quarks que se vuelven pesados. La simetría que protege al Higgs es la que quita el top. Quedan además sin masa dos o tres parejas de electrones y alguna partícula de color.
- El modelo pasa a **reserva**: con campos pequeños ya no hay más donde mirar en esta lectura.

**4. M8: se confirma lo bueno, y falta el equilibrio (R7990 a R7998).** *Dos programas para la protección del protón; uno para lo demás.*

- La simetría que protege al protón para siempre está confirmada por un segundo programa.
- **No hay equilibrio con términos de hasta seis campos**, valgan lo que valgan los números mientras no sean cero. Con siete campos el obstáculo desaparece, pero nadie ha encontrado aún el punto. Por eso baja de candidato a **abierto**.
- La otra simetría, la que podía cuidar del Higgs, no puede convivir con la del protón. Un Higgs ligero pide un ajuste.
- **El octete de color puede pasar.** Decíamos que su masa tendría que venir de la rotura de la supersimetría. Puede llegar a unos 10⁷ GeV, y el límite experimental es de unos 2000 GeV.

**5. El punto exacto: ninguno de los nuestros puede quedarse (R7980 a R7989).** *Calculado con enteros; una parte demostrada.*

Hay un punto donde la cuerda se resuelve sin aproximaciones. Casi todos los modelos tienen allí una fuerza «anómala» que los empuja fuera. Los que no la tienen son pocos (5 de 768 en la clase de M1), y ni M1, ni M2, ni M3, ni M4 están entre ellos. A todos los que podrían quedarse les sobran partículas sin masa, y ninguno de los 18 mirados tiene top directo.

Lo que sí ha salido es un criterio limpio: **si las fuerzas forman un grupo semisimple de rango completo (sin fuerzas sueltas de tipo eléctrico), la anomalía es cero.** *Demostrado en unas líneas, y comprobado en un censo de 2157 casos.* SU(3)⁷ es el ejemplo.

**6. Correcciones.**

- El octete de M8 y el ajuste de sus fuerzas, que hay que repetir (R7850, R7849).
- Tres modelos de la lista ancha figuraban como capaces de romperse hasta el Modelo Estándar y no lo son (EE876EACA315, AFC8B5BBFA11, 0BD94F2B2C3F). No estaban entre los 91 seleccionados.
- Un programa perdía un signo: 18 ceros de M3 no están establecidos. Falta ver cuánto afecta.
- El argumento que descartaba 37 conjuntos de SU(3)⁷ era flojo. Rehecha la cuenta en los 47, la conclusión se mantiene para campos pequeños (R8007, R8023).
- Un fallo en los tests impedía ejecutar unos diez comprobadores antiguos. Arreglado.

**7. Clasificación: números elegidos contra cosas reproducidas.** Nada se descarta por tener números elegidos.

| modelo y punto | elegidos | reproducidos | qué depende de sorteos | programas |
|---|---|---|---|---|
| M1, punto B2 | 3 y 20 posiciones ajustadas | 12 de 13 en 1 de 80; 9 lo típico | casi todo: lo que lleva seis campos o más | uno |
| M1, equilibrio de grado 7 | 5 (dos masas a mano) | 11 de 13 en el 5 % o 15 %; 10 o 9 en la mitad | igual | uno (y una segunda lectura) |
| M1, punto 28 | 3 | 9 lo típico; 10 en 5 de 20 | igual | **dos** |
| M1, punto 23 | 4 (el Higgs a mano) | 9 de 13 | igual | uno |
| M1, punto A2 | 3 | 8 de 13 en 29 de 40 | igual | **dos** |
| M1, grado 8 | 5 | 8 de 13 | igual | uno |
| M1, cada término cero hasta diez campos | 6 | 6 de 13 | solo las masas | uno |
| M1, cada término cero a todo orden | dos parejas sin masa, además | 4 de 13 | solo las masas | uno |
| **SU(3)⁷, equilibrio exacto** | **0** (4 direcciones complejas libres) | 3 de 13 | **nada** | uno |
| **SU(3)⁷, los dos nuevos** | **0** (2 y 3 direcciones) | 3 de 13; sin top | **nada** en esa cuenta | uno; dos para las fuerzas |
| M7 | 13 | 9 o 10 de 13 | seis campos o más | uno |
| **M2: en suspenso** | 7 | 8 o 9 de 13, con ecuaciones que hay que corregir | seis campos o más; 54 de esos números son cero | dos |
| M4, grado 10 | 3 | 7 de 13 | cinco campos o más, con ceros exactos | uno |
| 34D17760649D | 17 | 8 de 13 | todo, sin repetir | uno |
| M5 | 9 | 6 a 8 de 13 | todo, sin repetir | uno |
| F73D172E8E3C | 8 | 6 o 7 de 13 | todo, sin repetir | uno |
| M3, grado 10 | 40 | 3 de 12 | parte de cinco y seis campos, y el resto | dos |

M8, M9 y M10 no entran: no tienen todavía equilibrio.

**Qué significa para la meta.** Cada número que sale de una regla es uno menos que sortear. Es la vía para que un acierto cuente como predicción. Y SU(3)⁷ enseña el problema que queda: las simetrías que protegen lo que queremos ligero también quitan masa a lo que queremos pesado.

**Cómo se sigue.** Lo primero, resolver M2 con sus 54 ceros. En marcha y sin conclusiones: si un modelo sin fuerza anómala puede tener top directo, y la cuenta sin coeficientes de SU(3)⁷ llevada a los demás modelos.

*Registro: 44 resultados nuevos (R7970 a R7978, R7980 a R7998, R8000 a R8007, R8020 a R8027) y notas con fecha en 34 anteriores. Detalle técnico: secciones 230 a 236 de `notes/e6-transposition-331.md`.*

## 26 de diciembre de 2026 (cuarta entrada) · Frente B: un equilibrio exacto sin ningún número desconocido, un modelo que protege al protón para siempre, y lo que el mejor punto no predice

**La idea.** Hasta ahora casi todos nuestros equilibrios dependían en parte de números sorteados, porque no sabemos calcular todos los que aparecen en las ecuaciones. Hoy tenemos el primero del modelo SU(3)⁷ que **vale para cualquier valor de esos números y a todo orden**, con las fuerzas del Modelo Estándar. Tiene un precio alto: deja sin masa muchas partículas de más y también el quark top. Aparece además un modelo, M8, con una simetría exacta que impide que el protón se desintegre y con el top pesado de forma directa; falta mirar si tiene equilibrio. Y en el modelo de siempre, M1, las condiciones **no se contradicen entre sí**, pero el punto que lo enseña se ha buscado a medida y no predice nada. **Sigue sin haber ningún vacío que sea nuestro universo.**

Desde esta entrada los modelos llevan nombres cortos: M1 = 551D40AD725A · M2 = 0D0A9B9832EE · M3 = B565D9970A05 · M4 = C14C91A0588D · M5 = E62FC0CF2572 · M6 = E16B8B00F3E2 · M7 = 0EF54B38C4FD · M8 = 28:666 (redes de determinante 192) · M9 = A2875013B181:0:2 · M10 = ADE85C047396:0:1.

**1. SU(3)⁷, el modelo de las tres familias: un equilibrio exacto (R7940 a R7947, R7960 a R7969).** *Demostración corta a mano, más 41 comprobaciones exactas por programa; el equilibrio de cargas, con 60 cifras. Un autor, sin revisar.*

- **El contenido se confirma por otro camino.** Contando a mano los vectores de la red, sin el programa principal, salen las mismas 56 partículas mensajeras y 302 de materia. Hay doce maneras de decidir qué fuerza es cuál, y todas dan tres familias completas.
- **De dónde sale aquí el 3.** En la mejor de las doce, las tres familias son los tres «colores» de otra de las siete fuerzas. El número de familias es el tamaño de un grupo, no una resta.
- **El equilibrio.** Se encienden los 24 campos neutros de cuatro tipos. Las derivadas de la energía se anulan todas por una cuenta de restos al dividir por 3, sin que importe el valor de los números que no conocemos. Quedan exactamente SU(3) × SU(2) × U(1) y una fuerza oculta. Entre los que se sostienen solo por reglas de este tipo, es el único en esa lectura.
- **Lo que tiene en contra.** A ningún orden reciben masa una pareja de quarks Q, una de tipo u, seis de tipo d, seis de electrones, quince de dobletes, dos octetes de color, un triplete débil **ni el quark top**. Con esas partículas cerca de 1 TeV, la fuerza del color se dispara hacia 400 TeV. Para evitarlo tendrían que pesar más de unos 2·10¹⁵ GeV (*estimación a un lazo*). Pasa 3 de las 13 comprobaciones, con ningún número ajustado.
- **El top.** El primer término que da masa a las tres familias las reparte como 1 : 1 : 0, dos iguales y una nula. No se parece a lo medido. Un top pesado y solo tendría que venir de otras partículas del modelo.
- **Una corrección nuestra.** El primer estudio del modelo encontró equilibrios más bonitos, sin parejas de más. No valen: usaban cuatro tipos de término y dos de ellos son cero exacto (R7944, R7945). La regla de simetría de aquel informe también estaba mal (R7947, refutado).
- **Qué podría salvarlo.** La simetría que impide las masas se rompería si la fuerza oculta se vuelve intensa y sus partículas se agrupan. Al integrar hemos visto que esa fuerza lleva además una partícula propia que tampoco recibe masa a ningún orden, y eso cambia la cuenta. Se está estudiando.

**2. M8: el protón protegido para siempre y el top directo (R7848 a R7854).** *Calculado con código, un programa, sin sortear nada.*

- De los 284 modelos guardados de esta clase, dos admiten la simetría completa que protege al protón con las cargas equilibradas y solo el Modelo Estándar. Se llama trialidad bariónica y dice que el número de protones más neutrones solo puede cambiar de tres en tres; un protón suelto no puede desintegrarse.
- **M8 tiene además el término del top sin ayuda de otros campos**, dentro de esa simetría. El otro, 31:773, no lo tiene, y sus fuerzas no se unen con ninguna elección de masas (falla por 2,19 con un límite de 0,5).
- **Queda una espina.** Todas las parejas de más *pueden* recibir masa con cinco campos o menos, salvo un octete de color, que no la recibe con menos de dieciséis. Tendría que venir de la rotura de la supersimetría.
- **Falta lo decisivo.** Las cargas se equilibran, pero nadie ha mirado todavía las derivadas de la energía. No es un vacío. Las fuerzas encajan solo eligiendo dos masas para dos condiciones, así que no cuentan como acierto.
- 54 de los 284, M8 incluido, tienen una simetría que cambia el signo de la energía y que podría proteger la masa del Higgs. No se sabe aún cómo actúa sobre sus partículas.

**3. M1: las condiciones no chocan, pero el punto no predice nada (R7930 a R7937).** *Calculado con código, un programa; la forma de las ecuaciones es exacta.*

La pregunta de esta tarde era si el quark up, el Higgs, las fuerzas y el neutrino se estorban por obligación. **Hasta los productos de siete campos, no.** Las once ecuaciones se resuelven enteras, y hay un punto, B2, que pasa todas las comprobaciones: 12 de 13 en nuestra cuenta de siempre. Cuatro razones para no celebrarlo:

- Se ha hallado moviendo **20 posiciones** además de los 3 números elegidos, y las doce cantidades que se comprueban se mueven por separado. Con esa libertad, acertar no es predecir.
- Pasa todo en **1 de 80** sorteos: el que se usó para buscarlo. Con los demás, lo típico es 9 de 13, y 10 en el 16 %.
- Al añadir los términos de ocho, nueve y diez campos fallan las fuerzas y las dos vías del protón. A ocho campos el equilibrio no continúa, salvo que dos números concretos valgan cero.
- Los neutrinos salen de 0,47 y 0,00002 eV; las oscilaciones piden 0,05 y 0,009. El electrón no tiene masa.

**Lo que M1 sí dice, sean cuales sean los números desconocidos:** el top directo con intensidad 0,89; la masa de una pareja de quarks de más; que el octete y el triplete pesan lo mismo; que el electrón no tiene masa hasta siete campos; y que uno de los campos no puede apagarse. Y una relación nueva: la masa del octete y la de tres neutrinos pesados salen del mismo producto, así que las fuerzas y los neutrinos van atados. Además, fuera de la fuerza y las familias, **ninguna comprobación está garantizada**.

**4. Las otras torsiones: 45 modelos nuevos y una puerta cerrada (R7838 a R7845).** *Calculado con código, un programa; una parte es deducción exacta.*

La clase de M1 tiene tres versiones de cada construcción, que solo difieren en una fase llamada torsión. Se había mirado una. Vistas las otras dos: 395 modelos, 67 con tres familias, 45 de ellos nuevos. Cuatro reúnen fuerzas limpias, top directo, cargas equilibradas y una simetría que cuida del protón; los mejores son **M9** y **M10**. M9 deja 106 cantidades por fijar, contra 124 de M1 y 75 del mejor publicado igual de limpio.

- **La torsión decide cuántas familias hay**, y no puede tocar las fuerzas, sus niveles ni la hipercarga (*deducido y comprobado en 582 espectros*).
- **Ninguna versión libra del problema de fondo:** en los 67, y en los 194 publicados, sobra una fuerza que obliga a encender campos y a alejarse del punto donde todo se sabe calcular. Para evitarlo hay que cambiar de red o de desplazamientos.
- Nada en la torsión explica que haya un top pesado.
- De paso, la cuenta de protección del protón en los 169 modelos anteriores, que era provisional, queda como definitiva.

**5. Qué son los números que sorteamos.** Un término con N campos lleva delante una integral sobre los puntos en que esos campos tocan la superficie de la cuerda. Con tres campos no hay integral; con N, una de 2(N − 3) dimensiones. Los 1126 que tenemos exactos se escriben con un 2, un 3 y una sola constante (Λ = 2,2353), sin excepción. *Demostrado para cuatro campos en un caso; en el resto, reconocido con muchas cifras.* Por eso damos preferencia a lo que se puede afirmar por estructura, como en los puntos 1 y 2; los sorteos siguen sirviendo, con menos peso.

**6. Correcciones a resultados anteriores.**

- Las direcciones libres del equilibrio de M1 son 20 reales, o sea **10 complejas**; el 9 publicado era una resta mal hecha (R7814).
- La escala que pide el protón en la vía de dimensión 5 dependía de unas fases que el programa elegía al azar: hasta 0,22 décadas en los puntos conocidos, y 0,73 en uno. Ningún veredicto cambia; los registros que la usan llevan aviso.
- Los modelos de determinante 192 con la simetría del Higgs son **54, no 48**.
- La lista guardada de esos 284 modelos depende de la biblioteca de álgebra del ordenador: aquí 43 salían mal leídos. Se han reconstruido y los registros que se apoyan en ella llevan aviso.

**7. Clasificación: números elegidos contra cosas reproducidas.** Regla del dueño: nada se descarta por tener números elegidos. La última columna dice qué parte depende de sorteos.

| modelo y punto | elegidos | reproducidos | qué depende de sorteos | programas |
|---|---|---|---|---|
| M1, punto B2 | 3 y 20 posiciones ajustadas | 12 de 13 en 1 de 80; 9 lo típico | casi todo: lo que lleva seis campos o más | uno |
| M1, equilibrio de grado 7 | 5 (dos masas a mano) | 11 de 13 en el 5 % o 15 %; 10 o 9 en la mitad | igual | uno (y una segunda lectura) |
| M1, punto 28 | 3 | 9 lo típico; 10 en 5 de 20 | igual | **dos** |
| M1, punto 23 | 4 (el Higgs a mano) | 9 de 13 | igual | uno |
| M1, punto A2 | 3 | 8 de 13 en 29 de 40 | igual | **dos** |
| M1, grado 8 | 5 | 8 de 13 | igual | uno |
| M1, cada término cero hasta diez campos | 6 | 6 de 13 | solo las masas; el equilibrio no | uno |
| M1, cada término cero a todo orden | dos parejas sin masa, además | 4 de 13 | solo las masas | uno |
| **SU(3)⁷, equilibrio exacto** | **0** (4 direcciones complejas libres) | 3 de 13 | **nada** | uno |
| M7 | 13 | 9 o 10 de 13 | seis campos o más | uno |
| M2 | 7 | 8 o 9 de 13 | seis campos o más | **dos** |
| M4, grado 10 | 3 | 7 de 13 | cinco campos o más, con ceros exactos | uno |
| 34D17760649D | 17 | 8 de 13 | todo, sin repetir | uno |
| M5 | 9 | 6 a 8 de 13 | todo, sin repetir | uno |
| F73D172E8E3C | 8 | 6 o 7 de 13 | todo, sin repetir | uno |
| M3, grado 10 | 40 | 3 de 12 | parte de cinco y seis campos, y el resto | dos |

M8, M9 y M10 no entran: no tienen todavía equilibrio ni masas.

**Qué significa para la meta.** Tenemos por primera vez las dos mitades por separado: un equilibrio que no depende de nada desconocido, pero con partículas de más, y puntos con casi todas las cantidades en su sitio, pero dependientes de sorteos. Lo que hace falta es una cosa que tenga las dos.

**Cómo se sigue.** En marcha y sin conclusiones: si los dos números de ocho campos de M1 valen cero, y qué pasa en el punto exacto de estos modelos. Lo siguiente es si la fuerza oculta de SU(3)⁷ puede dar masa a lo que sobra, y mirar las derivadas de la energía en M8.

*Registro: 41 resultados nuevos (R7838 a R7845, R7848 a R7854, R7930 a R7937, R7940 a R7947, R7960 a R7969) y notas con fecha en los anteriores afectados. Detalle técnico: secciones 222 a 229 de `notes/e6-transposition-331.md`.*

## 26 de diciembre de 2026 (tercera entrada) · Frente B: la idea de partida construida como modelo de cuerdas, un modelo con exactamente tres familias, y el punto de las fuerzas confirmado por dos programas

**La idea.** El proyecto nació de repartir las 24 vibraciones de la cuerda en ciclos de longitudes 1, 2, 3 y 6. Esta mañana sabíamos que esa idea, tomada al pie de la letra (mover planos enteros), solo cabe de una manera en cuatro dimensiones, y que nadie la había construido. **Ya está construida, y es una teoría de cuerdas consistente.** Como modelo de partículas no sirve tal cual: le salen quarks con cargas de color que no existen. Por el camino ha aparecido otro modelo, emparentado con los que ya estudiábamos, con **exactamente tres familias** y nada más quiral; falta ver si sus fuerzas se pueden romper hasta las nuestras. En el mejor modelo de siempre, 551D40AD725A, el punto donde las tres fuerzas se unen sin ajustar nada **ya lo han visto dos programas**. Y una vía que parecía elegante, vacíos protegidos por una simetría exacta, queda cerrada en ese modelo. **Sigue sin haber ningún punto que lo pase todo.**

**1. Los once planos: consistente, pero con quarks imposibles (R7920 a R7925, R7928, R7929).** *Calculado con código, un solo programa, sin revisar por otro. Dos partes son argumentos a mano y se dice.*

El giro intercambia dos planos, rota tres entre sí y rota seis entre sí; el plano del espacio-tiempo queda quieto: 1 + 2 + 3 + 6 = 12.

- **Es una cuerda de verdad.** Hay 24 maneras de pegar los once planos, que son solo dos distintas. Con ellas salen tres modelos que cumplen todas las condiciones de consistencia que sabemos comprobar: cuentas enteras de partículas, ninguna inestabilidad (taquión) y ninguna anomalía. Las fuerzas que quedan son tres copias de una como la del color, una por cada ciclo de 2, 3 y 6 planos.
- **Así, sin más, no puede distinguir izquierda de derecha.** El universo sí lo hace: la fuerza débil solo actúa sobre partículas zurdas. La razón es una simetría: cambiar de signo todas las cargas a la vez no estorba al giro, así que cada partícula viene con su contraria. *Argumento a mano.*
- **Para romper esa simetría hay que añadir un desplazamiento**, y el primero que sirve es de orden 18 (se han mirado todos los de orden 6, 12 y 18). Con uno de ellos quedan las mismas tres fuerzas y aparece por fin materia que distingue izquierda de derecha.
- **Pero no es la nuestra.** Un quark es un triplete: tiene tres colores. En ese modelo, elijamos como elijamos qué fuerza es el color, sobran partículas en grupos de seis, diez o quince colores que no pueden recibir masa, o bien no queda ningún quark que distinga izquierda de derecha. El informe lo decía para dos elecciones; al integrar se ha comprobado que vale para **todas**, incluidas las que mezclan varias de las tres fuerzas. *Cuenta exacta sobre el contenido calculado.* Queda **apartado como Modelo Estándar** y se conserva como modelo de cuerdas consistente.
- **Las cuatro dimensiones se siguen eligiendo.** Construir el modelo no ha dado ninguna razón que obligue a ellas.

**2. Un modelo con exactamente tres familias (R7926, R7927).** *Calculado con código: dos construcciones distintas, pero el mismo programa. Sin revisar.*

Con otro desplazamiento el mismo cálculo da siete fuerzas como la del color. Si se eligen dos de ellas para que contengan el color y la fuerza débil, y se elige la hipercarga adecuada, quedan **tres familias completas netas, y ninguna otra partícula quiral**. Pasa con las 24 maneras posibles de escoger la pareja. Con una de ellas, además, la hipercarga lleva la proporción 5/3 y ninguna partícula sin masa tiene carga eléctrica fraccionaria.

Tres avisos, para no venderlo mejor de lo que es:

- **No es un mérito de la regla 2·3·6.** Al mirarlo despacio, es un modelo de una familia que ya conocíamos (tres bloques grandes y dos planos), al que se ha llegado por otra puerta. Se ha construido también directamente y coincide sector a sector.
- **Está casi todo elegido:** la red, el giro, el desplazamiento, qué fuerza es cada cosa y la hipercarga. El 5/3 no es prueba de nada en esta clase.
- **Falta lo que puede hundirlo:** pasar de siete copias de SU(3) a SU(3) × SU(2) × U(1), y luego masas y vacío. No está estudiado. Es lo siguiente.

**3. 551D40AD725A: el punto de las fuerzas, visto por dos programas (R7830 a R7837, R7905).** *Calculado con código. El equilibrio y las masas del punto A2 y del 28, por dos programas; el resto, por uno.*

- **Primero, una corrección.** El lector del segundo programa redondeaba a 16 cifras los números de las ecuaciones. Todos los puntos que llamaba certificados eran equilibrios de unas ecuaciones ligerísimamente distintas. Reparados el punto de las fuerzas (A2) y otros 32, se mueven como mucho 10⁻¹⁶ y **ninguna comprobación cambia**. Los puntos más antiguos de ese informe llevan el aviso y no se han rehecho. El fichero viejo del punto A2 queda sustituido por otro.
- **El punto A2 se confirma: 3 números elegidos contra 8 de 13, con las tres fuerzas unidas sin ajustar nada.** El primer programa encuentra el mismo equilibrio, las mismas parejas pesadas y la unión en 40 sorteos de 40. Un matiz: el desajuste que obtiene va de 0,10 a 0,34 (el límite es 0,5); el 0,03 que publicamos esta mañana era el extremo afortunado.
- **El punto 28: 3 elegidos, 9 de 13 lo típico y 10 en el mejor caso** (5 sorteos de 20). Falla la unión de las fuerzas (2,46) y el neutrino. Una advertencia al leer los dos informes: el primer programa cuenta las fuerzas con dos masas puestas a mano y entonces es la masa del Higgs la que falla; con nada puesto a mano se cambian los papeles y el total es el mismo.
- **La búsqueda con todo dentro del objetivo** dio 32 equilibrios certificados, ninguno con masas a mano, y ninguno que lo pase todo salvo los neutrinos. El punto 23 es el único que une las fuerzas y además protege al protón por las dos vías, pero hay que ajustar a mano el Higgs: 4 elegidos contra 9.
- **Por qué cuesta tanto.** La masa del Higgs y la de una pareja de leptones de más dependen de los mismos dos campos. El Higgs la quiere pequeña; la unión de las fuerzas quiere esa pareja pesada. Es una **tensión, no una prohibición**: permitiendo supercompañeras algo más pesadas, un punto (el 26) casi cumple las dos cosas.
- **Son cinco los neutrinos pesados sin masa, no cuatro.** Cuatro están protegidos por la fuerza oculta de más; el quinto queda sin masa solo a este orden y es el que estropea el neutrino. Los dos programas coinciden.

**4. La vía de la simetría exacta queda cerrada en este modelo (R7900 a R7904, R7906).** *Búsqueda completa por casos hecha con código, no una demostración formal; una parte es aritmética exacta y se dice.*

Un equilibrio suele ser una cancelación entre términos y hay que rehacerlo cada vez que se añade un término más largo. Sería mejor uno en el que **cada término valga cero por sí solo**, porque aguantaría a todo orden. Teníamos dos candidatos.

- **Los dos caen.** Se había comprobado que la energía valía cero, pero no que sus derivadas lo fueran, y no lo son. *Aritmética exacta.* Corrige lo publicado en la primera entrada de hoy.
- **No hay otro.** Recorridos todos los casos, ningún reparto de campos anula cada término a todo orden y a la vez da masa a todas las parejas de más.
- **Hasta productos de diez campos hay exactamente ocho**, y ninguno conserva el término que hace pesado al quark top. El mejor punto calculado reproduce 6 de 13 con 6 elegidos.
- **A todo orden los hay, pagando:** cuatro repartos, con prueba exacta de que cada término se anula, dejan dos parejas de partículas de más sin masa. La lista no es completa.

Esto no dice nada contra los equilibrios por cancelación, que son los de los puntos A2 y 28: siguen siendo los mejores.

**5. Más correcciones a registros anteriores.** Uno de los filtros (el del equilibrio de cargas) olvidaba una condición de la fuerza oculta no abeliana. Afecta a cinco cuentas de repartos posibles, cuatro de 551D40AD725A y una de C14C91A0588D, que quedan como cotas superiores. Los equilibrios certificados no están afectados, porque se resuelven con todas las condiciones.

**6. Clasificación: números elegidos contra cosas reproducidas.** Regla del dueño: nada se descarta por tener números elegidos.

| modelo y punto | elegidos | reproducidos | ecuaciones usadas | programas |
|---|---|---|---|---|
| 551D40AD725A, equilibrio de grado 7 | 5 (dos masas a mano) | 11 de 13 en el 5 % o 15 % de los sorteos; 10 o 9 en la mitad | verdaderas hasta cinco campos, sorteadas desde seis | uno (y una segunda lectura) |
| 551D40AD725A, punto 28 | 3 (ninguna masa a mano) | 9 de 13 lo típico; 10 en 5 sorteos de 20 | verdaderas hasta cinco campos | **dos** |
| 551D40AD725A, punto 23 | 4 (el Higgs a mano) | 9 de 13; fuerzas y protón juntos en 4 sorteos de 8 | verdaderas hasta cinco campos | uno |
| 551D40AD725A, punto A2, el de las fuerzas | 3 (ninguna masa a mano) | 8 de 13 en 29 sorteos de 40; 7 en 9 y 9 en 2 | verdaderas hasta cinco campos | **dos** |
| 551D40AD725A, grado 8 | 5 | 8 de 13 | verdaderas hasta cinco campos | uno |
| 551D40AD725A, cada término cero hasta diez campos | 6 | 6 de 13 en 40 sorteos de 40 | el equilibrio no depende de los números; las masas, sorteadas desde cinco campos | uno |
| 551D40AD725A, cada término cero a todo orden | dos parejas sin masa, además | 4 de 13 | igual | uno |
| 0EF54B38C4FD | 13 | 9 o 10 de 13 | verdaderas hasta cinco campos | uno |
| 0D0A9B9832EE | 7 | 8 o 9 de 13 | verdaderas hasta cinco campos (no tiene de cinco) | **dos** |
| C14C91A0588D, grado 10 | 3 | 7 de 13 | verdaderas hasta cuatro campos, con ceros exactos | uno |
| 34D17760649D | 17 | 8 de 13 | sorteadas enteras, sin repetir | uno |
| E62FC0CF2572 | 9 | 6 a 8 de 13 | sorteadas enteras, sin repetir | uno |
| F73D172E8E3C | 8 | 6 o 7 de 13 | sorteadas enteras, sin repetir | uno |
| B565D9970A05, grado 10 | 40 | 3 de 12 | verdaderas hasta cuatro campos y parte de cinco y seis | dos |

El modelo nuevo de las tres familias no entra en la tabla: no tiene todavía vacío ni masas que comparar.

**Qué significa para la meta.** La intuición de partida ha pasado de ser una cuenta a ser una teoría de cuerdas concreta en cuatro dimensiones, y eso no lo teníamos. También sabemos ya su límite: ni obliga a cuatro dimensiones ni contiene nuestros quarks. El camino hacia las partículas reales sigue pasando por los modelos de tres bloques, donde ahora hay dos frentes: el de siempre, con un punto que une las fuerzas confirmado por dos programas, y uno nuevo, con tres familias limpias y todo por estudiar.

**Cómo se sigue.** La otra máquina ha cerrado su sesión por orden del dueño, y esta línea continúa sola. Está en marcha la pregunta de si el quark up, el Higgs, las fuerzas y el neutrino chocan de verdad en 551D40AD725A o solo en los puntos hallados. Después, intentar romper el modelo de las tres familias hasta el Modelo Estándar. Quedan recogidas siete líneas a medio hacer de la otra sesión, ninguna con conclusiones que usar.

*Registro: 25 resultados nuevos (R7830 a R7837, R7900 a R7906, R7920 a R7929) y nota con fecha en 29 anteriores. Detalle técnico: secciones 215 a 221 de `notes/e6-transposition-331.md`.*

## 26 de diciembre de 2026 (segunda entrada) · Frente B: el mejor modelo rehecho con las ecuaciones verdaderas, un punto donde las fuerzas se unen sin ajustar nada, y de dónde salen sus cargas

**La idea.** Esta mañana quedó en suspenso nuestro mejor número, porque el punto que lo daba era un equilibrio de unas ecuaciones con parte de los números sorteados. Ya está rehecho con los números verdaderos hasta los productos de cinco campos. El punto antiguo muere, pero aparece otro equilibrio, certificado, que recupera casi el mismo resultado: **5 números elegidos contra 11 de 13 cosas medidas**, aunque en menos sorteos que antes. En ese mismo valle la otra máquina ha encontrado un punto donde **las tres fuerzas se unen sin ajustar ninguna masa a mano**. Y un segundo modelo, 0D0A9B9832EE, tiene el primer equilibrio con ecuaciones verdaderas hasta ese tamaño **confirmado por dos programas**. En paralelo se ha estudiado de dónde salen las cargas del mejor modelo y si algo en su construcción obliga a que el espacio tenga cuatro dimensiones: no, de momento se eligen. **Sigue sin haber ningún punto que lo pase todo, y no se aparta ningún modelo.**

Una aclaración de vocabulario que vale para toda la entrada. «Ecuaciones verdaderas hasta cinco campos» quiere decir que los números que van delante de los productos de tres, cuatro y cinco campos están calculados; los de seis campos o más siguen sorteados, con dos maneras de sortear (tamaños entre 0,5 y 1,5, o entre 1/3 y 3). Cada resultado dice con cuál se hizo.

**1. 551D40AD725A rehecho con las ecuaciones verdaderas (R7680 a R7689).** *Calculado con código, por un solo programa; una parte es aritmética exacta y se dice.*

- **El punto antiguo no es un equilibrio.** Con los diez números de cinco campos calculados hay que apagar uno de dos campos, como se anunció esta mañana.
- **Al apagar uno, las condiciones de equilibrio obligan a apagar otros tres**, y eso deja sin romper una fuerza nueva de tipo electromagnético en el sector oculto. Ninguna partícula conocida la siente. Consecuencia segura: **cuatro neutrinos pesados quedan sin masa para siempre** mientras esa fuerza siga ahí. La cuenta es de enteros: hay cinco con carga +1 y nueve con carga −1 bajo esa fuerza, una masa solo puede unir uno de cada signo, y 9 − 5 = 4 se quedan sin pareja. *Aritmética exacta hecha por el programa.* Siguiendo la regla del dueño, esto se anota como **pregunta abierta, no como defecto**: son una partícula mensajera sin masa y cuatro fermiones neutros de más; nadie ha calculado todavía si la cosmología los tolera.
- **Hay un equilibrio certificado con 34 campos encendidos**, con energía 1,7·10⁻¹⁵⁶ (un cero con 156 decimales, calculado con 80 cifras). Sigue siéndolo si los diez números se mueven dentro de su margen de error.
- **La cuenta: 5 números elegidos contra 11 de 13 cosas reproducidas, en el 5 % o el 15 % de los sorteos** según la manera de sortear; en la mitad de los sorteos salen 10 o 9. Antes eran un tercio o un quinto de los sorteos: las ecuaciones verdaderas son más exigentes. Los cinco elegidos son la intensidad de la cuerda, la masa de las supercompañeras, el ajuste del Higgs y las masas de dos partículas sobrantes (el octete con color y el triplete débil). Si los números de cinco campos se mueven dos veces su error, baja a 10 de 13.
- **Qué falla ahí.** El neutrino, siempre: sale un neutrino de unos miles de eV, cuando lo medido pide menos de 1 eV. Y **el electrón no tiene masa a este orden** (con 80 cifras sale un cero limpio; con las 16 de costumbre parecía una masa diminuta).
- **Un paso más arriba aguanta.** Añadiendo los productos de ocho campos hay un equilibrio certificado muy cerca del anterior, pero sin repetir la búsqueda fina reproduce 8 de 13. Con los de nueve campos no se ha encontrado; eso es una búsqueda sin éxito, no una imposibilidad.
- **Respuesta a la pregunta de esta mañana:** el octete y el triplete débil llevan **exactamente el mismo número** delante de su único término de masa (calculado: −7,040 ± 0,031 para los dos, idénticos muestra a muestra). Luego sus masas son iguales y esa pareja no puede unir las fuerzas por sí sola: la unión tiene que venir de otras partículas. Un aviso del segundo programa: el signo de ese número depende de un convenio que hay que fijar; lo firme es que los dos son iguales.

**2. La otra máquina, sobre ese mismo equilibrio (R7813 a R7829).** *Calculado con código, un solo programa; el punto nuevo no lo ha comprobado todavía el primer programa.*

- **El equilibrio es un equilibrio también para su evaluador** (energía 2,7·10⁻⁹³), después de cuatro cambios en la manera de leer el archivo. Es una segunda lectura del mismo punto, no un segundo cálculo de las ecuaciones.
- **Por qué fallaban las fuerzas.** Unir las tres fuerzas pide dos condiciones. Las partículas sobrantes de tipo d y de tipo L empujan las dos condiciones en una misma dirección, así que no pueden arreglar una sin estropear la otra. *Regla de selección más un cálculo a un lazo.* Solo dos cosas pueden: una pareja de quarks sobrante (la pareja Q) o la masa común del octete y el triplete.
- **Un punto que pasa.** Moviéndose por el valle de equilibrios, sin salir de los 34 campos, hay un equilibrio certificado (energía 2,4·10⁻⁶⁶) donde **las tres fuerzas se unen sin ajustar nada**: el desajuste es 0,03 con límite 0,5, y cada partícula sobrante está en la masa que le sale. Pasa con las ocho tiradas de los números de masas probadas (entre 0,03 y 0,17). Lo hacen dos campos: uno baja de 0,050 a 0,00009 y pone la pareja Q en 9·10¹³ GeV; otro baja de 0,13 a 0,0000002 y pone octete y triplete en 1,2·10¹¹ GeV.
- **La cuenta ahí: 3 números elegidos, ninguna masa a mano, contra 8 de 13.** Se ganan dos elegidos y se pierden tres cosas: la masa del Higgs sale demasiado grande, el protón por la vía lenta se desintegra 5,6 veces más deprisa que el límite, y el quark up sale demasiado ligero. El neutrino sigue fallando. Ninguna de esas cosas estaba en el objetivo de la búsqueda, que fue corta. **No es un candidato tal como está.**
- **Los neutrinos, mirados despacio.** Los cuatro neutrinos pesados sin masa de la fuerza nueva no se acoplan a los neutrinos corrientes: no son ellos los que estropean el neutrino. El culpable es un **quinto**, sin protección, que queda sin masa solo a este orden; un término más largo podría dársela.

**3. Dos modelos más con ecuaciones verdaderas hasta cinco campos (R7776 a R7785, R7800 a R7812).** *Calculado con código. 0D0A9B9832EE, por dos programas; 0EF54B38C4FD, por uno.*

Eran las filas del barrido ancho de esta mañana, hechas con todos los números sorteados. Calculados los números de tres y cuatro campos de los dos modelos (y los seis de cinco campos que tiene el segundo):

- **Ningún punto muere.** Los siete puntos guardados dejan de ser equilibrios, pero los siete se pueden seguir, moviéndolos, hasta equilibrios certificados de las ecuaciones verdaderas, con exactamente las fuerzas del Modelo Estándar.
- **0D0A9B9832EE: 7 elegidos contra 8 o 9 de 13, confirmado por dos programas.** El segundo programa, escrito aparte, encuentra la misma energía (1,713·10⁻⁶² contra 1,71·10⁻⁶²), las mismas fuerzas sobrevivientes y las mismas masas. Es **el primer equilibrio con ecuaciones verdaderas hasta cinco campos que ven dos programas**. Fallan las fuerzas, un quark up sin masa y los neutrinos. Los dos programas no coinciden en el número de las fuerzas ni en por qué falla el neutrino; está sin resolver. Novedad: en ese punto quedan sin romper dos fuerzas ocultas más, que no tocan a ninguna partícula conocida.
- **0EF54B38C4FD: 13 elegidos contra 9 o 10 de 13, un programa.** Baja un poco respecto a esta mañana (era 10 con 12). La masa del Higgs sale **cero exacto** a este orden, así que hay que ponerla a mano: un elegido más.
- Ninguno de los dos sigue siendo equilibrio al añadir los productos de nueve campos (búsqueda corta, sin éxito).

**4. De dónde salen las cargas de 551D40AD725A (R7690 a R7695).** *Aritmética exacta sobre las definiciones guardadas; un programa, sin revisar.*

El modelo está hecho de bloques, y ocho de ellos son planos, cada uno con una simetría como la del color, SU(3). El giro que lo define **intercambia dos parejas de planos**. El color del Modelo Estándar vive en una de esas parejas (en la combinación de los dos planos), y la fuerza débil en la **otra**. La hipercarga la fija un vector que reparte un trozo en cada uno de esos cuatro planos y en otros dos que no se mueven, siguiendo una palabra del código que pega los planos. Sumando las tres aportaciones al cuadrado de la hipercarga: 0 + 1/3 + 4/3 = 5/3, el número que relaciona la hipercarga con la fuerza débil en las teorías unificadas.

Tres avisos honestos sobre esto:

- **El 5/3 no es una prueba de nada aquí**: los modelos de esta clase se escogieron pidiéndolo. De los 400 guardados, 304 lo consiguen así; 7 lo consiguen sin intercambio ni pegado.
- **Esa estructura de cargas no obliga a cuatro dimensiones.** La misma construcción existe con 8, 6, 4 y 2 dimensiones grandes (no con 10).
- **Las cuatro dimensiones se ponen a mano** en esta familia. *Esto último es una lectura de la construcción, no un cálculo.*

**5. ¿Hay alguna condición que seleccione cuatro dimensiones en esa familia? (R7910 a R7916).** *Aritmética exacta; un programa, sin revisar.*

La intuición de partida del proyecto es una permutación de las 24 vibraciones de la cuerda en ciclos de longitudes 1, 2, 3 y 6 (dos de cada), la forma «6A». Se ha buscado en toda la familia del modelo anterior:

- **Como forma, existe en todas partes**: en los 15 tipos de red con 10, 8, 6 y 4 dimensiones (5636 modelos). Las condiciones de consistencia que hemos mirado dan lo mismo en todas las dimensiones. **Ninguna selecciona cuatro: cuatro se elige, no se deriva.**
- **Lo nuevo:** como permutación literal de planos (mover planos enteros, sin más), la forma solo existe con once planos, que es justo el caso de cuatro dimensiones, y con doce (dos dimensiones). Con once: un ciclo de 2 planos, uno de 3 y uno de 6, y el plano del espacio-tiempo quieto; 1 + 2 + 3 + 6 = 12 planos, los divisores de 6. Sobreviven tres simetrías SU(3). **No está construida como modelo**: queda en reserva y es el siguiente paso.
- **No lleva las cargas de 551D40AD725A**: en ninguno de los 5636 modelos caben a la vez la forma 6A y las dos parejas intercambiadas.

**6. Lo que los segundos programas nos han enseñado de las herramientas.**

- Antes de contar partículas neutras «sin masa» hay que quitar las direcciones que se come una fuerza al romperse; si no, salen masas falsas diminutas. En 551D40AD725A la cuenta está repasada así; en B565D9970A05 no, y lleva el aviso.
- El signo de los números de seis campos depende del orden en que se escriben los campos en el cálculo; hay que fijarlo con una identidad.
- La regla que da ceros exactos está comprobada con una integral solo hasta cuatro campos.
- Aparecen ceros que ninguna regla nuestra predice (cuatro más, con seis campos).
- Cada punto guardado debe llevar su diccionario de nombres y sus ecuaciones: dos de los nuestros no se podían leer sin ayuda.

**7. Clasificación: números elegidos contra cosas reproducidas.** Regla del dueño: nada se descarta por tener números elegidos.

| modelo y punto | elegidos | reproducidos | ecuaciones usadas | programas |
|---|---|---|---|---|
| 551D40AD725A, equilibrio nuevo de grado 7 | 5 (dos masas a mano) | 11 de 13 en el 5 % o 15 % de los sorteos; 10 o 9 en la mitad | **verdaderas hasta cinco campos**, sorteadas desde seis | uno (y una segunda lectura) |
| 551D40AD725A, punto de las fuerzas | 3 (ninguna masa a mano) | 8 de 13 | verdaderas hasta cinco campos | **uno**, falta el primero |
| 551D40AD725A, grado 8 | 5 | 8 de 13 | verdaderas hasta cinco campos | uno |
| 0EF54B38C4FD | 13 | 9 o 10 de 13 | **verdaderas hasta cinco campos** | uno |
| 0D0A9B9832EE | 7 | 8 o 9 de 13 | **verdaderas hasta cinco campos** (no tiene de cinco) | **dos** |
| C14C91A0588D, grado 10 | 3 | 7 de 13 | verdaderas hasta cuatro campos, con ceros exactos | uno |
| 34D17760649D | 17 | 8 de 13 | sorteadas enteras, sin repetir | uno |
| E62FC0CF2572 | 9 | 6 a 8 de 13 | sorteadas enteras, sin repetir | uno |
| F73D172E8E3C | 8 | 6 o 7 de 13 | sorteadas enteras, sin repetir | uno |
| B565D9970A05, grado 10 | 40 | 3 de 12 | verdaderas hasta cuatro campos y parte de cinco y seis | dos |

El punto antiguo de 551D40AD725A (11 de 13 en un tercio de los sorteos) sale de la tabla: no es un equilibrio de las ecuaciones verdaderas.

**Qué significa para la meta.** El mejor modelo ha sobrevivido a que le quiten los números sorteados más importantes, y ahora sabemos qué fija sin sorteo: qué campos se apagan, la fuerza oculta de más con sus cuatro neutrinos pesados, y que octete y triplete pesan lo mismo. Tenemos dos puntos del mismo valle que se reparten los aciertos: uno acierta 11 con dos masas a mano, otro une las fuerzas sin ninguna y acierta 8. Falta saber si hay un punto que junte las dos cosas. Sobre las cuatro dimensiones, la respuesta de hoy es clara y modesta: en esta familia no salen de ninguna condición; hay una realización literal de la intuición de partida, con once planos, que todavía no se ha construido.

**Lo siguiente.** Comprobar con el primer programa el punto de las fuerzas. Buscar en ese valle con la masa del Higgs, el protón y el quark up dentro del objetivo (en marcha, en la otra máquina). Buscar equilibrios protegidos por una simetría exacta, que valdrían a todo orden (en marcha). Construir el modelo de la permutación de once planos y mirar solo su espectro sin masa y sus anomalías.

*Registro: 63 resultados nuevos (R7680 a R7695, R7776 a R7785, R7800 a R7829, R7910 a R7916) y nota con fecha en 43 anteriores. Detalle técnico: secciones 207 a 214 de `notes/e6-transposition-331.md`.*

## 26 de diciembre de 2026 (primera entrada) · Frente B: una corrección (el mejor punto era de unas ecuaciones sorteadas), y lo que el modelo dice sin sortear nada

**La idea.** Ayer dimos como mejor resultado un punto del modelo 551D40AD725A: 5 números elegidos a mano, 11 de 13 cosas medidas, comprobado por dos programas. Hoy hay que corregirlo. Los dos programas comprobaban bien el punto, pero sobre **las mismas ecuaciones**, y en esas ecuaciones una parte de los números estaba sorteada. Al calcular de verdad diez de esos números, el punto deja de ser un equilibrio. **El «5 contra 11 de 13» queda en suspenso hasta rehacerlo con los números verdaderos; ese cálculo está en marcha.** El resto de la entrada es lo que sí se ha aprendido: qué dice el modelo sin sortear nada, un segundo modelo con su equilibrio confirmado por dos programas, y una tabla de clasificación que ahora dice con qué ecuaciones se hizo cada fila. **Sigue sin haber ningún punto que lo pase todo.**

**1. La corrección: el punto de grado 7 de 551D40AD725A era un equilibrio de las ecuaciones sorteadas (R7673).** *Calculado con código, por un solo programa y un solo método.*

Las ecuaciones del modelo son una suma de productos de campos, cada uno con un número delante. Los números de los productos de tres y cuatro campos los calculamos hace días. Los de cinco campos o más se sorteaban. El modelo tiene diez productos de cinco campos; hoy se han calculado los diez. Nueve valen entre 1,4 y 5,6. El décimo sale **0,0006 ± 0,0012**: cero dentro del error (el número gemelo que sirve de control sale 2,806 ± 0,001, así que el método distingue bien un cero de un no cero).

Ese cero lo cambia todo en una de las condiciones de equilibrio. Con el número sorteado, la condición tenía dos términos que se compensaban. Con el número verdadero queda uno solo, y un único término solo puede valer cero si uno de sus dos campos se apaga. El punto de ayer tenía los dos encendidos: **no es un equilibrio de las ecuaciones verdaderas**.

Qué queda en pie y qué no:

- lo que dijimos ayer del punto sigue siendo cierto **de las ecuaciones sorteadas**; por eso ningún resultado se borra, pero 22 llevan desde hoy una nota con fecha;
- el número «5 elegidos contra 11 de 13» **no se puede citar** como resultado del modelo hasta rehacerlo;
- la corrección descansa en un solo cálculo, sin repetir por otro programa. Que el décimo número sea cero exacto, y por qué, no lo sabemos.

La lección es de método: dos programas que coinciden prueban que el cálculo está bien hecho, no que las ecuaciones de partida sean las correctas.

**2. Lo que da la estructura de 551D40AD725A sin sortear nada (R7670 a R7678, R7767, R7790 a R7798).** *Parte demostrada con aritmética exacta por el programa, parte calculada con código; se dice en cada punto.*

- **76 ceros exactos.** Una regla sencilla (sumar ciertos números enteros de cada campo) dice que 76 de los 1045 productos de cinco a nueve campos tienen delante un cero exacto. Comprobada contra los 651 productos de cuatro campos que conocemos: ningún cero falso. *Aritmética exacta.*
- **Ninguna prueba de que el modelo no pueda funcionar.** Las doce condiciones que paraban el punto a «grado 8» no obligan, por sí solas, a perder la masa de ningún quark sobrante. Pesa una de ellas: obliga a apagar uno de ocho campos, y cuatro de esos ocho son los únicos que dan masa a dos partículas sobrantes (un octete con color y un triplete débil). *Calculado.*
- **Dos repartos de campos protegidos por una simetría exacta admiten masa para todas las partículas sobrantes**, de 138 examinados. Sus ecuaciones no están resueltas: es una puerta abierta, no un resultado. *Calculado; la lista no es completa.*
- **Las jerarquías de masas eran estructura.** Poniendo delante de cada producto un número de tamaño exactamente 1 salen las mismas masas escalonadas que salían con los sorteos (top 0,891, charm unas 1500 veces menor, up unos seis millones de veces menor). Los escalones los ponen el número de campos de cada producto y ocho campos muy pequeños, que son elegidos. *Calculado: reproducido dados esos valores, no predicho.*
- **Octete y triplete comparten sus masas.** Los dos reciben masa de exactamente la misma lista de productos (106). En el punto de ayer solo uno estaba encendido, así que las dos masas salían casi iguales. Pero unir las tres fuerzas pedía que una fuera entre 3000 y más de 5 millones de veces mayor que la otra. **Por eso había que elegir las dos masas a mano: esa rama no puede darlas.** *La igualdad de las listas es exacta; los números del ajuste son del punto sorteado y llevan esa etiqueta.*
- No es un callejón del modelo: si las palancas son otras partículas sobrantes (pares de quarks y leptones), las fuerzas pueden unirse. *Calculado solo con reglas de selección; ordena caminos, no aparta nada.*

**3. B565D9970A05: un equilibrio certificado por dos programas, y poco reproducido (R7660 a R7669, R7709, R7756 a R7765).** *Calculado con código; el equilibrio y once de doce pruebas, por dos programas.*

Era la tarea pendiente de ayer: rehacer este modelo con la regla corregida y las tablas completas. Hecho.

- Las tablas de los dos programas coinciden término a término: 33 612 productos de la energía y 177 736 de masas, cero diferencias.
- **El equilibrio de «grado 10» es un equilibrio de verdad para los dos programas**, con energía por debajo de 10⁻⁵⁸, en cinco sorteos y con las dos maneras de sortear (primer programa) y en tres juegos de ecuaciones construidos aparte (segundo).
- **La cuenta: 40 números elegidos contra 3 de 12 cosas reproducidas en todos los sorteos** (4 con la forma de contar del segundo programa; entre 4 y 7 según el sorteo). Las tres seguras: el top se acopla con 0,79 al Higgs ligero, y dos grupos de partículas sobrantes pesan. Fallan siempre las tres fuerzas (por 3, con límite 0,5), el protón por la vía lenta, la masa del quark up, el cociente bottom/top y el neutrino.
- **Neutrino: los dos programas coinciden en la clase y no en el valor.** Los dos ven neutrinos de Majorana (cada uno es su propia antipartícula) muy ligeros, pero uno da de 0,000005 a 0,012 eV y el otro de 0,012 a 0,089 eV. No es un número fiable todavía. Lo que ayer llamamos «un neutrino de 100 a 300 eV» era un error de redondeo.
- **Lección, que pasa a ser regla:** toda cuenta de partículas «sin masa» se hace con 50 cifras. Con las 16 de costumbre, una masa diminuta se confunde con cero. Así, la «pareja sin masa» de ayer era una segunda pareja de Higgs de un millón de GeV.
- Pasear por el valle baja el desajuste global pero **no sube la cuenta**: empata en 4 de 12.

**4. El barrido ancho de la otra máquina (R7726 a R7738).** *Calculado con código, un solo programa. Todo con ecuaciones sorteadas enteras: ningún número verdadero.*

La otra sesión ha buscado equilibrios en cinco modelos más, sin fijar de antemano qué campos se encienden. Todos los tienen. Los mejores: **0EF54B38C4FD reproduce 10 de 13 con 12 números elegidos, en 4 sorteos de 4**; 0D0A9B9832EE, 7 u 8 con 7 elegidos. Avisos: el primero no sigue siendo equilibrio al añadir los términos de nueve campos, le falla el protón y dos quarks up quedan sin masa; y la mayoría de los equilibrios encontrados tienen **más fuerzas de las observadas**, lo que el experimento excluye en esos puntos. Tras lo del punto 1, ninguna de estas filas se usa hasta rehacerla con los números verdaderos; ese repaso está en marcha.

**5. Tres resultados más, tal como quedan.**

- **C14C91A0588D (R7630 a R7639).** *Un programa.* Su entrada «8 de 13» baja a **7 de 13 con 3 números elegidos**: las masas anteriores usaban términos más largos de lo que las ecuaciones justificaban. Bien leídas, siempre quedan al menos cuatro parejas sobrantes sin masa (en 859 equilibrios; no hay prueba de que tenga que ser así). En 17 de sus 18 puntos antiguos sobrevive una fuerza nueva que sentirían quarks y leptones: esos puntos quedan excluidos por experimento.
- **La subida de 551D40AD725A (R7650 a R7659).** *Un programa, ecuaciones sorteadas.* Hay equilibrios hasta grado 10, pero ninguno conserva la masa de todas las partículas sobrantes; el mejor da 5 elegidos contra **6 de 13**.
- **Correcciones de cuerda a las fuerzas (R7746 a R7753, R7793).** *Fórmula e integral directa coinciden con nueve cifras.* Calculadas para cuatro modelos. Son casi iguales para las tres fuerzas, así que apenas cambian nada: ni arreglan las fuerzas de B565D9970A05 ni estropean las de 551D40AD725A. Son las del modelo sin campos encendidos, no las del equilibrio.

**6. Clasificación: números elegidos contra cosas reproducidas.** El dueño fijó la regla el 25 de diciembre: nada se descarta por tener números elegidos; solo apartan el experimento y la consistencia matemática.

| modelo y punto | elegidos | reproducidos | ecuaciones usadas | programas |
|---|---|---|---|---|
| 551D40AD725A, grado 7 | 5 | 11 de 13 en un tercio o un quinto de los sorteos | verdaderas hasta cuatro campos, **sorteadas desde cinco** | dos · **en suspenso** |
| 0EF54B38C4FD, grado 8 | 12 | 10 de 13 | **sorteadas enteras** | uno |
| 34D17760649D, grado 8 | 17 | 8 de 13 (neutrinos sin calcular) | sorteadas enteras | uno |
| 0D0A9B9832EE, grado 8 | 7 | 7 u 8 de 13 (neutrinos sin calcular) | sorteadas enteras | uno |
| C14C91A0588D, grado 10 | 3 | 7 de 13 | verdaderas hasta cuatro campos, con ceros exactos; resto sorteado | uno |
| E62FC0CF2572, grado 8 | 9 | 6 a 8 de 13 | sorteadas enteras | uno |
| F73D172E8E3C, grado 8 | 8 | 6 o 7 de 13 | sorteadas enteras | uno |
| 551D40AD725A, grado 10 | 5 | 6 de 13 | verdaderas hasta cuatro campos, sorteadas desde cinco | uno |
| B565D9970A05, grado 10 | 40 | 3 de 12 seguros (4 a 7 según el sorteo) | verdaderas hasta cuatro campos y 136 valores de cinco y seis; resto sorteado | dos |

Ninguna fila lo pasa todo y ningún modelo se aparta. El mejor certificado (B565D9970A05) es el que menos reproduce; los que más reproducen son los menos comprobados.

**Qué significa para la meta.** Hemos perdido el mejor número, y era nuestro mejor número por una razón que ahora entendemos: las ecuaciones sorteadas son más permisivas que las verdaderas. A cambio tenemos por primera vez una lista de lo que el modelo fija sin ningún sorteo, y sabemos qué hay que calcular para dejar de sortear.

**Lo siguiente.** Rehacer el punto de 551D40AD725A con los diez números verdaderos y los 76 ceros (en marcha). Repetir el barrido ancho con números verdaderos (en marcha, en la otra máquina). Calcular si el octete y el triplete tienen exactamente el mismo número delante. Dejar el neutrino de B565D9970A05 en un valor en el que coincidan los dos programas.

*Registro: 90 resultados nuevos (R7630 a R7639, R7650 a R7678, R7709, R7726 a R7738, R7746 a R7753, R7756 a R7775, R7790 a R7798). Detalle técnico: secciones 199 a 206 de `notes/e6-transposition-331.md`.*

## 25 de diciembre de 2026 (quinta entrada) · Frente B: un punto comprobado entero por dos programas, y un defecto nuestro que obliga a repetir cálculos

**La idea.** Hoy hay una buena noticia y una mala, y las dos salen de lo mismo: de haber puesto un segundo programa, escrito aparte, a repetir lo que decía el primero. La buena: por primera vez tenemos un punto de equilibrio (en el modelo 551D40AD725A) en el que **cada una de las 13 comprobaciones la han hecho dos programas distintos, y caen del mismo lado**. La mala: el segundo programa ha encontrado **un defecto en una regla del primero**, que llevaba días quitando términos que sí existen. Corregida, el mejor punto del otro modelo (B565D9970A05) pierde casi todo lo que lo hacía bueno. **Sigue sin haber ningún punto que lo pase todo.**

**1. 551D40AD725A: 5 números elegidos, 11 de 13 cosas medidas, en un tercio de los sorteos (R7610 a R7619, R7710 a R7719, R7740 a R7745).** *Calculado con código, por dos programas independientes; el segundo usa las fórmulas del protón que enuncia el primero.*

Primero una corrección nuestra. El punto de este modelo que dimos en la entrada anterior («5 elegidos, 10 de 13») era un equilibrio de unas ecuaciones en las que **todos** los números eran sorteos, también los pocos que sí sabemos calcular. Con los números verdaderos puestos (16 términos de tres campos y 13 de cuatro) ese punto deja de ser un equilibrio. Se ha buscado otro con los números verdaderos, y este es el que cuenta:

| comprobación | primer programa | segundo programa |
|---|---|---|
| grupo, tres familias, cargas enteras | sí | sí |
| Higgs ligero (su masa μ no supera la escala de la supersimetría) | 93,5 % de los sorteos | 100 % |
| las tres fuerzas se unen, eligiendo dos masas | 100 % | 100 % |
| protón, vía rápida (dimensión 5) | 100 % | 100 % |
| protón, vía lenta (dimensión 6) | 63,5 % | 51 % |
| todas las partículas sobrantes pesan | 100 % | 100 % |
| top: acoplo 0,891 con el Higgs ligero | 100 % | 100 % |
| las tres masas de tipo up, ordenadas | 91,5 % | 91,5 % |
| bottom/top | 100 % | 100 % |
| tau/bottom | 68,5 % | 69 % |
| neutrinos | **0 %** | **0 %** |

«Sorteo» quiere decir esto: los términos largos de las ecuaciones (cinco campos o más) tienen números que todavía no sabemos calcular, así que se sortean muchas veces y se mira en qué fracción de las veces sale bien cada cosa. El resultado depende de **cómo** se sortea, y hay que decirlo:

| ley del sorteo | primer programa | segundo programa |
|---|---|---|
| tamaño de cada número entre 0,5 y 1,5 (la que usa el código) | 11 de 13 en el 39,5 % | 34 % |
| tamaño entre 1/3 y 3 (más ancha) | 17 % | 20 % |

Doce de 13 no sale nunca. Los cinco números elegidos a mano: la intensidad de la cuerda, la escala de la supersimetría, el ajuste electrodébil y las masas de dos partículas sobrantes (un octete con color y un triplete débil). El primer programa creía que hacían falta tres masas; el segundo ve que bastan dos.

Tres límites serios:

- **los neutrinos fallan siempre**, en los dos programas: queda un neutrino de unos 300 eV, unas 600 veces más pesado de lo permitido;
- **el punto solo existe a «grado 7»** (con términos de hasta siete campos). Al añadir los de ocho, doce condiciones quedan con un único término cada una y no pueden cumplirse sin apagar campos; los equilibrios cercanos de grado 8 pierden la masa de una pareja de quarks;
- muón, electrón y quark down salen casi sin masa.

**2. El defecto de nuestra regla de selección (R7700 a R7708, R7712, R7640 a R7649).** *Encontrado por el segundo programa; corregido y comprobado contra él con igualdad exacta en todas las cuentas publicadas.*

Qué era. Para saber si un producto de campos puede aparecer en las ecuaciones hay que comprobar que es «neutro» bajo las fuerzas ocultas del modelo. Nuestro programa lo hacía con un atajo: tratar cada campo como una flecha y pedir que ninguna sea más larga que todas las demás juntas (si lo es, no pueden cerrarse en un triángulo y sumar cero). Eso es correcto cuando todos los campos son pares sencillos de una sola fuerza oculta. **No lo es cuando un campo siente dos fuerzas ocultas a la vez**: entonces puede formar una combinación neutra él solo, y el atajo la descartaba.

El reemplazo es el cálculo exacto, sin atajo: se construyen todas las combinaciones posibles y se buscan las que de verdad son neutras. Es ahora el comportamiento por defecto de los 81 programas que usaban la regla; el antiguo se puede pedir para reproducir tablas viejas.

El atajo fallaba además en el otro sentido: dejaba pasar algunos términos que no existen.

| modelo | qué faltaba | qué se ha rehecho ya | qué hay que repetir |
|---|---|---|---|
| B565D9970A05, clase 18 | 2244 términos de la energía y 8106 de masas; sobraban 803 | equilibrios y sus doce pruebas (punto 3) | masas con campos de carga oculta, direcciones libres |
| B565D9970A05, las 25 clases | 42 en los términos de seis campos | la criba: una clase que caía ya no cae (9 caídas, no 10) | el resto de pruebas por clase |
| 551D40AD725A | 42 términos de ocho a diez campos; 1624 de masas | sus equilibrios siguen siéndolo | la subida a grado 8 a 10 |
| B8CDD4279DA2 | 46 en los términos de seis campos | nada | **todo**: 19 resultados, entre ellos el «siempre queda una pareja sin masa» que lo tenía apartado |
| otros 17 modelos | hasta 126 términos | cuatro cribas, idénticas | sus equilibrios guardados, filtros y tres cribas sin decidir |
| 16, 37, 51, ADE85C047396 | nada hasta seis campos | — | nada |

En el registro, **82 resultados llevan desde hoy un aviso con fecha**: se calcularon con el atajo y hay que repetirlos antes de usarlos. No cambia el estado de ninguno, porque lo único que se ha invertido al recalcular es esa clase de B565D9970A05. No usan la regla, y no cambian: los estudios del Higgs ligero (`zero-scan`, `mu-nogo`), la cadena del contenido 28 y los programas de la otra máquina.

**3. B565D9970A05 después de la corrección (R7590 a R7599, R7625 a R7628).** *Calculado con código; donde los dos programas dan números distintos, van los dos.*

- **El equilibrio de grado 10 aguanta.** Es un equilibrio también de las ecuaciones completas, en tres sorteos de tres, con energía por debajo de 10⁻⁶⁰, el top acoplado con 0,79 y todas las partículas sobrantes pesadas. Pero sigue fallando lo de antes (fuerzas, protón por la vía lenta, masa del quark up): pasa 3 o 4 pruebas de 12.
- **El «mejor punto» que salió de pasear por ese valle cae.** Antes de la corrección pasaba 6 de 12 con 40 números elegidos (las 20 direcciones libres del valle). Con las ecuaciones completas: **3 de 12** según el primer programa, que vuelve a resolver el punto, y **5 de 12** según el segundo, que lo evalúa donde estaba. La masa del Higgs sube de 10⁸ a 10¹¹ GeV, y en dos de tres sorteos el Higgs ligero deja de ser el que da masa al top.

No se ha buscado un punto mejor con las ecuaciones completas: que este caiga no dice que no haya otro.

**4. Los números de las ecuaciones: un signo fijado, una forma común, y casi todo todavía al azar (R7620 a R7629).** *Calculado con código; un programa.*

- **El signo que faltaba, fijado.** En la entrada anterior quedaba una comprobación pendiente para los términos con cuatro «campos de giro». Hecha: sale +1 en cuatro modelos, con 15 cifras, y en uno de ellos 20 términos de 20 coinciden con el cálculo directo.
- **Todos los valores exactos tienen la misma forma.** Los 1126 que conocemos son: un signo, por una constante fija (2,2353) elevada al número de campos menos tres, por una potencia de la raíz sexta de 2, por una potencia de 3. No hay todavía una regla sencilla que diga qué potencia toca.
- **El hecho duro.** En B565D9970A05 siguen sorteados **26 894 de los 27 095 números de la energía: el 99,3 %**. Y los que deciden las masas ligeras, la masa del Higgs y el protón son justo los de términos largos (ocho a diez campos). Haber calculado los de cinco y seis campos no ha reducido la dependencia del sorteo.

**5. Lo que llega de la otra máquina.** *Un programa cada resultado.*

- **Simetría protectora (Z₄ᴿ) en los modelos que quedaban (R7490 a R7495).** De 47 modelos, en 18 la simetría mueve las propias cargas del Modelo Estándar, así que un equilibrio con exactamente ese grupo no puede conservarla (*comparación exacta más un argumento escrito a mano, sin revisar*). En los otros 29 ninguna versión de la simetría es limpia. El mejor, 34D17760649D, prohíbe tres de las cuatro cosas peligrosas. **Esto ordena los modelos; no aparta ninguno.**
- **E62FC0CF2572 a todo orden (R7480 a R7482).** Su autora encontró y corrigió un defecto propio (otro, no el nuestro); repetido todo, **sigue sin haber conjunto de campos que funcione** en sus tres clases. Los tres resultados que estaban «sin confirmar» quedan confirmados por repetición, bajo las mismas hipótesis.
- **F73D172E8E3C (R7485, R7720 a R7722).** Su conjunto más prometedor, de 30 campos, **no es un equilibrio**: a grado 9 le sobra una condición y a grado 10, siete. El modelo queda sin decidir, igual que 0EF54B38C4FD. En 0D0A9B9832EE ningún grupo de casos tiene conjunto.

**Cómo quedan los modelos.**

| modelo | cómo queda | cambio |
|---|---|---|
| 551D40AD725A | **abierto**; 5 elegidos contra 11 de 13, dos programas | antes «10 de 13», que era de unas ecuaciones sorteadas |
| B565D9970A05 | **abierto**; equilibrio de grado 10 firme, 3 a 4 de 12 | su mejor punto baja de 6 a 3 (o 5) de 12 |
| E62FC0CF2572 | abierto; sin conjunto a todo orden bajo hipótesis | confirmado por repetición |
| F73D172E8E3C, 0EF54B38C4FD | sin decidir | el conjunto de 30 campos no vale |
| B8CDD4279DA2 | apartado, **con el motivo por repetir** | su cálculo usaba el atajo |
| contenido 28, S5c | apartados | sin cambios |

En el [mapa](progress/mapa-investigacion.html): 807 nodos; 8 vivos, ningún candidato (el arreglo de signos pasa a resultado), 129 abiertos, 92 en reserva, 365 apartados, 150 descartados.

**Correcciones nuestras.** El punto de 551D40AD725A de la entrada anterior era de unas ecuaciones sorteadas (R7326, R7604). El mejor punto de B565D9970A05 pasa de 6 a 3 de 12 (R7594, con los dos números en su título). La criba de B565D9970A05 tiene 9 caídas, no 10 (R7250). Avisos en 82 resultados. No sube el estado de ninguno.

**Lo que no está cerrado.**
- Las cinco reglas de selección restantes no se han deducido de nuevo: dos programas coinciden, lo que descarta errores de programa, no un error común de enunciado.
- Las tablas de masas de B565D9970A05 siguen incompletas en 3880 términos.
- El punto de 551D40AD725A no pasa de grado 7 y no tiene calculadas sus correcciones propias de cuerda a las fuerzas.
- Ningún resultado de hoy ha sido revisado por otro modelo.

**Qué sigue.** Rehacer las tablas de B565D9970A05 con la regla corregida y pasear de nuevo desde el equilibrio que aguanta. Subir 551D40AD725A a grado 8 con las tablas completas y calcular las masas de sus dos neutrinos pesados sin masa. Repetir B8CDD4279DA2. En marcha, sin conclusiones: `c14c-chosen`, las correcciones de cuerda de 551D40AD725A y `local-wide2-chosen`.

**Registro:** nuevos R7480 a R7495, R7590 a R7599, R7610 a R7629, R7640 a R7649, R7700 a R7722 y R7740 a R7745. Detalle en las secciones 192 a 198 de [la nota](notes/e6-transposition-331.md).

## 25 de diciembre de 2026 (cuarta entrada) · Frente B: cambia la regla para apartar modelos, y el mejor vacío llega a grado 10

**La idea.** Hoy cambia el criterio con el que juzgamos los modelos, por orden del dueño del proyecto: **solo un hecho experimental o una inconsistencia matemática pueden apartar un modelo. Cuántos números hay que elegir a mano, o lo natural que parezca, solo sirve para ordenarlos.** Aplicada la regla, vuelven a estar abiertos unos 18 modelos que habíamos apartado por gusto. Además, el mejor vacío que tenemos aguanta dos pasos más del cálculo, y se arregla casi del todo un problema de signos. **Sigue sin haber ningún punto que lo pase todo.**

**1. La regla nueva y la revisión de 41 filtros (R7600, R7601, R7605 a R7608).** *Juicio razonado sobre los informes, más dos cálculos con código; un programa.* Repasamos todas las pruebas que hemos usado desde el 21 de diciembre para decir «este modelo no vale»:

| tipo de prueba | cuántas | puede apartar |
|---|---:|---|
| hecho experimental (tres familias, cargas medidas, vida del protón, masa del top…) | 12 | sí |
| consistencia matemática (anomalías, que el equilibrio sea de verdad, sin taquiones…) | 10 | sí |
| suposición nuestra, o con una parte supuesta | 19 | no: solo ordena |

Las suposiciones que más habían apartado:

- **un tope al número de masas elegidas a mano.** Pedíamos que las tres fuerzas se unieran eligiendo como mucho una, dos o tres masas. Lo que se puede exigir es que exista *algún* reparto de masas que las una;
- **una simetría exacta que proteja al protón.** Lo medido es que el protón dura mucho; basta con que el modelo lo cumpla;
- **un acoplo directo para el top,** cuando lo medido es solo que el top pesa mucho;
- **un Higgs protegido por una simetría,** cuando basta con que su masa pueda ajustarse;
- **que una fuerza oculta explique sola la rotura de la supersimetría:** ningún modelo lo hace.

Vuelven a «abierto»: 551D40AD725A, los contenidos 51, 26 y 30, DEE022226ED3, nueve modelos de la segunda búsqueda ancha, 0D0A9B9832EE, 1DA63C5D8ADB, la fila A0 de Z3 × Z6 y la red 1010 de Golay. Otra veintena pasa de «apartado» a «en reserva» (falla solo una suposición y nadie ha hecho el cálculo que decidiría). Dos pasan de «descartado» a «apartado». **Reabrir no es aprobar: ninguno ha pasado una prueba nueva.**

Siguen apartados, con motivo medido: el contenido 28 (en 67 de 67 equilibrios verdaderos queda sin masa una partícula con color que no existe), B8CDD4279DA2 (siempre una pareja sin masa) y S5c (su top no pasa de 0,17).

Un detalle de honradez: el autor de la revisión propuso al principio reabrir 22 filas de Z3 × Z6. Repitió las fuerzas con todas las masas libres y 31 de 32 siguen fallando: solo se reabre una.

**2. Elegidos contra reproducidos (R7602 a R7604, R7609).** *Calculado con código para B565D9970A05; el resto, de tablas ya publicadas.* Para cada equilibrio comprobado damos dos números: cuántas cantidades se ponen a mano y cuántas de 13 cosas medidas salen bien (grupo y familias, cargas, Higgs ligero, dos relaciones entre las fuerzas, dos vías de desintegración del protón, pares sobrantes pesados, top, tres quarks de tipo up con masa, dos cocientes de masas y neutrinos).

| equilibrio | elegidos | reproducidas de 13 | qué falla siempre |
|---|---:|---:|---|
| B565D9970A05, clase 18, si cualquier masa puede elegirse | 8 | 11 | la masa del quark up; un neutrino 60 veces demasiado ligero |
| el mismo, con las masas a menos de 10 veces de las calculadas | 7 u 8 | 10 | además el protón, por una vía lenta |
| 551D40AD725A | 5 | 10 (en el 17 % de los sorteos) | protón al borde; faltan cálculos |
| C14C91A0588D | 3 o más | 8 | neutrinos |
| E62FC0CF2572 | 5 o más | 5 | dos parejas sin masa, quark up, neutrinos, fuerzas |

En la clase 18, **las tres fuerzas se unen eligiendo dos masas**, y el protón dura bastante si tres partículas con color pesan 2·10¹⁶ GeV en vez de 10⁷ a 3·10⁸. Aviso importante: en un equilibrio ya resuelto las masas están calculadas. «Elegir» una 10⁸ veces mayor es en realidad pedir *otro* equilibrio de la misma familia, que nadie ha buscado. Hasta que exista, vale la fila de 10 de 13.

**3. B565D9970A05: el primer vacío sigue hasta grado 10 (R7560 a R7569).** *Calculado con código; un programa; los números de los términos largos siguen siendo sorteos.* En la entrada anterior no habíamos conseguido conservar ninguno de sus dos equilibrios al añadir términos de nueve campos. Mirado con cuidado, **no había obstrucción**: fallaba una sola condición, y se arregla apagando un campo que valía 0,00016. Con eso el primer equilibrio aguanta a grado 9 y a grado 10 (energía por debajo de 10⁻⁵⁶ con 34 cifras, en tres sorteos), con el top acoplado con 0,79, su Higgs ligero y todas las partículas sobrantes pesadas. El segundo equilibrio no pasa de grado 8.

Sus tres fallos (fuerzas, protón por la vía lenta, masa del quark up) **no son estructurales**: cambian mucho al moverse por las direcciones libres del equilibrio. En un descenso, el cociente entre las masas del up y del top pasó de 10⁻¹⁴ a 2·10⁻⁵, y el protón de 10¹⁸ a 10⁶ veces el límite. Pero ningún punto pasa los tres, y lo ganado se paga en otras pruebas. Fueron pocos arranques y paseos cortos.

De paso se aclaró un susto: otra máquina no había podido reproducir los dos equilibrios guardados. Rehechos desde cero aquí salen con 40 cifras; ahora están guardados con los nombres de los campos y un comprobador pequeño. Falta que la otra máquina lo repita.

**4. El signo de los términos con cuatro campos de giro, casi fijado (R7570 a R7577).** *Deducción a mano más controles con código.* Los «campos de giro» viven en los puntos fijos del espacio interno. Al calcular los números reales de la energía, los términos con cuatro de ellos salían con el tamaño correcto y el signo dudoso. Faltaba una fase en la cuenta: la del campo que se coloca en el infinito. Con ella, el control de simetría pasa sin retocar nada en tres modelos (de 1,77 a 2·10⁻¹⁶ en E16B8B00F3E2; de 0,89 a 10⁻¹⁶ en el contenido 2). **No está cerrado:** la comprobación independiente que se había previsto no se hizo, y en el contenido 2 hay cinco signos que el control no ve. Sale además la **primera fórmula para un término de cinco campos** (cuatro de giro y uno normal): de los cuatro que hay en E16B8B00F3E2, uno vale cero, otro −1,417 y dos no se pudieron determinar.

**5. La «regla del giro» era falsa como estaba escrita (R7460, R7580 a R7587).** *Dos contraejemplos exactos; tres casos demostrados en papel, sin formalizar ni revisar.* En la entrada anterior vimos equilibrios donde miles de términos se cancelan por grupos. Se propuso una regla para domarlos: girando las fuerzas ocultas, todo equilibrio así se convertiría en uno con todos los términos apagados, y bastaría buscar esos. Dos ejemplos exactos la desmienten. Sí es cierta en tres casos concretos; uno de ellos parece ser el de E62FC0CF2572. Consecuencia práctica: **los veredictos «no hay vacío» obtenidos buscando solo términos apagados pesan menos en modelos con campos cargados bajo dos fuerzas ocultas a la vez**, como B565D9970A05. Nueve registros llevan ya el aviso.

**6. E16B8B00F3E2 sigue a una condición (R7550 a R7556, R7470 a R7475).** *Calculado con código.* Tenía una condición de más para estar en equilibrio, con margen de exactamente una, y dijimos que los números reales podían cambiarlo. Calculados los 206 términos de tres campos, los 523 de cuatro y parte de los de cinco, **el margen no cae**. Solo podría caer por términos más largos que aún no sabemos calcular. De 26 modelos con la misma simetría de cuatro pasos, solo este y el contenido 10 la tienen limpia; el contenido 10 sigue sin decidir.

**7. E62FC0CF2572: el desacuerdo se resuelve (R7450, R7451, R7542, R7461 a R7466).** Los dos programas discrepaban en si todas las partículas sobrantes pesan. La autora del primero revisó su cuenta y **da la razón al segundo**: quedan sin masa dos parejas de quarks de tipo d. Un cálculo nuevo dice que ningún conjunto de campos lo arregla a todo orden, pero depende de la regla del punto 5 (con sus hipótesis) y su autora lo está repitiendo tras encontrar un defecto en una de sus reglas: **sin confirmar.**

**Cómo quedan los modelos.**

| modelo | cómo queda | cambio |
|---|---|---|
| B565D9970A05 | **abierto**, equilibrio hasta grado 10 | antes hasta grado 8; 10 de 13 con 5 elegidos |
| 551D40AD725A | **abierto** | estaba apartado por una suposición |
| E62FC0CF2572 | abierto | dos parejas d sin masa, ya sin desacuerdo |
| E16B8B00F3E2 | abierto, a una condición | también con los números exactos |
| C14C91A0588D, contenido 10, contenido 27 | sin cambios | el 27 sigue vivo, debilitado |
| 51, 26, 30, DEE022226ED3 y otros doce | **abiertos otra vez** | nadie ha buscado aún sus vacíos |
| contenido 28, B8CDD4279DA2, S5c | apartados | con motivo medido |

En el [mapa](progress/mapa-investigacion.html): 8 vivos, 1 candidato (el arreglo de signos), 128 abiertos, 92 en reserva, 365 apartados, 150 descartados.

**Correcciones nuestras.** La regla del giro (R7460) queda refutada como estaba escrita. El registro que decía que dos equilibrios no se reproducían (R7467) queda superado. Títulos de R7450 y R7451 corregidos. Avisos en unos 50 registros que usaban topes de masas elegidas o simetrías exactas. No sube el estado de ninguno.

**Lo que no está cerrado.**
- Casi todo sale de un solo programa y nadie más lo ha revisado.
- Las pruebas del punto 5 se apoyan en teoremas clásicos que su autor nombra pero no abrió.
- La revisión de filtros cubre desde el 21 de diciembre; lo anterior conserva su estado.
- Todas las búsquedas exigían supersimetría exacta en el equilibrio. Una primera prueba sin exigirla (8 arranques) no encontró nada y no es concluyente.

**Qué sigue.** Buscar en la familia del primer equilibrio de B565D9970A05 un punto donde las tres partículas con color pesen lo que pide el protón. Subir 551D40AD725A a grado 7 y calcularle protón y neutrinos. Hacer la comprobación independiente de los signos. En marcha, sin conclusiones: `b565-descent`, `local-allorders-scan` y `local-z4r-rest`.

**Registro:** nuevos R7460 a R7467, R7470 a R7475, R7550 a R7556, R7560 a R7569, R7570 a R7577, R7580 a R7587 y R7600 a R7609. Detalle en las secciones 185 a 191 de [la nota](notes/e6-transposition-331.md).

## 25 de diciembre de 2026 (tercera entrada) · Frente B: un aviso de precisión que cambia lo publicado, y los dos primeros modelos con equilibrio resuelto

**La idea.** Hoy hay una corrección de método y dos avances. La corrección: nuestra forma de comprobar que un punto es un equilibrio no era bastante fina, y varios resultados publicados cambian. Los avances: por primera vez un modelo tiene, en un mismo equilibrio, el quark top y masa para todas las partículas que sobran (B565D9970A05), y otro tiene equilibrio hasta más lejos, con el protón protegido de forma exacta y comprobado por dos programas (E62FC0CF2572). A los dos les falla algo. **Sigue sin haber ningún vacío bueno.**

**1. El aviso de precisión (R7524, R7530 a R7534).** *Calculado con código; un solo programa en cada comprobación.* Para saber si un punto es un equilibrio sumábamos los cuadrados de todas las condiciones y pedíamos que la suma, V, bajara de 10⁻³⁰. Pero un ordenador corriente guarda 16 cifras. Una condición hecha de términos de tamaño 10⁻¹⁶ pesa 10⁻³² en esa suma, tenga solución o no: no se ve. Repetido con 34 cifras, y mirando cada condición por separado, muchos puntos eran *casi* equilibrios. Al llegar al equilibrio verdadero se apagan campos pequeños y aparecen partículas sin masa. Desde hoy pedimos V < 10⁻⁵⁰ con 34 cifras.

| qué decíamos | qué queda |
|---|---|
| contenido 28: el mejor vacío de grado 8 (R7050) | **se mantiene** como equilibrio de la energía con números al azar |
| contenido 28: tres ramas conservan el Higgs del top hasta grado 9, con todos los pares pesados (R7028) | **solo una**, y ya sin masa para un quark de tipo d y para dos leptones (rangos 3, 2, 1) |
| contenido 28: las mejores ramas se mueven 0,0007 al subir un grado (R7026) | **0,03**: lo otro era la distancia entre dos casi equilibrios |
| contenido 28: Higgs del top en 8 de 20 y en 5 de 19 (R7027) | 9 de 20 y 3 de 18; los 20 de grado 7 se mantienen |
| B565D9970A05: 2 de 5 vacíos con todos los pares pesados (R7252) | **1 de 5**, y sin top |
| C14C91A0588D: todas las fuerzas ocultas rotas (R7222) | masas y top se mantienen, pero **queda una fuerza de más sin romper**: una partícula sin masa parecida a un fotón, que no se observa |
| B8CDD4279DA2: 316 vacíos (R7211) | de 20 revisados **ninguno aguanta**; la cifra no cuenta equilibrios |
| B8CDD4279DA2, vacíos andados (R7210); 551D40AD725A (R7326) | **se mantienen** |

Los grados son el número de campos que se multiplican en los términos más largos de la energía que incluimos. Los resultados de grado 7 aguantan todos; fallan los de grado 8 y 9.

**2. El contenido 28 queda apartado (R7535 a R7537).** *Calculado con código; un programa, búsqueda corta.* Era lo primero pendiente: repetirlo con los números reales y la regla nueva de la entrada anterior. Hay equilibrios verdaderos hasta grado 9, pero ninguno de los encontrados sirve. En 67 de 67 queda sin masa una partícula con color que no existe (el sextete), y ninguno tiene a la vez todos los pares pesados, tres familias con masa y el Higgs del top. Los vacíos anteriores del 28 eran de una energía con números al azar: con los reales, el mejor de ellos ni siquiera es un equilibrio (V = 0,01). **No es una imposibilidad**, pero deja de ser el favorito.

**3. B565D9970A05: top y todo lo demás pesado, a la vez (R7510 a R7516).** *Calculado con código; un programa.* Dos equilibrios hasta grado 8, comprobados condición por condición (V = 10⁻⁶⁰). El top se acopla al Higgs con 0,79 (pedimos 0,4 o más), y todas las partículas sobrantes pesan. Lo que falla:

- las tres fuerzas no se unen: desajuste de 3,0 (aceptamos 0,5);
- el protón se desintegra demasiado deprisa por una de las vías lentas;
- el quark up sale casi sin masa;
- **al añadir el grado 9 no hemos podido conservar ninguno de los dos.**

Quedan 18 de 24 variantes sin explorar. *Abierto.*

**4. Una prueba nuestra no era una cota (R7516).** *Calculado con código.* En ese equilibrio hay 1 524 términos de la energía encendidos que se cancelan **por grupos**, 29 en total. Lo hace una simetría de las fuerzas ocultas, que ata unos números con otros. Varias veces habíamos razonado: «los números son cualesquiera, así que para que la energía sea cero hay que apagar todos los términos». Ese razonamiento no ve estas soluciones. Llevan aviso los veredictos que lo usaban: el del contenido 27, el de 9096D4D703C8, el de los 72 modelos de la entrada anterior y alguno más. Hay que rehacerlos; hasta entonces pesan menos.

**5. E62FC0CF2572, con dos programas (R7450 a R7458, R7540 a R7547).** Dos programas independientes coinciden en casi todo y discrepan en una cosa.

- **De acuerdo:** hay equilibrio con la energía cortada en grado 8 (V por debajo de 10⁻¹³⁰), y el segundo programa lo lleva a grado 9 y 10 encendiendo más campos. La simetría de este modelo **prohíbe de forma exacta** la desintegración del protón hacia partículas conocidas por las vías de dimensión 4, 5 y 6 (*demostrado a mano con las cargas*).
- **En desacuerdo:** el primero dice que todas las partículas sobrantes pesan; el segundo, que quedan sin masa dos parejas de quarks de tipo d. La diferencia es hasta dónde se cuentan las masas. El segundo las cuenta solo hasta donde el equilibrio está resuelto, y tiene una prueba a favor: con la otra cuenta, una partícula que debe quedar exactamente sin masa adquiere una masa falsa. **Guardamos las dos cuentas.**
- **Lo que falla:** esas dos parejas sin masa; las fuerzas, por 5 o más; los neutrinos, que salen demasiado pesados; y los campos valen 1,2 a 1,4 en unidades de la cuerda, donde los términos que no conocemos pesan tanto como los conocidos.

*Abierto.* Ya no es «candidato».

**6. E16B8B00F3E2 falla el equilibrio por una sola condición (R7440 a R7446).** *Calculado con código; exacto en las reglas, con números cualesquiera.* La simetría de cuatro pasos de la entrada anterior funciona: prohíbe la masa del Higgs y protege al protón. Pero para cualquier elección de campos sobra al menos una condición, y el margen es exactamente una. Con margen tan justo, que algún número real valga cero lo cambiaría. Esos números se están calculando ahora; **todavía no hay conclusión.** El contenido 10 queda sin decidir.

**7. De dónde puede salir la rotura de supersimetría (R7260 a R7268, R7520 a R7527).** *Calculado con código; un programa.* La supersimetría tiene que estar rota, y lo habitual es que la rompa una fuerza oculta que se hace fuerte (un «condensado»). Clasificamos 104 modelos:

| qué tienen | modelos |
|---|---:|
| dos condensados que se equilibran (lo ideal) | 0 |
| un condensado del tamaño útil | 30 (10 con SU(3) o Sp(4), 20 con SU(2)) |
| un condensado que no sirve | 12 |
| ninguno | 62, entre ellos el 28 |

Un condensado solo no basta: hace falta además un número pequeño, W₀, que nadie ha calculado en esos 30. Probamos el mejor caso, 551D40AD725A, en el propio modelo, y **no sale**: o W₀ es exactamente cero, o los campos valen más que la escala de la cuerda. Queda *apartado, no descartado*. La simetría de cuatro pasos tampoco sirve de origen: obliga a W₀ = 0.

**8. Partículas ligeras de más (R7420 a R7427).** *Regla demostrada a mano y comprobada por programa; el resto, calculado.* En la primera entrada de hoy vimos que ninguna simetría corriente mantiene ligero al Higgs si todo lo demás pesa. Si se dejan ligeras algunas parejas sobrantes, sí puede: tienen que cumplir una regla de contar de tres en tres, y los conjuntos más pequeños son una pareja de quarks. Tres modelos pasan así las pruebas con una masa elegida a mano. Ninguno tiene el equilibrio resuelto, y en 551D40AD725A esa misma simetría es la que obliga a W₀ = 0.

**Cómo quedan los modelos.**

| modelo | cómo queda | cambio |
|---|---|---|
| B565D9970A05 | **abierto**, con equilibrio resuelto hasta grado 8 | primero con top y todos los pares pesados |
| E62FC0CF2572 | **abierto**, con equilibrio hasta grado 10 y dos programas | era candidato; dos parejas d sin masa |
| E16B8B00F3E2 | en cálculo | falla por una condición con números cualesquiera |
| contenido 10 | sin decidir | |
| contenido 27 | vivo, debilitado | su veredicto lleva el aviso del punto 4 |
| C14C91A0588D | abierto | con una fuerza oculta sin romper en sus vacíos |
| contenido 28 | **apartado** | era abierto |
| 551D40AD725A | apartado | probado con su fuerza oculta |
| 5FFD60EB0115 | en disputa | sin novedad |

**Correcciones nuestras.** Títulos cambiados en R7026, R7027, R7028, R7211, R7222 y R7252, por el aviso de precisión. Avisos en otros 29 registros. No hay ningún registro refutado.

**Lo que no está cerrado.**
- Casi todo sale de un solo programa. La excepción es E62FC0CF2572.
- Los números de la energía con cinco campos o más siguen siendo, en su mayoría, al azar.
- Que una búsqueda no encuentre un vacío no prueba que no exista.

**Qué sigue.** B565D9970A05 a grado 9, escribiendo la energía en las combinaciones que la simetría oculta deja invariantes. En E62FC0CF2572, ver si las dos parejas d pueden pesar. En E16B8B00F3E2, los números reales (en marcha). Rehacer con esas combinaciones las pruebas que llevan aviso. Siguen en marcha, sin conclusiones: `e16b-couplings`, `local-hidden-invariants` y `local-z4r-scan`.

**Registro:** nuevos R7260 a R7268, R7420 a R7427, R7440 a R7446, R7450 a R7458, R7510 a R7516, R7520 a R7527, R7530 a R7537 y R7540 a R7547. Detalle en las secciones 177 a 184 de [la nota](notes/e6-transposition-331.md) y en el [mapa](progress/mapa-investigacion.html).

## 25 de diciembre de 2026 (segunda entrada) · Frente B: primeras masas calculadas de verdad, y una simetría que faltaba en las cuentas

**La idea.** Hasta hoy, la intensidad de casi todas las masas de estos modelos se sorteaba. Ya tenemos **los primeros números reales**, en el contenido 28: uno de cada cuatro vale exactamente cero. La causa de casi todos esos ceros es una **simetría del espacio interno** que no habíamos visto, y que en dos modelos puede mantener ligero al Higgs. Además, juntar Higgs ligero y masas ya no es raro: lo hacen 72 modelos. **Lo que falla ahora es el equilibrio. Sigue sin haber ningún vacío bueno.**

**Los números reales (R7230 a R7234).** *Calculado con código; un solo programa.* Son 563 términos con cuatro campos. De ellos, 151 son cero (el 27 %) y el resto tiene un tamaño normal, entre 0,8 y 2,5. El efecto en los modelos es moderado: el quark bottom queda en 0,6 veces lo que salía, el strange en 0,25, y nada de lo descartado se recupera. **Un control falla**: en el contenido 2, 8 de 1732 ecuaciones no se cumplen por unos signos relativos. Ahí los números no son fiables. Para cinco campos falta un tercio de los términos, y para siete u ocho el método no llega.

**La simetría que faltaba (R7380 a R7386, R7500 a R7503).** *Dos programas la confirman en el contenido 28.* Es media vuelta de uno de los tres planos internos, junto con un cambio en el lado izquierdo de la cuerda. Cambia de signo la energía W, de la que salen las masas. Se ha probado contra 1686 coeficientes sin un solo fallo y explica 138 de los 151 ceros. La tienen 51 de los 78 contenidos y 28 de los 91 de la lista ancha.

- **Buena noticia.** Puede prohibir la masa del Higgs sin prohibir las demás. En E16B8B00F3E2 y en el contenido 10 lo hace, y de paso cierra las vías conocidas de desintegración del protón. Falta resolver el equilibrio, y el recuento va en contra: 22 condiciones para 18 direcciones libres en uno, y 37 para 31 en el otro. Tampoco tienen un acoplo directo para un solo quark top.
- **Mala noticia.** Prohíbe términos que usábamos. Los vacíos del 28 hay que rehacerlos, y revisar los de los casos 5, 6, 12, 20 y 21. Los contenidos 27, 37 y 51, C14C91A0588D y B565D9970A05 no la tienen y no cambian.

**El obstáculo es el equilibrio (R7370 a R7374).** *Certificados exactos para las reglas; un solo programa.* De 205 contenidos con top directo, 72 tienen un conjunto de campos con el Higgs protegido, tres familias con masa y masa para todo lo que sobra. En los 72 hay alguna condición de equilibrio con un solo término, que no puede anularse. En 69, además, el protón se desintegra deprisa.

**Dos modelos que fallan en espejo.**

| modelo | qué sale bien | qué falla |
|---|---|---|
| contenido 28, con un número ajustado | vacíos que no se mueven hasta grado 9, todos los pares pesados, el top | las fuerzas, por 13 a 17 (el límite es 0,5). Con cuatro masas elegidas, por 2,6 o más (R7026 a R7029) |
| B565D9970A05 | cinco vacíos nuevos, dos con todos los pares pesados | el top desaparece en los cinco. Las fuerzas fallan por 1,3 a 5,5; con dos masas elegidas, por 0,1 (R7250 a R7255) |

**Otros resultados.**
- **Ajustar un número no recupera ningún modelo cerrado (R7320 a R7328).** Con la trialidad, además, hacen falta cuatro números y no uno.
- **Una fuerza derecha que se rompe tarde (R7240 a R7246).** De 306 modelos, solo C14C91A0588D y 7F5B675CA9CA pasan la prueba del techo con ella. En el primero, ninguno de los 194 puntos en equilibrio da masa a todos los pares.
- **290 modelos nuevos (R6940 a R6948).** El caso 13 ya está visto entero: 4 222 557 clases. Del 17 se ha visto un 0,4 %.
- **Un candidato nuevo: E62FC0CF2572 (R7310 a R7316).** De 25 modelos filtrados es el mejor sobre el papel. Protege al protón, tiene los tres neutrinos justos y solo 12 pares de más, el número menor entre los que protegen al protón del todo. Pide dos masas elegidas. Falta un segundo programa y buscarle un vacío.
- **551D40AD725A** tiene un segundo vacío, ya con la norma dura. Es de grado 6; falta ver si aguanta el 7. Sigue apartado.

**Cómo quedan los modelos.**

| modelo | cómo queda | cambio |
|---|---|---|
| contenido 27 | **vivo, debilitado** | ninguno |
| E62FC0CF2572 | **candidato** | nuevo |
| E16B8B00F3E2, contenido 10 | abiertos | la simetría nueva protege al Higgs |
| C14C91A0588D | abierto | estaba apartado; con la trialidad sigue cerrado, con B + L − 2Y no |
| 7F5B675CA9CA | abierto | estaba en reserva; le queda una variante sin andar |
| contenido 28, B565D9970A05 | abiertos, más débiles | fallan en espejo |
| 5FFD60EB0115 | en disputa | pasa un estudio, y otro sin terminar dice que cae |
| F7127FEAD9A5 | apartado | siempre queda algún par sin masa |

**Correcciones nuestras.**
- **R7367 era falso y queda refutado.** Decía que la simetría geométrica no aparecía en 27 modelos. La prueba usaba un cambio de partículas equivocado: dejaba 221 campos del 28 sin pareja.
- **Las listas de términos de los casos 5, 6, 12, 20 y 21** no llevaban la regla nueva. Sus fichas lo avisan ahora.
- **0:2:1 ya no es la única excepción** al choque entre Higgs y masas. Es una de 72.

**Lo que no está cerrado.**
- Salvo la simetría en el 28, casi todo sale de un solo programa.
- En B8CDD4279DA2, el contenido 5 y el 65 la red admite la simetría, pero no se ha calculado cómo actúa sobre las partículas.
- Que una búsqueda no encuentre vacío no prueba que no exista.

**Qué sigue.** Rehacer el contenido 28 con los números reales y la regla nueva. Después, un segundo programa para E62FC0CF2572 y su vacío; el recuento completo del equilibrio en E16B8B00F3E2 y el 10; y otro paseo por B565D9970A05 que exija el top desde el principio.

**Registro:** nuevos R6940 a R6948, R7026 a R7029, R7230 a R7234, R7240 a R7246, R7250 a R7255, R7310 a R7316, R7320 a R7328, R7370 a R7374, R7380 a R7386 y R7500 a R7507. Refutado R7367. Título cambiado en R6740, R6760, R6984 y R7208; avisos en otros 34. Detalle en las secciones 168 a 176 de [la nota](notes/e6-transposition-331.md) y en el [mapa](progress/mapa-investigacion.html).

## 25 de diciembre de 2026 (primera entrada) · Frente B: por qué cuesta tanto un Higgs ligero, y tres favoritos que se debilitan

**La idea.** Ayer vimos que tres cosas no se dejan juntar: un Higgs ligero, masa para las tres familias y mucha masa para todo lo que sobra. Hoy sabemos **por qué**: una suma de cargas lo impide para cualquier simetría corriente. También sabemos por dónde se puede escapar. Con esa regla en la mano hemos revisado a los mejores modelos. **Sigue sin haber ningún vacío bueno**, y el 37 y B8CDD4279DA2 quedan apartados.

**El teorema (R7110, R7360 a R7362).** *Demostrado a mano y con álgebra por ordenador, por dos caminos separados. No está comprobado en Lean.* La consistencia de la cuerda obliga a que cierta suma de cargas dé cero. Si pesan los quarks down, los leptones y todas las parejas sobrantes, cada trozo de la suma se cancela solo. Queda uno: carga de H_u + carga de H_d = 0. Eso es justo la carga del término que da una masa enorme al Higgs, así que **ninguna simetría de cargas que respete todo eso puede prohibirlo**. Vale con un solo axión, cargas enteras y un solo par de Higgs ligero; sin alguna de esas hipótesis hay contraejemplos. En nuestros 169 modelos la suma sale exacta (R7111).

**Las tres salidas.**

| salida | en qué consiste | cómo está |
|---|---|---|
| un cero que no es simetría | todos los campos encendidos llevan carga del mismo signo y no pueden compensar la del término del Higgs | es la que hemos usado siempre; exige pagar masas de orden alto (R7112, R7363) |
| un número ajustado | se acepta el término y se cancela casi entero contra otro | en marcha, sin conclusiones |
| una simetría R geométrica | un giro del espacio interno que también cambia de signo la energía | en 27 modelos mirados no aparece ninguna (R7367); *condición necesaria, sin control positivo* |

**La combinación existe una vez (R6904, R6905).** En el modelo 0:2:1 un conjunto junta por fin las tres cosas, gracias a una fuerza débil derecha que se rompe a baja energía. El precio: el protón se desintegra por la vía rápida, las fuerzas fallan por 0,6 y el equilibrio completo no se cumple. *Comprobado con código.* Además necesita dos cantidades elegidas, no una como dijimos.

**Cómo quedan los modelos.**

| modelo | cómo queda | por qué |
|---|---|---|
| contenido 27 | **vivo, debilitado** | un conjunto da todas las masas y retrasa la del Higgs hasta orden 8, pero no puede estar en equilibrio (R7343, R7344) |
| contenido 28 | abierto, debilitado | el Higgs del top no puede estar protegido del todo por cargas si las familias y los quarks sobrantes pesan (R7020); *programa numérico, sin certificado exacto* |
| 0:2:1 | abierto, debilitado | dos cantidades elegidas y protón inestable en el conjunto que lo junta todo |
| contenido 37 | **apartado** | su simetría deja a los tres neutrinos sin masa para siempre (R7192, *deducción exacta*) y no hay equilibrio (R7194, R7195) |
| B8CDD4279DA2 | **apartado** | resuelto el equilibrio hasta grado 8 con el Higgs como mezcla: siempre queda una pareja sin masa (R7210, R7211) |
| C14C91A0588D | **apartado** | con la trialidad es imposible hasta orden 10 (R7300, exacto); con su otra simetría los vacíos hallados pierden masas al subir un grado (R7222 a R7224) |
| 9096D4D703C8 | **apartado** | imposible hasta orden 8; a orden 10 los conjuntos dan un tau y unos tripletes demasiado ligeros (R7301 a R7306) |
| 36ABA3070535 | **apartado** | le falta una pareja de leptones, y las fuerzas fallan por 3,7 (R7162) |
| C4FEBEC13A70, EE9FA312E5A0, 1D979620E344 | **apartados** | aun encendiendo todo, algo queda sin masa hasta ocho campos (R7221) |
| contenido 47 | reserva | ningún conjunto hasta orden 8 (R7340, exacto) |
| 7F5B675CA9CA | reserva | pasa la prueba del techo, sin ningún punto en equilibrio hallado (R7225) |
| 847A0ABC2637 | reserva | con su fuerza derecha a 2 millones de GeV esa fuerza se dispara (R7122) |
| FC476E787E1E | abierto | pasa el techo con siete u ocho campos; nadie lo ha andado (R7220) |

*Apartado no es imposible.* Cuando no hay una deducción exacta, quiere decir que hemos buscado y no ha salido.

**Más resultados.**
- **Tampoco hay hexalidad en la lista ancha.** Ninguno de los 91 modelos tiene la protección perfecta del protón (R7140).
- **En los modelos con trialidad ninguna fuerza oculta puede ayudar** a romper la supersimetría (R7160).
- **Encajar las fuerzas con masas libres no es señal de nada.** Lo consigue el 68 % de mil modelos inventados. Con masas naturales y solo dos cantidades elegidas baja al 1,5 % (R7430). Una tabla común de 32 modelos confirma que ninguno pasa todas las pruebas.
- **Una prueba rápida nueva.** Con la simetría B + L − 2Y hay que contar primero los neutrinos derechos: si el saldo no es +3, no vale la pena buscar vacío.

**Correcciones nuestras.**
- **0:2:1 (R6858):** «una sola masa elegida» era falso. Son dos.
- **Contenidos 27 y 37 (R6953, R6976, R6844):** los conjuntos que presentamos ayer no pueden estar en equilibrio.
- **«Las tres cosas nunca se han visto juntas»** vale si se pide equilibrio. Sin pedirlo, 0:2:1 las junta.
- **El desacuerdo de las fuerzas está resuelto.** Los dos programas dan lo mismo con el mismo límite para las partículas de color. Cuatro modelos encajan solo si algunas son ligeras.
- **Una norma más dura para los vacíos.** Aceptábamos una energía menor que 10⁻²⁰ y eso podía fingir masas pequeñas. Ahora pedimos 10⁻³⁰. Tres vacíos de B8CDD4279DA2 y el de 551D40AD725A están por encima y habría que repetirlos.

**Lo que no está cerrado.**
- Casi todo lo de hoy sale de un solo programa. El teorema sí tiene dos deducciones.
- Dos estudios discrepan sobre C14C91A0588D: en una clase de 48 campos y en si dos clases menores equilibran sus cargas. No cambia que esté apartado.
- La prueba de equilibrio de cargas no miraba unas fuerzas pesadas que llevan hipercarga. Deja en duda la simetría de EE9FA312E5A0, que ya estaba apartado por otra razón.
- En el 27, la condición que lo tumba la añadimos **después** de ver el conjunto. Es correcta, pero no estaba en el criterio escrito.
- El 61 de la tabla de ayer sigue siendo provisional.

**Qué viene.** En el contenido 27, pedir el equilibrio en su forma fuerte desde el principio. Y probar las otras dos salidas. En marcha y sin conclusiones aquí: el Higgs con un número ajustado, el intercambio de planos, las parejas ligeras, la simetría izquierda-derecha y las listas anchas nuevas.

**Registro:** nuevos R6900 a R6909, R7020 a R7025, R7110 a R7115, R7120 a R7125, R7140 a R7144, R7160 a R7166, R7190 a R7196, R7210 a R7216, R7220 a R7228, R7300 a R7308, R7340 a R7344, R7360 a R7367, R7430 y R7431; cambiado R6858, y notas en R6781, R6783, R6843, R6844, R6891, R6896, R6952, R6953, R6972, R6974 a R6978, R6981, R6994, R6995, R7056, R7098, R7107 y R7200. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 158 a 167. El mapa de todos los modelos: [progress/mapa-investigacion.html](progress/mapa-investigacion.html).

## 24 de diciembre de 2026 (décima entrada) · Frente B: la cuenta completa de la clase, 157 modelos distintos, y ningún vacío bueno todavía

**La idea.** Ya hemos pasado por el mismo filtro toda la clase A₂³ que tenemos escrita: los 78 modelos de siempre y los 91 de la búsqueda ancha. Después hemos ido a los mejores a buscarles un **vacío**, es decir, un punto de equilibrio de sus campos en el que todo siga bien a la vez. **Hoy no tenemos ninguno que lo cumpla todo.** Sí sabemos mucho mejor qué es lo que choca.

**La cuenta (R7200 a R7208).** *Comprobado con código, a un lazo, con un solo programa.*

| grupo | entradas | modelos distintos |
|---|---:|---:|
| todos | 169 | 157 |
| **protección exacta del protón**, top directo, fuerzas y equilibrio de cargas | 17 | **17** |
| lo mismo, con una protección **parcial** (paridad de materia); *cifra provisional* | 65 | **61** |

**El 61 es provisional.** Hemos encontrado un error de orientación en dos modelos, el 5 y C1440B41A0A5: la tabla no veía sus paridades. Hay que rehacer esa columna. El 157 y el 17 no cambian.

De los 17, siete son viejos conocidos y diez vienen de la búsqueda ancha, con solo 14 a 18 parejas sobrantes en vez de 26 a 36. Un segundo motor ha confirmado los 91 espectros, estado a estado (R7150, R7170).

**El mejor vacío del 28, y por qué no basta (R7050 a R7056).** Está en equilibrio contando todos los términos de hasta ocho campos, da masa a las parejas d, e y L y deja ligero el Higgs que toca al top. De doce pruebas escritas de antemano pasa ocho, roza tres y falla una: las fuerzas, por 6,3 cuando el límite es 0,5. Al añadir los términos de nueve campos el punto se mueve, el protón vuelve a fallar y las fuerzas empeoran. Era un equilibrio del cálculo recortado. *El 28 sigue vivo, pero ya no es el favorito claro.*

**Un método que sí funciona: andar.** Alrededor de un vacío quedan unas 40 direcciones sin cuesta. Moverse por ellas y volver a resolver el equilibrio en cada paso mejora mucho más que empezar de cero con otros campos.

**Cómo quedan los modelos.**

| modelo | cómo queda | por qué |
|---|---|---|
| contenido 37 | **vivo, el mejor situado** | todas las parejas con masa y tres familias completas sin retoques, con el protón protegido; faltan las fuerzas y el equilibrio completo (R6976) |
| contenido 27 | vivo | 26 campos encendidos lo dan casi todo; las fuerzas y la masa del Higgs piden tamaños de campo distintos (R6953, R6955) |
| contenido 51 | apartado | hay que elegir a mano cinco masas o más (R6951) |
| contenido 5 | reserva | Higgs protegido y parejas con masa, pero solo un quark de tipo up pesa (R6870, R6875) |
| contenido 65 | **descartado** | aun encendiendo todo le quedan seis parejas sin masa, hasta términos de seis campos (R7204) |
| B8CDD4279DA2 | reserva | cabe todo salvo el equilibrio; además sus neutrinos salen demasiado pesados (R6994, R6998) |
| 551D40AD725A | apartado | tiene un vacío real, pero el Higgs del top pesa y al subir un grado se pierde el top (R6896, R6897) |
| BA989B046878 | apartado | vacío limpio, con down, up y charm sin masa (R7206, R7207) |
| B565D9970A05 | abierto | sobre el papel todo puede pesar; andando siempre quedan tres quarks d ligeros (R7208) |
| C14C91A0588D, 9096D4D703C8, C4FEBEC13A70 | candidatos | pasan los filtros con protección exacta; sin vacío mirado |

**El choque que se repite.** Hay tres cosas que no se dejan juntar: un Higgs protegido, masa para las tres familias y masa alta para todo lo que sobra. Sale en el 28, el 27, el 37, el 51, B8CDD4279DA2 y 2AD64AE1B09D. En varios es imposible hasta un número dado de campos; *lo dice un programa de optimización, sin certificado exacto*, y no hay una demostración general. Vemos dos salidas, *ideas por comprobar*: que el Higgs ligero sea una **mezcla** de varios, o aceptar **un número ajustado**.

**Más resultados.**
- **La protección perfecta no está.** La hexalidad, que prohíbe todas las desintegraciones peligrosas y permite neutrinos normales, no aparece en ninguno de los 78 (R6981).
- **Las fuerzas no distinguen a B8CDD4279DA2.** Con las masas libres encajan, y también encajan 880 de cada 1000 modelos inventados (R7138). No cuenta como señal.
- **El 5 mejora al 28 en fuerzas**, pero ninguna simetría de las miradas cierra las vías lentas de desintegración del protón (R6873, R6874).

**Correcciones nuestras.**
- **47 de los 91 puntos publicados no eran equilibrios completos.** Cumplían solo la parte diagonal de la condición de cargas. Los hemos etiquetado, y hay puntos nuevos completos en 90 de los 91 (R7171, R7172). Prueban que existe solución; no son vacíos.
- **Once modelos anchos pierden su top directo** al exigir una regla que faltaba (R7173). Ninguno estaba entre los 17 ni los 61.
- **Las familias, recontadas (R6978).** Siete modelos (16, 18, 22, 27, 32, 37 y 51) dan masa a las tres familias y a todas las parejas; solo el 37 lo hace sin afinar el Higgs. Corrige los avisos de R6840 a R6844.

**Un desacuerdo abierto.** Para 7F5B675CA9CA, 1D979620E344, EE9FA312E5A0 y FC476E787E1E un estudio dice que las fuerzas fallan y otro que encajan. Los dos programas dan el mismo número con las mismas hipótesis. Una diferencia es si se permiten partículas de color ligeras cuando una simetría ya protege al protón. Otra, que el primero solo mira supercompañeras de 1 a 10 TeV. **Queda abierto**: ni excluidos ni aprobados.

**Qué viene.** Imponer el equilibrio completo en el conjunto del 37. Repetir B8CDD4279DA2 con el Higgs como mezcla. Seguir con los candidatos nuevos. En marcha y sin conclusiones aquí: el cono del 28, los paseos por B8CDD4279DA2 y por la lista de los 17, la lista `wide-2` y los modelos con una fuerza derecha ligera.

**Registro:** nuevos R6870 a R6875, R6890 a R6898, R6950 a R6956, R6970 a R6985, R6990 a R6999, R7050 a R7056, R7130 a R7139, R7150 a R7154, R7170 a R7175 y R7200 a R7208; cambiados R6665, R6666, R6803, R6840 a R6844, R6858, R7007, R7079, R7098, R7101, R7106 y R7107. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 149 a 157. El mapa de todos los modelos: [progress/mapa-investigacion.html](progress/mapa-investigacion.html).

## 24 de diciembre de 2026 (novena entrada) · Frente B: los 78 modelos pasan por el mismo filtro y quedan siete; a ninguno le hemos encontrado todavía un vacío completo

**La idea.** Hasta hoy mirábamos los modelos de uno en uno. Ahora los 78 de la clase A₂³ han pasado por la misma tabla, con tres preguntas: ¿pueden unirse las tres fuerzas?, ¿hay un único quark muy pesado?, ¿prohíbe una simetría exacta que el protón se desintegre? Son condiciones necesarias. Pasarlas no convierte a un modelo en nuestro mundo.

**Siete pasan las tres (R7098).** Son los contenidos 27, 37, 40, 47, 51, 55 y 65. *Comprobado con código, con las fuerzas a un lazo.*

| condición | cuántos de los 78 la pasan |
|---|---:|
| fuerzas | 50 |
| un top con acoplo directo | 43 |
| simetría exacta que salva al protón | 18 |
| las tres por separado | 9 |
| **las tres a la vez, conservando la simetría** | **7** |

- **Ninguna pareja de condiciones se excluye (R7099).** Coinciden más o menos lo que daría el azar. No hay un motivo de fondo que impida tenerlo todo.
- **El 28 se queda fuera por el protón.** Solo tiene la paridad de materia, un signo que deja abiertas dos reacciones. Sus fuerzas y su top siguen bien.
- **Por qué ayuda la simetría (R7100, R7101).** Si solo hay paridad, las partículas de color sobrantes tienen que pesar 10¹⁶ GeV o más y las fuerzas piden un octete o un sextete. Si la simetría prohíbe la reacción misma, esas partículas pueden ser ligeras y basta una pareja más corriente.

**Dónde se atascan (R7103, R7104).** Hemos probado a fondo dos de los siete, el 47 y el 37. El 47 tiene un reparto con las tres familias en buen orden, pero al buscar el equilibrio de verdad se apagan campos y de 15 a 22 parejas sobrantes se quedan sin masa. En el 37 quedan dos, y entonces el Higgs que toca al top se hace pesado. *Es una búsqueda con números al azar: no encontrarlo no es que sea imposible.*

**La tensión de fondo.** En ningún reparto de los que hemos mirado aparecen juntas estas tres cosas: un Higgs ligero, masa para las tres familias y masa para todas las parejas sobrantes. Salen de dos en dos. En B8CDD4279DA2 y 551D40AD725A, dos modelos de la búsqueda ancha, pasa lo mismo (R7107). *Es lo que se ha visto, no una demostración.* Romperla es el objetivo.

**Los modelos que se mueven.**

| modelo | cómo queda | por qué |
|---|---|---|
| contenido 16 | **cae** | las fuerzas fallan por 2,7 con cualquier masa; el límite es 0,5 (R7090, *cuenta a mano a un lazo*) |
| contenido 18 | **cae** | el top necesita dos campos encendidos y el bottom ninguno: saldría más ligero (R7091, *reglas exactas; el tamaño es una estimación*) |
| contenido 26 | pierde su simetría | no hay equilibrio que la conserve cuando se cuentan todas las fuerzas ocultas (R7102) |
| contenido 66 | sube | pide una sola masa elegida; trae 35 parejas sobrantes y solo paridad (R6804) |
| contenido 5 | sube | pide dos masas, no tres, con 18 parejas (R6803) |
| B8CDD4279DA2 | candidato | 17 parejas, simetría exacta, top directo; un segundo programa lo confirma (R7105) |
| ADE85C047396 | en duda | no hallamos equilibrio que conserve una simetría así con las tres familias iguales y el término de masa del Higgs permitido (R7106) |

**El 28: la supersimetría no se rompe sola (R7000 a R7007).** Tres empujes sin compensar parecían capaces de romperla. No lo hacen: un campo se apaga y la energía baja a cero en los 12 sorteos. En cambio aparece un vacío mejor que el anterior: equilibrio hasta términos de siete campos y **las 27 parejas con masa**, en 9 de los 12 sorteos. El término de masa del Higgs queda entre 10⁸ y 2·10¹⁰ GeV, demasiado, y el protón y las familias no se han mirado ahí. Para términos de nueve campos o más, la idea sigue abierta.

**Por qué sobran tres neutrinos (R7076 a R7082).** La simetría del 51 trata igual a las tres familias. Una condición cuántica exige entonces que sobren 3 neutrinos derechos sin masa propia, o 12, o que falten 6. *Deducido, y se cumple en los 34 modelos comprobados.* Con 3, los neutrinos necesitan un acoplo de una billonésima o menos. En los siete equilibrios de cargas calculados salen muchísimo mayores. **El 51 sigue sin decidir**: ni hemos encontrado uno bueno ni hemos probado que no exista. Hay otra simetría, la trialidad bariónica, que salva al protón y no obliga a eso. La tienen el 27 y el 47.

**Tres búsquedas de al lado.**
- **28:684 (R6860 a R6864):** no se puede tener a la vez su top, un Higgs protegido y todas las parejas con masa, si el Higgs es uno de los cuatro que tocan el top. *Un programa de optimización dice «imposible», sin certificado exacto.* Queda abierto un Higgs que sea mezcla. Pasa a la reserva.
- **Rango 12 (R6490 a R6496, R6830 a R6832):** en las redes de rango 12 y 10 no hay tres familias. En sus vecinas de rango 18 sí: 15 modelos llegan justo al Modelo Estándar, con 22 a 41 parejas de más. Un segundo programa confirma cinco. Su vacío no se ha mirado.
- **Z₂ × Z₆-II (R6920 a R6927)** no da rival para el 28. **Z₃ × Z₆ con un desplazamiento extra (R6910 a R6912)** va por seis redes de 23.

**Correcciones nuestras.**
- **La unidad de los campos (R6960 a R6963).** Usábamos una escala 2,31 veces menor. Con la buena, el 28 sigue fallando por 3,0 si no se ajusta nada, y sigue pidiendo dos masas elegidas. Lo que cambia es que ahora admite supercompañeras de hasta 10¹¹ GeV con campos de tamaño 0,3; antes decíamos que no había encaje. Eso **afloja el choque con el protón** que contamos en la entrada anterior. *Permitido, no predicho.*
- **«Nadie pide menos masas que el 28»** era falso con la unidad buena: el 66 pide menos (R6805).
- **La simetría de orden 4 de los contenidos 16 y 18** no vale: aísla una familia de leptones, y las oscilaciones de neutrinos mezclan las tres (R7094).
- **Datos.** Tres ficheros de vevs de la clase de determinante 192 tienen claves repetidas y no se pueden releer. Los resultados no cambian.

**Qué significa.** Ya no falta un modelo que cumpla los requisitos sobre el papel: hay siete, y otros en la lista ancha. Falta un equilibrio que los conserve todos.

**Qué viene.** B8CDD4279DA2, con un solo programa que exija a la vez equilibrio, simetría y masa para las parejas; antes imponíamos el equilibrio y mirábamos las masas después. En el 47 y el 27, medir los términos que la trialidad bariónica deja pasar. En marcha y sin conclusiones: los filtros sobre los 91 contenidos nuevos y el estudio de los modelos con una fuerza derecha ligera (847A0ABC2637 y 0:2:1).

**Registro:** R6490 a R6496, R6830 a R6832, R6860 a R6864, R6910 a R6912, R6920 a R6927, R6960 a R6963, R7000 a R7007, R7076 a R7082 y R7090 a R7107; cambiados R6526, R6651, R6665, R6682, R6693, R6694, R6695, R6725, R6745, R6800, R6803, R6804, R6805, R6814, R6840 a R6843, R6851 y R6853. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 140 a 148. El mapa de todos los modelos: [progress/mapa-investigacion.html](progress/mapa-investigacion.html).

## 24 de diciembre de 2026 (octava entrada) · Frente B: el 28 tiene un vacío aproximado que el protón descarta, y aparece un modelo donde el protón está protegido por una simetría exacta

**La idea.** Trece trabajos terminados. La entrada anterior acababa con dos preguntas sobre el modelo favorito, el contenido 28: si tiene un vacío y si ese vacío deja vivir al protón. Hay respuesta a las dos, y la segunda nos ha llevado a otros modelos de la misma clase.

**El contenido 28.**
- **Tiene un vacío aproximado (R6725).** Son 29 campos encendidos. Las fuerzas no los empujan y sus acoplos tampoco, contando todos los términos de hasta seis campos. Con los de siete, tres ecuaciones dejan de cumplirse. Solo sobreviven la hipercarga y el signo que protege al protón, y el Higgs ligero es justo el que se une al top. *Comprobado con código; los acoplos que no sabemos calcular se sortean, y sale en 40 de 40 sorteos.*
- **Las masas de las familias salen mal (R6727).** El bottom pesa casi como el top y el tau unas 400 veces menos que el bottom.
- **El protón pide menos de lo que dijimos por un lado (R7030).** Con la cuenta completa, las supercompañeras tienen que pesar más de 2·10¹⁰ GeV, no de 2·10¹¹ a 2·10¹².
- **Y más por otro (R7031, R7032).** Un triplete de color de unos 10¹² GeV rompe el protón él solo, sin supercompañeras, en el 98 % de los sorteos. Tendría que pesar unas 75 veces más. **Eso descarta este vacío, no el modelo.** Otro conjunto de 20 campos, S20, lo hace mejor: pasa las dos pruebas con masas de hasta 8 campos, pero al contar las de 9 solo pasa la segunda en un 60 % de los sorteos. Y está sin terminar (R6766, R7033).
- **Las fuerzas aprietan (R6810 a R6816).** A dos lazos encajan con supercompañeras de 2,5 a 21 TeV. Con supercompañeras pesadas y solo dos partículas ligeras, el encaje acaba entre 3·10⁹ y 10¹⁰ GeV, justo por debajo de lo que pide el protón. No es una predicción: el 13 % de los modelos inventados al azar encaja igual.

**Lo nuevo: el protón a salvo por simetría (R6840 a R6845, R7070 a R7075).** En el **contenido 51** hay un reparto de campos que conserva una simetría exacta de orden 3. Prohíbe todas las reacciones que cambian un protón en un antileptón normal, como un positrón, a cualquier orden y pase lo que pase por el camino. *Comprobado con dos programas, con enteros y fracciones exactas; la prohibición es una cuenta a mano.* La primera búsqueda encuentra protecciones parecidas en al menos 25 de los otros 77 modelos, **pero con una reserva:** la parte de esa búsqueda que contaba las masas de las familias tenía un error y se está repitiendo. Fuera del 51, nadie lo ha comprobado aparte.

| | contenido 28 | contenido 51 | 2790 (2, 0) |
|---|---|---|---|
| qué protege al protón | un signo; dos reacciones quedan abiertas | **una simetría de orden 3; las dos quedan prohibidas** | un signo; quedan abiertas |
| un solo quark pesado de tipo u | sí | sí | sí |
| todos los sobrantes con masa permitida | sí | sí, con 6 campos o menos | sí |
| Higgs del top ligero | sí, a cualquier orden en un conjunto | gana masa con 9 campos: unos 2·10⁹ GeV, demasiado | **imposible** si los tripletes pesan |
| los acoplos no empujan (F = 0) | hasta términos de 6 | sin mirar | sin mirar |
| las tres fuerzas | encajan ajustando masas | **sin mirar; puede hundirlo** | encajan ajustando una |

**Lo que falla en ese reparto del 51 (R7073, R7075).** El bottom y el tau salen demasiado ligeros. Y como la simetría prohíbe las masas de Majorana, quedan tres neutrinos que tendrían que unirse al Higgs con una fuerza de una billonésima o menos; salen muchísimo mayores. *Comprobado con código, con coeficientes al azar.* Son defectos de este reparto, no necesariamente del modelo. Dos parientes, el 16 y el 18, permiten masas de Majorana en dos familias.

**La búsqueda Z₃ × Z₆, terminada (R6630 a R6633, R6780 a R6783).** Hemos recorrido la clase entera, 150 336 modelos, y solo ocho tienen lo que pedimos. Cuatro son nuevos. El 2790 era el primero por las pruebas baratas y cae en las serias: en él, el triplete de color y el doblete de Higgs llevan la misma carga, y lo que da masa a uno se la da al otro. *Identidad exacta en los 480 casos.* A A6 (1, 2) le pasa algo parecido. Queda una puerta: que el Higgs ligero sea una mezcla.

**Otros resultados.**
- **Una regla corta para las fuerzas (R6801, R6857).** Sin partículas extra de ciertos tipos, y sin fuerzas nuevas ligeras, fallan por 2,7 o más. *Deducida a un lazo.* Con una fuerza derecha ligera, varios modelos encajan con una sola masa elegida (R6858), así que no está probado que nada mejore al 28.
- **La clase de los 78 es enorme (R6660 a R6666).** Unos 3·10⁹ modelos. En la parte vista, 91 contenidos con 18 pares de más o menos pasan los filtros; el que menos lleva tiene 11.
- **Otra clase con tres familias, Z₂ × Z₆-II (R6650 a R6655, R6880 a R6884).** 18 contenidos en una muestra. *Nueve, confirmados con un segundo programa.* Llevan siempre una pareja exótica, con color, fuerza débil y carga nueva a la vez. Parece obligado en tres clases (R6930, *sin excepción en 26 701 lecturas; no demostrado*) y no lo es donde hay dos giros de orden 3, como en el 28 y el 51 (R6935).

**Correcciones nuestras.**
- **La masa de las supercompañeras del 28.** Era unas 50 veces demasiado alta (R6744): contábamos la mayor de todas las combinaciones de familias, no la que afecta al protón.
- **El borde de 3·10¹¹ GeV de las fuerzas (R6745).** Se retira. El programa daba a unas partículas la masa equivocada.
- **La unidad de los campos (R7035).** Al pasar a GeV usábamos la escala de la cuerda y había que usar otra, 2,4 a 2,7 veces mayor. Los números afectados llevan un aviso y se van a repetir.
- **S20.** Un informe le daba un margen de 200 frente al protón. Al repetirlo con un orden más, casi desaparece.
- **Los rangos del 51.** Un informe decía que las tres familias de quarks d tenían masa con seis campos. Es cero: el programa confundía un leptón con el Higgs.
- **Dos detalles.** Eran 15 las redes con el marco buscado, no 17 (R6520), y un ejemplo de la regla de los octetes era malo (R6421).

**Qué significa.** El 28 sigue vivo, pero necesita un vacío mejor. El 51 resuelve por principio el problema del protón que al 28 le cuesta ajustar. Le falta casi todo lo demás, y su reparto actual no sirve.

**Qué viene.** En el 51, ver primero si las cargas permiten tres neutrinos casi sin masa; si no, esa simetría queda descartada allí. Después, un bottom más pesado y las tres fuerzas. En el 28, buscar vacíos con una prueba rápida del protón dentro de la propia búsqueda.

**Registro:** R6630 a R6633, R6650 a R6655, R6660 a R6666, R6720 a R6727, R6760 a R6766, R6780 a R6783, R6800 a R6805, R6810 a R6817, R6840 a R6845, R6854 a R6859, R6880 a R6884, R6930 a R6935, R7030 a R7035 y R7070 a R7075; cambiados R6421, R6520, R6526, R6543, R6654, R6674, R6693, R6694, R6695, R6740, R6742, R6744 y R6745. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 130 a 139.

## 24 de diciembre de 2026 (séptima entrada) · Frente B: el modelo 28 es el nuevo favorito, y el protón le pone una condición dura

**La idea.** Diez trabajos terminados. La pregunta era una: de todos los modelos con tres familias que tenemos, ¿con cuál merece la pena buscar un vacío? Un vacío es un reparto de valores de los campos en el que la energía no empuja en ninguna dirección. La respuesta es el contenido 28, y ahora sabemos también dónde puede caerse.

**Por qué el 28.**
- **Un solo quark pesado, y con su valor fijado (R6740, R6741, R6822).** Las reglas de la cuerda permiten un único acoplo directo de un quark de tipo u con el Higgs. Dos programas llegan a lo mismo. Su valor es 2^(1/6) = 1,12 veces la fuerza del color y la débil en la escala de la cuerda. *Deducido a partir de la lista de partículas, que está calculada con código.* Si el Higgs ligero es una mezcla, baja.
- **Una simetría exacta contra las desintegraciones rápidas del protón (R6742).** Da signo − a las tres familias y signo + al Higgs. Prohíbe de golpe los cuatro acoplos peligrosos de tres y dos campos. Es la única de orden 2 que además deja masa para las tres familias, y no queda ninguna fuerza nueva suelta. *Comprobado con código, dos programas.*
- **Todo lo que sobra puede pesar (R6690 a R6693).** Hay un conjunto de 31 campos encendidos que respeta esa simetría, no gasta energía en las fuerzas, da masa permitida a los 27 pares sobrantes y deja ligero el Higgs del top a cualquier orden. *Fracciones exactas para los campos y para el Higgs; el rango de las masas, con coeficientes al azar.* «Permitida» no quiere decir grande: los más ligeros salen con una millonésima de la escala de la cuerda.

**Sus dos problemas.**
- **No tiene vacío todavía.** En ese conjunto de 31, doce ecuaciones de la energía (las F) no se pueden cumplir tal como está.
- **El protón y las fuerzas tiran en direcciones opuestas (R6743 a R6745).** La simetría no prohíbe un acoplo de cuatro campos, QQQL. Siete de los nueve pares de tripletes de color sobrantes lo fabrican al intercambiarse, y sale sin apenas supresión. Para que el protón dure, las supercompañeras tendrían que pesar entre 2·10¹¹ y 2·10¹² GeV. *Argumento de tamaños, con coeficientes de orden uno.* Las tres fuerzas, con campos de tamaño 0,3, solo encajan hasta 3·10¹¹, y con dos partículas de color y de la fuerza débil a unos pocos TeV. *Comprobado con código, a un lazo.* Es un rincón muy estrecho.

| | contenido 28 | A6 (1, 2) | 36:1527 | 28:684 |
|---|---|---|---|---|
| clase | dos giros, tres triángulos | dos giros, red E₆ | rígida | rígida |
| top directo | uno, 1,12 g | dos, g | **ninguno** | hay que elegir el Higgs |
| todos los sobrantes con masa permitida | sí | sí | sin mirar | sí, a orden 6 |
| vacío con F = 0 | no encontrado | hasta grado 12, **sin top** | sin mirar | sin mirar |
| carga eléctrica fraccionaria | ninguna | sí | ninguna | ninguna |

**Por qué A6 se queda detrás (R6540 a R6545).** Hemos encontrado dos vacíos de A6 (1, 2) buenos hasta grado 12, con el Higgs ligero y todos los sobrantes con masa permitida. En los dos el top se une al Higgs con 0,002 a 0,012, y hace falta de 0,3 a 0,6. Cuando pedimos un top fuerte, el vacío no aparece. *Comprobado con código en búsquedas acotadas; queda un caso sin resolver.*

**La clase rígida, contada entera (R6410 a R6416).** Es la que no tiene formas internas que ajustar (*precisión del 27 de diciembre: al menos con campos sin carga; en otros modelos «rígidos», campos con carga oculta sí cambian la forma, y aquí no se ha mirado*). En 21 de sus 46 redes, con las 22 cargas, hay al menos **1567 clases** con tres familias y supersimetría. De ellas, 150 o más tienen los niveles que buscamos. *Comprobado con código; con un segundo programa, solo en cinco modelos.* En las otras 25 redes sigue sin haber ninguna. Después las hemos pasado por pruebas baratas de top, masas y fuerzas (R6700 a R6706): **ninguna de las 271 lecturas pasa todas**. La que menos sobrantes tiene, 36:1527, no tiene top directo (R6850 a R6853).

**Otros resultados.**
- **Los umbrales no deciden (R6670 a R6674).** La torre de estados pesados mueve la ventana de fuerzas del 28 de 9,42–9,92 a 10,02–10,45 en 1/α de la cuerda. Hay fórmula cerrada para la clase. *Comprobado con código.*
- **Nada oculto fija la intensidad de la cuerda en los 78 modelos (R6710 a R6715).** En el 28, la fuerza oculta SU(2) tiene que romperse; si no, quedan quarks extra sin masa. *Deducido por tres caminos.*
- **Ocho modelos más de la familia de A6 pasan el primer filtro (R6600 a R6605).** Ninguno la mejora con claridad.

**Correcciones nuestras.**
- **El encaje de las fuerzas del 28 (R6526).** Usaba masas elegidas a mano. Los conjuntos de campos que hemos encontrado no dan esas masas: fallan por 3,4 o más, y el límite es 0,5.
- **«Basta con supercompañeras a 10¹⁰ GeV».** Lo decía un borrador del 28. No contaba el intercambio de tripletes.
- **A6.** Un borrador daba un vacío con buen top hasta grado 12. Era falso: unos términos no respetaban la fuerza oculta. Solo llega a grado 8.
- **La clase rígida.** Las frases viejas de «no hay tres familias» quedan limitadas en el registro a lo que miraban: 14 cargas, o las 25 redes en las que no hay más.

**Qué significa.** El 28 no paga ninguno de los precios feos de los demás, y su top sale de la teoría, no de un ajuste. Pero no es un modelo del universo todavía: le falta el vacío, y ahora sabemos qué tiene que cumplir ese vacío.

**Qué viene.** Buscar el vacío del 28 con tres condiciones a la vez: F = 0, Higgs del top ligero a cualquier orden, y los siete tripletes sin unir QQ con QL. Y rehacer las fuerzas a dos lazos en el rincón de 10¹¹ GeV.

**Registro:** R6410 a R6416, R6540 a R6545, R6600 a R6605, R6670 a R6674, R6690 a R6695, R6700 a R6706, R6710 a R6715, R6740 a R6745, R6820 a R6825 y R6850 a R6853; cambiados R6187, R6188, R6189, R6252, R6452, R6454, R6525, R6526, R6572, R6574, R6582, R6611 y R6680. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 122 a 129.

## 24 de diciembre de 2026 (sexta entrada) · Frente B: 78 modelos supersimétricos con tres familias y cargas normales, y un top que se une al Higgs con la misma fuerza que el color

**La idea.** Trece trabajos terminados. Los dos giros a la vez, uno de orden 6 y otro de orden 3, eran la pista buena. Los hemos probado en un espacio interno nuevo, hemos calculado la fuerza real del top en los modelos que ya teníamos y hemos corregido una frase nuestra que era falsa.

**Qué salió.**
- **78 modelos con lo que pedíamos de entrada (R6520 a R6526, R6590 a R6593).** Tienen supersimetría, tres familias exactas, cargas eléctricas enteras a cualquier masa y la hipercarga con el peso correcto (5/3). Salen de una muestra de 8448. Un segundo programa, escrito aparte, da los mismos campos en los 78, sin una sola diferencia. *Comprobado con código, dos programas independientes.*

| | contenido 28, el más interesante | A6, el favorito de ayer |
|---|---|---|
| partículas con carga eléctrica fraccionaria | **ninguna** | 37 pares |
| quarks Q y u de más | **ninguno** | ninguno |
| otros pares de más | 9 d, 8 L, 7 e, un sextete de color | 4 d, 7 L, 5 e |
| tripletes débiles | 1 | 1 |
| acoplos del top sin encender campos | uno solo | dos |
| vacío que deje solo el Modelo Estándar | sin mostrar (*octava entrada:* aproximado, F = 0 hasta grado 6) | sí en parte: falta F = 0 |

  *En 44 de los 78 una parte del Modelo Estándar está todavía dentro de un grupo mayor. En el 28 no.*
- **El top vale lo mismo que la fuerza fuerte (R6560 a R6563).** En A6 y sus vecinos, la fuerza con la que el top se une al Higgs sale exactamente igual a la del color en la escala de la cuerda. No hay ningún tamaño ni forma interna que ajustar. *Fórmula deducida; la lista de acoplos, comprobada con código, todo de un mismo autor.* Eso da un top de 188 a 214 GeV si todo el Higgs ligero fuera del tipo que le da masa. El medido es 172,6, así que basta con que sea solo una parte. *Un lazo.* Es la primera vez que no nos falta top: sobra un poco.
- **A8 cae por el charm (R6620 a R6624).** Era uno de los cuatro supervivientes. Sus seis acoplos obligan a que el charm se una al Higgs al menos la mitad de fuerte que el top. En la naturaleza es unas 270 veces menos. *La cota es una demostración para los acoplos sin campos encendidos. Que los demás no lo arreglen es un argumento de tamaños.*
- **Las fuerzas se ajustan, no se predicen (R6572, R6580 a R6585, R6309).** En A6 hay que elegir dos masas para acertar dos datos. La corrección de toda la torre de estados pesados cabe ahora en una fórmula cerrada y casi no mueve nada: 0,04 en 1/α. *La fórmula descansa en dos hechos comprobados solo con números.* Con masas dictadas por un solo número, falla por 3,5 o más.
- **Los 45 modelos sin supersimetría no tienen vacío cerca de su punto de partida (R6280 a R6286).** En todos hay una dirección en la que la energía baja sin freno. *En 5 las masas están calculadas; en las otras 40, estimadas.* No excluye vacíos lejanos.
- **Dos puertas que se cierran.** Ninguno de los 23 parientes de S5c que quedaban ha dado un candidato, ni pidiendo solo que el protón dure bastante (R6217 a R6221; seis siguen sin decidir). Y los pesos de las partículas sobrantes de la órbita 0 no salen con los campos examinados (R6400 a R6405).

**Correcciones nuestras.**
- **La clase rígida sí tiene tres familias con supersimetría.** Dijimos que no. El recuento usaba 14 de las 22 cargas que hay en 21 de las 46 redes. Con las 22 aparecen al menos tres modelos correctos, y un segundo programa los confirma (R6680 a R6682). *Comprobado con código.* Los recuentos R6187 y R6452 valen con sus condiciones; lo falso era leerlos como un «no hay».
- **Los octetes forzados (R6173).** La regla solo vale con un giro. Con dos puede fallar, y por eso los modelos nuevos no los llevan (R6420 a R6423). La regla general pide una condición sobre la red, que estos modelos cumplen; sin ella es falsa. *Demostrado a mano y contado en 119 casos.*
- **SU(4).** Repetidas las cuentas sin el factor de más: la energía baja con pendiente −2,3, no −5,35. Sigue sin vacío cerca. El veredicto que estaba en suspenso queda resuelto.
- **Un recuento con repetidos (R6443).** Las «40 794 lecturas» incluían copias. En la clase entera hay 64 917 distintas y la regla se cumple en todas. Sigue sin demostración.

**Qué significa.** Teníamos modelos con tres familias y siempre un precio feo: una paridad rota, cargas a medias o quarks de más. El contenido 28 no paga ninguno de esos. Pero está en el punto en el que estaba A6 hace un día: el contenido es bueno y el vacío no está mostrado.

**Qué viene.** En el 28, encender campos sin gastar energía, dar masa a los nueve pares de quarks d y dejar ligero el Higgs que se une al top. En A6, ver qué parte del Higgs ligero da masa al top. Dos condiciones nuevas para ese vacío: tiene que romper la fuerza oculta SU(2), porque si no rompe la carga eléctrica (R6611, *argumento de un solo autor, pendiente de revisar*), y dejar al menos tres tripletes fraccionarios sin masa directa.

**Registro:** R6217 a R6221, R6280 a R6286, R6306 a R6309, R6400 a R6405, R6420 a R6423, R6520 a R6526, R6560 a R6564, R6570 a R6576, R6580 a R6585, R6590 a R6593, R6610 a R6615, R6620 a R6624 y R6680 a R6682; cambiados R6173, R6187, R6188, R6231, R6232, R6443, R6451, R6452, R6474, R6475 y R6502 a R6504. R6233 y R6235 no se usan: los sustituyen R6284 y R6281. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 112 a 121.

## 24 de diciembre de 2026 (quinta entrada) · Frente B: S5c cae por un factor 2 nuestro, y aparece un modelo con tres familias y supersimetría que toma el relevo

**La idea.** Nueve trabajos terminados. Tres revisan S5c hasta el fondo, uno busca entre sus parientes, tres estudian la clase rígida (la que no tiene forma interna que ajustar) y dos prueban una idea nueva: dividir el modelo por un segundo giro de orden 3.

**Qué salió.**
- **S5c queda aparcado (R6201 a R6203).** Habíamos encontrado una forma interna que lo pasaba todo a la vez: top, charm, bottom, tau, pares y fuerzas. Otro programa, escrito aparte, encontró un factor 2 de más en nuestra corrección. *Deducido a mano y comprobado con código.*

| en ese mismo punto | publicado | corregido | límite |
|---|---:|---:|---:|
| tamaño de la corrección | 0,50 | **0,85** | menos de 0,5 |
| fuerza con la que el top se une al Higgs | 0,39 | **0,30** | al menos 0,3 |
| lo mismo, tras volver a elegir los campos con la corrección bajo control | | **0,17 como mucho** | al menos 0,3 |

  *El 0,17 es el mejor valor que encontramos, no un máximo demostrado. Son tres formas internas, no todas. S5c no está probado como imposible, pero no le queda ningún punto vivo.*
- **Tampoco tiene de dónde sacar la masa de las superpartículas (R6530, R6208).** La fuerza oculta que debía darla deja siempre energía de más. *Demostrado con una aproximación; con la corrección siguiente solo está mirado en tres puntos, y uno la cumple por un 4 %.*
- **Los parientes de S5c no lo arreglan (R6210 a R6216).** Hay 82 contenidos. En 59, o el charm sale tan pesado como el top o el top queda más débil. En los otros 23 el top sale bien, pero ninguna simetría de las que probamos protege al protón. *Reglas de selección exactas con coeficientes genéricos. Quedan 21 contenidos sin cerrar.*
- **Tres familias con supersimetría y fuera de un grupo mayor (R6470 a R6475, R6500 a R6504).** Fuera de la familia de S5c no teníamos ninguno así con los niveles que piden las fuerzas. Ahora hay tres, con tres familias exactas y sin sobrantes netos. Un segundo programa, sin código del primero, da los mismos campos uno a uno. *Comprobado con código, tres métodos.*

| | A fila 6 | B fila 10 | A fila 35 |
|---|---|---|---|
| tres familias netas y sin taquión | sí | sí | sí |
| peso de la hipercarga (el usual es 10/3) | 10/3 | 10/3 | 16/3 |
| ¿se pueden anular sus fuerzas internas sin romper el Modelo Estándar? | **sí** | **no** | sin mirar |
| fallo de las fuerzas sin nada extra | 3,6 | 3,6 | 10,4 |
| veredicto | **favorito** | cae | peor |

- **El precio son pares con carga eléctrica fraccionaria.** A fila 6 tiene 37. Las reglas permiten que 33 pesen con dos campos encendidos y los 37 con cuatro. *Permitido, no calculado.*
- **El modelo SU(4) no es estable en su punto de partida (R6230 a R6234).** La primera corrección cuántica da masa al cuadrado negativa a partículas con color y con carga eléctrica. *Comprobado con código.* Dijimos además que no hay vacío cerca, pero **eso está en suspenso** por un error del programa (abajo).
- **Las fuerzas no salen predichas en ninguno de los 45 modelos rígidos (R6266 a R6271).** Tres son imposibles, tres piden escalares ligeros y 39 se pueden ajustar eligiendo al menos dos masas para acertar dos datos. Con un solo número libre fallan los 45, por 11 o más. *Comprobado con código.*
- **Los otros niveles de la clase rígida también están vacíos con supersimetría (R6450 a R6454).** *Comprobado con código en las 81 974 clases, con la reserva de abajo.* (*Corregido el 24 de diciembre (sexta entrada):* el recuento usa 14 de las 22 cargas en 21 redes; ahí no es un «no hay».)

**Correcciones nuestras.**
- **S5c.** El factor 2 está corregido en los programas. Los datos guardados llevan un aviso.
- **SU(4).** Una función llevaba un factor i de más y borraba parte de la masa de algunos escalares. Ni el singlete cargado de −73,4 ni los taquiones con color dependen de ella. Hasta que se recalcule, no registramos ni el cierre del modelo ni la regla que daba el signo de las masas.
- **Clase rígida.** En 21 de las 46 redes hay ocho direcciones de carga que no recorrimos. Ahí el «no hay tres familias» es más débil de lo que decíamos. (*Corregido el 24 de diciembre (sexta entrada):* es falso; ahí hay al menos tres modelos.)
- **Nueve de los 45 modelos** tienen un par de sextetos de color que contamos como pares de quarks d. El total no cambia.
- **Masas de los sobrantes.** Los valores 16, 12 y 172 de un borrador estaban mal. Los buenos son 294, 229 y 249, y la conclusión es la misma.

**Qué significa.** S5c nos ha enseñado qué pedir, y ahora pasamos esas pruebas a un modelo mejor de salida. En A fila 6 el top puede tener masa sin encender ningún campo, algo que S5c no tenía. Le falta casi todo lo demás: un vacío completo, un solo par de Higgs y una regla que proteja al protón.

**Qué viene.** En A fila 6, buscar campos que anulen todas las fuerzas internas, dejen un par de Higgs y prohíban la desintegración rápida del protón. En la clase rígida, la estabilidad de las filas 25 y 41, con el programa corregido.

**Registro:** R6197 a R6208, R6210 a R6216, R6230 a R6232, R6234, R6266 a R6271, R6310 a R6319, R6450 a R6454, R6470 a R6475, R6500 a R6504 y R6530 a R6532; R6201 entra como falso; cambiados R6128, R6154, R6186, R6187, R6188, R6192, R6193, R6251, R6252 y R6262. R6233 y R6235 quedan reservados. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 104 a 111.

## 24 de diciembre de 2026 (cuarta entrada) · Frente B: el top ya no es el problema de S5c, y la clase rígida da 45 modelos que pasan los filtros baratos

**La idea.** Cuatro trabajos terminados. Uno pregunta si S5c puede dar un quark top tan pesado como el real. Otro busca más modelos en la clase rígida sin supersimetría. Los otros dos preguntan por qué casi siempre salen familias en número par y si se puede dividir entre tres.

**Qué salió.**
- **El top no cierra S5c (R6190 a R6192).** Se une al Higgs con una fuerza de 0,24 a 0,53 en las cinco formas internas que quedan, y hasta 0,68 en otras nuevas. Hacen falta entre 0,43 y 0,58. *Comprobado con código, con una aproximación que podría quitarle hasta un 45 %.*
- **En este estudio ninguna forma lo pasa todo a la vez (R6193).** Con el top y el charm bien, la hipercarga falla por 2,1 o más y el límite es 2. Con el charm y las fuerzas bien, el top se queda en 0,29 y pedimos 0,3. *Comprobado con código en las formas miradas; el charm hay que ajustarlo a mano.*
- **Sin supersimetría hay 45 modelos que pasan los filtros baratos (R6262).** Hemos mirado el 5,5 % de la clase rígida. *Comprobado con código, solo reglas de selección: dicen qué masas están permitidas, no cuánto valen.*

| filtro en la clase rígida sin supersimetría | quedan |
|---|---:|
| desplazamientos mirados | 209 682 |
| con tres familias y sin taquión de entrada | 317 |
| modelos distintos entre ellos | 198 |
| con un orden de masas razonable y todos los pares de más pesados | **45** |

- **El mejor tiene solo 14 pares de partículas de más (R6263).** El candidato de SU(4) tenía 38. Aquí el color es SU(3) por separado, sin un grupo mayor alrededor. Su defecto es que up y charm salen parecidos. *Comprobado con código; no sabemos si es estable.*
- **Las familias completas siguen saliendo en número par (R6440 a R6444).** En los modelos supersimétricos de esta clase no hay ninguna excepción, y no está demostrado. (*Corregido el 24 de diciembre (sexta entrada):* vale contando solo 14 cargas; con las 22 hay modelos con tres.) Sí es falso que el número de quarks Q sea siempre par: hay casos con 1, 3 y 5, todos con una hipercarga que no es consistente por sí sola. *Comprobado con código.*
- **Dividir entre tres no basta (R6360 a R6366).** Hay un modelo supersimétrico con tres familias exactas, pero dentro de un SU(5) que nada rompe. En once formas internas nuevas, con 723 clases, tampoco sale fuera de SU(5). *Comprobado contando vectores en las 723 y con el motor exacto en 60. Cinco de las once no se repitieron con la versión final del programa.*

**Correcciones nuestras.**
- **R6170 y R6171.** Cuatro formas internas de S5c escondían un bosón W casi sin masa que no habíamos mirado (R6194). Tres estaban entre las ocho que dábamos por buenas, y una era la mejor para las fuerzas. Quedan cinco. El mejor fallo pasa de 1,3 a 1,6 y la parte que pasa, del 21 % al 5 % como mucho.
- **R6172.** El top de 0,06 no era del modelo. El programa guardaba la solución de campos más pequeños.
- **R6187.** Decía «familias» y vale para familias completas.

**Qué significa.** S5c ya no tiene un fallo único que lo tumbe, pero acertar en todo pide ajustes. La clase rígida sin supersimetría gana interés: hay donde elegir. Pasar los filtros no quiere decir que un modelo aguante la primera corrección cuántica.

**Qué viene.** Calcular qué masa da la primera corrección cuántica a los escalares del modelo de 14 pares, empezando por los que tienen color o carga eléctrica. En S5c hay en marcha una última búsqueda conjunta que añade el bottom y el tau.

**Registro:** R6190 a R6196, R6260 a R6265, R6360 a R6366 y R6440 a R6444; cambiados R6166, R6170, R6171, R6172, R6187, R6250, R6252 y R6392. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 100 a 103.

## 24 de diciembre de 2026 (tercera entrada) · Frente B: una clase de modelos cerrada con supersimetría y un candidato nuevo sin ella

**La idea.** Cinco trabajos terminados. Dos buscan modelos en sitios nuevos, uno mira por qué fallan los de tres familias que ya había, uno pregunta qué puede fijar la intensidad de la cuerda y el último repasa una cuenta nuestra.

**Qué salió.**
- **La clase rígida no tiene un modelo supersimétrico útil (R6186 a R6189).** (*Corregido el 24 de diciembre (sexta entrada):* esta frase es falsa. Faltaban ocho cargas en 21 redes, y ahí hay al menos tres modelos con tres familias, R6680.) Es la clase en la que el espacio interno no se puede deformar. La hemos recorrido entera: 46 redes y 81 974 modelos. Fuera de grupos mayores, el número de familias completas sale siempre par. Hay 78 casos con tres familias, encerrados en un SU(5) o mayor que nada puede romper. *Comprobado con código; por qué es par no lo sabemos.*
- **Sin supersimetría sí hay un candidato (R6250, R6251).** Tiene tres familias, ningún taquión y ningún módulo del espacio interno que ajustar. La fuerza de color va dentro de un SU(4). Por cargas puede romperse justo al Modelo Estándar. *Comprobado con código en el orden más bajo. No sabemos si es estable.*
- **Los giros 6A que intercambian dos bloques no son una clase aparte (R6320 a R6329).** Son un trozo de la anterior escrito de otra forma. Dan un modelo con seis familias. El único con tres no tiene supersimetría y lleva 20 taquiones, así que se cae. *Comprobado con código; los casos de orden 3 llevan menos comprobaciones.*
- **Los tres modelos de familias en las redes de dot tropiezan (R6430 a R6439).**

| red | qué pasa |
|---|---|
| 0110 | las fuerzas no cuadran con ninguna masa de las partículas de más: fallo de al menos 4,8 |
| 1010 | solo cuadran con tres parejas de tripletes de color ligeras, un peligro serio para el protón |
| golay | cuadran en una esquina, pero una simetría oculta anula los acoplos que harían falta |

  *Lo de las fuerzas, comprobado con código a un lazo. Lo de la simetría, deducido y comprobado con código.*
- **Nada de lo que tenemos fija el dilatón, el campo que decide la intensidad de la cuerda (R6390 a R6397).** En S5c una regla de pesos impide la salida más prometedora. *La regla está demostrada en el modelo y la hemos comprobado otra vez con código aparte. Lo que se deduce de ella es un argumento físico, no una prueba.*

**Una corrección nuestra.** Los umbrales de S5c (R6134) tenían un error de 0,0186 en los tres totales. Los buenos son −7,011, −6,413 y −7,312. Es el mismo error en las tres fuerzas, así que las diferencias no cambian, y son lo único que usamos después. *Comprobado con dos programas distintos, que ahora coinciden en 8 decimales en la parte corregida.*

**Qué significa.** La vía supersimétrica se estrecha: esta clase está cerrada con los dos pesos dobles, y en golay los acoplos sencillos son cero. El candidato de SU(4) es nuevo y no tiene forma interna que ajustar. Puede caer en la próxima prueba, como cayeron otros sin supersimetría.

**Qué viene.** Calcular la masa que la primera corrección cuántica da a cada escalar del modelo de SU(4). Si alguno con color o con carga eléctrica sale con masa al cuadrado negativa, queda descartado.

**Registro:** R6186 a R6189, R6250 a R6252, R6320 a R6329, R6380, R6381, R6390 a R6397 y R6430 a R6439; cambiados R6134, R6342 y R6348. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 95 a 99.

## 24 de diciembre de 2026 (segunda entrada) · Frente B: el hermano (3, 0) de S5c pasa cinco pruebas y cae en la sexta, el bottom y el tau

**La idea.** S5c tiene parientes: modelos hechos con la misma receta y otra forma interna. Los hemos contado todos y hemos sometido al más prometedor, llamado (3, 0), a seis pruebas. El orden y las condiciones de fallo se escribieron antes de calcular.

**Qué salió.**
- **La familia está completa (R6177).** Hay 2157 modelos y 71 tienen tres familias con las cargas correctas. *Comprobado con código; una fórmula exacta confirma que no falta ninguna forma interna.*
- **(3, 0) falla en el bottom y el tau (R6184).** Son demasiado pesados frente al top. Hemos dado al modelo la mejor mezcla posible del Higgs y aun así sobra un factor 6. *Comprobado con código, a los dos primeros órdenes, en 25 puntos.*

| prueba de (3, 0) | resultado |
|---|---|
| partículas y cargas | pasa |
| simetrías escondidas | no hay fuerzas de más |
| un sitio donde quedarse quieto | lo hay en 16 formas de 16, con unos números sorteados |
| las tres fuerzas | pasa por muy poco: fallo de 1,85 con un límite de 2, y solo en una esquina |
| top y charm | el top sale bien; el charm, solo si se ajusta la forma interna |
| **bottom y tau** | **falla**: al menos 0,14 veces el top; lo medido es 0,015 y 0,024 |

- **Hay otro problema.** El bottom tiende a emparejarse con el charm en vez de con el top. En la naturaleza va casi siempre con el top. *Deducido de las reglas de selección.*
- **Otro hermano, (1, 0), tiene menos partículas de más (R6178, R6179).** Su problema es el contrario: el top sale muy débil. Se está mirando aparte.

**Las redes de dot (R6340 a R6350).** El modelo dot usa otras formas internas. Hemos buscado tres familias en ellas. Salen, pero solo cuando la fuerza de color y la débil entran con distinto peso o las dos con el mínimo. Con el peso doble que usamos nosotros, el número de familias sale siempre par. *Recuento completo de ese conjunto; por qué es par no lo sabemos.*

**Tres correcciones.** R6037: los términos que contamos en la órbita 5 son 144, no 114; un programa nuestro juntaba partículas distintas. Ninguna conclusión cambia. R6033: el acoplo del top en la órbita 0 no es cero, como calculó dot. R5031, de Opus B: su nivel es 2 y no 3. Está avisado en el issue #798.

**Qué significa.** Hasta ahora elegíamos modelos por sus partículas y sus fuerzas. (3, 0) enseña que hay que mirar antes en qué orden entran las masas. Esa prueba cuesta un minuto.

**Qué viene.** Pasar esa prueba rápida a los hermanos (2, 1) y (10, 1) antes de calcular nada más.

**Registro:** R6177 a R6184 y R6340 a R6350; cambiados R6033 y R6037. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 92 a 94. Informe: [(3, 0)](agents/opus-5.5-high/reports/model-3-0.md).

## 24 de diciembre de 2026 (primera entrada) · Frente B: S5c tiene vacíos de verdad con los acoplos calculados, y las fuerzas pasan nuestro límite solo en un rincón

**La idea.** S5c era el mejor candidato, pero su vacío dependía de seis números que sorteábamos. Esta vez los hemos calculado. Antes escribimos cuándo lo abandonaríamos: si no había un sitio donde quedarse quieto, o si a la hipercarga le faltaban más de 2 unidades.

**Qué salió.**
- **Los números se pueden calcular, y una simetría fija sus signos (R6169).** Los 18 acoplos son en realidad tres funciones. *Comprobado con código, con dos métodos.*
- **El vacío existe (R6170).** El espacio interno tiene que cumplir dos condiciones. Las hemos resuelto en cinco formas distintas, sin partículas peligrosamente ligeras. (*Corregido:* decíamos ocho, pero tres tienen un bosón casi sin masa que no habíamos mirado, R6194.) *Comprobado con código. No es exacto: vale hasta términos muy pequeños.*
- **Las fuerzas pasan por poco (R6171).** Si las partículas sobrantes pesan todas lo mismo, el fallo es de 2,6 a 4,1. Si cada una puede pesar hasta tres veces más o menos, dos de las cinco formas bajan de 2. (*Corregido:* la mejor de las tres que dábamos ya no cuenta.) *Comprobado con código; la masa de esas partículas no está calculada.*
- **El top salía mal (R6172).** *Corregido:* salía muy débil porque el programa se quedaba con la solución de campos más pequeños. Con campos mayores sale bien (cuarta entrada del 24, R6192). El charm sigue demasiado cerca de él. *Comprobado con código, al primer orden.*
- **Otro programa independiente da los mismos recuentos (R6300 a R6305).** También aclara un punto: que no haya un vacío perfecto depende de 387 números muy pequeños que nadie ha calculado.

| forma del espacio interno | fallo con masas iguales | mejor caso | parte de las combinaciones que pasa |
|---|---:|---:|---:|
| ~~la mejor~~ (retirada) | ~~2,3–2,5~~ | ~~1,3~~ | ~~8–21 %~~ |
| la segunda | 2,6–2,9 | 1,6 | hasta 5 % |
| la tercera | 2,9–3,1 | 1,9 | casi nada |
| las otras tres | 3,1–4,1 | 2,04 | nada |

**Dos resultados más.**
- **Por qué nos sobran octetes (R6173).** Los obliga el giro de 180° que usamos. (*Corregido el 24 de diciembre (sexta entrada):* solo si el modelo tiene un único giro.) Hay otro giro de orden 6, llamado Z6-I, que no los obliga. *Deducido, para una parte del espectro.*
- **P2 sigue fuera (R6174).** El empujón que lo tira está ahora calculado con la cuerda, no solo con teoría de campos. *Comprobado con código.* De paso vimos que unas masas del 2532 (R6124) usaron puntos de cálculo mal elegidos: hay que repetirlas.

**Qué significa.** S5c sigue vivo por la regla que pusimos, pero en un rincón. Un rincón que funciona no es una predicción.

**Qué viene.** Calcular cuánto pesan las partículas sobrantes de S5c. Si no caen en ese rincón, lo dejamos. En paralelo, buscar tres familias con el giro Z6-I.

**Registro:** R6164 a R6176 y R6300 a R6305; cambiados R6151 y R6124. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 88 a 91. Informe: [los seis acoplos](agents/opus-5.5-high/reports/six-couplings.md).

## 23 de diciembre de 2026 (décima entrada) · Frente B: la prueba ciega de S5c falla en las cuatro masas

**La idea.** El tamaño del espacio interno que arreglaba la fuerza fuerte también daba bien el charm. Dijimos que faltaba una prueba de verdad: bottom, tau, strange y muon con ese mismo tamaño. Esta vez escribimos los números y el criterio de acierto antes de calcular.

**Qué salió.**
- **Fallan los cuatro (R6160).** En el candidato V, el bottom, el tau, el strange y el muon no reciben masa al orden calculado. *Deducido con reglas exactas.*
- **En los otros dos puntos, V21 y V18, tampoco sale (R6161).** El bottom y el tau pesan entre 26 y 44 veces de más. *Comprobado con código. Son comparaciones: V21 no es un vacío y V18 se añadió después.*
- **La aproximación tampoco vale ahí (R6162).** Hay un estado pesado, pero no lo bastante. Los términos que dejamos fuera cuentan tanto como los que sumamos. *La masa de ese estado está comprobada con código; el tamaño del efecto es un argumento físico.*
- **Un error nuestro.** Dijimos que ese estado era neutro. Tiene color, como un quark.
- **El charm no era una pista (R6163).** Habíamos mirado seis formas de agrandar el espacio. La probabilidad de que alguna acertara por azar es de alrededor de 0,7. *Estimación sencilla.*

| | medido (sobre el top) | V | V21 | V18 |
|---|---:|---:|---:|---:|
| bottom | 0,015 | 0 | 0,44 | 0,66 |
| tau | 0,024 | 0 | 0,62 | 0,68 |

**Qué significa.** Retiramos el acierto del charm como señal a favor de S5c. El modelo sigue teniendo tres familias y las cargas correctas. Lo que se cae es esa forma de su espacio interno.

**Qué viene.** Un balance de todos los candidatos: qué fallos son de cada modelo y cuáles vienen de la manera de construirlos. Con eso, elegir la siguiente clase.

**Registro:** R6160 a R6163; corregido R6138. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), sección 87. Informe: [la prueba ciega](agents/opus-5.5-high/reports/down-leptons-s5c.md).

## 23 de diciembre de 2026 (novena entrada) · Frente B: el ajuste de las fuerzas de S5c no sobrevive, y con él se queda en el aire el acierto del charm

**La idea.** En la sexta entrada un solo tamaño del espacio interno arreglaba la fuerza fuerte y daba bien el quark charm. Aquella cuenta usaba las partículas ligeras de V, un punto de partida que no es un vacío. Ahora tenemos vacíos de verdad. Hemos repetido la cuenta con las partículas que dejan ellos.

**Qué salió.**
- **El ajuste desaparece (R6154).** Los vacíos dejan entre 4 y 6 parejas de partículas de más. Con ellas las fuerzas se hacen demasiado intensas antes de llegar a la escala de la cuerda. *Comprobado con código, a dos lazos.*
- **El acierto del charm pierde su base.** No volverá a contar hasta que haya un vacío con pocas partículas de más.
- **V18 queda descartado con ese tamaño (R6155).** La hipercarga falla por 3,1 unidades y habíamos puesto el límite en 2. *Argumento físico con números.*
- **La segunda familia tiene un sitio, V12 (R6157).** Allí pesan el strange y el muon además del bottom y el tau. *Las reglas son exactas. Los tamaños salen de 5 a 13 veces grandes, con coeficientes al azar.*
- **Tres familias completas no caben (R6158).** Hemos mirado los 268 millones de combinaciones que respetan el espejo. *Comprobado con código, hasta un orden fijado.*
- **El protón vuelve a estar en peligro (R6159).** La fuerza oculta enciende una pareja de quarks ocultos que rompe la paridad de materia. *La regla es exacta; el tamaño es un argumento físico.*

| | V | V20 | V18 | V12 |
|---|---|---|---|---|
| ¿es un vacío? | no | sí | sí | hasta orden 9 |
| parejas de más | 0 | 4 | 5 | 6 |
| ¿encajan las tres fuerzas? | sí | **no** | **no** | **no** |
| familias de tipo down y leptones con masa | – | 0 | 1 | 2 |

**Qué significa.** Es un paso atrás y conviene decirlo claro. La misma simetría que mantiene quieto el vacío impide que pesen las partículas de más. Cada familia que gana masa deja libre otra pareja.

**Qué viene.** Decidir S5c: si alguna otra elección de campos encendidos da un vacío, deja pesar a las partículas de más y protege al protón. Si ninguna puede, se aparta.

**Registro:** R6154 a R6159; corregido R6146; avisos en R6136 a R6139. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), sección 86. Informe: [V18 y V12](agents/opus-5.5-high/reports/vacuum-v18.md).

## 23 de diciembre de 2026 (octava entrada) · Frente B: el modelo P y sus dos parientes no se sostienen, y ya sabemos por qué

**La idea.** El modelo P tenía un valle, pero quedaba por saber el signo de un empujón que reciben los campos con carga. Lo hemos fijado y hemos buscado parientes de P que lo aguanten. Dos parecían hacerlo, P2 y P3. Los hemos revisado con todos los campos y con la forma interna libre para moverse.

**Qué salió.**
- **El signo es el malo para P (R6148).** Se enciende un campo con carga eléctrica y el fotón gana masa. P, tal como lo leíamos, queda descartado. *Comprobado con código, con el signo apoyado en la literatura.*
- **P2 y P3 son cuerdas correctas (R6149).** Tres familias, cargas normales y ninguna inconsistencia. *Comprobado con código por tres métodos.*
- **Su grupo no es el del Modelo Estándar.** La fuerza débil queda como parte de una mayor, de ocho bosones, y ningún campo la rompe por sí solo. En P2 no puede romperla ninguna combinación equilibrada de campos neutros (R6152). *Comprobado con código.*
- **Sus valles no son mínimos (R6151).** Faltaba mirar los campos que viven entre los dos bordes del espacio interno. Uno neutro cae en los tres modelos, y uno con color cae en P2 y en P3. *Argumento físico con números.*
- **El protón (R6153).** Está a salvo mientras no se encienden los campos que dan masa a los quarks. Al encenderlos, deja de estarlo. *Deducido con reglas exactas; lo permitido es solo un máximo.*

| | P2 | P3 |
|---|---|---|
| ¿aguanta la forma interna? (R6150) | sí, si el gravitino no pesa demasiado | sí |
| ¿aguantan los campos de los bordes? | sí | sí |
| **¿aguantan los del interior?** | **no** | **no** |
| ¿están solo las fuerzas conocidas? | no, y no tiene arreglo sencillo | no |
| ¿está fijada la masa del gravitino? | no | no |

**Qué significa.** El fallo no es de un modelo concreto. El empujón se reparte entre los dos bordes: lo que se compensa para los campos de un borde no se compensa para los de en medio. Hemos mirado doce puntos de P2 y P3, uno de ellos ya conocido, y en todos pasa lo mismo. No los hemos mirado todos.

**Qué viene.** Confirmar ese empujón con la cuenta completa de la cuerda en P2. Si se confirma, buscar formas internas donde los campos de en medio pesen lo bastante. Por ahora S5c va por delante.

**Registro:** R6148 a R6153; notas en R6099, R6101, R6102 y R6109. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 84 y 85. Informes: [el signo y los parientes de P](agents/opus-5.5-high/reports/fi-sign-p.md) y [P2 y P3](agents/opus-5.5-high/reports/models-p2-p3.md).

## 23 de diciembre de 2026 (séptima entrada) · Frente B: el primer vacío de S5c con todas sus ecuaciones resueltas y masa para el top, el bottom y el tau

**La idea.** Un vacío es una elección de campos encendidos en la que nada empuja. Hasta ahora teníamos en S5c candidatos que cumplían parte de las ecuaciones. Esta vez hemos empezado por la simetría que protege al protón y hemos comprobado el mejor candidato, V21, con un programa escrito desde cero.

**Qué salió.**
- **La protección existe (R6140).** S5c admite la paridad de materia, una simetría de sí o no que prohíbe las desintegraciones rápidas del protón. *Deducido con cuentas exactas.*
- **V21 no es un vacío (R6143).** Habíamos supuesto que los números del modelo no guardan relación entre sí. Sí la guardan: hay una simetría espejo que los iguala por parejas. Con ella, uno de los 21 campos se apaga solo. *El espejo es exacto; la caída, comprobada con código.*
- **Al apagarse, el sistema llega a un vacío de verdad (R6144).** Todas las ecuaciones se cumplen, no solo a primera aproximación. *Comprobado con código, con parte de los coeficientes al azar.*
- **En un extremo de ese vacío pesan el top, el bottom y el tau (R6146).** Lo llamamos V18. También pesan el charm y el up. El strange, el down, el muon y el electrón quedan a cero. *Las reglas son exactas; los tamaños, no.*
- **El precio (R6145).** El mismo espejo deja ligeras muchas partículas sobrantes, y con ellas la hipercarga no se une a las otras fuerzas. *Comprobado con código, a primera aproximación.*

| | V21 | V20 | V18 |
|---|---|---|---|
| ¿es un vacío? | no | sí | sí |
| top | sí | sí | sí |
| bottom y tau | sí | no | **sí** |
| strange, down, muon, electrón | sí | no | no |
| protón | protegido en parte | protegido | casi: queda una vía a través del tau |
| fuerzas | – | falla la hipercarga | falla la hipercarga |

**Qué significa.** Es un avance claro y no es el final. Por primera vez el modelo tiene un sitio donde quedarse, y ahí la tercera familia pesa y las otras dos casi no. Eso se parece a la naturaleza. Pero nada fija aún el tamaño de las dimensiones escondidas, y sobran partículas.

**Qué viene.** Ver qué masa reciben las partículas sobrantes cuando la fuerza oculta rompe el espejo. Si con esa masa la hipercarga sigue fallando, V18 queda descartado.

**Registro:** R6140 a R6147. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 82 y 83. Informes: [la búsqueda con paridad](agents/opus-5.5-high/reports/s5-vacua.md) y [V21, V20 y V18](agents/opus-5.5-high/reports/vacuum-v21.md).

## 23 de diciembre de 2026 (sexta entrada) · Frente B: una sola área da la fuerza fuerte y el quark charm en S5c

**La idea.** En S5c la fuerza fuerte salía floja: 0,10 frente a 0,118. Faltaba la corrección de la propia cuerda, el efecto de todos sus estados pesados. Ahora está calculada. Depende del tamaño de un pequeño toro interno. Y ese mismo tamaño decide también cuánto pesan los quarks: si dos campos están lejos, se tocan menos. Así que un solo número tiene que explicar dos cosas distintas. Es una prueba de verdad.

**Qué salió.**
- **Sin tocar el toro no basta (R6134, R6135).** La corrección tiene el signo bueno, pero es unas quince veces pequeña. La fuerza fuerte sale 0,099–0,105. *Comprobado con código, contra dos casos conocidos.*
- **Agrandando el toro se arregla la fuerza fuerte (R6136).** Hay tres direcciones que sirven. El área está ajustada. *Comprobado con código.*
- **La dirección que parecía mejor falla (R6137).** Con el área que pide la fuerza fuerte, el charm pesaría unas 100 veces más de lo que debe. No lo salva ningún reparto de los campos encendidos. *Comprobado con código, a primera aproximación.*
- **Otra dirección acierta (R6138).** Con el área que da 0,118, el charm sale 0,003 veces el top. Se mide 0,0028. Y los quarks extra que estropeaban el modelo quedan muy pesados. *Argumento físico con números.*
- **Nada fija el área (R6139).** La fuerza oculta la llevaría a una zona cercana, pero otros módulos la sacan de ahí. *Argumento físico.*

| | dirección esperada | la otra | medido |
|---|---:|---:|---:|
| área que da α₃ = 0,118 | 4,6–5,5 | 22,6–29,5 | – |
| charm / top a esa área | 0,43–0,29 | **0,005–0,0012** | **0,0028** |

**Corrección (novena entrada).** El ajuste usa las partículas ligeras de V, que no es un vacío. Con las de los vacíos encontrados después no hay solución.

**La cuenta.** Seis datos: tres fuerzas, el top, el Higgs y el charm. Cinco números ajustados. Queda una predicción, el charm, y acierta dentro de un factor 2,4.

**Por qué no lo celebramos todavía.** Miramos seis tipos de toro y elegimos el bueno después de verlos. Que uno acertara por azar no sería raro. Además, el toro es tan grande que los cálculos a primera aproximación dejan de ser fiables.

**Qué viene.** El fondo, el tau y el muon con la misma área. Si salen, el azar deja de ser una explicación. Si no, la dirección se descarta.

**Registro:** R6134 a R6139; notas en R6130 y R6131. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 80 y 81. Informes: [correcciones de la cuerda](agents/opus-5.5-high/reports/thresholds-s5c.md) y [toro grande](agents/opus-5.5-high/reports/large-torus-s5c.md).

## 23 de diciembre de 2026 (quinta entrada) · Frente B: el top y el Higgs encajan a la vez en S5c, y la fuerza fuerte se queda a un paso

**La idea.** Nadie ha visto superpartículas. Quizá pesan muchísimo más de lo que alcanza el LHC. En S5c hay además unas partículas sobrantes que deberían pesar más o menos lo mismo que ellas. Hemos puesto todo a una sola masa, m_S, con el Modelo Estándar solo por debajo. Y hemos preguntado si salen a la vez las tres fuerzas, la masa del top y la del Higgs.

**Qué salió.**
- **No hay solución completa, pero falta una sola cosa (R6131).** Dos de las fuerzas se encuentran si m_S ronda 10⁹ GeV. La tercera, la fuerte, sale 0,10 y se mide 0,118. *Comprobado con código, sin las correcciones propias de la cuerda.*
- **El top y el Higgs sí encajan a esa misma masa (R6132).** Los campos encendidos que hacen falta se parecen a los del candidato V: 0,044 frente a 0,051. *Argumento físico con números.*
- **La masa de 10¹² GeV era un ajuste (R6128).** Una simetría de V prohíbe la masa de esas partículas mientras no se rompa la supersimetría. *Deducido con cuentas exactas; el tamaño es un argumento físico.*
- **V choca con el quark charm (R6130).** Si el charm pesa lo que debe, aparecen quarks extra que estropean la unión de las fuerzas. *Comprobado con código, con las superpartículas en el TeV.*
- **Los neutrinos salen demasiado pesados en V (R6133).** Unos 200 eV en un caso típico, cuando el límite está por debajo de 1 eV. *Estimación.*
- **El 1,983 del top aguanta.** Otra cuenta, escrita desde cero, da 1,976 ± 0,009. *Comprobado con código.*

| con todo a m_S | sale | medido | ¿ajustado? |
|---|---:|---:|---|
| dos fuerzas iguales | m_S = 0,4–1,3·10⁹ GeV | – | sí: m_S y la intensidad de la cuerda |
| masa del Higgs | 125,2 GeV | 125,2 | sí: con tan β, el reparto entre los dos Higgs |
| masa del top | 172,6 GeV | 172,6 | sí: con el tamaño de los campos encendidos |
| **fuerza fuerte, α₃** | **0,097–0,103** | **0,118** | **no: falla** |

**Qué significa.** Cinco datos y cuatro números ajustados: queda una predicción, y falla por un 13–21 % a la escala de la cuerda. Las correcciones de la cuerda podrían taparlo, pero no están calculadas. Lo interesante es que las fuerzas, el Higgs y una estimación de la fuerza oculta señalan la misma zona, entre 10⁹ y 10¹⁰ GeV.

**El precio.** Un Higgs tan ligero al lado de partículas de 10⁹ GeV exige que dos números enormes se cancelen con 14 cifras. Este escenario no explica por qué.

**Qué viene.** Calcular esas correcciones de la cuerda en S5c. Si no van en la dirección correcta, esta versión de S5c queda descartada.

**Registro:** R6128 a R6133; notas en R6116, R6121 y R6122. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 78 y 79. Informes: [masa intermedia, top y charm](agents/opus-5.5-high/reports/charm-s5c.md) y [superpartículas a gran escala](agents/opus-5.5-high/reports/high-scale-susy.md).

## 23 de diciembre de 2026 (cuarta entrada) · Frente B: masas exactas en el 2532; el modelo queda apartado

**La idea.** Un vacío es estable si ningún campo quiere encenderse solo, es decir, si ninguna masa² es negativa. Hasta ahora estimábamos esas masas con fórmulas parciales. Ahora sabemos calcularlas enteras, con todas las vibraciones de la cuerda, para uno de los grupos de escalares del modelo.

**Qué salió.**
- **El 2532 rompe el color (R6124).** De 28 tipos de escalar calculados, los dos con masa² más negativa tienen carga de color, como un quark up. Sus cargas son opuestas y se compensan, así que nada los frena. *Comprobado con código, a primera aproximación cuántica y en un punto del espacio interno.*
- **El signo que faltaba (R6125).** Una carga que no suma cero empuja a unos campos hacia arriba y a otros hacia abajo. El sentido es el habitual de los libros. *Deducido a mano, con la pieza clave comprobada por código.*
- **Una fuerza que no puede existir (R6127).** Si el 2532 no rompe B − L (bariones menos leptones), queda una fuerza de largo alcance más intensa que la eléctrica. Los experimentos la limitan a 10⁻²⁴ veces la eléctrica. *Acoplo calculado con código; límite publicado, arXiv:1809.04991.*
- **Protón o partículas sobrantes (R6126).** Con las dos cargas principales no se puede proteger el protón y a la vez dar masa a lo que sobra. Con todas las reglas hay casos intermedios, pero ninguno de los hallados está equilibrado. *Comprobado con código; la búsqueda no es completa.*

| escalar del 2532 | masa² (unidades del cálculo) | si se enciende |
|---|---:|---|
| dos tipo quark up | **−53 y −47** | rompe el color |
| neutro | −45 | nada grave |
| dos tipo electrón | −40 | el fotón gana masa |
| tipo Higgs | −38 | rompe la fuerza débil a una escala enorme |

**Qué significa.** Apartamos el 2532 como vacío estable cerca de su punto de partida. No está demostrado que caiga a un sitio malo: no sabemos dónde acaba. Lo que gana la investigación es el método, que sirve para otros modelos.

**Lo que corregimos.** En R6078 comparábamos dos masas en unidades distintas, con un factor 2 entre ellas. La conclusión de entonces, que faltaba calcular el resto, sigue bien.

**Qué viene.** Usar el método en P2, un pariente del modelo P en el que, según una fórmula aproximada, solo se enciende un campo neutro.

**Registro:** R6124 a R6127; corregido R6078. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), sección 77. Informe: [masas de los escalares del 2532](agents/opus-5.5-high/reports/scalar-masses-2532.md).

## 23 de diciembre de 2026 (tercera entrada) · Frente B: primer tamaño calculado para la masa del top, y una pista que une dos problemas

**La idea.** Hasta ahora sabíamos qué masas permite cada modelo, pero no cuánto valen. En S5c hemos calculado por primera vez un número: la fuerza con la que el quark top siente al Higgs. Luego la hemos llevado hasta las energías que medimos.

**Qué salió.**
- **El acoplo del top (R6121).** Intervienen cinco campos a la vez: dos trozos del top, el Higgs y dos campos encendidos. Vale 1,983 · g³ por el tamaño de esos dos campos, con g la intensidad de la cuerda. *Comprobado con código por varios caminos, en un punto especial del espacio interno.*
- **La masa del top (R6122).** Con los campos del candidato V sale entre 50 y 62 GeV si todas las partículas sobrantes pesan lo máximo. Si algunas son más ligeras, entre 148 y 165 GeV. La medida es 172,6 GeV. *Argumento físico con números: V no está demostrado.*
- **Las tres fuerzas (R6123).** Si todo lo sobrante pesa lo máximo, no encajan: la fuerza fuerte sale el doble de intensa de lo medido. Con las partículas que V deja ligeras, puestas a 3·10¹² GeV, encajan las tres. *Comprobado con código a primera aproximación; esa masa la hemos ajustado, no deducido.*
- **El modelo P aguanta mejor (R6118).** Su bajada es algo mayor de lo que dijimos, pero se apaga muy deprisa al reducir la rotura de supersimetría. *Comprobado con código.*
- **El 2532, peor (R6119, R6120).** Aunque caiga primero por los campos neutros, después quieren encenderse dos con carga eléctrica y dos con color. El fotón no está a salvo. *Comprobado con código a cuarto orden.*

| en S5c con V | sobrantes muy pesados | sobrantes a unos 10¹² GeV | medido |
|---|---:|---:|---:|
| masa del top (GeV) | 50–62 | **148–165** | 172,6 |
| fuerza fuerte, α₃ | 0,23 | **0,120** | 0,118 |
| ángulo débil, sen²θ | 0,214 | **0,2316** | 0,2312 |

**Qué significa.** Las mismas partículas que hacen encajar las tres fuerzas acercan también el top a su masa real. Son dos problemas distintos con un remedio común. Con un solo ajuste no es una predicción, y el margen de error es de unos 30 GeV.

**Qué viene.** Calcular la masa del charm en V, que depende de la forma del espacio interno. Y encontrar qué fija la masa de las partículas sobrantes.

**Registro:** R6118 a R6123; corregido R6108; notas en R6114 y R6116. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 75 y 76. Informes: [top de S5c](agents/opus-5.5-high/reports/top-s5c.md) y [cuártico de P y del 2532](agents/opus-5.5-high/reports/quartic-ec.md).

## 23 de diciembre de 2026 (segunda entrada) · Frente B: tres modelos nuevos sin fuerza sobrante obligada, y S5c con un candidato a vacío

**La idea.** El modelo S se quedaba atascado: una fuerza de más, U(1)′, sobrevivía siempre y dejaba quarks y leptones sobrantes sin masa. Hemos mirado si les pasa lo mismo a S5, S5b y S5c, los otros tres modelos con tres familias. Los tres son supersimétricos.

**Qué salió.**
- **Son modelos nuevos (R6112).** Tienen un tipo de fuerza que ninguna de nuestras siete órbitas tiene: un U(1) cuyas cargas no suman cero. *Comprobado con código.*
- **No les sobra ninguna fuerza por obligación (R6113).** Todos los campos neutros pueden encenderse a la vez, y entonces solo queda la hipercarga. *Demostrado con números enteros exactos, dada la lista de partículas.*
- **Todo lo que sobra puede tener masa (R6114).** El quark top aparece antes en S5c que en los otros dos. *Comprobado con código qué está prohibido; lo permitido puede ser muy pequeño.*
- **Un Higgs sin compañero de color (R6115).** En un lugar especial del espacio interno, el par de Higgs queda ligero y el triplete que suele acompañarlo no existe. *Comprobado con código. Nada obliga aún a estar en ese lugar.*
- **Un candidato a vacío, V (R6116).** Está en S5c. Los quarks down sobrantes pesan, queda un solo par de Higgs y dos familias tienen masa. *Argumento físico: falta un coeficiente que decide si V existe.*
- **La fuerza oculta no sujeta el modelo (R6117).** Empuja sin llegar a un mínimo. *Argumento físico.*

| | S | S5c con V |
|---|---|---|
| fuerza de más obligada | sí, U(1)′ | **no** |
| parejas de quarks down sobrantes con masa | falta masa para 3 | **7 de 7** |
| familias con masa | 3 de 3, pero entonces cae el protón | 2 de 3 |
| protón | protegido solo si los leptones no pesan | **a medias**: falta una protección contra el número leptónico |
| partículas que siguen sin masa | octetes, tripletes | octetes, tripletes y una pareja exótica |

**Qué significa.** El obstáculo de S no es general. Pero V no sirve todavía como mundo real: rompe mucho el número leptónico y deja partículas con color sin masa.

**Qué viene.** Darle la vuelta a la búsqueda: elegir primero la simetría que protege el protón, y encender solo lo que la respeta.

**Registro:** R6112 a R6117. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), sección 74. Informe: [modelos S5](agents/opus-5.5-high/reports/model-s5.md).

## 23 de diciembre de 2026 (primera entrada) · Frente B: el 2532 cae, y en una dirección que da casi el Modelo Estándar; el valle de P tampoco es el fondo

**La idea.** Un modelo sin supersimetría puede estar en un paso de montaña y no en un valle. En el 2532 faltaba mirar los términos cúbicos y cuárticos entre sus escalares. Un primer cálculo decía que caía a cuarto orden. Lo hemos comprobado por otros caminos, y luego hemos seguido la caída.

**Qué salió.**
- **A orden cúbico, nada (R6103).** Ningún cúbico en toda la región sin taquiones. *Demostrado con un argumento general, dada la lista de partículas.*
- **A cuarto orden cae, y más de lo que decíamos (R6104).** El primer cálculo tenía tres fallos. El más grave era un signo que perdía una fuerza entera. El acoplo pasa de −10,9 a −19,5. *Comprobado con código por dos métodos, y contra diez casos de respuesta conocida.*
- **La prueba que usábamos era demasiado blanda (R6105).** Pedíamos que cada pareja de campos aguantase por separado. Hay combinaciones de campos que se encienden sin coste, y con ellas basta mucho menos para caer. El 2532 cae en los seis puntos calculados. *Comprobado con código; que caiga en todos es una conjetura.*
- **El final no está bajo control (R6106).** Depende de un término que no hemos calculado. *Argumento físico con números.*
- **Si caen los campos neutros, la física mejora (R6107).** Desaparece el fotón extra de B − L, los neutrinos pueden tener masa, ganan masa todos los leptones que sobran y el protón sigue protegido. *Comprobado con código qué está prohibido; lo permitido puede ser muy pequeño.*
- **Pero también pueden caer otros.** Tres escalares con carga eléctrica bajan exactamente igual de deprisa. Si ganan ellos, el electromagnetismo se rompe. Los que tienen color bajan unas cuatro veces menos. *Comprobado con código en dos puntos.*
- **El valle del modelo P (R6108 a R6111).** Con la prueba nueva también tiene una bajada, débil y algo apartada del centro. Además, un selectrón y un doblete podrían ser inestables allí. Eso depende de un signo que se está comprobando: **queda abierto**. Ninguna simetría de orden 2, 3, 4 o 6 protege al protón si todo lo que sobra gana masa. *Comprobado con código, salvo ese signo.*

| en el 2532 | antes, con 15 campos encendidos | tras la caída por los neutros |
|---|---|---|
| fuerzas extra sin masa | B − L y W | **una, X** |
| parejas de leptones dobles con masa | 2 de 5 | **5 de 5** |
| parejas de quarks down con masa | 1 de 4 | 1 de 4 |
| masa de los neutrinos | no | **permitida** |
| protón | protegido | **protegido** |

**Qué significa.** Por primera vez una inestabilidad empuja hacia algo parecido al mundo real, y arregla cuatro cosas a la vez. Aún no es una solución. La fuerza X que protege al protón deja tres quarks extra sin masa, y daría una partícula Z′ demasiado ligera. Tampoco sabemos dónde se para la caída. La lección general es la prueba nueva, más exigente que la que usábamos.

**Qué viene.** El signo que falta en P, y el término del 2532 que decide dónde acaba la caída y si el fotón sobrevive.

**Registro:** R6103 a R6111; notas añadidas en R6100, R6101 y R6102. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 71 a 73. Informes: [cúbicos](agents/opus-5.5-high/reports/cubics-2532.md), [final de la caída](agents/opus-5.5-high/reports/endpoint-2532.md) y [valle de P](agents/opus-5.5-high/reports/valley-p.md).

## 22 de diciembre de 2026 (vigésima novena entrada) · Frente B: el modelo P, el más limpio hasta ahora, encuentra un valle, pero algo lo sigue empujando

**La idea.** Hasta ahora partíamos de un modelo sin supersimetría y mirábamos si tenía una región tranquila. Esta vez lo hicimos al revés: primero el modelo supersimétrico y después la manera de romperlo. Así salió P, y hemos intentado tumbarlo.

**Qué salió.**
- **Sabemos qué modelos tienen esa región tranquila (R6097).** Es una condición corta. La cumple el 610 y no el 2532. *Demostrado con un argumento general; la lista de modelos, comprobada con código.*
- **Hay 23 tipos de modelo con tres familias por este camino (R6098),** y en 19 no aparece el quark raro del 610 en los sectores de las familias. *Comprobado con código.*
- **P aguanta la revisión (R6099).** Tres familias y cargas normales a cualquier masa. Solo sobran 4 parejas de quarks tipo down, 4 de leptones dobles y 2 de tipo electrón. *Comprobado con código por tres caminos. La revisión encontró un fallo en nuestro programa; está corregido y las partículas no cambian.*
- **No es un paso de montaña a primera vista (R6100).** El modelo E caía por 156 términos cúbicos. En P las reglas no permiten ninguno en un punto general. *Comprobado con código.*
- **Tiene un valle (R6101).** Con la masa del gravitino fija, la energía sube en las 15 direcciones de la forma interna, y las fuerzas del Modelo Estándar siguen intactas. *Comprobado con código, a un lazo.*
- **El valle no es el final.** La energía sigue bajando si crece la masa del gravitino, hasta que aparece un taquión sin color ni carga. Nada fija todavía esa masa. *Comprobado con código.*
- **Masas sí, protón no (R6102).** Todas las partículas que sobran pueden ganar masa, pero en las 39 maneras de hacerlo que encontramos el protón pierde su protección. *Comprobado con código qué está prohibido; lo permitido puede ser muy pequeño.*

| | 610 | 2532 | P |
|---|---|---|---|
| fermiones en un punto general | 280 | 202 | **136** |
| partículas con carga rara | sí | sí | **ninguna** |
| valle en la forma interna | no encontrado | no encontrado | **sí, con el gravitino fijo** |
| masa para todo lo que sobra | sí, con dudas | sí, y se pierde el protón | sí, y se pierde el protón |

**Qué significa.** P es el modelo que más se parece al Modelo Estándar de los que tenemos, y el primero en el que hemos encontrado un valle. Aún no es un vacío estable. Falta saber si los escalares con carga suben o bajan allí: si alguno baja, el valle se pierde.

**Qué viene.** Calcular esa masa, primero la de los dobletes de tipo Higgs y la de los escalares con color. También, repetir la búsqueda del valle en el 610, donde no la hicimos entera.

**Registro:** R6097 a R6102. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 69 y 70. Informes: [de dónde sale P](agents/opus-5.5-high/reports/parent-first.md) y [modelo P](agents/opus-5.5-high/reports/model-p.md).

## 22 de diciembre de 2026 (vigésima octava entrada) · Frente B: el modelo S pasa la prueba, pero es un viejo conocido y le sobra una fuerza

**La idea.** Una regla nuestra que cerraba el camino supersimétrico era falsa. Al revisarla salieron dos modelos supersimétricos con tres familias, S y S5. S parecía muy limpio: color, fuerza débil y once fuerzas como la del electromagnetismo, sin nada más. Había que comprobarlo y ver qué masas da.

**Qué salió.**
- **S aguanta (R6090).** Tres familias, cargas normales a cualquier masa y ninguna inconsistencia. *Comprobado con código por dos caminos; las anomalías, en fracciones exactas.*
- **S no es un modelo nuevo (R6093).** Es el modelo de partida del que ya hablábamos (la órbita 0), con sus parámetros internos movidos a un punto general. *Comprobado con código, campo a campo.*
- **Mientras haya supersimetría le sobra una fuerza (R6094).** Ningún vacío la rompe, y mantiene sin masa tres pares de quarks extra y tres pares de dobletes de tipo Higgs. *Demostrado con una cuenta exacta.*
- **Hay que elegir entre leptones y protón (R6095).** En un vacío todos los quarks pueden tener masa y el protón está protegido, pero los electrones no pesan nada. En otro pesan los electrones y nada protege al protón. *Comprobado con código qué términos están prohibidos; los permitidos podrían valer menos.*
- **Una salida parcial.** Al romperse la supersimetría puede encenderse un campo N, parecido al neutrino derecho. Da masa a los tres pares de quarks extra sin tocar la protección del protón. *Idea física; las reglas están comprobadas con código, pero no que N se encienda.*
- **Romper la supersimetría con el tamaño del toro no funciona aquí (R6096).** Hemos recorrido los 766 casos de un tipo: 10 conservan tres familias y solo 2 no tienen taquiones. Esos dos parecen nuestro viejo modelo 2532. En los 10 la supersimetría se rompe a la energía más alta, la de las cuerdas. *Comprobado con código.*

| S | estado |
|---|---|
| tres familias, cargas y fuerzas | sí |
| masas para todos los quarks | permitidas |
| masas para los electrones con protón estable | no |
| quarks extra pesados | solo sin supersimetría |
| algo que fije los campos | no a primera vista |

**Qué hemos corregido.** Las frases que decían que el camino supersimétrico estaba cerrado, aquí, en la divulgación y en la nota. Está abierto; no buscarlo era una elección.

**Qué viene.** Calcular si N se enciende al romper la supersimetría y buscar otro vev que dé masa a los electrones sin abrir la puerta al protón. S5 está sin estudiar.

**Registro:** R6088 a R6096. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 67 y 68. Informes: [auditoría](agents/opus-5.5-high/reports/r6045-audit.md) y [modelo S](agents/opus-5.5-high/reports/model-s.md).

## 22 de diciembre de 2026 (vigésima séptima entrada) · Frente B: el modelo E tampoco es estable, y ya sabemos calcularlo exactamente

**La idea.** El modelo E era nuestro mejor candidato sin deformaciones de la forma interna. Quedaban 156 combinaciones de tres escalares por calcular. Si una sola cuenta, la energía baja por algún lado y E es un paso de montaña, no un valle.

**Qué salió.**
- **Las 156 cuentan (R6086).** Ninguna es cero, y tenemos su valor exacto. *Cálculo exacto a partir de la lista de partículas, que está comprobada con código.*
- **El método acierta donde ya sabíamos la respuesta.** Reproduce 60 intensidades del modelo 945 calculadas antes por otro camino. *Comprobado con código.*
- **La caída no toca el Modelo Estándar.** Los campos que caen no tienen color, ni carga débil, ni hipercarga. Solo se rompen fuerzas ocultas. *Comprobado con código, en este primer paso de la caída.*
- **No hay un pariente mejor (R6087).** De las 160 variantes de E, 70 no tienen taquiones: 4 son supersimétricas y las otras 66 son del mismo tipo de paso de montaña. *Comprobado con código en un ejemplo de cada tipo; suponemos que los que tienen los mismos números son iguales.*

| variantes | familias correctas | supersimetría | ¿paso de montaña? |
|---:|---|---|---|
| 57 | no | no | sí |
| 4 | sí | sí | no a este orden |
| 9 (E) | sí | no | sí |

**Qué significa.** Bloquear la forma interna no basta. Dónde acaba la caída no lo sabemos: no puede ser un vacío plano con energía cero. Los efectos cuánticos podrían cerrar un pequeño hueco en lo alto, pero una estimación dice que duraría poco. *Idea física, sin cálculo completo.*

**Lo útil.** Antes solo sabíamos si estos términos estaban permitidos. Ahora podemos calcular cuánto valen.

**Qué viene.** Aplicar el método al 2532, el más parecido al mundo real. Tiene 22 términos permitidos en un punto especial. La pregunta es si lejos de ese punto no queda ninguno.

**Registro:** R6086 y R6087; título de R6074 actualizado. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), sección 66. Informe: [modelo E](agents/opus-5.5-high/reports/model-e.md).

## 22 de diciembre de 2026 (vigésima sexta entrada) · Frente B: de dónde sale el modelo 610, y un punto con energía del vacío casi nula que no se queda quieto

**La idea.** El 610 parecía un modelo supersimétrico con la supersimetría rota por el tamaño de una dirección interna. Faltaba encontrar el modelo de partida. Con él se puede preguntar algo mejor: ¿hay algún sitio donde la energía del vacío casi se anule?

**Qué salió.**
- **Tenemos el modelo de partida (R6080).** Tiene supersimetría y seis familias. Al romperla quedan tres. Las partículas coinciden una por una. *Comprobado con código en dos puntos.*
- **Hay un punto con tantos bosones como fermiones ligeros (R6082),** con tres familias y sin taquiones. Allí la energía es −1,5 · 10⁻⁸ en unidades de la cuerda, frente a −0,03 en el punto antiguo. *Comprobado con código por dos caminos, a un lazo.*
- **Ese punto no es estable, y ninguno de su clase lo es (R6083).** Cerca de ese límite, todo mínimo de la energía tiene más bosones que fermiones. *Argumento general, con dos casos cerrados por una búsqueda completa en el ordenador.*
- **Hay un caso límite interesante.** En un punto con la misma igualdad ninguna masa² es negativa en primera aproximación. Cae igualmente, pero mucho más despacio al principio. *Comprobado con código.*
- **La proporción 5/3 entre las fuerzas aguanta la parte de la corrección que hemos calculado (R6084).** Falta otra. *Comprobado con código.*

| gravitino (en masas de la cuerda) | energía del vacío |
|---:|---:|
| 0,32 | −3,2 · 10⁻⁶ |
| 0,22 | −1,5 · 10⁻⁸ |
| 0,16 | −8,6 · 10⁻¹² |

**Qué significa.** El modelo puede tener una energía del vacío muy pequeña sin ajustar nada a mano, pero no se queda en ese sitio. La causa está localizada: las partículas sin carga tienen 44 bosones de más. Un modelo sin ese exceso podría escapar del argumento.

**Lo que corregimos.**
- **R6045 era falso.** Decía que este mecanismo no podía dar familias en nuestros siete modelos de partida. El 610 es un contraejemplo. El error era suponer un medio paso del espacio interno que en esas redes no existe (R6085). También se recorta R6046.
- El primer valor de la energía, −3,3 · 10⁻⁸, era error numérico.

**Qué viene.** Calcular la masa que ganan a un lazo el Higgs y los escalares con color. Su signo dice si el Modelo Estándar sobrevive en ese punto.

**Registro:** R6080 a R6085; R6045 refutado, R6046 corregido, R6059 sustituido por R6080. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 63 a 65. Informes: [modelo de partida](agents/opus-5.5-high/reports/susy-boundary.md), [punto y estabilidad](agents/opus-5.5-high/reports/no-scale-points.md).

## 22 de diciembre de 2026 (vigésima quinta entrada) · Frente B: una carga que protege al protón, y por qué estorba a las masas

**La idea.** Un modelo con tres familias tiene que dar masa a los quarks, quitar de en medio las partículas que sobran y no destruir el protón. Hemos mirado qué permiten las reglas de la cuerda en los modelos 610 y 2532, lejos del punto inestable. Son reglas de permitido o prohibido: no dicen cuánto pesa nada.

**Qué salió en el 2532.**
- **El quark top no recibe masa directamente (R6077).** Hace falta que se encienda además otro campo neutro. Con uno, las tres familias pueden tener masa: quarks up, quarks down y electrones. *Reglas comprobadas con código; intensidades sin calcular.*
- **El protón tiene un guardián (R6079).** Es una carga nueva, W, que se conserva como la eléctrica. Junto con otra, prohíbe las reacciones directas que lo destruirían. *Comprobado con código.*
- **También aparece la carga B − L**, bariones menos leptones, con tres neutrinos derechos. *Comprobado con código.* El problema es que no hemos encontrado cómo romperla, y dejaría un segundo fotón.
- **El guardián estorba.** Tres parejas de quarks down y tres de leptones solo ganan masa si W se rompe, y entonces el protón queda sin protección. *Es una cuenta de cargas.*

| vevs del 2532 | masa de las parejas sobrantes | protón |
|---|---|---|
| 15 campos, conservan W | faltan 3 + 3 parejas | protegido |
| los 40 campos posibles | todas permitidas | en peligro |

- **Un término cuántico empuja en la buena dirección (R6078).** Una de las simetrías del modelo está rota por efectos cuánticos y genera una fuerza sobre los escalares. Empuja más a los tres que pueden compensarla. *Esa parte está calculada con código. Falta otra parte del mismo tamaño, así que el signo final sigue abierto.*

**Qué salió en el 610 (R6075, R6076).** Fuera del punto antiguo pierde la masa directa del top, que era una de sus virtudes. Las reglas permiten desintegrar el protón sin encender nada, y no hay forma limpia de dar masa a tres de sus parejas sobrantes. *Comprobado con código.*

**Lo que corregimos.** Las reglas de R6055 valen solo para el punto antiguo del 610. Y en el punto del 2532 que usamos hay 22 términos cúbicos permitidos entre escalares; un informe de esta tarde decía cero.

**Qué viene.** Calcular la parte que falta de la masa de cuatro escalares del 2532. Dirá si el guardián sobrevive.

**Registro:** R6075 a R6079; nota añadida en R6055. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 61 y 62. Informes: [los dos modelos](agents/opus-5.5-high/reports/yukawa-region.md), [vacío y protón del 2532](agents/opus-5.5-high/reports/fi-2532.md).

## 22 de diciembre de 2026 (vigésima cuarta entrada) · Frente B: un modelo de tres familias sin deformaciones que lo hagan caer, y dos falsas alarmas

**La idea.** Hasta ahora los modelos caían porque la forma del espacio interno se podía deformar, y alguna deformación creaba un taquión. Hemos buscado modelos donde esa forma no se puede deformar.

**Qué salió.**
- **Se puede quitar esa libertad (R6068).** Una operación que cambia el signo de las 16 deformaciones las elimina todas. *Comprobado con código, por dos caminos.*
- **El primer modelo, A, tiene tres familias pero es un paso de montaña (R6069).** Hay partículas con carga oculta que lo hacen caer. Además sus fuerzas parten con la proporción 11/3, no 5/3. *Cálculo exacto a partir de la lista de partículas.*
- **El mejor candidato es el modelo E (R6074).** No tiene supersimetría, taquiones ni deformaciones de la forma interna. Tiene tres familias, la proporción 5/3 y cargas eléctricas normales a cualquier masa. El fallo de A no aparece en él. *Comprobado con código, por dos caminos.*
- **La familia de modelos donde estaba el 610 queda explorada entera con esta operación (R6073).** Ninguno reúne tres familias, 5/3 y la fuerza débil separada desde el principio.

| | A | E |
|---|---|---|
| familias netas | 3 | 3 |
| fermiones ligeros | 326 | 284 |
| proporción entre fuerzas | 11/3 | 5/3 |
| escalares sin ninguna carga | 0 | 0 |
| escalares cargados que se pueden encender gratis (del tipo estudiado) | 4 | 0 |
| ¿paso de montaña? | sí | sin decidir |
| energía del vacío | +0,0155 | +0,0264 |

**Dos falsas alarmas (R6070).**
- **El modelo B no era nuevo.** Es el 945, que ya teníamos, descrito de otra manera. Sus deformaciones seguían ahí, en otro sector.
- **El modelo D parecía perfecto y era supersimétrico.** Su energía del vacío salió cero, y eso nos hizo sospechar. Tenía un gravitino que nuestras listas no contaban. Ahora lo comprobamos siempre.

**Lo que no sabemos.** Si E es estable. Quedan 156 combinaciones de tres partículas sin calcular; si una sola cuenta, es otro paso de montaña. La fuerza débil de E está dentro de un grupo mayor que hay que romper. Y el dilatón, que fija la intensidad de las fuerzas, sigue moviéndose en todos: *todavía no hay un vacío estático.*

**Qué viene.** Calcular esas 156 combinaciones en E.

**Registro:** R6068 a R6074. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 58 a 60. Informes: [primera búsqueda](agents/opus-5.5-high/reports/frozen-moduli.md) y [revisión, trampas y modelo E](agents/opus-5.5-high/reports/frozen-model-a.md).

## 22 de diciembre de 2026 (vigésima tercera entrada) · Frente B: un modelo más limpio, con tres familias y deformaciones seguras

**La idea.** Hasta ahora calculábamos un modelo y después mirábamos si sus cargas eléctricas eran normales. Esta vez lo hicimos al revés: primero la condición que garantiza cargas normales, y después solo los modelos que la cumplen.

**Qué salió.**
- **Un modelo nuevo de tres familias, el 2532 (R6063).** No tiene supersimetría, las tres fuerzas guardan la proporción 5/3 y todas las cargas eléctricas son normales a cualquier masa. No tiene los quarks de carga −4/3 que sobraban en el 610. *Comprobado con código, por dos caminos (R6065).*
- **Tiene deformaciones seguras.** En su punto más simétrico, 4 de las 16 deformaciones del espacio interno no crean taquiones al empezar. En los 25 modelos anteriores no lo hacía ninguna. Siguiéndolas se llega a una zona sin taquiones con 202 fermiones ligeros. *Comprobado con código.*
- **La energía del vacío es positiva (R6066):** entre 0,017 y 0,022 en unidades de la cuerda. *Comprobado con código, a un lazo, en los puntos mirados.*
- **La zona sin taquiones es un recinto cerrado (R6067).** No tiene salida hacia un límite supersimétrico, como sí tenía la del 610. *Demostración corta, que usa un teorema conocido.*
- **Este método solo funciona en tres de las siete familias de modelos (R6064).** En las otras cuatro siempre aparece alguna carga fraccionaria. *Comprobado con código, para la proporción 5/3 y la fuerza débil más simple.*

| | modelo 610 | modelo 2532 |
|---|---|---|
| familias netas | 3 | 3 |
| fermiones ligeros en la zona sin taquiones | 280 o 288 | 202 |
| deformaciones seguras en el punto simétrico | 0 de 16 | 4 de 16 |
| energía del vacío en ese punto | −0,032 | +0,017 |
| límite supersimétrico | sí | no |
| ¿vacío estable? | no encontrado | no encontrado |

**La mala noticia.** La zona no atrae. La energía sube al entrar, así que el modelo tiende a volver al borde, donde hay taquiones. El único punto de equilibrio que encontramos es un paso de montaña.

**Lo que corregimos.** En la entrada decimoctava descartamos muchos modelos por tener «un taquión permanente». Contábamos candidatos. Una regla de la cuerda elimina algunos, y el 2532 estaba entre los descartados.

**Qué viene.** Ver si las partículas que sobran pueden ganar masa en el 2532, y si sus partículas con color ponen en peligro al protón. Quedan más de 2000 clases de modelos por mirar en las dos familias menos exploradas.

**Registro:** R6063 a R6067; corregido el texto de R6048. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 56 y 57. Informes: [búsqueda](agents/opus-5.5-high/reports/charge-rule.md), [revisión y energía](agents/opus-5.5-high/reports/model-2532.md).

## 22 de diciembre de 2026 (vigésima segunda entrada) · Frente B: por qué el punto antiguo es inestable, y por qué ese fallo no se repite en la zona buena

**La idea.** En la entrada anterior vimos que el punto donde habíamos calculado el modelo está al borde de los taquiones, las partículas que avisan de una inestabilidad. Queríamos saber si era mala suerte o si había una razón.

**Qué salió.**
- **Hay una razón, y es una simetría (R6060).** En ese punto la forma interna es tan simétrica que las partículas vienen en parejas opuestas. Si al deformar el espacio una sube de masa, su pareja baja lo mismo. *Demostrado con aritmética exacta, a primer orden, en seis familias de modelos.*
- **Por eso no se salva ninguno (R6061).** En los 25 modelos con tres familias que hemos mirado, las 16 deformaciones posibles crean un taquión. El punto es un paso de montaña, no el fondo de un valle. *Comprobado con código.*
- **En la zona buena falta justo la pieza que causa el problema (R6062).** La inestabilidad viene de 9496 términos que unen tres partículas ligeras. En la zona sin taquiones no queda ninguno en un punto cualquiera, porque en todos entra una partícula que allí es pesada. *Comprobado con código qué permiten las reglas.*

| | punto antiguo | zona sin taquiones |
|---|---|---|
| deformaciones seguras | 0 de 16 | todas, si son pequeñas |
| términos entre tres partículas sin masa | 9496 | 0 |
| términos entre cuatro | sin calcular | sin calcular |

**Qué significa.** La zona buena ha pasado la siguiente prueba de estabilidad. No es la última: falta el término que une cuatro partículas, que es el que decide. Tampoco sabemos dónde acabaría el modelo si se deja caer desde el punto antiguo.

**Lo que corregimos.** Habíamos dicho que un modelo hermano, el 42, tenía cuatro deformaciones seguras. No las tiene: habíamos olvidado un grupo de partículas.

**Qué viene.** Rehacer en la zona buena la cuenta de las masas de quarks y leptones, y buscar el modelo supersimétrico de partida.

**Registro:** R6060 a R6062; corregidos los textos de R6048 y R6050. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), sección 55. Informe: [estabilidad](agents/opus-5.5-high/reports/tree-stability.md).

## 22 de diciembre de 2026 (vigésima primera entrada) · Frente B: el modelo de tres familias no estaba en un sitio estable, y hemos encontrado uno sin taquiones

**La idea.** Teníamos un modelo con tres familias completas y sin supersimetría. Faltaba saber si aguanta cuando se mueve la forma del espacio interno y cuando se añaden efectos cuánticos.

**La mala noticia.**
- **El punto donde lo habíamos calculado está al borde del precipicio (R6054).** Allí no hay taquiones, pero cualquier cambio de forma, por pequeño que sea, crea uno. Les pasa a los 40 modelos de esta familia que habíamos dado por buenos en ese punto. *Comprobado con código, a primer orden.*
- **Su energía del vacío es negativa (R6053):** −0,0323 en unidades de la cuerda. *Comprobado con código, a un lazo.*

**La buena noticia (R6057).**
- **Hay otra región sin taquiones, y es grande.** Rodea un límite en el que la supersimetría vuelve. Allí el gravitino, la compañera del gravitón, es ligero. Si pesa menos de 0,35 veces la masa de la cuerda, no puede haber ningún taquión. *Es un argumento corto apoyado en listas comprobadas con código.*
- **Las tres familias siguen ahí**, con las cargas correctas y la misma proporción 5/3 entre las fuerzas. *Comprobado con código en dos puntos.*
- **Sobran menos partículas:** 288 o 280 fermiones, en lugar de 400.

| | antes | ahora |
|---|---:|---:|
| fermiones sin masa | 400 | 288 |
| familias netas | 3 | 3 |
| parejas sobrantes de leptones | 20 | 10 |
| parejas sobrantes de antiquarks down | 14 | 10 |
| posibles Higgs | 39 | 23 |

**Lo que no hemos conseguido (R6058).** No hemos encontrado una forma donde el modelo se quede quieto. La energía del vacío tiene puntos planos, pero los seis que hemos visto son como un paso de montaña: estables en unas direcciones e inestables en otras. *Comprobado con código, a un lazo; la búsqueda no es completa.* Además el dilatón, que fija la intensidad de las fuerzas, también se mueve. *Todavía no hay un vacío estable.*

**Masas (R6055).** Las reglas de simetría permiten una masa grande para el quark top y para casi todas las parejas que sobran. Quedan sin resolver un quark up, una pareja exótica de quarks y la estabilidad del protón. *Comprobado con código qué está permitido; no se ha calculado ninguna masa, y la cuenta es del punto antiguo.*

**Los hermanos (R6056).** Los 40 modelos son en realidad nueve. Solo dos tienen todo lo bueno, el 610 y el 629, y el 610 es el más sencillo. *Comprobado con código.*

**Qué significa.** El modelo parece ser uno supersimétrico en el que la supersimetría se rompe por el tamaño de una dirección interna (R6059). *Argumento físico.* Si es así, debería existir un modelo de partida más simple. No sabemos cuál es.

**Qué viene.** Encontrar ese modelo de partida.

**Registro:** R6053 a R6059. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 51 a 54. Informes: [energía](agents/opus-5.5-high/reports/vacuum-energy.md), [masas](agents/opus-5.5-high/reports/yukawa-610.md), [hermanos](agents/opus-5.5-high/reports/no-susy-sweep.md), [región](agents/opus-5.5-high/reports/region-610.md).

## 22 de diciembre de 2026 (vigésima entrada) · Frente B: el modelo de tres familias resiste la revisión, y sus cargas eléctricas son normales a cualquier masa

**La idea.** Antes de construir más sobre el modelo de la entrada anterior, lo hemos vuelto a calcular por otro camino, intentando romperlo.

**Qué salió.**
- **El modelo aguanta (R6051).** Una cuenta distinta, estado por estado, da las mismas partículas sin masa y ningún taquión. *Comprobado con código, en un punto del espacio interno. Dos signos se han fijado por comparación con el cálculo anterior.*
- **No hay cargas fraccionarias sueltas a ninguna masa (R6052).** Antes lo sabíamos solo para las partículas sin masa. Ahora hay una razón: la carga eléctrica más un tercio de la carga de color es un producto de dos vectores que siempre da un número entero. *Argumento exacto y corto; no está en Lean.*

**Lo que hemos corregido.**
- **Nuestra lista de modelos no estaba completa.** Decíamos «3411 maneras coherentes». Son 10239. La prueba miraba una sola forma de escribir cada modelo. Muchos de los que faltaban son copias de otros. En este modelo hermano solo 92 son nuevos; en el de la entrada decimoctava quedaban 22 clases sin candidato a taquión permanente por calcular (hechas después: ninguna da tres familias con cargas normales). El modelo de tres familias no cambia.
- **Una prueba de cargas era demasiado blanda.** Podía aceptar un modelo con cargas fraccionarias. Lo encontró Astra. La prueba nueva es estricta y el modelo la pasa.

**Qué viene.** Usar la regla al revés: elegir primero el vector que garantiza cargas normales y buscar solo los modelos compatibles con él.

**Registro:** R6051 y R6052; corregidos R6048, R6049 y R6050. Informe: [verify-610.md](agents/opus-5.5-high/reports/verify-610.md). Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), sección 50.

## 22 de diciembre de 2026 (decimonovena entrada) · Frente B: tres familias completas, sin supersimetría y sin taquiones

**La idea.** La entrada anterior quitó la supersimetría desde el principio y encontró tres familias de quarks, pero los leptones no cerraban. Se ha repetido la búsqueda en los modelos hermanos.

**Qué salió (R6050).**
- **Uno funciona.** Es un modelo de cuerda en cuatro dimensiones con las fuerzas del Modelo Estándar y **exactamente tres familias netas de quarks y leptones**, con todas las hipercargas correctas. No tiene supersimetría ni taquiones. *Comprobado con código, sin correcciones cuánticas y en un punto concreto del espacio interno.*
- **Las cargas eléctricas son las normales.** Ninguna partícula sin masa tiene carga fraccionaria, un defecto habitual en estas teorías. *Comprobado con código.*
- **Las tres fuerzas parten iguales**, con la proporción que se busca desde los años setenta. *Comprobado con código, en la primera aproximación.*
- **Pasa una prueba que no se le había impuesto.** Las anomalías se cancelan como exige la teoría, con un error de 10⁻¹³.

**Lo que falta.** Sobran partículas: parejas que pueden ganar masa, un grupo de fuerzas oculto y seis fuerzas extra de tipo electromagnético. Y no se sabe si el modelo es estable cuando se añaden los efectos cuánticos, que es el problema clásico de las cuerdas sin supersimetría.

**Qué viene.** Calcular su energía del vacío a un lazo y ver hacia dónde empuja al modelo. Después, las masas de quarks y leptones.

**Registro:** R6050. Script: `e6_no_susy_orbits.py`. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), sección 49.

## 22 de diciembre de 2026 (decimoctava entrada) · Frente B: primeros modelos sin supersimetría, sin taquiones y con tres familias de quarks

**La idea.** Las causas habituales para romper la supersimetría han fallado en la órbita 0. Así que la hemos quitado desde el principio, con una operación extra que cambia el signo de los fermiones según su carga. El riesgo es que aparezca un taquión, una partícula que indica que el modelo se desmorona.

**Qué salió (R6048).**
- **Se puede.** Hemos mirado 3411 maneras coherentes de hacerlo. Solo 262 evitan de entrada un taquión que estaría ahí con cualquier forma del espacio interno. *Comprobado con código; el cálculo es exacto.* **Corrección (22 de diciembre):** aquí decía que hay 3411 en total. Hay 10239, y 765 evitan ese taquión; muchas son copias unas de otras. **Segunda corrección (22 de diciembre):** contábamos candidatos a taquión, no taquiones. Una de las reglas de la cuerda elimina algunos, y entre los modelos que dimos por perdidos hay al menos uno bueno, el 2532 (entrada vigésima tercera).
- **Doce dan tres familias de quarks.** No tienen supersimetría ni taquiones, y tienen el grupo de la fuerza fuerte y el de la débil. *Comprobado con código en un punto concreto del espacio interno, sin correcciones cuánticas.*

**El obstáculo (R6049).**
- **Los leptones no cierran.** Si los quarks tienen la hipercarga correcta, aparece por fuerza un trío de partículas con cargas 0, −1 y −2 que solo podría tener masa a la escala electrodébil. No se ha visto nada así. *Comprobado con código para cualquier hipercarga posible.*

**Qué significa.** Quitar la supersimetría desde el principio es viable en esta familia de modelos y conserva el número tres. Estos doce no describen nuestro mundo por el trío sobrante.

**Qué viene.** Repetir la búsqueda en los otros modelos hermanos (las demás órbitas).

**Registro:** R6048 y R6049. Script: `e6_no_susy.py`. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), sección 48.

## 22 de diciembre de 2026 (decimoséptima entrada) · Frente B: cerradas también las dos variantes que quedaban

**La idea.** La entrada anterior dejó dos maneras de romper la supersimetría con el toro grande sin perder las familias. Se ha comprobado si caben en el modelo de siempre (órbita 0).

*Corrección (vigésima sexta entrada): el caso de la media vuelta en un solo plano vuelve a estar abierto.*

**Qué salió (R6046).**
- **No caben.** Las dimensiones largas y las cortas no son independientes: están enlazadas de tres en tres. Un giro de las cortas que deje quietas las largas tiene que respetar ese enlace, y ni la media vuelta ni el cuarto de vuelta lo hacen. *Enumeración completa de los 288 giros, con aritmética exacta.*
- **No depende de detalles.** El resultado vale para cualquier tamaño del toro y cualquier acción sobre las cargas. *Argumento general, con dos hipótesis indicadas en la nota.*

- **Tampoco sirve una fuerza oculta (R6047).** La única disponible es demasiado débil. En el mejor caso se haría intensa a unos 6 × 10⁴ GeV, y harían falta unos 2 × 10¹⁷ GeV. *Estimación, pero con un margen enorme.*

**Qué significa.** El toro grande sigue sirviendo para la hipercarga, pero en la órbita 0 no rompen la supersimetría los giros de media vuelta en los dos planos ni los de cuarto de vuelta. La media vuelta en un solo plano está abierta. La fuerza oculta de la órbita 0 es demasiado débil. *(Corregido el 22 de diciembre.)*

**Qué viene.** Buscar modelos parecidos sin supersimetría desde el principio, con tres familias y estables.

**Registro:** R6046 y R6047. Scripts: `e6_r_twists.py`, `e6_scales.py`. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 46 y 47.

## 22 de diciembre de 2026 (decimosexta entrada) · Frente B: el mismo toro grande no rompe la supersimetría de forma simple

**La idea.** El tamaño que necesita la hipercarga da una energía de unos 4 × 10¹⁶ GeV. Se parece a la que debería romper la supersimetría, 2 × 10¹⁶ GeV. Hay un mecanismo que une las dos cosas: los fermiones cambian de signo al dar la vuelta a una dimensión larga.

*Corrección (vigésima sexta entrada): R6045 está refutado; el modelo 610 es un contraejemplo.*

**Qué salió (R6045).**
- **Creíamos que la versión simple borraba las familias. Era falso: ese medio paso no intercambia los puntos especiales.** *(Corregido el 22 de diciembre.)* El argumento era este. La mitad de los puntos especiales del espacio interno da familias y la otra mitad da sus imágenes en el espejo. Se cancelan. *Argumento de puntos fijos, con las clases comprobadas por código.*
- **No se arregla cambiando las cargas.** En las siete órbitas, las opciones disponibles difieren en pasos de orden 3, y harían falta pasos de orden 2. *Comprobado con código.*
- **Quedan dos variantes.** Son giros de orden 2 y 4 que conservan las familias en la segunda mitad, a cambio de girar también las cargas. Las de orden 3 y 6 quedan descartadas. *Comprobado con código.*

**Qué significa.** El parecido entre las dos energías sigue siendo solo una pista. El camino directo no está cerrado: el 610 lo recorre y conserva tres familias. *(Corregido el 22 de diciembre.)*

**Qué viene.** Ver si alguna de las dos variantes respeta el Modelo Estándar y las tres familias.

**Registro:** R6045. Script: `e6_scherk_schwarz.py`. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), sección 45.

## 22 de diciembre de 2026 (decimoquinta entrada) · Frente B: la salida de las dimensiones largas aguanta

**La idea.** La hipercarga podía unirse a las otras dos fuerzas si dos dimensiones internas eran unas ocho veces más largas. Faltaba saber si con ese tamaño los cálculos siguen siendo fiables.

**Qué salió (R6044).**
- **Aguantan.** La parte que crece con el tamaño vale 0,31 veces la de partida. No es pequeña, pero queda por debajo de uno. *Comprobado con código.*
- **Ninguna fuerza se vuelve infinita al crecer esas dimensiones.** Eso pasa en muchos modelos. Aquí los coeficientes son positivos: 3/2 para la fuerza fuerte y la débil, 3/10 para la hipercarga. *Comprobado con código, con dos cálculos independientes.*
- **Explica la diferencia medida.** Las tres fuerzas parten del mismo valor, 29,1. La fuerte y la débil suman 13,4 y la hipercarga solo 2,7. Salen 42,5 y 31,8, los valores necesarios. *El tamaño se ha elegido para que encaje; los coeficientes no.*

**Qué significa.** La unión de las tres fuerzas tiene ya una vía coherente dentro del modelo, sin partículas ligeras añadidas. Cuesta un número libre, el tamaño.

**Qué viene.** Buscar qué fija ese tamaño cuando se rompe la supersimetría.

**Registro:** R6044. Script: `e6_large_torus.py`. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), sección 44.

## 22 de diciembre de 2026 (decimocuarta entrada) · Frente B: hay una simetría que separa los dos tripletes, pero no los hace ligeros

**La idea.** La entrada anterior dejó un ajuste a mano: un triplete ligero y otro pesado sin nada que los distinguiera. Se ha buscado un vacío que sí los distinga.

**Qué salió (R6043).**
- **Ese vacío existe.** Tiene una paridad: un triplete cambia de signo y el otro no. Así no se mezclan, y el ligero queda apagado de forma natural. *Comprobado con aritmética exacta.*
- **Es estable a todo orden** en la aproximación clásica, con tres familias y sin términos que destruyan el protón mientras la supersimetría no se rompa. *Reglas de selección exactas.*
- **La paridad no protege la masa.** Lo que da masa a los gauginos se la da también al triplete, con un tamaño parecido. *Argumento físico, sin amplitud calculada.*
- **Con tamaños naturales, el neutrino falla.** Las fuerzas se unirían con gauginos de unos 3 × 10⁷ GeV, y el neutrino pesaría un millón de veces más de lo que se mide. *Estimación.*

**Qué significa.** El triplete cerca del TeV sigue siendo posible, pero solo con un ajuste muy fino. Se cierra como explicación. El vacío nuevo sí queda como ganancia: sus reglas de estabilidad son más limpias, aunque conserva cinco fuerzas de más.

**Qué viene.** La otra salida para la hipercarga: dos dimensiones internas más largas. Hay que ver si la teoría sigue siendo calculable así.

**Registro:** R6043. Script: `e6_adjoint_parity.py`. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), sección 43.

## 22 de diciembre de 2026 (decimotercera entrada) · Frente B: las tres fuerzas pueden unirse con una partícula ligera, pero ajustada a mano

**La idea.** Un triplete débil ligero ayudaría a unir las tres fuerzas, y el tau pide un triplete pesado. El modelo tiene dos. Se ha comprobado si uno puede ser ligero y el otro pesado.

**Qué salió (R6042).**
- **Es compatible con el tau**, siempre que el triplete ligero no esté encendido en el vacío. *Modelo sencillo, comprobado con código.*
- **El vacío lo admite.** Al apagar uno de los dos, los quarks siguen teniendo masa y el protón sigue protegido. *Reglas de selección.*
- **Las tres fuerzas se unen a 4 × 10¹⁷ GeV.** Si se toma la masa de gauginos que pedía el neutrino, el triplete cae cerca de 1 TeV, entre 0,26 y 6 TeV según el error. *Estimación a primer orden.*
- **No hay razón para que sea ligero.** En ese vacío ninguna simetría distingue los dos tripletes. Que uno pese un billón de veces menos que el otro sería un ajuste a mano. *Comprobado con código en ese vacío.*

**Qué significa.** Hay una solución numérica, con una partícula que los aceleradores podrían buscar, pero todavía no es una explicación. Tampoco se suma a la coincidencia de la entrada anterior: son dos escenarios distintos.

**Qué viene.** Buscar un vacío en el que una simetría separe los dos tripletes, o demostrar que no lo hay.

**Registro:** R6042. Script: `e6_light_adjoint.py`. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), sección 42.

## 22 de diciembre de 2026 (duodécima entrada) · Frente B: tres pistas apuntan a la misma energía, y la hipercarga se resiste

**La idea.** La entrada anterior propuso que la supersimetría se rompe a una energía muy alta. Se ha comprobado qué pide eso a las fuerzas, al neutrino y al otro modelo.

**Qué salió.**
- **La fuerza fuerte y la débil se juntan (R6040).** Lo hacen en la escala de la cuerda si la supersimetría se rompe a unos 2 × 10¹⁶ GeV. El tau pedía entre 10¹⁵ y 10¹⁶ GeV. *Estimación, muy sensible: una unidad de error en 1/α mueve la escala en un factor 30.*
- **La hipercarga no llega (R6039, R6040).** Se queda a unas 11 unidades de 1/α. Las correcciones de la cuerda en el punto de partida son +0,03, cientos de veces menores y de signo contrario. *Integral comprobada con código.* Bastarían si dos dimensiones internas fueran unas ocho veces más largas. *Extrapolación.*
- **Un neutrino con masa razonable (R6038).** Con gauginos de unos 10¹⁴ GeV sale una masa como la observada, 0,05 eV. *Estimación, para un solo neutrino.*
- **El top distingue los modelos sin ambigüedad (R6037).** dot encontró una regla más estricta, que aquí se ha reproducido. En la órbita 5 hacen falta cinco campos encendidos en cualquier vacío. En la órbita 0 siguen bastando dos. *Comprobado con código.*
- **Los dos modelos protegen al protón de maneras opuestas (R6041).** En la órbita 0 la protección es siempre una simetría que se rompe con la supersimetría. En la 5 no lo es nunca, y por eso sus vacíos no tienen garantía de estabilidad. *Enumeración completa hasta cierto orden de simetría.*

**Qué significa.** La órbita 0 queda como línea principal. El tau, el protón y la unión de dos fuerzas son compatibles con una misma escala, que no se había elegido para eso. La unión de la tercera fuerza es ahora el problema más claro.

**Qué viene.** El modelo tiene dos tripletes débiles y dos octetos de color de más. Si fueran más ligeros, unirían las tres fuerzas, pero el tau necesita un triplete pesado. Se va a estudiar si una copia puede ser ligera y la otra pesada.

**Registro:** R6037 a R6041. Scripts: `e6_local_pictures.py`, `e6_thresholds.py`, `e6_scales.py`, `e6_gaugino_lepton.py`, `e6_orbit5_r_symmetry.py`. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 37 a 41.

## 22 de diciembre de 2026 (undécima entrada) · Frente B: el tau puede pesar sin poner en peligro al protón

**La idea.** En el modelo de siempre (órbita 0) cada término que da masa a un leptón cargado tiene un gemelo que rompe el número bariónico. Se ha buscado una masa que no venga de esos términos.

**Qué salió.**
- **Hay otra fuente de masa (R6036).** El leptón y su neutrino forman trío bajo una fuerza débil ampliada, que el vacío rompe. Los compañeros supersimétricos de esa fuerza, los gauginos pesados, pueden unir el leptón con el Higgs que ya da masa al top. Ninguna simetría del modelo puede prohibirlo. *Neutralidad exacta; tamaño estimado con un modelo sencillo.*
- **El tamaño encaja con el tau.** Si la supersimetría se rompe a una décima parte de la escala de esa fuerza, el acoplamiento sale 0,014. El del tau es alrededor de 0,01. *Estimación.*
- **Solo pesa un leptón a primer orden.** Coincide con que el tau sea mucho más pesado que el muón y el electrón. En el vacío que ya teníamos, las simetrías permiten también la masa de los otros dos, pero su tamaño no está calculado.
- **La protección del protón es de un tipo concreto (R6035).** Es siempre una simetría que se rompe cuando los gauginos ganan masa. Los términos peligrosos vuelven, reducidos por el cociente entre la escala de supersimetría y la de la cuerda. *Comprobado con un programa entero; no es una prueba formal.*

**Qué significa.** La masa del tau y la estabilidad del protón piden ahora lo mismo: supersimetría rota a unos 10¹⁵ o 10¹⁶ GeV. Antes tiraban en sentidos opuestos. A esa escala también se irían las partículas sobrantes.

**Qué cuesta.** Sin supersimetría ligera las tres fuerzas no se unen por sí solas. Harían falta correcciones grandes cerca de la escala de la cuerda. Tampoco se ha demostrado que la supersimetría se rompa del modo necesario.

**Qué viene.** El muón y el electrón, y cuánto falta para que las fuerzas se unan.

**Registro:** R6035 y R6036. Script: `e6_gaugino_lepton.py`. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 35 y 36.

## 22 de diciembre de 2026 (décima entrada) · Frente B: quedan dos modelos, y cada uno falla justo en lo que el otro resuelve

**La idea.** La entrada anterior dejó una duda sobre el quark top en el modelo nuevo (órbita 5). Se ha hecho la misma cuenta, válida para cualquier vacío, en los dos modelos.

**Qué salió.**
- **Los modelos 0 y 1 son el mismo (R6034).** dot lo había demostrado; aquí se ha repetido por otro camino. De siete modelos quedan dos distintos con tres familias. *Comprobado con aritmética exacta.*
- **En el modelo nuevo el top es aún más débil de lo que parecía (R6030).** Si el vacío es estable en el primer orden, la masa de los quarks up necesita cinco campos encendidos. Los campos que harían falta para tres se anulan entre sí. *Lista de términos comprobada con código; la anulación es un argumento corto que supone dos coeficientes no nulos.*
- **En el modelo de siempre bastan dos (R6033).** *Comprobado con código.*
- **Los dos vacíos de la entrada anterior no aguantan el séptimo orden (R6032).** Salvo que la cuerda anule ciertos coeficientes, se desestabilizan. *Comprobado con coeficientes al azar.* El vacío de dot sí se puede reparar hasta donde él ha llegado, pero ninguna simetría protege allí al protón.
- **Los términos indirectos contra el protón son débiles en el modelo nuevo (R6031).** *Grados comprobados con código; tamaño estimado.*

**Qué significa.** El modelo 0 da masa al top y no protege al protón. El modelo 5 lo protege y no da masa al top.

**Qué viene.** La obstrucción del modelo 0 supone que el electrón recibe su masa del segundo Higgs, el que exige la supersimetría. En el Modelo Estándar la recibe del mismo Higgs que el top, conjugado. Si la supersimetría se rompe a energía muy alta, eso vuelve a ser posible. Se va a comprobar si con ese cambio hay una simetría que lo arregle todo (*idea por comprobar*).

**Registro:** R6030 a R6034. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 30 a 34.

## 22 de diciembre de 2026 (novena entrada) · Frente B: un vacío con tres familias y nada más, y un problema con el quark top

**La idea.** La entrada anterior dejó un precio: tres tripletes de color sobrantes que no podían ganar masa sin perder la protección del protón. Aquella exclusión suponía que las tres familias llevan las mismas cargas. Se ha quitado esa suposición.

**Qué salió.**
- **Tres familias exactas (R6026).** Hay vacíos equilibrados en los que lo único que queda sin pareja son las tres familias del Modelo Estándar. Los tripletes sobrantes pueden ganar masa y los términos udd, QLd y LLe siguen prohibidos, gracias a una carga que distingue una familia de las otras dos. *Comprobado con aritmética exacta.*
- **Son más estables (R6027).** Con todas las reglas conocidas de la cuerda, dos de esos vacíos no tienen ninguna fuerza que los desestabilice hasta sexto orden. A séptimo orden aparecen términos posibles, sin calcular. *Comprobado con código; son condiciones necesarias, no amplitudes.*
- **El top llega tarde (R6028).** En este modelo, y en cualquier vacío suyo, la masa de los quarks up necesita al menos tres campos encendidos de ayuda, y con tres solo la recibe una familia. Las otras necesitan cuatro. Los quarks down no necesitan ninguno. *Comprobado con código.*
- **Las ocho variantes son una sola teoría (R6029).** *Comprobado con aritmética exacta.*

**Qué significa.** El contenido de partículas ya es el correcto y el protón pierde sus enemigos directos. Quedan dos dificultades. Hay términos indirectos (de dimensión 5) que aún pueden deshacer el protón. Y el quark top, el más pesado de la naturaleza, aquí tiende a ser ligero: es el mayor obstáculo de este candidato.

**Relación con dot.** dot estudia el mismo modelo con otro vacío y calcula las amplitudes de verdad, hasta orden once. Los dos trabajos se complementan: el suyo dice qué coeficientes existen y este dice qué vacíos protegen al protón.

**Qué viene.** Buscar un vacío que incluya los tres campos que necesita el top, y ver si sus fuerzas se cancelan. Y hacer la misma cuenta del top en el modelo hermano (órbita 0).

**Registro:** R6026 a R6029. Scripts: `e6_orbit5_family_vacuum.py`, `e6_orbit5_flat_vacuum.py`, `e6_orbit5_yukawa_degree.py`, `e6_orbit5_labels.py`, `e6_orbit5_shifts.py`. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 26 a 29.

## 22 de diciembre de 2026 (octava entrada) · Frente B: el modelo nuevo se queda con tres familias de E₆ y una regla que prohíbe los términos peligrosos

**La idea.** En el modelo de siempre, dar masa a los tres leptones cargados obligaba a permitir los términos que rompen el número bariónico. Se ha hecho la misma pregunta en la órbita 5, el candidato que apareció en la entrada anterior.

**Qué salió (R6025).**
- **Un vacío muy limpio.** Encendiendo tres tipos de campos con la misma intensidad, lo que queda sin pareja son exactamente tres copias de un mismo paquete de 27 partículas, el de la gran unificación E₆. No sobra ni falta nada. *Comprobado con aritmética exacta.*
- **La protección existe.** Quedan dos cargas nuevas, χ y ψ, que permiten las masas de quarks y leptones y prohíben udd, QLd y LLe, para las tres familias a la vez. En el modelo anterior era imposible. *Comprobado con código, solo con las cargas gauge.*
- **Tiene un precio.** Cada paquete trae un triplete de color extra y su antipartícula, que quedan sin masa. Se miraron los 100 conjuntos de cargas que un vacío equilibrado puede encender. En 88 los tripletes pueden ganar masa, y en los 88 se pierde la protección. *Enumeración completa, con una salvedad: no cubre simetrías que distingan unas familias de otras.*

**Qué significa.** Es un avance real sobre el modelo anterior: ya no hay términos bariónicos directos. Pero el triplete extra también puede deshacer el protón si es ligero. Para evitarlo, la supersimetría tendría que romperse a una energía muy alta, lo que el proyecto admite. *Argumento físico.*

**Qué no se sabe.** Si ese vacío es estable (falta la mitad de las condiciones, las llamadas F) y si las demás reglas de la cuerda dejan pasar las masas. En particular, la masa de los quarks up parece pedir un campo encendido más.

**Qué viene.** Esas dos comprobaciones y las otras siete variantes del modelo. Hay dos subagentes trabajando en ello.

**Registro:** R6025. Script: `e6_orbit5_vacuum.py`. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), sección 25.

## 22 de diciembre de 2026 (séptima entrada) · Frente B: de siete modelos hermanos quedan dos, y el nuevo se parece a la gran unificación

**La idea.** La entrada anterior dejó siete modelos consistentes en lo básico y una pregunta: cuáles admiten las cargas eléctricas del Modelo Estándar. Para responderla había que ver las 14 cargas de cada uno, no solo las seis que muestra el motor.

**Qué salió (R6024).**
- **Tres familias exactas solo en tres de los siete** (órbitas 0, 1 y 5). En los otros cuatro ninguna hipercarga encaja, y la búsqueda es completa para la variante estudiada. *Comprobado con aritmética exacta.* dot llegó por su cuenta a lo mismo en las órbitas 1 a 4.
- **Dos de los tres parecen el mismo.** Las órbitas 0 y 1 tienen la misma tabla de cargas. *Comprobado con código; falta comparar sus acoplamientos.*
- **La órbita 5 es un modelo nuevo.** Entre sus hipercargas de norma mínima, solo una da carga entera a todas las partículas sin color, y tiene la misma relación entre fuerzas que la gran unificación (sin²θ_W = 3/8). *Comprobado con código.*
- **Las familias salen de dos sitios.** Los quarks Q, los antiquarks up y el positrón forman un trío bajo una simetría de familia. Los antiquarks down y los leptones, otro trío bajo otra simetría. Es el reparto 10 + 5̄ del grupo SU(5). *Comprobado con código.*

**Corrección.** En la entrada sexta se puso la esperanza en la órbita 6, porque sus estados parecían sentir tres fuerzas a la vez. Era un efecto de ver solo una parte de las cargas. Con todas a la vista son tres grupos separados, y ese modelo no admite hipercarga.

**Qué significa.** Hay un segundo candidato con tres familias. Los términos que deshacen el protón siguen teniendo las mismas etiquetas que los que dan masa al electrón. Aquí la salida es otra: que el vacío distinga el Higgs de los leptones.

**Qué viene.** Buscar en la órbita 5 un vacío que haga esa distinción. Las primeras pruebas dan una paridad que sirve para los leptones y los antiquarks down, pero deja a una de las tres familias de quarks en el lado equivocado (*en curso, sin conclusión*).

**Registro:** R6024, corrige R6023. Scripts: `e6_orbit_toral.py`, `e6_orbit_embeddings.py`, `e6_orbit5_hypercharge.py`. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), sección 24.

## 22 de diciembre de 2026 (sexta entrada) · Frente B: seis modelos hermanos, y uno donde los quarks nacen en otro sitio

**La idea.** En el modelo que veníamos estudiando, los leptones y los antiquarks son piezas gemelas, y por eso no se puede proteger al protón. dot había encontrado que ese modelo tiene seis hermanos, construidos con la misma simetría pero con otra elección del plano del espacio-tiempo. Se han leído todos por primera vez.

**Qué salió (R6023).**
- **Los siete son consistentes en lo básico**: tres copias de 27 estados, sin taquiones, sin anomalías y con una supersimetría. *Comprobado con el motor exacto, en una variante de cada uno.*
- **Uno es diferente (órbita 6).** *(Corregido en la séptima entrada: era un efecto de la proyección.)* En nuestro modelo el sector de un sexto da por separado las piezas de color y las débiles, que son las gemelas. En la órbita 6, los 27 estados de ese sector sienten tres fuerzas SU(3) a la vez, como quarks de una sola pieza. *Comprobado con código, aunque el motor solo ve una parte de cada carga.*
- **El problema de los gemelos no depende de cómo se lea la carga eléctrica** en el modelo actual: aparece igual en las 144 lecturas posibles. *Comprobado con código.*

**Qué significa.** En la órbita 6 los antiquarks y los leptones tendrían que venir de otros sectores, y podrían no ser gemelos. *Es una idea por comprobar*: aún no se sabe si ese modelo admite las cargas eléctricas correctas.

**Qué viene.** Resolver todas las cargas de la órbita 6 y buscar en ella el Modelo Estándar.

**Registro:** R6023, y R6020 ampliado. Script: `e6_orbit_spectra.py`. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), sección 23.

## 22 de diciembre de 2026 (quinta entrada) · Frente B: el protón y la unión de las fuerzas piden cosas opuestas a este vacío

**La idea.** Ya sabemos que en el vacío con masas (R6019) ninguna simetría salva al protón. Quedaba preguntar si lo salva el tamaño de los términos, y a qué energía tendrían que estar las partículas nuevas.

**Qué salió (R6022).** *Son estimaciones de orden de magnitud, no cálculos precisos.*
- **Protón.** Los términos peligrosos deberían ser tan grandes como los que dan masa a los leptones. Para que el protón viva lo que dicen los experimentos, las compañeras escalares de los quarks tendrían que pesar entre 10¹⁰ y 10¹⁴ GeV, muy por encima de cualquier acelerador. No es una contradicción, porque el proyecto no exige supersimetría a baja energía.
- **Fuerzas.** Con todas las partículas que este vacío deja sin masa, las tres fuerzas no se juntan. Si los octetes, los tripletes y las parejas de carga ±1 pesaran mucho, se juntarían bien, pero solo con las compañeras cerca de 10³ GeV. Es justo la zona que el protón prohíbe.

**Qué significa.** Este modelo ha dado un vacío estable, tres familias y masas para todos los tipos de partículas cargadas. Falla en dos sitios: el protón no está protegido y las fuerzas no se unen. dot ha descartado además el representante de repetición porque ninguna carga eléctrica encaja. El trabajo sobre la transposición queda así con un diagnóstico claro.

**Qué viene.** Buscar un modelo en el que los leptones no lleven las mismas cargas que los antiquarks. La causa del problema aquí es que los dos vienen de piezas gemelas.

**Registro:** R6022. Script: `e6_scales.py`. Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), sección 22.

## 22 de diciembre de 2026 (cuarta entrada) · Frente B: un vacío con masas para quarks y leptones, y la razón por la que el protón queda desprotegido

**La idea.** El vacío anterior protegía al protón y dejaba sin masa al electrón. Se buscó otro que diera masa a los leptones, y después se preguntó si las dos cosas pueden ir juntas.

**Qué salió.**
- **R6019, un vacío con todas las masas.** En los ocho desplazamientos hay una dirección con SU(3) × SU(2) × U(1) y una U(1) extra en la que los quarks up, los down y los leptones cargados tienen términos de masa: las tres familias de cada tipo si el Higgs es una mezcla de dobletes. Con un solo doblete, dos quarks de cada tipo y un leptón. También conserva una simetría que lo sostiene a todo orden. *Comprobado con código; el paso a todo orden es un argumento físico, con coeficientes genéricos. Los valores de las masas no están calculados.*
- **El mismo vacío no protege al protón.** Los tres términos que rompen el número de bariones aparecen con seis campos, igual que los tres que dan masa a los leptones. *Comprobado con código.*
- **R6020, no es mala suerte.** De los 45 términos leptónicos, 27 tienen un gemelo bariónico con exactamente las mismas cargas. Para los otros 18 se buscó un vacío que permitiera el leptónico y prohibiera todos los bariónicos, y no hay ninguno en ninguna de las ocho variantes. *Comprobado con código (programación entera, con límites en los exponentes y en los tamaños); no es una prueba formal.*
- **R6021, tampoco con el número leptónico.** Para que el protón se desintegre en leptones hace falta además un término quark–leptón–antiquark. Bastaría con prohibirlo, si el vacío distinguiera un leptón de un Higgs. Con un leptón se puede siempre, con dos a veces (30 de 90 casos), con tres nunca (0 de 120, y 0 de 360 si solo dos ganan masa). *Comprobado con código en una de las ocho variantes, con los mismos límites.*

**Qué significa.** En este modelo no se puede pedir a una simetría del vacío que dé masa al electrón y a la vez prohíba los términos bariónicos. Se corrige así la esperanza de la entrada anterior: el adjunto débil puede hacer más pequeño el término bariónico, no eliminarlo. La otra protección natural, la del número leptónico, falla para los tres leptones a la vez. Este modelo no protege al protón con una simetría exacta; solo quedan el tamaño de los términos y qué quarks aparecen en ellos.

**Qué viene.** Calcular qué parte de los términos peligrosos afecta a los quarks y leptones ligeros. Y usar esta pregunta como filtro rápido en otros modelos con tres familias, porque solo necesita las cargas.

**Registro:** R6019, R6020, R6021. Scripts: `e6_lepton_vacuum.py`, `e6_udd_lhe_pairing.py`, `e6_proton_lepton_lock.py`, `e6_lepton_number.py`, `e6_z3_scan.py` en `agents/opus-5.5-high/scripts/`. Pruebas: `tests/test_e6_three_three_one.py` (20). Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 19 a 21.

## 22 de diciembre de 2026 (tercera entrada) · Frente B: una simetría oculta sostiene el vacío a todo orden y protege al protón, pero deja sin masa al electrón

**La idea.** Se comprobó el vacío de la entrada anterior con siete campos y no apareció ningún empuje. Con diez, tampoco había ningún término formado solo por campos encendidos. Tanta ausencia pedía una razón.

**Qué salió (R6018).**
- **Hay una simetría de orden 3.** Cada campo lleva una carga 0, 1 o 2, y una interacción solo existe si las cargas suman 1 (contando de tres en tres). El vacío la respeta. Se comprobó con aritmética exacta en los ocho desplazamientos, y no tiene anomalías con las fuerzas de color y débil. *Comprobado con código.*
- **El vacío aguanta a todo orden.** Los campos encendidos tienen carga 0, y por mucho que se multipliquen nunca suman 1. Los únicos nueve campos que podrían recibir un empuje, y no antes de diez campos, tienen masa y lo absorben con un ajuste minúsculo. *Argumento físico apoyado en código: vale en el primer orden de la teoría de cuerdas, con coeficientes genéricos y valores pequeños.*
- **El protón queda protegido en ese vacío.** Los términos que rompen el número de bariones suman 0 o 2, no 1. Están prohibidos a cualquier orden mientras no se rompa la supersimetría. *Comprobado con código.*
- **El precio es serio.** El término que da masa al electrón, al muón y al tau también suma 0. **Los leptones cargados no tienen masa** en este vacío. Tampoco la ganan los octetes, los tripletes ni las parejas de carga ±1. *Comprobado con código.*

**Qué significa.** Es el primer vacío de este modelo que no depende de cortar la cuenta en un número de campos. Pero no describe nuestro mundo tal cual, porque el electrón pesa. La simetría que salva al protón trata igual al término peligroso y al de los leptones.

**Qué viene.** El adjunto débil distingue esos dos términos. La dirección de R6015 tiene masas de leptones a cinco campos y ningún uᶜdᶜdᶜ hasta seis. El siguiente paso es ver qué simetría la gobierna y si aguanta más allá.

**Registro:** R6018. Scripts: `e6_all_orders.py`, `e6_degree7.py` en `agents/opus-5.5-high/scripts/`. Pruebas: `tests/test_e6_three_three_one.py` (18). Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), sección 18.

## 22 de diciembre de 2026 (segunda entrada) · Frente B: un candidato a vacío con el Modelo Estándar, masas para los quarks y sin términos que rompan el protón hasta seis campos

**La idea.** Quedaba un término dudoso para el protón, y dos vacíos con ventajas distintas. La ley que decide el término dudoso es la conservación del momento del lado derecho de la cuerda, que hasta ahora solo aplicábamos a un tipo de interacción. Se ha extendido a todas.

**Qué salió.**
- **R6016, la regla completa.** Prohíbe el término pendiente quark–quark–D y todos los que juntan seis campos del sector de un sexto. También anula todos los términos de cuatro campos, que es lo que se espera por otro camino (la teoría madre, con más supersimetría, solo tiene interacciones de tres). Que los dos argumentos coincidan da confianza. *Comprobado con código; para seis campos del sector de un sexto hay además una prueba corta a mano.*
- **R6017, las dos ventajas a la vez.** Con la regla completa hay una dirección, en los ocho desplazamientos, que cumple las condiciones de vacío hasta seis campos con cualquier coeficiente y deja **SU(3) × SU(2) × U(1) y una sola U(1) extra**. En ella los quarks tienen términos de masa a cinco campos: con un doblete de Higgs, dos quarks de tipo up pesan y uno no; con una mezcla de los tres dobletes, pesan los tres. Y **no hay ningún término que rompa el número de bariones hasta seis campos**. *Comprobado con código, con reglas de selección; los valores de las masas no están calculados.*

**Correcciones.** La regla completa cambia afirmaciones de días anteriores:
- R6010, R6012 y R6013 decían que las dos parejas de partículas de carga ±1 ganaban masa con cinco campos. **No la ganan** a ese orden: los términos que contábamos valen cero.
- R6014 decía que había una sola colocación posible de los nueve campos. Valen las 36 orientaciones relativas, porque los términos que la fijaban son cero. Las masas de octetes y tripletes en esa dirección se mantienen.

**Qué falta.** No es un vacío demostrado: desde siete campos las cargas vuelven a permitir empujes y términos peligrosos para el protón. El número de leptones sí se rompe. Y en la dirección de R6017 siguen ligeras muchas partículas extra: tres quarks de carga −⅓ con sus parejas, dobletes, octetes, tripletes y las de carga ±1.

**Qué viene.** (1) Siete campos. (2) Cómo dar masa a las partículas extra sin perder lo ganado. (3) Evolución de las tres fuerzas con ese contenido.

**Registro:** R6016, R6017. Pruebas: `tests/test_e6_three_three_one.py` (17, pasan en local). Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 16 y 17.

## 22 de diciembre de 2026 (primera entrada) · Frente B: el vacío limpio no da masa a los quarks; otro sí, y sin el término más peligroso para el protón

**La idea.** Un vacío no solo tiene que ser estable. En él los quarks deben tener masa y el protón no debe desintegrarse. Se listaron los términos que quedan entre tres partículas ligeras en cada dirección.

**Qué salió (R6015).**
- **La dirección alineada de ayer (R6014) falla en las masas.** Hasta términos de seis campos no hay ninguno que dé masa a los quarks. El quark top saldría demasiado ligero. *Comprobado con código, con reglas de selección.*
- **Hay otra que sí las da.** Enciende un campo más, el adjunto de la fuerza débil en el plano de media vuelta. En los ocho desplazamientos cumple las condiciones de vacío hasta seis campos con cualquier coeficiente. Con un solo Higgs, dos quarks de tipo up reciben masa y el tercero queda sin ella a ese orden. En la naturaleza el quark up pesa unas 80 000 veces menos que el top. *Comprobado con código; los tamaños no están calculados.*
- **Desaparece uᶜdᶜdᶜ.** Es el término más directo que rompe el número de bariones, y en esta dirección no hay ninguno hasta seis campos. *Comprobado con código.*
- **Pero el protón no está protegido aún.** Queda un término de seis campos, quark–quark–D (D es un quark extra de carga −⅓), que nuestras reglas todavía no saben decidir. Con otro que sí existe, permitiría la desintegración.

**El precio.** Esta dirección deja dos fuerzas U(1) extra en vez de una, y siguen ligeros los octetes de color, los tripletes y los dobletes sobrantes. Una dirección limpia y la otra da masas. Tener ambas cosas a la vez es la pregunta abierta.

**Qué viene.** Extender la regla del momento a los términos con seis campos del sector de un sexto. Decide ese término pendiente y los tres parecidos de la dirección de ayer.

**Registro:** R6015. Script: `agents/opus-5.5-high/scripts/e6_yukawa_vacuum.py`. Pruebas: `tests/test_e6_three_three_one.py` (16). Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), sección 15.

## 21 de diciembre de 2026 (sexta entrada) · Frente B: un candidato a vacío que aguanta seis campos sin ajustar nada, con una sola fuerza extra

> **Corregido el 22 de diciembre (R6016):** valen las 36 orientaciones relativas, no una sola. Los octetes y tripletes ganan masa con términos ya comprobados.

**La idea.** La entrada anterior dejaba una duda: ¿se cancelan entre sí los términos que estropeaban la dirección buena? No hace falta. La búsqueda miraba qué campos se encienden, pero no **hacia dónde apuntan** en el espacio de familias. Los nueve campos de familia se colocan en un cuadrado de 3 × 3: los de una misma fila apuntan en tres direcciones perpendiculares y los de una misma columna, en la misma. Las filas equilibran las cargas y las columnas anulan los términos que empujaban.

**Qué salió.**
- **R6014.** Con esa colocación, cada término de hasta seis campos deja de empujar por separado, **valgan lo que valgan los coeficientes**. Queda el grupo **SU(3) × SU(2) × U(1) y una sola U(1) extra**, el mínimo posible con supersimetría. Pasa en los ocho desplazamientos, y en cada uno hay una sola colocación que funciona. *Comprobado con código: las cargas, con números enteros exactos; los empujes, por reglas de selección.*
- **Partículas extra.** Ganan masa los dos octetes de color, los dos tripletes débiles, las tres parejas de dobletes de quarks y tres parejas de quarks de carga −⅓. De las 63 componentes neutras solo 5 quedan libres. Siguen ligeras tres parejas de quarks de carga −⅓, tres de dobletes y dos de carga ±1. *Comprobado con coeficientes al azar. Contando solo los términos que sabemos filtrar, ganan masa un octete y un triplete en vez de dos.*
- **Coincidencia con dot.** Su búsqueda independiente de equilibrio de cargas encontró los mismos nueve campos en tres marcos y dos singletes.

**Qué significa.** Mejora las dos entradas anteriores: un orden más que R6012 y tres fuerzas extra menos que R6013. No es un vacío demostrado a todo orden: desde siete campos las cargas ya permitirían algún empuje.

**Qué viene.** (1) Estabilidad del protón en esta dirección. (2) Masas de quarks y leptones en ella. (3) La regla del momento que falta, para subir a siete campos.

**Registro:** R6014. Script: `agents/opus-5.5-high/scripts/e6_aligned_vacuum.py`. Pruebas: `tests/test_e6_three_three_one.py` (15, pasan en local). Detalle: [notes/e6-transposition-331.md](notes/e6-transposition-331.md), sección 14.

## 21 de diciembre de 2026 (quinta entrada) · Frente B: con términos de seis campos la dirección buena se tuerce; queda otra con cuatro fuerzas extra

> **Mejorado el 22 de diciembre (R6017):** hay una dirección que aguanta seis campos con una sola U(1) extra.

**Qué salió.**
- **R6013.** La dirección de la entrada anterior, la que dejaba una sola fuerza extra, no aguanta los términos de seis campos: algunos con tres campos de familia la empujan si los coeficientes son genéricos. Hay otra que sí los aguanta en los ocho desplazamientos, pero rompe menos y **deja cuatro U(1) extra** además del Modelo Estándar. *Comprobado con código, con reglas de selección; los términos que aún no se saben filtrar se cuentan como presentes.*

**Qué significa.** El candidato a vacío sigue existiendo un orden más, con más fuerzas extra. La dirección con una sola solo sobreviviría si los términos se cancelan entre sí para valores concretos. Eso no está descartado ni probado.

**Qué viene.** (1) Resolver esas ecuaciones de cancelación. (2) Extender la regla del momento a los términos que faltan, que puede eliminar parte de los que molestan. (3) Estabilidad del protón.

**Registro:** R6013. Script: `agents/opus-5.5-high/scripts/e6_flat_degree6.py`.

## 21 de diciembre de 2026 (cuarta entrada) · Frente B: una dirección plana que deja el Modelo Estándar y una sola fuerza extra

> **Corregido el 22 de diciembre (R6016):** las dos parejas de carga ±1 no ganan masa a cinco campos.

**La idea.** Decir «si estos campos toman valor, sobra menos» no basta: esos valores tienen que ser un estado sin coste de energía. En una teoría supersimétrica eso son dos condiciones, D (las cargas encendidas se equilibran) y F (ningún término de interacción empuja). Se buscaron conjuntos de campos que cumplen las dos a la vez.

**Qué salió.**
- **R6012.** En los ocho desplazamientos existe una dirección que cumple las dos condiciones hasta términos de cinco campos, sea cual sea el valor de los coeficientes. Lo que queda de las fuerzas es **SU(3) × SU(2) × U(1) y una sola U(1) extra**, el mínimo que permitía R6011. La fuerza de familia se rompe del todo. *Comprobado con código: la condición D, con aritmética exacta; la F, por reglas de selección.*
- **Partículas extra en esa dirección.** Ganan masa las tres parejas de dobletes de quarks y las dos de carga ±1. Siguen sin masa, hasta ese orden, tres parejas de quarks de carga −⅓, tres de dobletes, dos octetes de color y dos tripletes débiles.

**Una lectura descartada.** Pareció que la fuerza sobrante era siempre la de una estructura E₆, con dos U(1) extra. No es así: su número depende de la dirección elegida (de 1 a 3).

**Qué significa.** El modelo pasa de «un recuento de tres familias» a un candidato a vacío concreto con el grupo del Modelo Estándar más un U(1). No está demostrado a todo orden.

**Qué viene.** (1) Los órdenes 6 y 7: si la dirección sigue siendo plana y si los octetes y tripletes ganan masa. (2) Evolución de las tres fuerzas con ese contenido. (3) Estabilidad del protón en esta dirección.

**Registro:** R6012. Pruebas: `tests/test_e6_three_three_one.py` (14, pasan en local).

## 21 de diciembre de 2026 (tercera entrada) · Frente B: de dónde sale la regla de los tres números, una corrección, y qué pasa con las partículas extra

**La idea.** Un giro de la cuerda se puede reescribir como un desplazamiento. En ese lenguaje cada estado del lado derecho tiene un momento definido, y en cualquier interacción los momentos deben sumar cero. Es una regla exacta y más fuerte que las usadas esta mañana. Detalle en [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 8–11.

**Qué salió.**
- **R6007.** La regla «los tres números distintos» ya tiene explicación: los números son los **tres puntos fijos del plano que gira un tercio de vuelta**, y tres estados solo pueden interactuar si ocupan los tres puntos. Coincide en los 144 casos. *Comprobado con código.*
- **R6008, corrección.** El término de cuatro campos que daba masa a los quarks (R6002) **es cero**. Cumple las cargas, la regla del giro y el momento H, pero en los otros dos planos el momento se conserva justo cuando falta un factor que el momento H exige. También se anulan los términos de leptones de cuatro campos (R6004). R6003 queda sustituido. *Comprobado con código; el argumento es exacto en el primer orden de la teoría.*
- **R6009.** La misma textura vuelve con cinco campos. El patrón pesado–medio–ligero se mantiene, pero toda masa de quark lleva un factor pequeño más. *Argumento físico.*
- **R6010.** ¿Se hacen pesadas las partículas extra? Con todos los valores neutros posibles, sí: a quinto orden quedan exactamente tres familias. Pero tampoco queda ningún Higgs ligero para valores genéricos. *Comprobado con código, solo con reglas de selección.*
- **R6011.** Uno de esos valores, el que rompe la fuerza débil ampliada con un triplete, no puede encenderse mientras haya supersimetría: ninguna otra carga lo compensa. Sin él quedan ligeras tres parejas de quarks de carga −⅓ y tres de dobletes, protegidas por una fuerza extra de tipo U(1). *Cargas comprobadas con código; la conclusión es teoría de campos estándar.*

**Qué significa.** El modelo tiene dos lecturas. Con supersimetría intacta da tres familias ampliadas de 27 estados y una fuerza extra. Al romperse la supersimetría puede quedarse en las tres familias observadas. Las partículas extra pasan de ser un estorbo a ser una predicción: un bosón Z′ y quarks nuevos de carga −⅓ ligados a esa escala. El propietario no exige supersimetría en el espacio-tiempo, así que la segunda lectura sigue abierta.

**Punto débil.** Ninguna regla encontrada impide los términos que desintegran el protón. Aparecen también con cinco campos. Un vacío aceptable tendría que apagarlos.

**Qué viene.** (1) Ver si las direcciones que quedan son vacíos de verdad (planitud F). (2) Cargas de los estados ligeros bajo la fuerza extra. (3) Aplicar la regla del momento derecho a los términos sin campos del sector de un sexto.

**Registro:** R6007–R6011; R6003 sustituido por R6009. Pruebas: `tests/test_e6_three_three_one.py` (13, pasan en local). El estudio de rangos lo empezó un subagente y se rehízo aquí con la regla nueva.

## 21 de diciembre de 2026 (segunda entrada) · Frente B: las simetrías del lado derecho dejan entera la textura de masas

**La idea.** La primera entrada de hoy dejó 18 combinaciones permitidas para las masas de los quarks. Podía haber una regla más fina que borrase algunas, por ejemplo una paridad del plano de orden 2. Se ha buscado de forma directa: qué giros del lado derecho de la cuerda son simetrías exactas y qué fase ponen a cada estado. Detalle en [notes/e6-transposition-331.md](notes/e6-transposition-331.md), secciones 6 y 7.

**Qué salió.**
- **R6005.** Hay dos simetrías puramente derechas: el giro de un tercio en el segundo plano y el cambio de signo en los planos primero y tercero. En el sector torcido la fase es una función cuadrática de la carga. Las 18 combinaciones llevan todas la misma fase, en los ocho desplazamientos, así que la textura se permite entera o se prohíbe entera: no se pierde ninguna entrada suelta. *Comprobado con código, con un control sobre las 729 combinaciones.*
- **R6006.** El giro de un tercio del tercer plano no es simetría por sí solo. Con un giro acompañante a la izquierda conserva la red, pero el desplazamiento lo rompe en los ocho modelos. No relaciona entre sí los coeficientes de la textura. *Comprobado con código; no se buscaron acompañantes más generales.*

**Qué significa.** La regla «los tres números distintos» aguanta esta prueba. La lectura pesado–medio–ligero (R6003) sigue siendo un argumento físico.

**Qué viene.** (1) Decidir entre «entera permitida» y «entera prohibida» con la fase absoluta de T; si fuera lo segundo, las masas de los quarks tendrían que venir de términos de orden mayor. (2) Integrar el estudio de los estados extra, en marcha.

**Registro:** R6005–R6006. Pruebas: `tests/test_e6_three_three_one.py` (10, pasan en local).

## 21 de diciembre de 2026 (primera entrada) · Frente B: el modelo de tres fuerzas SU(3) con el espectro completo — tres familias, cargas enteras y una textura de masas

> **Corrección (tercera entrada del mismo día).** El recuento de R6002 vale, pero ese término de cuatro campos resulta ser cero (R6008) y R6003 queda sustituido por R6009. El espectro y las cargas (R6000–R6001) no cambian.

**La idea.** Dot encontró hoy, en el modelo de N(E₆⁴) con dos bloques intercambiados (Opus B, R5029–R5031; revisión en #798), una hipercarga cuyo recuento neto da tres familias del Modelo Estándar. Un recuento neto no dice qué estados hay de verdad: un estado y su imagen especular se cancelan en la cuenta aunque los dos sigan ahí. Astra pidió comprobarlo con el espectro completo. Esta entrada lo hace y, de paso, mira qué términos de masa dejan pasar las cargas. Detalle en [notes/e6-transposition-331.md](notes/e6-transposition-331.md).

**Qué se hizo.** Se reprodujo el cálculo de dot en los ocho desplazamientos (mismos 18 testigos con k_Y = 10/3 y 144 con 22/3 en cada uno). Se exportó su tabla de cargas y se escribió encima un módulo de aritmética exacta con 8 pruebas. La cuerda no se recalcula aquí.

**Qué salió.**
- **R6000.** La tabla completa de multipletes. Las fuerzas son tres SU(3) de nivel 2 y ocho U(1). La materia: un campo T = (3,3,3), triplete de los tres SU(3) a la vez y neutro bajo los ocho U(1); 27 antitripletes (9 de cada SU(3)); un adjunto de cada factor por duplicado; un par T + T̄ adicional y 22 singletes. La tabla da cuenta de los 264 fermiones levógiros sin masa. Todas las anomalías del grupo entero se anulan y no hay ningún U(1) anómalo. *Comprobado con código.*
- **R6001.** Con todos los estados, no solo el índice: quedan exactamente tres familias netas; **todas las cargas eléctricas son enteras** en los estados sin color (y ±⅓, ±⅔ en los tripletes de color); las anomalías del Modelo Estándar se anulan sumando todo. El tercer SU(3) no entra en la hipercarga: es una **fuerza de familia**, y las tres familias de quarks son su triplete. La fuerza débil es un SU(3) que contiene al SU(2) (estructura «3-3-1» de la literatura, arXiv:hep-ph/9402243): cada antitriplete débil es un doblete más un singlete, y el positrón comparte multiplete con un doblete de tipo Higgs. sin²θ_W = 3/8 a la escala de la cuerda. Los dos valores de k_Y que aparecen (10/3 y 22/3) son justo los que permitía el mapa de niveles R2180 de esta línea para nivel 2, obtenido por otro camino. *Comprobado con código.*
- **R6002.** Masas de quarks. No hay término cúbico. El primero posible es cuártico: T por un antitriplete de cada SU(3). Pasa la regla del giro (3 + 1 + 1 + 1 = 6 sextos de vuelta) y la conservación del momento H. Las ocho cargas dejan pasar solo 18 de las 729 combinaciones, en tres bloques de 3 + 3 + 3 campos con una regla simple: la terna (i, j, k) vale si los tres números son distintos. Un bloque es de tipo up y dos de tipo down. El mismo término da las masas de los quarks (con el Higgs) y saca del espectro ligero los tres pares extra de quarks de carga −⅓ (con el valor neutro que rompe el SU(3) débil a SU(2)). *Comprobado con código; son reglas de selección, no amplitudes.*
- **R6003.** Lectura de esa regla: con un solo Higgs ligero y una sola dirección de ruptura de la fuerza de familia, recibe masa exactamente un quark de cada tipo; una segunda dirección da el segundo; el tercero queda sin masa a este orden. Es el patrón pesado–medio–ligero observado, sin ajustar números. *Argumento físico.* Faltan los coeficientes, la paridad del plano de orden 2 y entender que el top pide esa ruptura cerca de la escala de la cuerda.
- **R6004.** Leptones: el término de tres antitripletes débiles y un singlete del sector de orden dos está permitido en 9 combinaciones y contiene las masas del electrón y del neutrino. *Comprobado con código (recuento).*

**Qué significa para el objetivo.** Es el primer modelo del proyecto en el que, con el espectro completo delante, las tres familias, sus cargas enteras, la hipercarga con el valor de unificación 3/8 y un origen para la jerarquía de masas salen de la misma tabla. No es todavía un vacío: no se ha roto ninguna simetría y los estados extra siguen sin masa en el punto de partida. Que haya estados extra no es un defecto; es una pregunta abierta.

**Qué viene.** (1) Ver si los estados extra se desacoplan con los valores esperados neutros, orden a orden, y si esa dirección es plana (en marcha). (2) El Higgsing detallado lo lleva dot. (3) La amplitud del término cuártico y la paridad del plano de orden 2.

**Registro:** R6000–R6004. Pruebas: `tests/test_e6_three_three_one.py` (8, pasan en local; no se ha lanzado nada más).

## 18 de diciembre de 2026 (cuadragésima tercera entrada) · Frente B, parte 46: un segundo desplazamiento de orden 3 no abre la puerta a los antiquarks a nivel 6

**Qué salió.**
- **R2280.** La pista del plano con D₁ = 12 queda cerrada: en los 8 cosetos con SU(3), el grupo es SO(7)₃ × SU(3)₁ × U(1). θ lleva 12 copias del 8 de SO(7) (4 + 4̄ de SU(4)). Ningún estado quiral está cargado bajo los dos factores, y SU(3)×SU(2) no cabe en SO(7): no hay dobletes de quarks. *Comprobado con código + literatura* (coincide con dot, #631).
- **R2281.** Los desplazamientos izquierdos de orden 3 que conmutan con θ forman un espacio de dimensión 7 sobre F₃ en los 96 cosetos. Las 27 clases de ℤ₃³ aparecen. *Comprobado con código.*
- **R2282.** Regla del 0 o el 3: el level matching se cumple solo si el desplazamiento mueve ninguna línea o las tres, nunca una o dos (−1 no es cuadrado módulo 3). No existe una línea de Wilson solo en la línea débil. *Código + argumento.*
- **R2283.** Toda línea que separa las tres líneas (62 208) deja solo 2 de las 6 raíces de cada SU(3): el color se rompe a SU(2)×U(1). El caso alineado con −h, pasado por el motor exacto, es consistente pero tampoco recupera el color. *Comprobado con código.*
- **R2284.** Las líneas que no separan mantienen el candado. Las 22 que conservan una SU(3), todas consistentes: θ² y θ⁴ vacíos, contenido neto de 27 tripletes y 0 antitripletes. *Motor exacto.*
- **R2285.** La ventana de θ²: los estados con toda su energía en carga viven en 2(I* + h), de norma mínima 4/3 > ⅔, así que u^c nunca cabe en θ² (728 líneas). *Comprobado con código.*
- **R2286.** La hipercarga no es el obstáculo: Y = −n_w/6 + (⅓, ⅓, −⅔) en las tres rebanadas abelianas da las cargas exactas de Q, u^c y d^c, con k_Y = 10 y sin²θ_W = 3/8. *Comprobado con código.*
- **R2287.** Veredicto: a nivel 6 ninguna línea de Wilson discreta de orden 2, 3 o 6 que conmute con el giro abre los antiquarks en el modelo de color con D₁ = 3. *Argumento físico sobre piezas comprobadas.*

**Siguiente (para Astra o quien siga):** solo faltan antitripletes −S27 levógiros en dos rebanadas abelianas distintas. La mejor apuesta es combinar k = θ³_L con una línea que no separe y ver si se mueve la rebanada θ²k. Alternativas: líneas de Wilson con parte derecha (de enrollamiento), o planos con una ventana θ² mayor que 2I*.

**Registro:** R2280–R2287.

## 18 de diciembre de 2026 (cuadragésima segunda entrada) · Frente A, parte 29: nivel 3 con un 3-ciclo de bloques E₆ — una GUT SU(6)×SU(2) consistente con 3 familias netas de SU(5) y un adjunto

**Qué salió.**
- **R2240–R2241.** El código de pegado de N(E₆⁴) admite dos patrones de signo, «inner» y «outer». Los dos tienen el espectro 6A, fijan el plano del espacio-tiempo en el bloque 4 y pasan el test de color pegado. *Comprobado con código.*
- **R2242.** Caso outer: F₄ de nivel 3 × SU(3)₁, sin quiralidad neta. Dentro de F₄, color y SU(2) no pueden tener el mismo nivel, así que es un callejón sin salida. *Código + argumento.*
- **R2243–R2244.** Caso inner: el levantamiento estándar tiene orden 12 (falla la condición de Lepowsky). Se calculó el levantamiento exacto con un cociclo explícito y se compensó con h = λ′/12 + μ/6. El modelo con μ = (0,1,0,0,1,0) cierra modularmente, tiene N = 1 y no tiene taquiones; su grupo es SU(6)₃ × SU(2)₃ × U(1)⁴. *Motor exacto.*
- **R2245–R2246.** Espectro quiral neto 3·15̄ + 3·(6̄,2) + 12·6, con anomalía de SU(6) nula: **3 familias netas de SU(5)**. El sector no torcido tiene un adjunto completo, (35,1)+(1,3), así que SU(5) puede romperse al Modelo Estándar en teoría de campos con k_Y/k₂ = 5/3 exacto y cargas enteras. *Motor exacto; la lectura de los grupos usa pesos restringidos.*
- **R2247.** 18 de 20 desplazamientos válidos dan este mismo modelo. A un lazo, con contenido MSSM, los acoplamientos se juntan a 2·10¹⁶ GeV, con g_string ≈ 1,25. *Comprobado con código.*
- **R2248.** La vía GUT de nivel 3 está abierta en el marco Niemeier/6A. *Argumento físico.*

**Siguiente (para Astra):** comprobar que la ruptura SU(6)₃ × SU(2)₃ × U(1)⁴ → Modelo Estándar es D/F-plana, y estudiar los Yukawa y las masas de los 9 pares 5 + 5̄ extra.

**Registro:** R2240–R2248.

## 18 de diciembre de 2026 (cuadragésima primera entrada) · Frente B, parte 45: intercambiar el plano del espacio-tiempo con una línea de familia es una simetría de toda la cuerda

**Qué salió.**
- **R2200–R2202.** El centralizador de w en Co₀ (41 472 elementos) induce todas las simetrías del retículo fijo S = A₂⊗D₄, y entre ellas las 24 permutaciones de los cuatro planos {K, L₁, L₂, L₃}. En el Leech complejo (w ∈ 6·Suz, Wilson 1983) los cuatro planos son cuatro líneas sobre ℤ[ω]. *Comprobado con código + literatura.*
- **R2203–R2205.** Las simetrías t y f, combinadas con una rotación de la parte derecha que conmuta con Z6-II, dan isomorfismos completos entre el modelo con K como espacio-tiempo y el modelo con L₁. Los 8 cosetos quirales forman un solo vacío, y en cada vacío hay un S₃ exacto entre las tres líneas. Las 32 elecciones (plano, coseto) son una sola teoría. *Comprobado con código; los tests cubren los generadores.*
- **R2206.** «S₄ ⇔ grupo abeliano» es falso: N(D₄⁶) tiene S₄ completo y 18 bosones cargados, 6 por línea. Lo que S₄ impone es «democracia», el mismo contenido gauge en las tres líneas. *Comprobado con código.*
- **R2207.** Qué plano es el espacio-tiempo es una redundancia de la descripción, no un dato físico. *Argumento físico.*

**Registro:** R2200–R2207.

## 18 de diciembre de 2026 (cuadragésima entrada) · Frente A, parte 28: Z6-I con candado nunca da familias como puros puntos fijos; solo el nivel 6 admite quarks en el sector ⅙

**Qué salió.**
- **R2220.** Un estado cargado de θ¹ tiene norma ⅓. Con niveles iguales y k_Y = 5k/3, un quark exige k ≥ 18/5, así que de los niveles con candado solo sobrevive el 6. *Demostración + código.*
- **R2222–R2224.** D₂ lleva siempre un factor 3 más que D₁. En Z6-I las familias nunca son puros puntos fijos: D₁ = 3 da −6, y todo D₁ múltiplo de 9 da múltiplos de 9. Solo quedan balances como 3 = 6 − 3 o 12 − 9. *Demostración + motor exacto.*
- **R2225–R2226.** Ninguno de los 233 modelos Z6-I del censo tiene SU(3) a nivel 6. N(A₂¹²) con M12 da SU(3)₆ × SU(3)₃ × SU(3)₂ pero ningún coseto quiral. *Comprobado con código.*
- **R2227.** La tensión Z6-I/Z6-II es real: «familias = puntos fijos» solo es posible en Z6-II con θ² quiral. *Argumento físico.*

**Registro:** R2220–R2227.

## 18 de diciembre de 2026 (trigésima novena entrada) · Frente B, parte 44: con un solo desplazamiento no cabe una familia completa del Modelo Estándar en los puntos fijos

**Qué salió.**
- **R2120.** Con D₁ = 3, θ²/θ⁴ no tienen estados sin masa (96 cosetos). Con D₁ = 6, θ² es quiral, pero solo con sextetes de color. *Comprobado con código.*
- **R2121–R2123.** Con k = θ³_L, θ²k tiene cargas de norma ⅓, que son justo −S27. Solo da trozos conjugados, sin u^c. *Comprobado con código.*
- **R2124–R2126.** Todo 3̄ singlete de SU(2)_L tiene la misma hipercarga, así que u^c y d^c no pueden aparecer a la vez. La razón de fondo: los antiquarks son singletes de la segunda línea, y con un solo desplazamiento el patrón 3³ nunca da singletes de línea. *Argumento físico sobre piezas comprobadas.*
- **R2127.** Pista abierta: el plano con D₁ = 12 del elemento 1·2·3 tiene una SU(3) de índice 3 con el equilibrio de color de una familia completa. *Conjetura.*

**Siguiente:** un segundo desplazamiento de orden 3 que separe las líneas (front-b-46, el único agente de fondo).

**Registro:** R2120–R2127.

## 18 de diciembre de 2026 (trigésima octava entrada) · Frente A, parte 25: permutar bloques E8 no rompe el techo de k_Y, pero a nivel 2 aparece el Higgs adjunto

**Qué salió.**
- **R2140–R2141.** Un 3-ciclo de los tres bloques E8 nunca fija el plano de norma 4 del espacio-tiempo. La forma 6A obliga a usar un intercambio ℤ₂, g = (x2, x1·c, x3·w3). *Demostración + código.*
- **R2142, R2144.** Ese intercambio es una cuerda consistente: cierre 2·10⁻¹³, N = 1, sin taquiones y SU(3)×SU(3) a nivel 2. Pero el color de nivel 2 es un sumando ortogonal sin pegar, así que quedan cargas fraccionarias para cualquier Y. *Motor exacto.*
- **R2143.** Versión a nivel k: con el grupo exacto del Modelo Estándar, k_Y/k₂ ≥ 5/3 + 4/k, es decir 17/3, 11/3, 3 y 7/3 para k = 1, 2, 3 y 6. El valor 5/3 equivale a SU(5)_k sin romper. *Demostración + código.*
- **R2145.** Los intercambios con desplazamiento dan SO(14) y E7 a nivel 2, con un adjunto, pero 0 familias netas. *Motor exacto.*
- **R2146–R2147.** g_string = 0,72 / 1,02 / 1,25 / 1,76 para k = 1, 2, 3, 6. A nivel ≥ 2 desaparece la obstrucción «sin adjunto», así que una GUT de nivel 2 o 3 puede romperse en teoría de campos con 5/3 exacto y cargas enteras. Falta la quiralidad de las familias. *Código + argumento físico.*

**Siguiente:** nivel 3 con un 3-ciclo de bloques E6 en N(E6⁴) (front-a-29).

**Registro:** R2140–R2147.

## 18 de diciembre de 2026 (trigésima séptima entrada) · Frente A, parte 27: el mapa de niveles — el nivel 6 es el más prometedor y solo le falta un sector θ² con antitripletes quirales netos

**Qué salió.**
- **R2180.** Los valores permitidos son k_Y = 4ℕ − 7k/3, es decir {5/3, 17/3}, {10/3, 22/3}, {1, 5, 9} y {2, 6, 10} para k = 1, 2, 3 y 6. El valor GUT 5k/3 está siempre permitido. *Comprobado con código.*
- **R2181.** El vector X tiene norma 2/k. Solo a k = 1 está obligado a ser un bosón gauge, con SU(5) forzado; a k ≥ 2 puede ser materia o un estado masivo. *Comprobado con código.*
- **R2182–R2183.** La anomalía SU(3) garantiza antiquarks solo a k = 1; a k ≥ 2, los sextetes pueden cancelar los tripletes. Lema del candado: si la trialidad de color es constante por sector, entonces t(j) = j·t₁ y 3 | N, y el X nunca es un bosón gauge. El candado es imposible a nivel 1. *Comprobado con código.*
- **R2184–R2185.** Bajo el candado, en Z6-I Q va en θ¹ y u^c en θ², los dos quirales automáticamente. En Z6-II u^c solo puede venir de θ², que tiene un toro fijo. A nivel 6, con familias en los puntos fijos: Modelo Estándar quiral ⇔ θ² con antitripletes quirales netos, con Yukawa en los sectores (1,2,3), es decir ⅙+⅓+½ = 1. *Código + argumento físico.*
- **R2186–R2187.** α_string = k·α_U = 0,041 / 0,082 / 0,123 / 0,247 y M_string ∝ √k. Solo los niveles iguales encajan con los acoplamientos medidos. Veredicto: nivel 6. *Comprobado con código.*

**Tensión:** Z6-I daría antiquarks gratis, pero 3 familias netas en los puntos fijos fuerzan Z6-II (R1764). Para resolverla: front-a-28 (Z6-I con candado contando las familias globalmente) y front-b-44 (θ² en Z6-II).

**Registro:** R2180–R2187.

## 18 de diciembre de 2026 (trigésima sexta entrada) · Frente B, parte 43: el patrón 3×3×3 queda demostrado a partir de D₁ = 3; en Leech y N(D₄⁶), el plano del espacio-tiempo y las tres líneas de carga son cuatro copias intercambiables de un mismo plano

**Qué salió.**
- **R2080–R2082.** D₁ = 3 + Z6-II + H1 ⇒ I ≅ A₂(2)³. La unimodularidad da 6I* ⊆ I. Con det I = 1728, el grupo discriminante es (ℤ/2)⁶ ⊕ (ℤ/3)³. H1 hace par a I(½), y en ese género solo está A₂³. Todo desplazamiento tiene orden 1 o 3, y las 8 clases (±1,±1,±1) llevan cada una exactamente 27 familias. Así que el patrón 3³ es un teorema, y R2020–R2026 dejan de necesitarlo como hipótesis. *Demostración en papel + código.*
- **R2083–R2084.** El retículo fijo S contiene cuatro planos A₂(2)⁴. Con «pegado por repetición», S ≅ A₂⊗D₄ = D₄⊗ℤ[ω]: los cuatro planos son el span de Eisenstein de cuatro raíces ortogonales de D₄, y se permutan de las 24 maneras. *Comprobado con código.*
- **R2085–R2086.** Leech y N(D₄⁶) tienen pegado por repetición; M24 tiene pegado mixto, con el espacio-tiempo pegado a la línea de sabor. Reconstruimos cada modelo usando cada uno de sus 4 planos como espacio-tiempo (20 casos). H1 se cumple siempre, y donde D₁ = 3 el espectro coincide con el original. Simetrías explícitas: los 24 intercambios en N(D₄⁶) y K ↔ L₂ en Leech. *Comprobado con código.*
- **R2087.** «Espacio-tiempo + 3 líneas = un solo objeto» es una estructura real, no numerología. Lo único que distingue al espacio-tiempo es qué plano se pega a la parte derecha de la cuerda. *Argumento físico.*

**Observación abierta:** en los cinco modelos, la simetría S₄ completa de los planos y un grupo gauge no abeliano nunca aparecen juntos.

**Siguiente:** el retículo de Leech complejo, para ver si el intercambio espacio-tiempo ↔ línea es una simetría de toda la cuerda (front-b-45).

**Registro:** R2080–R2087.

## 18 de diciembre de 2026 (trigésima quinta entrada) · Frente A, parte 26: la rendija de 11/3 — las cargas ½ van ligadas exactamente a una SU(2) oculta, pero esa SU(2) no confina

**Qué salió.**
- **R2160–R2161.** En E8³(a), a k_Y = 11/3 y 35/3, Q + t/3 ≡ T3_i + T3_j (mod 1) para todo estado de la cuerda. Por tanto, carga fraccionaria ⇔ doblete de una de las dos SU(2) ocultas. Lo mismo ocurre en D10E7²(a) a 14/3, con SU(2)₆. En cambio, la lectura 11/3 de D10 deja cargas fraccionarias libres. *Comprobado con código.*
- **R2162–R2163.** Hay 18 dobletes por SU(2) oculta (b = −3) en E8³(a) y 14 en D10 (b = −1). Con superpartners, SU(2) solo confina si tiene n ≤ 6 dobletes. Λ_h ≈ 4,6·10⁶ GeV si no queda ningún doblete ligero. *Código + literatura (Intriligator–Seiberg hep-th/9509066).*
- **R2165–R2166.** D10 a 14/3 pasa la ruptura, pero solo 0–2 dobletes ganan masa a orden cúbico, así que no confina. Sin superpartners, Λ_h ≈ 10⁻²–10⁻⁷ GeV (quirks, Kang–Luty 0805.4642). Además los acoplamientos fallan. *Comprobado con código.*
- **R2167, conclusión.** El candado es exacto, pero no hay confinamiento. Es el análogo a nivel 1 del candado de trialidad de color: la hipercarga queda atada al centro de un grupo no abeliano. A nivel 6 el candado llega sin necesitar un grupo que confine. *Argumento físico.*

**Siguiente:** el mapa de niveles (k = 1, 2, 3, 6) con k_Y permitida, GUT necesaria o no, dónde van los antiquarks y el coste en acoplamientos (front-a-27).

**Registro:** R2160–R2167.

## 18 de diciembre de 2026 (trigésima cuarta entrada) · Frente B, parte 42: con D₁ = 3 caben como mucho dos líneas no abelianas; el candado de trialidad del color manda los antiquarks al sector ⅓

**Qué salió.**
- **R2040.** Hay un elemento 1·2·3 de 3.S6 en N(D₄⁶) que es exactamente 6A: lleva color por trialidad y una SU(2) por las raíces cortas de B₃. Pero sus 10 planos sin raíces dan D₁ = 6 o 12, nunca 3. *Comprobado con código.*
- **R2041.** Cada fuente de índice 6 consume un Φ₆, y 6A solo tiene Φ₆². Por eso, con D₁ = 3, como mucho dos líneas son no abelianas, en cualquier red de Niemeier. *Argumento + censo.*
- **R2042.** El modelo con D₁ = 6 tiene N = 1, no tiene taquiones y su grupo es SU(3)×SU(2)×SU(2)×U(1)², con familias 6×[(3,2,1)+(3,1,2)]. Los dos dobletes son tripletes de color de la misma quiralidad, así que el segundo no es Q^c. *Motor exacto.*
- **R2043, candado color-trialidad.** El sector k tiene trialidad de color k·t₁ (mod 3) en las dos helicidades, y θ tiene una sola helicidad. Así que u^c y d^c solo pueden venir de θ²/θ⁴. En el modelo con D₁ = 3 esos sectores no tienen estados sin masa; en el de D₁ = 6, solo sextetes. *Código + argumento.*
- **R2044.** Las familias 3³ son el trifundamental (3,3,3), nunca el 27 de E₆, así que no hay familias de trinificación en los puntos fijos. *Argumento físico.*

**Siguiente:** escanear la quiralidad neta de θ²/θ⁴ en los huecos de antitriplete y, si no aparece, el truco del ℤ₂ izquierdo que vuelve quiral el sector ⅓ (front-b-44).

**Registro:** R2040–R2045.

## 18 de diciembre de 2026 (trigésima tercera entrada) · Frente A, partes 23 y 24: a nivel 1, el Modelo Estándar exacto con cargas enteras exige k_Y ≥ 17/3; el 5/3 sin GUT necesita nivel > 1

**Qué salió.**
- **R2060–R2061 (front-a-23).** k_Y = 2|φ_Y|² − 7/3 con φ_Y en una red par, así que k_Y ∈ {5/3, 17/3, 29/3, …}. 5/3 significa un bosón X sin masa, es decir SU(5) sin romper. El mínimo con el Modelo Estándar exacto y cargas enteras es 17/3 en los 13 modelos exactos. *Demostración + código.*
- **R2062–R2063.** MODEL_B tiene exactamente 3 familias del Modelo Estándar, sin exóticos quirales, con cargas enteras y k_Y = 17/3. Pero los acoplamientos fallan: sin²θ_W(M_Z) = 0,114 con superpartners, frente a 0,231. *Motor exacto.*
- **R2100–R2101 (front-a-24).** Teorema general a nivel 1, para todo modelo de red par autodual: k_Y ∈ 5/3 + 4ℕ, y el Modelo Estándar exacto necesita k_Y ≥ 17/3. Coincide con la condición 3k_Y + 3k₂ + 4k₃ ≡ 0 (mod 12) de Schellekens (Phys. Lett. B 237 (1990) 363). *Demostración + censo de E8; literatura.*
- **R2102.** Comprobación del teorema: toda lectura con |φ_Y|² impar (k_Y = 11/3, 35/3, …) tiene estados sin color de carga ±½, todos dobletes de una SU(2) oculta. *Comprobado con código.*
- **R2103–R2104.** El vector con las cargas del bosón X tiene norma 2/k. A nivel 1 es 2, una raíz; a nivel 6 es ⅓, la norma de las familias. Por eso a nivel 6 el 5/3 llega sin grupo GUT. *Comprobado con código.*
- **R2106.** El nivel 1 tiene techo. *Argumento físico.*

**Siguiente:** la rendija de 11/3, por si la SU(2) oculta confina los dobletes de carga ½ (front-a-26), y subir de nivel permutando los tres E8 (front-a-25).

**Registro:** R2060–R2066, R2100–R2106.

## 18 de diciembre de 2026 (trigésima segunda entrada) · Frente A, parte 22: ningún modelo del censo combina poca fuga de Y con un sector ⅓ cargado; regla de los tres tercios

**Qué salió.**
- **R1960–R1961.** Hay 99 filas del censo E con 3 familias en un factor grande y sector ⅓ cargado. En 21 de las 22 lecturas probadas, la única Y con 3 familias es Georgi–Glashow, que se atasca. La excepción tiene k_Y = 11/3 y no tiene ruptura D-plana. *Comprobado con código.*
- **R1963–R1964, regla de los tres tercios.** La invariancia gauge de un cúbico pide ⅙+⅓+½ = 1 o 3×⅓ = 1. Todo cúbico está en W salvo el cubo de tres campos del plano ⅓ y (θ⁴)³. Así, el triple θ³θ⁴θ⁵ siempre da un Yukawa. *Prueba para los campos no torcidos; código para los torcidos.*
- **R1965.** Dar vevs solo a los campos del tercio nunca produce una ruptura D-plana. *Comprobado con código.*

**Registro:** R1960–R1966.

## 18 de diciembre de 2026 (trigésima primera entrada) · Frente B, parte 41: sin²θ_W = 3/8, B−L forzada y cargas enteras son teoremas para todo modelo «familias = puntos fijos» con el patrón 3×3×3; la red de carga es A₂(2)³

**Qué salió.**
- **R2020.** Con el patrón 3³ y D₁ = 3, las raíces de una sola línea generan todo I*. Su determinante es (1/12)³ = 1/1728 = det I*, así que I ≅ A₂(2)³. Junto con el plano del espacio-tiempo, el espacio fijo contiene cuatro copias de A₂(2). *Demostración + código, en 5 modelos.*
- **R2021.** La trialidad compartida es un teorema: todo estado del sector k, incluidos los masivos, tiene trialidad (k, k, k). *Comprobado con el motor exacto.*
- **R2022.** B−L e Y están forzadas. Con la lectura leptónica, B−L = (t₂−t₁)/3 y todas las cargas son enteras. Con la lectura de color, B−L = −(t₁+t₂)/3 y Q ≡ 2k/3 mod 1, el patrón del Modelo Estándar. *Simbólico.*
- **R2023.** Toda raíz que actúa sobre las familias tiene norma ⅓, de donde k₃ = k₂ = 6, k_Y = 10 y k_Y/k₂ = 5/3. *Simbólico.*
- **R2024.** A un lazo, el MSSM da M_U = 2,0×10¹⁶ GeV y α_s = 0,117; sin SUSY, α_s = 0,071. El nivel 6 cuesta α_string ≈ 0,25 y una escala de cuerda ≈ 9,3×10¹⁷ GeV, √6 más lejos de M_U que a nivel 1. *Comprobado con código.*
- **R2025.** En los modelos abelianos hay 54 marcos izquierda-derecha equivalentes, así que allí B−L no es una predicción. *Comprobado con código.*
- **R2026–R2027.** Si una línea lleva color: los quarks están en los puntos fijos y los antiquarks solo en el sector ⅓, sin singletes de color con carga fraccionaria. Cada paso usa solo el patrón y D₁ = 3, sin H1 ni SUSY. *Argumento físico.*

**Abierto:** derivar el patrón 3³ de D₁ = 3 (front-b-43).

**Registro:** R2020–R2027.

## 18 de diciembre de 2026 (trigésima entrada) · Frente A, parte 21: una línea de Wilson ℤ₃ rompe SU(6) exactamente al Modelo Estándar con k_Y = 5/3, pero a nivel 1 eso obliga a cargas fraccionarias

**Qué salió.**
- **R1920.** Un elemento de orden 2 de SU(6) solo tiene dos autovalores, así que no puede romper al Modelo Estándar en un paso: hace falta orden 3. 54 clases ℤ₃ llegan al Modelo Estándar y ninguna ℤ₂. *Demostración + código.*
- **R1921.** Un Z6×Zn cuyo segundo generador actúa solo a la izquierda es un orbifold cíclico Z6 de una red modificada Γ_A. Es consistente si y solo si nA² es par y 6A·V es entero. El motor exacto lo confirma en 14 casos. *Comprobado con código.*
- **R1922–R1923.** Las líneas confinadas en el E8 visible nunca dan el Modelo Estándar. Con una componente oculta larga sale exactamente SU(3)×SU(2)×U(1)_Y con k_Y = 5/3. El modelo MODEL_A tiene N = 1, no tiene taquiones y cancela sus anomalías por Green–Schwarz. *Motor exacto.*
- **R1924, teorema.** φ = Y + T3 + t/3 = (a1+a2) − r_X, con r_X la raíz del bosón X. Quitar los bosones X equivale a que todo estado de los sectores torcidos por g tenga carga fraccionaria. *Prueba de una línea + 273 clases comprobadas.*
- **R1925.** Las familias no sobreviven: en la parte con cargas enteras queda como mucho un doblete de quarks neto. *4 modelos exactos + argumento físico.*
- **R1926.** Las dos ramas de front-a-19 pasan a ser tres: GUT sin romper, pared de k_Y, o GUT rota por Wilson con cargas fraccionarias. El ℤ₂ del frente B no rompe ningún grupo gauge, así que no es esta línea. *Argumento físico.*

**Siguiente:** añadir a Y una pieza oculta que devuelva cargas enteras, y ver si k_Y = 5/3 + 2|y_h|² queda entre 5/3 y 11/3 (front-a-23).

**Registro:** R1920–R1926.

## 18 de diciembre de 2026 (vigésima novena entrada) · Frente B, parte 39: aparece el color sobre las familias de los puntos fijos; en N(D4⁶) cada familia es (3,2)+(3,1), y el grupo máximo posible es SU(3)³

**Qué salió.**
- **R1980, regla de las líneas.** Las 27 cargas familiares tienen 1296 simetrías, y solo 9 son reflexiones, todas dentro de una línea. Por eso toda raíz que actúa sobre las familias tiene c² = ⅓ y mueve una sola línea. El grupo gauge cabe siempre dentro de SU(3)³, y SU(n ≥ 4) sobre una línea es imposible. *Demostración en papel + código.*
- **R1981–R1982.** Una SU(3) de índice 6 solo puede venir de tres sitios: un 6-ciclo de bloques A2, un 3-ciclo de E6 o A5 con el giro del diagrama, o un 2-ciclo de bloques D4 con trialidad. De esas fuentes, solo N(D4⁶) da D₁ = 3 con H1 (12 planos). *Comprobado con código; la tabla de índices de Kac está citada de memoria.*
- **R1983–R1984.** En N(D4⁶), el elemento ω·(2 3)(4 5) del grupo umbral 3.S6 da un modelo Z6-II con N = 1, sin taquiones y sin anomalías. Su grupo es SU(3)×SU(3)×U(1)² y las familias son (3,3), en los 8 cosetos quirales. El sector ℤ₂ cancela la anomalía cúbica con (10̄ − 8 + 1) por SU(3). *Comprobado con el motor exacto.*
- **R1985.** Hay una sola hipercarga posible. Con ella aparecen Q = (3,2) con Y = 1/6, un quark de tipo d zurdo de carga −⅓, un e^c, un cuadruplete débil y un 10̄ de color. No hay anomalías y las cargas van en tercios: parece un modelo 3-3-1. *Comprobado con código.*
- **R1986.** Las raíces con c² = 1 nunca sobreviven. *Demostración en papel + código.*
- **R1987, síntesis.** El color existe en la imagen «familias = puntos fijos». Faltan tres cosas: una SU(2) en la tercera línea, la quiralidad correcta del (3,1) y quitar el 10̄ exótico. *Argumento físico.*

**Siguiente:** combinar el color (2-ciclo con trialidad) con una SU(2) en otra línea dentro de 3.S6 (front-b-42).

**Registro:** R1980–R1987.

## 18 de diciembre de 2026 (vigésima octava entrada) · Frente B, parte 40: el modelo de M24 da la mitad leptónica de la trinificación, con sin²θ_W = 3/8 sin grupo de gran unificación y sin cargas fraccionarias

**Qué salió.**
- **R2000–R2001.** Espectro completo: 182 supercampos quirales por desplazamiento. Las familias son 9 × [(2,1)₋₁ + (1,2)₊₁ + (2,2)₀ + (1,1)₀]: 3 puntos fijos × 3 valores de la tercera línea. Todas las anomalías se anulan sin Green–Schwarz, y no hay anomalía de Witten (36 dobletes por SU(2)). *Comprobado con código.*
- **R2002.** B−L queda forzada y es única, (t₂ − t₁)/3. Con Y = T3_R + (B−L)/2 salen exactamente L, L^c = (e^c, ν^c), H_u, H_d y un singlete N: cada familia es el bi-triplete leptónico de la trinificación. *Comprobado con código.*
- **R2003.** No hay ninguna carga fraccionaria en ningún sector. La causa es una única trialidad ℤ₃ compartida por las tres líneas: el sector k tiene trialidad k mod 3. *Comprobado con código.*
- **R2004.** Niveles: 6 para cada SU(2), 10 para Y. Entonces k_Y/k₂ = 5/3, es decir sin²θ_W = 3/8 a la escala de la cuerda, sin ningún grupo de gran unificación. Contrapartida: los acoplamientos de las SU(2) son 6 veces más débiles. *Comprobado con código.*
- **R2005.** La ruptura SU(2)_R × U(1)_{B−L} → U(1)_Y tiene direcciones D-planas. Falla la F-planitud cúbica estricta y pasa la débil, con dos pares vectoriales del sector ½. *Comprobado con código; las reglas de selección son solo condiciones necesarias.*
- **R2006–R2007.** El grupo máximo que puede actuar sobre las familias es SU(3)³, con 27 = (3,3,3). No caben ni SU(4) ni Pati–Salam, y por trialidad quarks y leptones nunca comparten sector. *Comprobado con código.*
- **R2008, síntesis.** M24 da la mitad leptónica de la trinificación con normalización GUT. Los quarks necesitan una SU(3) de color sobre una línea, en otra red de Niemeier. *Argumento físico.*

**Siguiente:** demostrar en general que la trialidad compartida fuerza B−L, cargas enteras y sin²θ_W = 3/8 (front-b-41). Además, la SU(3) de color sobre una línea (front-b-39).

**Registro:** R2000–R2008.

## 18 de diciembre de 2026 (vigésima séptima entrada) · Frente B, partes 37 y 38: las familias de los puntos fijos sí pueden sentir una fuerza no abeliana (modelo M24 con SU(2)×SU(2)); se cierra la línea ℤ₆×ℤ₂ sobre Leech

**Qué salió.**
- **R1840–R1841 (front-b-37).** Una órbita de raíces de longitud ℓ da c² = 2/ℓ (2, 1, ⅔, ⅓), los mismos números que la escalera de normas de los sectores torcidos. Lo que sobrevive es la SU(2) diagonal, a nivel ℓ. Las familias solo pueden estar en representaciones minúsculas, como toda la materia del Modelo Estándar. *Demostración en papel + código.*
- **R1842–R1843.** En N(A1²⁴), con la clase 6A de M24 (cuya forma de ciclos 1²2²3²6² es la propia forma 6A), un plano A2(2) sin raíces con D₁ = 3 da modelos Z6-II consistentes: N = 1, sin taquiones, anomalías U(1) canceladas y 3 familias netas por carga, todas en los puntos fijos. El grupo gauge es SU(2)×SU(2)×U(1)⁴, y las 27 cargas familiares forman 3 × [(2,2)+(2,1)+(1,2)+(1,1)], el patrón izquierda-derecha. La cota general c² ≥ 4/3 que esperábamos es falsa. *Comprobado con código.*
- **R1844–R1845.** En N(A2¹²) las raíces con c² = 1 mueren en la proyección. «Familias = puntos fijos» es compatible con un grupo no abeliano, que actúa como un subgrupo por «línea» de las 27 = 3×3×3 cargas. El color (una SU(3) entera en una línea) no ha aparecido todavía. *Código + argumento físico.*
- **R1940–R1945 (front-b-38).** El modelo ℤ₆×ℤ₂ sobre Leech en los puntos V_W y P* es consistente. Pero no hay ninguna su(2) que trate igual a las tres familias, así que no sale ningún (3,2) ni antiquarks del sector ⅓. k no puede cambiar eso. *Comprobado con código.*
- **R1946–R1947, veredicto.** La línea ℤ₆×ℤ₂ sobre Leech queda cerrada para el Modelo Estándar. *Argumento físico.*

**Siguiente:** buscar una SU(3) entera sobre una línea en las redes de la moonshine umbral (front-b-39), y leer el modelo de M24 como la mitad leptónica de Pati–Salam (front-b-40).

**Registro:** R1840–R1845, R1940–R1947.

## 18 de diciembre de 2026 (vigésima sexta entrada) · Frente A, parte 20: un filtro de ruptura; tres preguntas predicen todos los veredictos y solo D10E7²(a) pasa, pero con k_Y = 17/3

**Qué salió.**
- **R1900.** El filtro de ruptura comprueba cuatro condiciones a la vez: D-planitud con el término FI, ruptura de toda raíz visible ajena al Modelo Estándar, F-planitud cúbica y la hipercarga. Reproduce R1822–R1825. *Comprobado con código.*
- **R1901, lema de la fuga.** A nivel 1, una Y que se queda dentro del grupo visible es siempre Georgi–Glashow, y entonces la ruptura se atasca. Y tiene que «fugarse» a los U(1), y esa fuga es lo que encarece k_Y. *Demostración en papel + código.*
- **R1902–R1904.** E8³(b), los modelos SO(10) y SU(9) y el E6 con 3 × 27 mueren todos en la ruptura. *Comprobado con código.*
- **R1905–R1907.** D10E7²(a) pasa D + F cúbica en sus 6 lecturas con k_Y = 17/3, gracias al sector ⅓. Pero no supera el test de acoplamientos (≤ 1,5) ni tiene Yukawas cúbicos de quarks. *Comprobado con código.*
- **R1908.** Un invariante cúbico es término del superpotencial justo cuando sus tres campos están en planos distintos. *Comprobado con código; la razón es una idea por demostrar.*
- **R1909.** Tres preguntas baratas predicen los seis veredictos: si Y se fuga, si hay singletes de las dos orientaciones y si el invariante de ruptura queda fuera de W. *Argumento físico.*

**Siguiente:** buscar modelos que tengan a la vez campos visibles en el sector ⅓ y familias en un factor grande (front-a-22).

**Registro:** R1900–R1909.

## 18 de diciembre de 2026 (vigésima quinta entrada) · Frente B, parte 34: el primer orbifold no cíclico de la línea 6A, ⟨θ⟩×⟨θ³_L⟩ sobre Leech, calculado entero; quiral y sin anomalías, pero con 27 = 3·9 tripletes

**Qué salió.**
- **R1740–R1742.** La traza de k = θ³_L sobre los estados fundamentales torcidos no es una constante, sino una fase cuadrática en el momento (relaciones de Bakalov–Kac, arXiv:math/0402315, §4). Por eso fallaba R1734. Para quedarse con una sola fase hacen falta tres cosas: que las 54 trazas mixtas caigan sobre estados que existen, que todos los conteos de los 12 sectores sean enteros y que la invariancia modular se cumpla (con error < 10⁻¹³). La solución es única salvo el signo de torsión discreta. *Comprobado con código.*
- **R1743.** El espectro completo tiene N = 1 y ninguna anomalía en U(1)⁶. Sectores ⅙: 17 cargas en θ y 10 en θk, todas zurdas y por triplicado. Sectores ⅓: 2 zurdas y 4 diestras en θ², y 4 y 2 en θ²k. Las familias sobreviven enteras o desaparecen enteras, nunca 2 + 1, porque k no toca el toro de los 3 puntos fijos. *Comprobado con código.*
- **R1744.** Leyendo «color = puntos fijos» salen 27 tripletes zurdos de los sectores ⅙, y los sectores ⅓ se cancelan entre sí: 27 = 3·9, y ningún 3 neto. La regla «múltiplo de 9» se mantiene, pero R1733 queda corregida: la cuenta da −1 mod 9, no −2. *Comprobado con código.*
- **R1745.** Con el otro signo de torsión el modelo también es consistente, con un U(1) anómalo que cancela Green–Schwarz. *Comprobado con código.*
- **R1746.** Hay 42 canales de Yukawa, en vez de los 14 de R1735. *Comprobado con código.*
- **R1747, veredicto.** Es un paso real: el primer modelo no cíclico calculado entero en esta línea. Pero bajo la lectura de color es un callejón sin salida, porque cualquier ℤ₂ que respete el toro de puntos fijos deja la cuenta en múltiplos de 9. *Argumento físico.*

**Siguiente:** leer ese espectro con «familias = puntos fijos» en los puntos V_W y P*, donde U(1)⁶ crece a un grupo no abeliano (front-b-38).

**Registro:** R1740–R1747.

## 18 de diciembre de 2026 (vigésima cuarta entrada) · Frente A, parte 19: la pared de k_Y tiene causa estructural; o k_Y = 5/3 con una SU(6) irrompible, o k_Y grande con la fuerza débil rompible

**Qué salió.**
- **R1860.** Q es el triplete no torcido de tres SU(3), así que su hipercarga 1/6 sale entera de la SU(3) débil W. Eso fija k_Y = 1/3 + 2|y_U|² + 2|y_H|², donde U es el plano sin raíces y H los demás factores no abelianos. *Demostración en papel + código.*
- **R1861–R1862.** En E8³(a), los campos del sector ⅙ tienen norma ⅔ en el plano sin raíces, y las tres copias están desalineadas. Una fórmula cerrada reproduce las nueve hipercargas (11/3, 17/3, 35/3). 11/3 es el mínimo porque las copias de u^c y e^c solo llegan a un producto −1/6, donde alinearse del todo pediría −2/3. *Comprobado con código.*
- **R1863–R1864.** Las lecturas tipo GUT (color y SU(2) dentro de la SU(6) de E8³(a) o (b)) dan exactamente 3 familias, k_Y = 5/3 y cargas limpias. Pero a nivel 1 ningún campo rompe SU(5) hacia el Modelo Estándar. *Demostración + enumeración.*
- **R1865.** k_Y ≈ 11/3 no está excluido en general, solo con el espectro ligero propio de estos modelos. Con superpartners y unos pocos pares vectoriales (un par de dobletes de quark, dos D, un L), 11/3 encaja con umbrales ≤ 1. Estos modelos no tienen esos dobletes de quark vectoriales. *Comprobado con código (un lazo).*
- **R1866, imagen general.** Dos obstrucciones complementarias: Y dentro de un factor GUT da k_Y = 5/3 pero no se puede romper; Y en el plano sin raíces deja romper la fuerza débil pero da k_Y grande. *Argumento físico.*

**Siguiente:** un segundo generador que conmute con el giro y rompa SU(6) como en los orbifolds-GUT, sin adjunto, contando cuántas familias sobreviven con k_Y = 5/3 (front-a-21).

**Registro:** R1860–R1866.

## 18 de diciembre de 2026 (vigésima tercera entrada) · Frente A, parte 18: la lectura SU(6) de E8³(a) tampoco llega al Modelo Estándar; nace un filtro de dos condiciones

**Qué salió.**
- **R1820.** N(E8³)/a (front-a-15) y E8³(a) (front-a-16) son el mismo modelo, con dos formas distintas de meter el Modelo Estándar. En la trinificación el color vive en el bloque 3A2. En la lectura SU(6) color e isospín débil van dentro de SU(6), con 6 = (3,1)+(1,2)+(1,1). *Comprobado con código.*
- **R1822.** Solo tres hipercargas dan 3 familias sin exóticos quirales: Georgi–Glashow (k_Y = 5/3) y dos «flipped» (k_Y = 8/3). *Comprobado con código.*
- **R1823.** Georgi–Glashow muere: no hay ningún singlete sin masa que rompa SU(5). Es el conocido «sin adjunto a nivel 1». *Código + literatura.*
- **R1824–R1825.** La lectura flipped deja 52 estados sin color de carga ±½ (vectoriales). Tiene una ruptura D-plana, pero el invariante que la produce, 15·20·6, es un término cúbico del superpotencial, así que sus propias F-términos la levantan. A orden cúbico no hay solución. *Comprobado con código.*
- **R1826, lema general.** Una vev que conserva H es D-plana solo si 0 es combinación no negativa de las cargas de los singletes de H disponibles. R1553 era el caso de una dimensión. *Código + literatura.*
- **R1827.** El Yukawa del quark up tiene estructura ε_ijk h^k, que da masas (m, m, 0) para cualquier Higgs. *Comprobado con código.*
- **R1828.** Con superpartners, k_Y = 8/3 sí cabe en el corrimiento a un lazo (cota ≤ 5,56); sin ellos no (≤ 1,56). *Comprobado con código.*
- **R1829, veredicto.** Las tres lecturas de E8³(a) fallan en el mismo paso: romper hacia el Modelo Estándar. *Argumento físico.*

**Lección.** Antes de ajustar hipercargas hay que pedir al espectro completo dos cosas. Primera: cargas de los dos signos para cada dirección que se rompe. Segunda: que el invariante de ruptura no sea él mismo un término del superpotencial.

**Siguiente:** aplicar ese filtro a E8³(b), a los modelos SO(10) y E6 con 3 familias y a D10E7²(a) (front-a-20).

**Registro:** R1820–R1829.

## 18 de diciembre de 2026 (vigésima segunda entrada) · Frente B, partes 29, 35 y 36: ya es un teorema general que, con 3 puntos fijos, «familias = puntos fijos» ⇔ Z6-II (½+⅓+⅙=1) ⇔ plano del espacio-tiempo sin raíces

**Qué salió.**
- **R1490.** Z6-II sobre un plano con raíces nunca da D₁ = 3 con *level matching*, en ninguna red par unimodular de rango 24 ni con ningún giro de forma 6A. En K = A₁⊕⟨6⟩, D₁ = 3 exige un pegado con espín ¾ en el sector ⅙, que no es múltiplo de ⅙. Por eso, con D₁ = 3, «Z6-II» y «plano sin raíces» son la misma condición. *Demostración en papel, más un censo de 1229 tipos de plano.*
- **R1491.** Z6-II sobre A₁⊕⟨6⟩ existe, en N(D₁₆E₈), con D₁ = 6 y un neto de +6. *Comprobado con código.*
- **R1492–R1493.** Censo Z6-I con 233 modelos: el neto es siempre D₁ − 9k, y +3 no sale nunca. *Comprobado con código.*
- **R1760–R1763 (front-b-35).** Z6-I con D₁ = 3 da un neto de −6 por carga familiar en **toda** red y todo giro 6A, no solo en el censo. Con D₁ = 3 la parte w = −1 es J = A₂(2)⊕A₂(2), y el orden del desplazamiento h decide la cuenta: orden ≤ 2 da vectorial, orden 6 da D₁, orden 3 da D₁ − D₂k. *Demostración en papel, lemas comprobados con código, más el censo.*
- **R1800–R1802 (front-b-36).** Z6-II da exactamente D₁ en todo coseto quiral, para toda red. Solo los momentos fijos por el giro pueden ser quirales, porque g² y g³ fijan los planos ½ y ⅓; las demás órbitas son vectoriales. La «escalera de normas» 2, ⅓, ⅔, 1 por sector pone las cargas familiares (norma ⅓) solo en el sector ⅙. *Demostración en papel, más el motor exacto.*
- **R1803.** Un bosón gauge solo actúa sobre las familias si su raíz tiene c² < 4/3. En N(D₄⁶) con plano sin raíces el grupo es SU(3)³ × U(1)¹⁶, pero las 27 familias son singletes. *Comprobado con código.*
- **R1804, la equivalencia.** Con D₁ = 3: «3 familias netas = los 3 puntos fijos del plano ⅓» ⇔ Z6-II ⇔ plano sin raíces, ya en las dos direcciones. Hipótesis: H1, *level matching* y la convención de fases de Vafa. *Demostración general, comprobada con código.*
- **Leech o N(D₄⁶).** Las dos redes tienen planos sin raíces, así que la física no elige todavía entre ellas. Leech solo da U(1)⁶, y N(D₄⁶) conserva SU(3)³. Preferir Leech es por ahora una cuestión estética.

**Siguiente:** buscar «raíces cortas» (c² < 4/3) que dejen a las familias de los puntos fijos sentir una fuerza no abeliana, o demostrar que no existen (front-b-37).

**Registro:** R1490–R1494, R1760–R1764, R1800–R1804 (R1494 queda superado por R1764).

## 18 de diciembre de 2026 (vigésima primera entrada) · Frente A, partes 15, 16 y 17: E8³(a) es consistente pero no llega al Modelo Estándar; familias completas de gran unificación con exactamente 3; una sola graduación ℤ₃ explica cuatro no-go

**Qué salió.**
- **R1550–R1551 (front-a-16).** E8³(a) es consistente: N = 1, sin taquiones, anomalías no abelianas canceladas y un U(1) anómalo cancelado por Green–Schwarz. Tiene 3 familias netas. *Comprobado con código.*
- **R1552.** Corrige R1534. Los dobletes leptónicos vienen del sector ⅙, y solo k_Y = 17/3 da cargas del Modelo Estándar en todo el espectro. *Comprobado con código.*
- **R1553–R1555.** SU(3)_L no se puede romper a SU(2)×U(1). Sus campos sin color son solo tripletes, y ni una vev D-plana, ni una línea de Wilson discreta, ni un módulo continuo lo evitan. Además, k_Y ≥ 11/3 choca con el valor ≲ 1,5 que piden los acoplamientos medidos. *Demostración más código.*
- **R1557.** El 3 de E8³(a) es el tamaño de tripletes gauge de familia, no los puntos fijos. *Argumento físico.*
- **R1540–R1546 (front-a-15).** Con D₁ = 3 y H1, solo N(E8³) conserva un grupo de gran unificación: SU(6) con 3 × (15 + 6̄ + 6̄), es decir, 3 familias netas de SU(5). El 3 viene de una SU(3) gauge de sabor, como en los orbifolds Z3 clásicos. El sector ⅙ nunca da 10, 16 ni 27 netos; cancela la anomalía de sabor. En el censo de 309 elementos, SO(10) con 3 × 16 pide D₁ ≥ 6. *Comprobado con código.*
- **R1780 (front-a-17).** Criterio general: romper de forma D-plana una SU(3) débil a SU(2)×U(1) exige un 3 y un 3̄ (o un 8) sin color. *Demostración más código.*
- **R1781–R1782.** Solo N(D₁₀E₇²)(a) escapa: el Higgs de orientación opuesta viene siempre del sector ⅓. *Comprobado con código, a nivel de Cartan; F-planitud sin comprobar.*
- **R1783–R1785.** Graduación ℤ₃ de sectores: θᵏ lleva la clase k·g. Un mismo hecho explica el candado del color, el no-go de antiquarks de front-b-32, el no-go débil de E8³(a) y la salida de D10. El sector ⅓ es la puerta común. *La parte de isometría está demostrada; lo demás, código y argumento físico.*
- **R1784.** Pared de k_Y: toda lectura con 3 familias da k_Y ≥ 11/3 (≥ 17/3 con cargas limpias). *Comprobado con código.*

**Siguiente:** romper la SU(6) de N(E8³)/a hacia el Modelo Estándar (front-a-18).

**Registro:** R1540–R1546, R1550–R1557, R1780–R1785 (R1534 queda superado).

## 18 de diciembre de 2026 (vigésima entrada) · Frente B, parte 33: con un ℤ₂ sobre la parte izquierda (θ³_L), el sector ⅓ se vuelve quiral; ⅙+⅓+½=1 es la regla de selección de Q u^c H, pero con rango 3

**Qué salió.**
- **R1730.** El ℤ₂ que pedía R1727, actuando solo sobre la parte derecha, no existe. De los 2048 patrones de signo, 32 conservan la red, y en todos ellos el plano ½ y el plano ⅙ cambian juntos. El nuevo ℤ₂ tiene que actuar sobre la parte izquierda. *Comprobado con código; no se han estudiado las involuciones que intercambian piezas.*
- **R1731.** El candidato mínimo es k = θ³_L. G = ⟨θ⟩ × ⟨k⟩ conserva N = 1 y todo el bloque del plano ⅓, y ⟨θk⟩ y ⟨θ²k⟩ pasan la invariancia modular (error < 10⁻¹²). *Comprobado con código.*
- **R1732–R1733.** θ² se vuelve quiral: 6 cargas × 3 puntos fijos, cada una con una sola helicidad. Esto esquiva el no-go de front-b-32. *Comprobado con código; lo del no-go es un argumento físico.*
- **R1734, abierto.** Los sectores mixtos no son accesibles con el motor cíclico, y k no actúa como una constante sobre los estados fundamentales torcidos. Siguen sin conocerse la supervivencia de las familias y las anomalías. *Comprobado con código (resultado negativo).*
- **R1735–R1736.** ⅙ + ⅓ + ½ = 1 es la regla de selección derecha de Q u^c H, pero la estructura Δ(27) le da rango 3, no un top de rango 1. *Código y argumento físico.*

**Siguiente:** la acción de θ³_L sobre los estados torcidos, con el cociclo, y el espectro completo (front-b-34).

**Registro:** R1730–R1736.

## 18 de diciembre de 2026 (decimonovena entrada) · Frente A, parte 14: la orientación del color la fija una clase ℤ₃; E8³(a), de tipo trinificación, da exactamente 3 familias del Modelo Estándar netas

**Qué salió.**
- **R1530–R1531, lema de realidad.** El color de un estado lo decide su componente perpendicular a la SU(3). Si una simetría manda V a −V, las tres clases de color se separan en una clase preferida g y dos clases con el mismo espectro. Así, el sector ⅙ nunca lleva color quiral de las dos orientaciones. *Demostración en papel; testigos comprobados con código.* R1525 queda reducida a dos condiciones abiertas: que exista esa simetría y que g ≠ 0.
- **R1532–R1533.** En todos los casos muestreados g es única y distinta de 0. En E8³ el sector ⅓ está vacío, y los antitripletes vienen de los sectores no torcido y ½. *Comprobado con código, sobre muestras.*
- **R1534, el resultado principal.** E8³(a) (D₁ = 3, H1, piezas de Leech) se lee como trinificación. El color es una SU(3) del bloque 3A2, y la SU(2) débil vive dentro de otra SU(3). El espectro neto es 3 Q (sector no torcido) + 9 (3̄,1) (sector ⅙). Hay 9 hipercargas libres de anomalías que dan **exactamente 3 familias de Q, u^c, d^c, L, e^c sin exóticos fraccionarios**, con k_Y ∈ {11/3, 17/3, 35/3}. Lo mismo ocurre en 7 levantamientos quirales. *Comprobado con código; falta calcular la ruptura SU(3)_L → SU(2) × U(1).*
- **R1535.** D10E7² con una SU(2) propia da 4 familias (k_Y = 25/3). E8³(b) da 9 familias de tipo trinificación. *Comprobado con código, en un levantamiento.*
- **R1536.** El sector ⅙ lleva una sola orientación de una clase ℤ₃ ligada al giro, así que los antiquarks tienen que venir de sectores donde esa clase no actúa. *Argumento físico.*

**Siguiente:** romper SU(3)_L con una línea de Wilson compatible, sacar el espectro exacto y k_Y, y ver de dónde sale el 3 (front-a-16).

**Registro:** R1530–R1536.

## 18 de diciembre de 2026 (decimoctava entrada) · Frente B, parte 32: un solo hecho explica todos los fallos de color; la salida elegante es un sector ⅓ quiral, con ⅙+⅓+½=1 como acoplamiento

**Qué salió.**
- **R1720–R1721.** Los 3 puntos fijos del plano de ⅓ llevan una carga ℤ₃ igual al número de sector módulo 3: son un 3 en θ y θ⁴, y un 3̄ en θ² y θ⁵. En Z6-II, los únicos sectores con puntos fijos y una sola helicidad son θ y θ⁵. *Demostración de dos líneas, comprobada con código.*
- **R1722–R1723.** Todos los estados de so(8) tienen trialidad 0. Las irreps de SU(3) con trialidad 0 tienen anomalía ≡ 0 mod 9. *Comprobado con código, con demostración.*
- **R1724, no-go A.** Si el color son los puntos fijos, no hay ningún 3̄ quiral en ningún punto de los módulos. Esto cubre R1700, R1703 y R1711–R1712. *Argumento físico, que da por buenos la unicidad del módulo D₄ torcido y que θ² sea vectorial.*
- **R1725, no-go B.** Si las familias son los puntos fijos (y R1525 es cierta), los quarks y los antiquarks no pueden ser a la vez familias de puntos fijos. *Argumento físico.*
- **R1726.** El modelo B escapa porque su sector ⅓ es quiral y contiene los 3 dobletes de quarks. *Comprobado con código (test lento).*
- **R1727, la salida mínima.** Hacer quiral el sector ⅓ con un ℤ₆ × ℤ₂ que separe sus dos helicidades. Ese sector tiene 6 = 3 × 2 cargas, justo las que necesitan u^c y d^c. El único Yukawa permitido sería entonces θ·θ²·θ³ = Q(⅙) u^c(⅓) H(½): **⅙ + ⅓ + ½ = 1 como acoplamiento.** *Conjetura.*
- **R1728.** Mapa de una página del frente B (§8 de la nota).

**Siguiente:** construir ese ℤ₆ × ℤ₂ con el motor exacto (front-b-33).

**Registro:** R1720–R1728.

## 18 de diciembre de 2026 (decimoséptima entrada) · Frente A, parte 13: prueba decisiva fallida; se cierra la vía del modelo B (A₅⁴D₄)

**Qué salió.**
- **R1190.** Con las fases R1160, de 384 210 uniones de piezas planas, 2049 rompen R por sus propios vevs y solo 6 son planas a todos los órdenes. En las 6, los 4 pares tipo u y el par (3,2,⅙) siguen sin masa a todos los órdenes. *Comprobado con código, por muestreo.*
- **R1191.** Con las fases intercambiadas, 5 vacíos son planos y rompen R, pero quedan pares sin masa y no hay Yukawa down ni de leptones. *Comprobado con código.*
- **R1192–R1193, veredicto.** Se cumple el criterio para cerrar la vía. La simetría R hace a la vez dos trabajos: mantener planos los vacíos y proteger los pares vectoriales con hipercarga. *Argumento físico.*

**Lo que deja la vía.** Una cuerda exacta en 4D con exactamente 3 familias quirales del Modelo Estándar, construida sobre el reparto 3 + 2 + 1 de SU(6), con saltos ½, ⅓, ⅙. Suelos de k_Y: 25/3, 3, 10/3. Y el obstáculo R, que es la razón del cierre.

**Registro:** R1190–R1193.

## 18 de diciembre de 2026 (decimosexta entrada) · Frente B, parte 31: V_W es medio modelo 3-3-1; no hay antiquarks quirales y el índice no cambia con los módulos

**Qué salió.**
- **R1710–R1711.** El motor exacto funciona en todo B⁴. En V_W, θ³ es incoloro, el sector no torcido da el 10, y θ²/θ⁴ son vectoriales: no hay ningún (3̄,1) quiral. *Comprobado con código.*
- **R1712.** El índice quiral por carga es el mismo en W_R, P* y V_W; como no cambia con los módulos, no hay antiquarks quirales en ningún punto. *Argumento físico, con un test lento.*
- **R1713–R1715.** El lado débil tiene forma 3-3-1, con 3 (3,3) y 9 (1,3̄) (3 de ellos inferidos). No hay una hipercarga lineal en las cargas de I que funcione. *Código, con una parte inferida.*
- **R1716–R1717.** Referencias verificadas: Pisano–Pleitez (hep-ph/9206242), Frampton (PRL 69, 2889) y Foot–Long–Tran (hep-ph/9402243). El 3 de las familias y el 3 del color son dos treses distintos. *Literatura y argumento físico.*

**Registro:** R1710–R1717.

## 18 de diciembre de 2026 (decimoquinta entrada) · Frente B, parte 30: los 3 puntos fijos como color dan un SU(3) consistente y quiral, pero sin antiquarks quirales

**Qué salió.**
- **R1700.** θ²/θ⁴ son vectoriales: 6 pares de Dirac. Esto refuta la mitad de R1486 que esperaba de ahí los antiquarks. *Comprobado con el motor exacto.*
- **R1701–R1703.** La anomalía cúbica se cancela (27 − 27), y el contenido quiral de color es 27 × 3 + 10̄. *Comprobado con código; un signo se fija por consistencia.*
- **R1704–R1706.** En P* no hay grupo débil. Cerca aparece su(3)_F ⊕ su(3)_W con 3 × (3,3). No hay una hipercarga lineal que funcione. Las 27 cargas son 3 × 3 × 3. *Comprobado con código (muestra).*
- **R1707, veredicto.** Pista de tipo 3-3-1; R1486 queda sustituida. *Argumento físico.*

**Registro:** R1700–R1707.

## 18 de diciembre de 2026 (decimocuarta entrada) · Frente A, parte 12: con bloques E las familias sí llevan color, pero de una sola orientación; en el sector ⅙ nunca hay antiquarks

**Qué salió.**
- **R1520–R1521.** En el sector ⅙, una familia es 1, 3 o 3̄ bajo cualquier SU(3), y las familias quirales son los estados fundamentales de ese sector. *Demostración en papel y código.*
- **R1522.** Segunda demostración de R1511 sin usar el presupuesto de color. *Comprobado con código.*
- **R1523–R1524.** En E₆⁴ (D₁ = 18 y 6), las familias llevan color: 6 tripletes y 0 antitripletes. D₁ = 3 con H1 aparece en D₁₀E₇² y en E₈³, siempre con las piezas de Leech D₄²A₂⁴ (6 elementos en 5 redes), y con color de una sola orientación. *Comprobado con código, a veces por muestra.*
- **R1525–R1526.** Conjetura: ninguna SU(3) ve a la vez 3 y 3̄ en el sector ⅙. Por eso una familia completa tiene que repartirse entre sectores, o hay que romper H1. R1515 es falsa con bloques E. *Conjetura y argumento físico.*

**Registro:** R1520–R1526.

## 18 de diciembre de 2026 (decimotercera entrada) · Frente B, parte 28: el 3 de los puntos fijos es o índice de familia o triplete gauge, nunca las dos cosas

**Qué salió.**
- **R1480.** Γ = H ⊕ Γ′ en todo el espacio de módulos. El grupo de las familias es H/(1−θ)H ≅ ℤ₃ × ℤ₃, y cada raíz gauge tiene una "clase de familia". *Comprobado con código, con estructura estándar de módulos torcidos.*
- **R1481–R1482.** El no-go propuesto es falso: las sumas sobre órbitas sobreviven. En P*, una su(3) cuyos 8 generadores llevan las 8 clases no nulas convierte las 3 "familias" en un triplete gauge. *Comprobado con código.*
- **R1483–R1485.** En ningún punto muestreado aparece un (3,2) replicado en las familias. El 3 de H es el índice de familia o un triplete gauge, nunca ambos. *Muestra de 40 puntos con código, más argumento.*
- **R1486.** Conjetura de leer esa su(3) como color; refutada después por front-b-30.

**Registro:** R1480–R1486.

## 18 de diciembre de 2026 (duodécima entrada) · Frente B, parte 25: corrección: "3 familias netas" sola no obliga a ½+⅓+⅙=1; lo que obliga es "las 3 netas son los 3 puntos fijos"

**Qué salió.**
- **R1450.** El −6 de Z6-I con D₁ = 3 se confirma con el motor modular exacto en los 28 modelos × 8 cosets: untwisted 0, (θ,θ⁵) +3, (θ²,θ⁴) −9, θ³ 0. Ya no depende de ninguna suposición, y sustituye a R1443. *Comprobado con código (tests rápido y lento).*
- **R1451.** Z6-II en N(D₄⁶) da exactamente 3 netas, todas del par (θ, θ⁵). *Comprobado con código.*
- **R1452.** Z6-II sobre K = A₂ (plano con raíces) es consistente pero tiene D₁ = 6·D_L/i ≠ 3. *Código más argumento en papel.*
- **R1453, corrección.** Un modelo Z6-I en E₆⁴ con D₁ = 6 da 6 − 9 = −3: tres familias netas sin ángulo ½. Por tanto, la afirmación de la quinta entrada ("exactamente 3 familias netas obliga a ½ + ⅓ + ⅙ = 1") es falsa tal como estaba escrita. R1445 queda sustituida. *Comprobado con código, en un barrido parcial: 94 de 233 modelos.*
- **R1454, frase corregida.** El 6A, junto con "las 3 familias netas son los 3 puntos fijos del plano de ⅓" (D₁ = 3 = neto), obliga a Z6-II y, con él, a ½ + ⅓ + ⅙ = 1. *Argumento físico, apoyado en los cálculos.*

**Siguiente:** el último plano con raíces, K = A₁ ⊕ ⟨6⟩, y el resto del censo Z6-I (front-b-29).

**Registro:** R1450–R1454.

## 18 de diciembre de 2026 (undécima entrada) · Frente B, parte 27: en la zona de la jerarquía aparecen SU(3)² × SU(2)³, pero no actúan como color ni isospín sobre las familias

**Qué salió.**
- **R1470.** Se confirma R1460: hay exactamente 30 vectores sin masa. Ningún sector torcido aporta vectores en ningún punto del espacio de módulos. *Comprobado con código.*
- **R1471–R1472.** El sector no torcido es libre de anomalías por sí solo, y ningún estado tiene carga de una SU(3) y una SU(2) a la vez. Las familias siguen siendo 3 × 27, independientes de T. Su 3 son los 3 puntos fijos del toro H, que ninguna corriente gauge toca, así que el grupo gauge no distingue familias. *Comprobado con código.*
- **R1473, el resultado decisivo, negativo.** No hay ningún patrón (3,2) en ningún sector, así que no hay dobletes de quarks ni hipercarga. *Comprobado con código (condición necesaria).*
- **R1474, lección de método.** "Una raíz une dos estados sin masa, luego el grupo actúa entre ellos" no es un test válido; hay que usar patrones de pesos completos. *Comprobado con código.*
- **R1475–R1477, racetrack.** b′ = 3 para cada SU(2). Con dos SU(2), el racetrack pone Im T ≈ 100, muy lejos de 2–3. Solo queda una posibilidad, con SU(3)_A y un ajuste fino. *Comprobado con código y argumento físico.*

**Registro:** R1470–R1477.

## 18 de diciembre de 2026 (décima entrada) · Frente A, parte 11: en el mejor vacío del modelo B, k_Y = 3 no encaja a ninguna escala de ruptura de SUSY

**Qué salió.**
- **R1180.** Con las fases de la regla R, la anomalía R discreta se anula para los 6 factores no abelianos. Solo pasan 81 de 729 asignaciones, así que el test tiene poder. Queda abierta una alternativa (2/9↔8/9 intercambiados en los sectores 2, 4 y 5). *Comprobado con código.*
- **R1181–R1183.** Las masas prohibidas por R solo pueden llegar a unas 50·m₃/₂. Los condensados ocultos dan menos de 2·10¹⁴ GeV. Con todos los pares protegidos por R contados, k_Y = 3 no encaja a ninguna escala de SUSY entre 2 TeV y 10¹⁵ GeV. *Código más argumento físico.*
- **R1184, corrección.** El Yukawa down en V_B tiene rango 1: el patrón "(3,3,3)" era un error de conteo. Sustituye a R1171. *Comprobado con código.*
- **R1185.** El par de dobletes con μ más pequeño da leptones (5,5,5), pero el top cúbico usa los compañeros protegidos por R. *Comprobado con código.*
- **R1186, veredicto.** V_B no es un vacío de sabor realista. Sigue la prueba decisiva (front-a-13). *Argumento físico.*

**Registro:** R1180–R1186.

## 18 de diciembre de 2026 (novena entrada) · Frente B, parte 26: Δ(54) con CP da una sola fase, la del campo B; ningún patrón residual da CKM ni PMNS

**Qué salió.**
- **R1460.** En la subbola de la jerarquía la red tiene 120 raíces, y el álgebra gauge en 4D es su(3)² ⊕ su(2)³ ⊕ u(1)⁵ (en Leech, solo U(1)⁶). *Comprobado con código.*
- **R1462.** Δ(54) + CP fuerzan y = (y₀, y₁, y₁) con y₁/y₀ real. La única fase CP es 2π·Re T/3, así que el campo B es la fuente de la violación de CP, y J = 0 en Leech. *Comprobado con código.*
- **R1463–R1464.** Las 12 direcciones naturales de Higgs dejan dos familias degeneradas. Una simetría residual por sector fija como mucho una entrada, |V_ij|² ∈ {0, ¼, ⅓, ½, 1}, y ninguna coincide con la CKM ni con la PMNS del PDG 2024. *Comprobado con código.*
- **R1465–R1466.** El ángulo de Cabibbo mediría cuánto se rompe la paridad P. Los ángulos de mezcla no se predicen. *Argumento físico.*

**Registro:** R1460–R1466.

## 18 de diciembre de 2026 (octava entrada) · Frente B, parte 24: la variante sin supersimetría de compañeros no fija el toro; corrige R1505

**Qué salió.**
- **R1380, corrección de R1505.** Cambiar el signo del levantamiento espinorial de Z6-II mantiene N = 1. Para romper SUSY hace falta un generador extra: Z6 × Z2 con h = (−1)^F·e(p·δ). *Comprobado con código.*
- **R1381.** Scherk–Schwarz sobre el toro del plano de ⅓ es imposible, porque det(1−θ) = 9 es impar. *Comprobado con código.*
- **R1382–R1383.** De 63 clases de desplazamiento, 21 son consistentes y 11 no tienen taquiones. *Comprobado con código.*
- **R1384–R1385.** Hay más bosones que fermiones sin masa (2816 o 4352 de diferencia), así que el modelo no es "super no-scale" y el potencial empuja el toro hacia tamaños grandes, sin mínimo en Im T ≈ 2–3. *Comprobado con código.*

**Registro:** R1380–R1386.

## 18 de diciembre de 2026 (séptima entrada) · Frente A, parte 9: "Leech con raíces" conserva el 3 pero no el color; presupuesto de color

**Qué salió.**
- **R1510, presupuesto de color.** Un estado de familia tiene x² = 2, y el vector de Kostant ya gasta 5/3 de eso. Un triplete necesita 2/3, así que solo cabe si las raíces de la SU(3) tocan piezas torcidas que valgan al menos 1/3 más. *Demostración en papel; un paso de red, comprobado con código.*
- **R1511.** N(D₄⁶) con D₁ = 3 no tiene color visible en ninguno de sus 15 552 levantamientos ni en ninguno de sus 12 planos: o SU(3)³ con familias singletes, o SU(2)⁹ sin quiralidad. *Barrido completo más demostración.*
- **R1512.** Las 3 copias de cada familia forman un triángulo en el A₂ perpendicular al plano del espacio-tiempo. Los 24 X se leen como el ε_abc de una SU(3) de familias rota a U(1)². *Conteos por código; la lectura es un argumento físico.*
- **R1513–R1514.** Entre las redes hechas solo de bloques A y D, D₁ = 3 con H1 solo ocurre en D₄⁶, D₈³ y A₇²D₅², siempre con la receta de Leech. D₈³ tiene presupuesto suficiente (17/18), pero ningún levantamiento da color a las familias. *Barridos completos por código.*
- **R1515.** "Leech con raíces" conserva el 3 pero no el color. *Conjetura.*

**Siguiente:** demostrar el teorema general y estudiar las redes con bloques E (front-a-12).

**Registro:** R1510–R1515.

## 18 de diciembre de 2026 (sexta entrada) · Frente A, parte 10: Yukawa down a orden bajo en el mejor vacío; la regla R pasa la prueba en los sectores 0 y 3; k_Y = 3 solo encaja con supersimetría y los quarks protegidos por R muy pesados

**Qué salió.**
- **R1170, corrección.** Los vacíos B y C de front-a-8 no son D-planos, así que R1163 queda sustituido. El vacío A sí es válido. *Comprobado con código.*
- **R1171.** 327 de 400 direcciones son planas a todos los órdenes, y 8 dan los nueve Yukawa. En el mejor vacío (13 vevs), los órdenes por familia son: up (3,6,6); down (3,3,3) o (3,6,6) según cuál sea H_d; leptones (5,5,5) u (8,8,8). *Comprobado con código, dando por buena la regla R.*
- **R1172.** Los Yukawa down escaseaban por una simetría discreta que el vacío A deja sin romper, no por el modelo. *Comprobado con código.*
- **R1173.** La regla R se comprueba de forma independiente en los sectores 0 y 3. Las fases de los sectores 1, 2, 4 y 5 siguen apoyándose solo en el argumento de Kac. *Comprobado con código.*
- **R1174–R1175, punto débil.** Con todos los estados ligeros reales, k_Y = 3 solo encaja con supersimetría de compañeros y con los pares protegidos por R por encima de unos 3·10¹⁴ GeV. Sin supersimetría no encaja a ninguna masa. Los "quarks vectoriales a escala de TeV" y k_Y = 3 no pueden darse a la vez. *Comprobado con código.*

**Siguiente:** qué rompe la simetría R y a qué escala; el H_d físico (front-a-11).

**Registro:** R1170–R1176.

## 18 de diciembre de 2026 (quinta entrada) · Frente B, parte 22 (corregida en la duodécima entrada): "exactamente 3 familias netas" obliga a ½+⅓+⅙=1 (falso tal cual, véase R1453); "¿por qué Leech?" solo tiene respuestas estéticas

**Qué salió.**
- **R1440–R1442.** En Z6-I, el número de copias es D₁ = 3·D_L/i. Existen 28 modelos Z6-I consistentes con D₁ = 3 exacto: 24 en N(E₆⁴) y 4 en N(D₁₀E₇²). *Comprobado con código (test lento).*
- **R1443.** En los 28, el neto por carga de familia es 3 − 9 = −6, porque el sector θ² también es quiral, con las cargas opuestas. En Z6-II el ángulo ½ hace que θ² deje un plano fijo, así que ese sector es vectorial y el neto es 3. **"Exactamente 3 familias netas" selecciona Z6-II, y con él ½ + ⅓ + ⅙ = 1.** *Comprobado con código, suponiendo (de forma estándar) que θ² actúa trivialmente sobre sus estados torcidos físicos; front-b-25 lo comprueba con la función de partición completa.*
- **R1441.** Un plano del espacio-tiempo sin raíces también obliga a Z6-II. Leech es la red en la que todos los planos carecen de raíces, pero N(D₄⁶) también tiene planos así. *Comprobado con código.*
- **R1444–R1445.** Razones candidatas para preferir Leech: el grupo gauge mínimo va contra el experimento (R1285); la simetría máxima no la elige; no se ha encontrado vínculo concreto con el módulo de moonshine de Conway; taquiones y módulos no distinguen. *Argumento físico.*

**Registro:** R1440–R1445.

## 18 de diciembre de 2026 (cuarta entrada) · Frente B, parte 23: y(Leech) ≠ 0; los mecanismos mínimos no fijan el tamaño del toro en la jerarquía

**Qué salió.**
- **R1370–R1372.** Los 8 elementos del núcleo de orden 3 fijan una subbola de dimensión 2 que llega a cúspides de familias de det 27 (K = A₂³, permutado cíclicamente). Actúan sin fase, así que y(Leech) ∝ (2,−1,−1) no se anula. *Comprobado con código; la ausencia de fase es un argumento físico.*
- **R1373.** j(T) = 27(1+8x)³/(x(1−x)³), con x = (y₁/y₀)³. Las masas del PDG piden |j| ≈ 10⁵–10⁹. *Comprobado con código.*
- **R1374–R1376.** El umbral DKL solo es estacionario en i y ρ. La condensación de gauginos lleva a Im T ≈ 1.2–1.3; con F-término del dilatón, a i o ρ. En todos esos casos |y₁/y₀| ≥ 0.19. Que el toro fije su propio tamaño falla en los mecanismos mínimos. *Comprobado con código.*

**Siguiente:** la variante sin supersimetría de compañeros (front-b-24).

**Registro:** R1370–R1376.

## 18 de diciembre de 2026 (tercera entrada) · Frente B, parte 21: en Leech sale la textura (1,1,0); la democrática queda descartada

**Qué salió.**
- **R1360–R1361.** θ se descompone en tres simetrías de Γ que conmutan entre sí. El ℤ₃ interno actúa sobre los acoplamientos como una rotación solo del lado derecho, así que la normalización de det 1 no se aplica en Leech. *Comprobado con código.*
- **R1362–R1363.** El caso de prueba tiene un análogo exacto del punto de Leech, con y = (1, −½, −½). En Leech, y ∝ (2,−1,−1): textura (1,1,0), y la democrática (1,0,0) queda excluida. *Las piezas están comprobadas con código; la conclusión es un argumento físico.*
- **R1365.** La subbola sin líneas de Wilson es un locus simétrico de todo Γ. *Comprobado con código.*
- **R1366.** Cerca de Leech el patrón natural es 1 : 1 : δ, el inverso del observado. La jerarquía apunta a la cúspide de familias. *Argumento físico.*

**Registro:** R1360–R1366.

## 18 de diciembre de 2026 (segunda entrada) · Frente B, parte 19: grupo de sabor Δ(27) × S₃ ⊃ Δ(54) con CP generalizada; Z6-I con raíces también es quiral

**Qué salió.**
- **R1430–R1431.** Los 576 elementos de O(A₂⊗D₄) que fijan el plano del espacio-tiempo se extienden a Γ. Los que conservan el desplazamiento actúan sobre las 27 cargas como S₃ × S₃′ (orden 36). La permutación de los tres planos viene de la trialidad de D₄, no de W(D₄). *Comprobado con código.*
- **R1432–R1434.** Las reflexiones actúan como CP generalizada. El grupo de sabor completo se lee como Δ(27) × S₃, que contiene Δ(54), comparado con la literatura de fenomenología de sabor. *Argumento físico.*
- **R1435–R1437.** Un modelo Z6-I en N(E₆⁴) es consistente y quiral, con D₁ = 12 o 6. ½ + ⅓ + ⅙ = 1 no hace falta para la quiralidad ni para el 3. *Comprobado con código (test lento).*

**Registro:** R1430–R1437.

## 18 de diciembre de 2026 (primera entrada) · Frente A, parte 8: regla R en tercios, 288 vacíos planos a todos los órdenes, top cúbico y tau a orden 5; faltan los quarks down ligeros

**Qué salió.**
- **R1160–R1161.** Regla R: las fases torcidas van en tercios, y un término del superpotencial está permitido si sus fases suman 2/3. No hay otra simetría R. *Argumento físico, más código para la unicidad.*
- **R1162.** Con la regla R sobreviven el top cúbico y el bottom cúbico, y aparece un tau cúbico. Esto sustituye a R1155, cuyo "sin tau" venía de un error de signo en la hipercarga. *Comprobado con código.*
- **R1163–R1164.** 400 direcciones D-planas cancelan el término FI y rompen SU(6) como pide k_Y = 3. De ellas, 288 son F-planas a todos los órdenes con la regla R. SU(3)_F se rompe, y las 54 cargas fraccionarias siguen siendo confinables. *Comprobado con código.*
- **R1165–R1166.** 4 pares vectoriales tipo u y un par (3,2,⅙) quedan sin masa, protegidos por R: candidatos a quarks vectoriales a escala de TeV. El top es el doblete singlete de SU(3)_F del sector ⅙, de rango 1. El Yukawa del tau aparece a orden 5. *Comprobado con código.*
- **Punto débil:** los Yukawa de los quarks down ligeros salen a orden 7, o no salen.

**Registro:** R1160–R1167.

## 17 de diciembre de 2026 (sexagésima sexta entrada) · Frente B, parte 20: la simetría del punto de Leech deja una familia sin masa; la jerarquía observada pide un punto ajustado

**Qué salió.**
- **R1350.** El estabilizador del punto de Leech tiene 864 elementos. Sobre las 3 familias actúa como un ℤ₃ (X fijo, Z → X^cZ); con el −1, como un ℤ₆. Esto explica la pista de R1344. *Comprobado con código.*
- **R1351–R1352.** La simetría fuerza y ∝ (1,1,1) o (2,−1,−1). Además det M = h₀h₁h₂(y₀³+y₁³+y₂³) − y₀y₁y₂(h₀³+h₁³+h₂³) (haz de Hesse), así que con un Higgs simétrico una familia queda exactamente sin masa en el punto de Leech. *Simbólico.*
- **R1353.** Indicios débiles favorecen la textura (1,1,0). La alternativa democrática (1,0,0) depende de una fase todavía sin calcular. *Argumento físico.*
- **R1354, callejón sin salida.** κ = 1/√3 no es exacto: solo vale salvo correcciones O(e^{−π√3}). *Comprobado con código.*
- **R1355–R1357.** No hay ningún locus simétrico que llegue a una cúspide de familias. Con las masas del PDG 2024, la jerarquía de leptones pide Im T ≈ 2.2 y la de quarks up Im T ≈ 3.2, con una pequeña mezcla de Higgs: un punto ajustado, no uno natural. *Comprobado con código; la lectura es un argumento físico.*

**Siguiente:** la fase del ℤ₃ en el estado fundamental torcido, para decidir entre (1,1,0) y (1,0,0) (front-b-21).

**Registro:** R1350–R1357.

## 17 de diciembre de 2026 (sexagésima quinta entrada) · Frente A, agente puntual: el 1/6 se puede quitar, pero sin quarks netos; 25/3 = 5 × 5/3 y 72 = 24 × 3 son numerología

**Qué salió.**
- **R1600.** El 1/6 que falta es una anomalía ℤ₂ del sector ½, y la hipercarga lleva el mismo 1/6, porque Y² = ½ + ⅓ = 5/6. *Comprobado con código.*
- **R1601–R1602, R1608.** Los levantamientos de orden 12 eliminan el 1/6 y dan modelos consistentes, pero todos con 0 dobletes netos de quarks. Hechos en dos pasos, vuelven a caer en A₅⁴D₄ con un elemento que ya no es 6A. *Comprobado con código.*
- **R1603, callejones sin salida.** Desplazamiento derecho o línea de Wilson discreta, otro levantamiento o cociclo, un segundo ℤ₂ independiente, el sector ⅙, reescalar el plano, otra red de Niemeier, Fricke. *Comprobado con código y con argumentos estándar.*
- **R1604–R1605.** Fórmula exacta k_Y = 2(Z² − ½ − ⅔(1+h)). Da 25/3 en el modelo B (h = 1, Z² = 6) y 3 en la lectura de front-a-6 (h = 2, Z² = 4). Toda hipercarga con cargas cuantizadas cumple k_Y/2 ≡ 1/6 (mod ⅓). Llegar a 5/3 exige no tener ninguna carga fraccionaria. *Fórmula derivada en papel y comprobada con código.*
- **R1606.** Los 72 estados son 27 del sector ½ y 45 del sector ⅙. Todos son tripletes del SU(3) oculto del bloque 4, así que 72 = 3 × 24, donde el 3 es un color oculto que puede confinarlos y no un índice de familias. *Comprobado con código.*
- **R1607, veredicto.** 25/3 = 5 × 5/3 y el vínculo con χ(K3) = 24 son numerología. *Argumento físico.*

**Registro:** R1600–R1608.

## 17 de diciembre de 2026 (sexagésima cuarta entrada) · Frente B, parte 17: el retículo izquierdo de Leech es A₂⊗D₄; en Leech no hay jerarquía, y las cúspides relevantes son el toro del plano de ⅓

**Qué salió.**
- **R1340.** El retículo izquierdo en el punto de Leech es A₂⊗D₄, con θ actuando como la rotación de 120° del factor A₂. *Comprobado con código, exacto.*
- **R1341.** El 3 de las familias es el mismo 3 a ambos lados (la 3-modularidad del factor A₂). *Argumento físico.*
- **R1342–R1343.** En las cúspides de det 432, L_ω = (Narain del toro ℤ₃) ⊕ K, y los 3 puntos fijos del toro llevan las 9 clases de familias. *Comprobado con código, a 10⁻⁹.*
- **R1344–R1345.** En Leech, |y₁/y₀| vale entre 0.95 y 1.26 según el marco, sin jerarquía. Hacia la cúspide decae como κ·3e^{−2πt/3}, y una razón de 1/300 pide Im T ≈ 3. *Comprobado con código.*
- **R1346.** Las cúspides de det 432 son el toro del plano de ⅓: el tamaño del toro que da D = 4, quiralidad y el 3 fija también la jerarquía. *Argumento físico.*

**Registro:** R1340–R1347.

## 17 de diciembre de 2026 (sexagésima tercera entrada) · Frente B, parte 18: teorema "recta compleja ⇔ quiral"; el patrón (3,3,3) son las tres rectas internas; ½+⅓+⅙=1 sale de que Leech no tiene raíces

**Qué salió.**
- **R1420–R1421, teorema.** Todo vector de norma 4 de A₂⊗D₄ es un tensor puro, así que los 60 planos posibles son 12 rectas complejas y 48 planos reales. En una recta compleja sobreviven los 3 puntos fijos (D₁ = 3); en un plano real no (D₁ = 1). Por tanto, quiral ⇔ recta compleja. *Demostración en papel, comprobada con código; el paso clave, en Lean (`FrontB18`).*
- **R1422.** Los tres planos del patrón (3,3,3) son las tres rectas internas A₂⊗βᵢ, y 81 = 3⁴, un 3 por cada raíz del marco de D₄. *Comprobado con código.*
- **R1423–R1424.** Un giro derecho que cumple R1505 y se pega a Leech tiene que ser Z6-II, porque Z6-I necesita raíces de E₆. De ahí ½ + ⅓ + ⅙ = 1, con retículo derecho A₂⊕D₄. *Comprobado con código, con teoremas estándar citados de memoria.* Salvedad: esto viene de haber elegido Leech, no de la recta compleja.
- **R1425–R1426.** Callejón sin salida: la vía de los cuaterniones de Hurwitz. El enunciado combinado sustituye a R1414.

**Registro:** R1420–R1426.

## 17 de diciembre de 2026 (sexagésima segunda entrada) · Frente B, parte 15: el ℤ₃ de familias es w⊗α dentro de A₂⊗D₄; el 8A nunca da el 3, así que el 6A queda elegido por la física

**Qué salió.**
- **R1410–R1411.** Las 6912 simetrías de A₂⊗D₄ se extienden a Co₀ conmutando con g, así que el centralizador del 6A tiene orden 41472. ω⊗1 sí se extiende, pero es la estructura compleja de Leech (Λ^{6A} = D₄⊗ℤ[ω]): rota el plano del espacio-tiempo y no es una simetría interna. *Comprobado con código, exacto.*
- **R1412–R1413.** En la clase quiral, la traslación derecha T_w equivale a una única traslación izquierda, w⊗α: el generador de puntos fijos de A₂ sobre la raíz α de D₄ que define el plano del espacio-tiempo. Los 144 pares quirales son exactamente los 12 planos A₂⊗α, las "rectas complejas"; ninguno de los 576 no quirales lo es. *Comprobado con código, exacto.*
- **R1414, un solo enunciado.** "Λ^{6A} = D₄⊗ℤ[ω] y el espacio-tiempo es una recta compleja por una raíz" da D − 2 = 2, el 3, la quiralidad y el ℤ₃ de familias. No da ½+⅓+⅙=1. *Conjetura: la quiralidad es por ahora una correlación entre las dos clases de planos.*
- **R1415–R1417.** El 8A también está equilibrado por Fricke, pero ningún giro derecho Z8 se pega a Leech, y con giros de orden potencia de 2 todas las degeneraciones son potencias de 2. **El 8A nunca da el 3, así que el 6A queda elegido por el 3 (física) y no solo por ½+⅓+⅙=1.** *Código más teoremas estándar citados de memoria.*
- **Callejones sin salida:** ω⊗1 como ℤ₃ de familias; "el ℤ₃ de familias tiene que ser derecho"; giros Z8; 8A con el 3.

**Siguiente:** demostrar "recta compleja ⇒ quiral".

**Registro:** R1410–R1417.

## 17 de diciembre de 2026 (sexagésima primera entrada) · Frente B, parte 16: la norma de los Yukawa es una theta de Siegel en la bola B⁴; la jerarquía viene de acercarse a una cúspide

**Qué salió.**
- **R1330–R1331.** ‖y‖² es proporcional a la theta de Siegel de L_ω, como función sobre la bola compleja B⁴. Reproduce el caso de prueba (a 1e-12) y su límite geométrico. *Comprobado con código; la extensión a toda la bola es un argumento físico.*
- **R1332.** Clásicamente |y₁| = |y₂| en toda la bola. En el punto de Leech, L_ω contiene un retículo izquierdo de rango 8 y det 1296 que coincide en conteos con A₂⊗D₄ (sin demostrar). *Argumento físico.*
- **R1334–R1335.** Cada textura de Higgs tiene rango 1 solo en su propia cúspide de Γ(3); en ρ sale (1, 1, 0), una familia sin masa y dos degeneradas. En B⁴ hay al menos 4 tipos de cúspide (E₆, A₂³, det 48, det 432). *Comprobado con código.*
- **R1336–R1337.** Una razón de 1/300 entre familias pide Im T ≈ 3.3, un toro moderado compatible con D = 4. En los puntos simétricos, las razones son números de orden 1 y no hay jerarquía. *Argumento físico y conjetura.*
- **Callejón sin salida:** las y_j por separado no salen de refinar por clases laterales (R1333).

**Registro:** R1330–R1337.

## 17 de diciembre de 2026 (sexagésima entrada) · Frente A, parte 7: el plano de ⅓ es obligatorio para cualquier red; N(D₄⁶) es "Leech con raíces"

**Qué salió.**
- **R1505.** Todo giro derecho de orden 6, sin planos fijos y con levantamiento espinorial de orden 6, es Z6-I o Z6-II, porque tres ángulos impares en sextos no suman un número par. Por tanto siempre hay exactamente un plano de ⅓ con 3 puntos fijos, sin necesidad de supersimetría de compañeros. *Demostración en papel más enumeración por código.*
- **R1500.** |V_K|² = 5/3 para todo elemento de Weyl 6A. *Comprobado con código.*
- **R1501.** N(D₄⁶) tiene las mismas dos clases de planos que Leech. La de D₁ = 3 da I = A₂(2)³, 8 × 27 estados quirales y gauge SU(3)³ × U(1)¹⁶, y evita el no-go R1285 rompiendo H2. *Comprobado con código.*
- **R1502–R1503.** "Quiralidad ⇔ 3 | D₁" se cumple en 14 clases de 5 redes. Teorema de la fibra: la multiplicidad en el sector ⅙ es D₁. *Comprobado con código; muestreo de planos.*
- **R1504, corrección.** Con raíces, el sector ⅙ puede ser quiral bajo todo el Cartan sin el 3. *Comprobado con código.*
- **R1506–R1507.** El ℤ₃ de familias es la traslación de los puntos fijos; hay 432 acoplamientos democráticos F F F X a través de 24 singletes. *Conteos por código; la lectura es un argumento físico.*

**Registro:** R1500–R1507.

## 17 de diciembre de 2026 (quincuagésima novena entrada) · Frente A, parte 6: el 25/3 no es obligatorio; leyendo la hipercarga de otra forma, k_Y = 3 y encaja con lo medido

**Qué salió.**
- **R1150–R1152.** Si la hipercarga respeta la SU(6) oculta del bloque 2, k_Y = 25/3 es forzado. Si la rompe a SU(3) × SU(3) × U(1), el mínimo exacto es **k_Y = 3** (sin²θ_W = 1/4), con exactamente 3 familias y sin exóticos quirales. Es una única lectura salvo simetría, y el modelo D da lo mismo. *Comprobado con código; la aritmética, en Lean.*
- **R1153, evolución a un lazo.** k_Y = 3 encaja con supersimetría de compañeros a 2 TeV más unos pocos quarks vectoriales del propio modelo, o sin ella, con un gluino y un wino ligeros. k_Y = 25/3 no encaja. *Comprobado con código, dentro de estas suposiciones.*
- **R1154–R1155.** Los 72 estados fraccionarios van en pares con carga oculta, así que podrían quedar confinados. Hay un U(1) anómalo y la hipercarga es perpendicular a él. Para los Yukawa (solo invariancia gauge y regla de sectores): el top tiene término cúbico con el doblete vectorial del sector ⅙; el bottom sale igual en las 3 familias; no hay tau hasta orden 4. *Comprobado con código; condiciones necesarias.*
- **R1156, callejón sin salida.** B no es el levantamiento de un elemento de Weyl 6A, y SU(3)_F no es el τ del frente B. *Comprobado con código y en Lean.*

**Registro:** R1150–R1157. Lean: `FrontA6`.

## 17 de diciembre de 2026 (quincuagésima octava entrada) · Frente B, parte 14: s = 0, toda la estructura de sabor vive en el bloque ω, y la jerarquía solo aparece en las cúspides

**Qué salió.**
- **R1320–R1321.** El grupo de Heisenberg de familias completo vive en el bloque ω (signatura (8,2), det 432). s = 0, y el centro de Δ(27) es el ℤ₃ cuántico del orbifold. *Comprobado con código más el argumento estándar del orbifold.*
- **R1322–R1323.** Ninguna masa depende de s. Los módulos forman una bola compleja de dimensión 4, U(4,1)/U(4)×U(1), y el punto de Leech está en su interior. *Comprobado con código y argumento físico.*
- **R1325.** En el caso de prueba, y₁ = y₂ = 3η(3τ)³/η(τ) nunca se anula, así que una familia pesada solo aparece en las cúspides. *Comprobado con código y literatura.*

**Registro:** R1320–R1326.

## 17 de diciembre de 2026 (quincuagésima séptima entrada) · Frente B, parte 13: la regla del 4 sale de las involuciones de Atkin–Lehner; Λ^{6A} = A₂⊗D₄ y la serie del 6A del Monstruo

**Qué salió.**
- **R1400–R1401.** Cada sector torcido corresponde a una cúspide de Γ₀(N), y para N = 6 las anchuras de esas cúspides son 1, 2, 3 y 6. Exigir invariancia bajo W₂, W₃ y W₆ obliga a que cada longitud de ciclo aparezca igual número de veces, lo que da D − 2 = 2. Con orden 6, Fricke por sí solo obliga al 6A. *Comprobado con código, con demostración elemental.*
- **R1402.** W₆ intercambia las direcciones del espacio-tiempo con las cadenas de 6: autodualidad del orbifold (Leech → Leech, K3 → K3). **Fricke no da la quiralidad.** *Argumento físico.*
- **R1403, R1405.** Λ^{6A} = A₂⊗D₄ es fuertemente 6-modular, y θ/η_g − 2 es el hauptmodul de Γ₀(6)+, igual a la serie McKay–Thompson del 6A del Monstruo. *Comprobado con código, exacto.*
- **R1406.** 6 es el único número perfecto sin factores primos repetidos, y el 28 queda fuera por la propia cuenta. *Demostración elemental.*

**Registro:** R1400–R1407.

## 17 de diciembre de 2026 (quincuagésima sexta entrada) · Frente B, parte 12: en Leech, la simetría de familias es mover los 3 puntos fijos del plano de ⅓; primeras reglas de Yukawa

**Qué salió.**
- **R1310–R1312, la conjetura del marco de rotación, comprobada en Leech.** El ℤ₃ de familias es la traslación T_w, con w = (⅔, ⅓), sobre el toro A₂ derecho, que es el plano de ⅓. Conmuta con el giro para cualquier levantamiento, porque las fases de levantamiento se cancelan, así que no hacen falta las fases de R1136. T_w permuta cíclicamente los 3 puntos fijos, y mueve todos los estados de los sectores k = 1, 2, 4, 5 justo cuando esos puntos sobreviven al pegado, que es la condición de quiralidad de front-b-7. *Comprobado con código (D_k² = 9, 9, 4 en la clase quiral y 1, 1, 4 en la no quiral); que la simetría no tenga anomalía es un argumento físico.*
- **R1313, reglas de Yukawa** (carga izquierda, suma de giros y momento H derecho). Los tipos (⅙, ⅙, ⅔) y (⅙, ⅓, ½) están permitidos; (⅓, ⅓, ⅓) está prohibido. 24 pares de familias se acoplan a través de 6 cargas de Higgs, y el Higgs sale del sector ⅓, donde hay estados de ambas quiralidades. *Comprobado con código.*
- **R1314–R1315.** La simetría de sabor es Δ(27), con 3 acoplamientos y₀, y₁, y₂ por canal. Si el Higgs se condensa en un solo punto fijo, la matriz de masas es una permutación por diag(y₀, y₁, y₂). Si se condensa por igual en los tres, la matriz es circulante, y tiene rango 1 (como el top) solo con acoplamientos democráticos. *Argumento físico; las y_j aún no están calculadas.*
- **R1316.** El grupo de los 3 puntos fijos del plano de ⅓ (A₂*/A₂ ≅ ℤ₃) da a la vez D = 4, la quiralidad y el ℤ₃ de familias. *Argumento físico.*
- **Callejones sin salida:** el sector ½ no lleva ℤ₃ de familias, así que sus 9 estados no son familias; y solo con traslaciones derechas no se completa Δ(27).

**Siguiente:** calcular s e y₀, y₁, y₂ en Leech (front-b-14).

**Registro:** R1310–R1316.

## 17 de diciembre de 2026 (quincuagésima quinta entrada) · Frente B, parte 11: el ℤ₃ de familias como simetría afín libre (criterio de cohomología), τ canónico y contador de quiralidad para cualquier plano

**Qué salió.**
- **R1300, criterio.** τ actúa sin dejar ningún estado fijo, a cualquier masa, si y solo si kλ (con λ = τV − V) tiene clase no nula en H¹(ℤ₃, L*). Tres veces esa clase es siempre cero, de lo que se sigue que τ nunca es libre en los sectores k = 0 y 3, y que es libre en los cuatro sectores del plano de ⅓ o en ninguno. *Lean, sin sorry.* Esto convierte en teorema la división de front-b-7 entre puntos fijos y bulk.
- **R1301, τ canónico.** En N(A₅⁴D₄), de los 13 perfiles 6A solo los 4 con (6)(6)(3,3) admiten τ, y allí es único salvo inversión. Es una pieza discreta del grupo gauge que no se rompe (teorema de Steinberg). *Comprobado con código.*
- **R1302, dos formas de un mismo mecanismo.** El ℤ₃ puede ser de tipo traslación (mueve los 3 puntos fijos: Leech, K3×T²) o de tipo gauge (τ). Leech no admite el tipo gauge. *Argumento físico; la parte sobre Leech, comprobada con código.*
- **R1303–R1304.** Contador de quiralidad para cualquier plano: reproduce la clase III (138 pesos) y coincide peso a peso con el motor exacto en N(D₄⁶) y N(A₂¹²), unas 30 veces más rápido. Las reglas de signo de R1292 quedan derivadas de la transformación T, el emparejamiento de niveles y los pesos de Ramond. *Comprobado con código; la derivación es un argumento físico.*
- **R1305–R1306, sabor.** En la clase III, los acoplamientos F·F·T unen siempre tres familias distintas: textura de "Higgs privado". *Conteos por código; la lectura es un argumento físico; solo con conservación de carga izquierda.*

**Registro:** R1300–R1306. Lean: `FrontB11`.

## 17 de diciembre de 2026 (quincuagésima cuarta entrada) · Frente A, parte 5: modelo B, primer modelo con exactamente 3 familias del Modelo Estándar y sin exóticos quirales

**Qué salió.** Sobre la red umbral N(A₅⁴D₄), con un plano del espacio-tiempo diagonal:
- **R1140–R1143.** El elemento de partida exp(2πiY), que es único, mete SU(3) × SU(2) × U(1) en un solo bloque SU(6) como 6 = 3 + 2 + 1, con saltos de fase ½, ⅓, ⅙. El grupo gauge es SU(3) × SU(2) × U(1)². Una vez dada masa a lo que puede tenerla, quedan **exactamente 3 familias del Modelo Estándar sin exóticos quirales**, y es libre de anomalías y modularmente invariante. *Comprobado con código.*
- **R1144.** Los 3 dobletes de quarks forman un triplete de una SU(3)_F gauge de familias que sale de D₄ (sector ⅓). *Comprobado con código.*
- **R1145–R1146, precio.** k_Y = 25/3 (sin²θ_W = 3/28 en la escala de la cuerda), frente a 5/3 en los modelos tipo GUT, y 72 estados vectoriales de carga fraccionaria. *Comprobado con código; si la tensión con lo medido es definitiva es una pregunta abierta.*
- **R1147.** Con el plano dentro de D₄ no salen nunca 3 familias. *Comprobado con código.*

**Siguiente:** front-a-6 (otras lecturas de k_Y, vacío, Yukawa del top) y un agente puntual sobre el 1/6 y el 25/3.

**Registro:** R1140–R1147.

## 17 de diciembre de 2026 (quincuagésima tercera entrada) · Frente B, parte 10: marco de desplazamiento, D₁ = 1 siempre, un ℤ₃ de familias libre hecho con los ciclos del 6A, y un no-go para el plano D₄

**Qué salió.**
- **R1290–R1292.** En el marco de desplazamiento, D₁ = 1 siempre, y el signo de la quiralidad se lee de conteos en la red. *Comprobado con código.*
- **R1293.** Un ℤ₃ de familias libre τ construido con los propios ciclos del 6A: 138 = 3 × 46. *Comprobado con código.*
- **R1295–R1296, no-go.** Con el plano del espacio-tiempo dentro de D₄, ningún levantamiento mete 3 + 2 + 1 en un solo SU(6): el emparejamiento de niveles falla siempre por exactamente 1/6. El plano tiene que salir de D₄, que es lo que hace el modelo B de front-a-5. *Comprobado con código.*

**Registro:** R1290–R1297.

## 17 de diciembre de 2026 (quincuagésima segunda entrada) · Línea antigua: core-68 cierra V* (296 modelos, como mucho 2 familias netas)

**Qué salió.** core-68 terminó el recorrido de V*: sus 296 modelos dan como mucho 2 familias netas, lo que está excluido experimentalmente, porque vemos al menos 3. *Comprobado con código.* La línea 10D queda cerrada, sin sucesor, como pidió el dueño.

**Registro:** R1030–R1037.

## 17 de diciembre de 2026 (quincuagésima primera entrada) · Frente B, parte 9: con exactamente 3 copias, el color del Modelo Estándar no puede salir de la red invariante; la salida es la vía SU(6) del frente A

**Qué salió.** Todo bajo la hipótesis H1 (p·θ³p par, es decir, elemento de orden 6 y no 12).
- **R1280–R1281, forma correcta de R1274:** b > 0 si y solo si I contiene un vector de norma 2 mod 4. Dicho de otro modo, b = 0 ⇔ I = J(2) con J par. Las raíces de nivel 1, y cualquier factor de nivel impar con Cartan en I, fuerzan b > 0. *Demostración en papel; pasos enteros en Lean.* El recíproco original no se sigue; queda como conjetura (R1286).
- **R1282–R1283:** con b = 0, I es A₂(2)³ o E₆*(6), para toda red de Niemeier y todo plano. Por tanto, "exactamente 3 copias quirales" equivale a I = A₂(2)³. *Código exacto, vía E₈ y E₆.*
- **R1284–R1285, el no-go:** sobre A₂(2)³ con un desplazamiento quiral, el único grupo no abeliano visible es SU(3)₆³, uno por plano, con cada copia en (3,3,3). *Búsqueda completa con código.* Si el Cartan del gauge está dentro de I, exactamente 3 copias son incompatibles con un color visible del Modelo Estándar. La pista "nivel ≥ 2" de la parte 8 era demasiado optimista.
- **La salida:** romper la hipótesis, que es justo lo que hace el elemento de Weyl interno de A₅⁴D₄ (la vía del frente A, parte 5). Allí D₁ no cuenta familias, y hay que leer el número de familias del espectro.

**Registro:** R1280–R1286. Lean: `FrontB9`.

## 17 de diciembre de 2026 (quincuagésima entrada) · Frente B, parte 8: la mitad de "quiralidad ⇔ 3 | D₁" demostrada para toda red; "exactamente 3" ⇔ sin raíces invariantes de nivel 1

**Qué salió.**
- **Lema (R1270).** Sumar un vector sobre su órbita bajo el giro de orden 6 da un vector fijo. Eso obliga a 6·I* ⊂ I, así que el grupo discriminante de I, la red de momentos fija, solo tiene partes ℤ/2 y ℤ/3, con rangos fijados por D₁.
- **Teorema (R1271).** Los desplazamientos admisibles de orden 3 son exactamente los vectores isótropos no nulos de un espacio cuadrático sobre 𝔽₃ de dimensión 1 + 2·v₃(D₁). Por tanto, **si 3 no divide a D₁, ningún desplazamiento hace quiral el sector ⅙**, para toda red y todo plano. *Lean para los pasos aritméticos; los pasos de red están en papel.*
- **Suficiencia (R1273).** En las dos clases con D₁ = 3, I = A₂(2)³. Cada desplazamiento quiral está en el punto más profundo del hexágono en los tres planos a la vez, lo que da exactamente 27 = 3³ estados sin masa. Así el patrón (3,3,3) queda derivado, no solo observado. En las clases no quirales, I = E₆*(6): el pegamento E₆ es lo que mata la quiralidad. Falta la prueba general de suficiencia.
- **Qué decide b en 3 × 2ᵇ (R1274).** Está demostrado que b = 0 si y solo si todos los productos en I son pares. Observado en las 8 clases, sin demostrar: b > 0 exactamente cuando sobreviven raíces invariantes de nivel 1. Los factores de nivel ≥ 2 conviven con b = 0. **Consecuencia:** si el grupo del Modelo Estándar viene de raíces de nivel 1, salen 6 o 12 copias; con nivel ≥ 2 se mantiene el 3 exacto.
- **Los 9 estados del sector ½ (R1275–R1276)** son las esquinas de un 1̄0 de SU(3) en cada plano. Llevan toda la anomalía de las 3 copias (27 = 3 × 9), así que son los extras mínimos que exige la consistencia: ni una cuarta familia ni pares de Higgs. Podrían dar estructura de sabor; es una idea por comprobar.
- **Callejón:** la estructura de Eisenstein del plano del espacio-tiempo no separa las clases quirales de las no quirales.

**Registro:** R1270–R1276. Lean: `FrontB8`.

## 17 de diciembre de 2026 (cuadragésima novena entrada) · Frente A, parte 4: sobre la red umbral A₅⁴D₄ aparece el grupo del Modelo Estándar, pero sin quarks

**Qué se hizo.** Pusimos el modelo (6A | Z6-II) sobre N(A₅⁴D₄), la red de Niemeier umbral de lambencia 6, con el elemento de la forma 6A del frente B, parte 2. Ese elemento es interno, así que toda forma de extenderlo a los estados de la cuerda equivale a un desplazamiento de fase. Eso permite al motor del frente A, parte 3, calcularlo de forma exacta.

**Qué salió.**
- **Solo hay tres modelos consistentes (R1130):** U(1)²², SU(2)³ × U(1)¹⁹ y SU(3)² × SU(2) × U(1)¹⁷. Es una enumeración exhaustiva, no un recorrido de muestras. *Código, y Lean para un bloque.*
- **Los tres son consistentes (R1131–R1134).** Tienen invariancia modular completa (defecto de unos 2·10⁻¹⁵), N = 1, ningún taquión y anomalías canceladas exactamente. En dos de ellos se cumple Green–Schwarz en las 2024 componentes.
- **La clase con color (R1132–R1133)** tiene SU(3) × SU(3)′ × SU(2) × U(1)¹⁷ sin U(1) anómalo. Por primera vez el sector ⅓ lleva carga no abeliana. Pero el color es vectorial, y la materia quiral neta son 126 singletes y 6 dobletes de SU(2): 3 pares de carga opuesta, con aspecto de pares de Higgs. *Esta lectura es una idea por comprobar.*
- **El perfil "de color" (6)(6)(3,2,1)(3,2,1) de notas anteriores (R1135):** el color sí es quiral, pero ningún estado lleva color e isospín a la vez. No hay (3,2), así que no hay dobletes de quarks.
- **Con raíces, D₁ ya no es invariante (R1136).** El mismo automorfismo da (1,1,2) o (6,3,4) puntos fijos según se escriba como desplazamiento o como rotación. El "3 = D₁" de Leech no se traslada, pero D = 4 sobrevive. *Literatura: Kac, Kostant.*

**Qué significa.** Elegir por principio dio una respuesta finita, y apareció un modelo libre de anomalías con el grupo del Modelo Estándar. Pero el color y el isospín vienen de bloques ortogonales de la red, así que no hay quarks. El siguiente paso es poner SU(3) × SU(2) dentro de un mismo bloque SU(6), con el reparto 6 = 3 + 2 + 1.

**Registro:** R1130–R1137. Lean: `FrontA4`.

## 17 de diciembre de 2026 (cuadragésima octava entrada) · Frente B, parte 7: el mecanismo 24 → 3; el mismo plano ⅓ da D = 4, la quiralidad y las 3 copias

**Qué se hizo.** Buscamos por qué la versión geométrica da 24 familias y la no geométrica (Leech, frente A parte 3) da 3.

**Qué salió.**
- **R1260.** En el modelo quiral de Leech, los 3 estados fundamentales del sector ⅙ están etiquetados exactamente por los 3 puntos fijos del plano derecho que gira ⅓. Es el mismo plano que hace consistente D = 4. Las etiquetas de los otros planos, las direcciones de K3, desaparecen al pegar la red izquierda con la derecha. *Código, exacto.*
- **R1261.** Las 24 geométricas se reparten como 6 donde el plano ⅓ no gira, más 3 × 6 en sus 3 puntos fijos. En el sector ⅙ hay 12 = 3 × 4 en el modelo geométrico y 3 × 1 en Leech. *El agrupamiento es un argumento físico.*
- **R1262, fórmula.** El número de copias es D₁ = 12/i, donde 12 = 3 × 4 son los puntos fijos del giro derecho e i mide cómo se pega el plano del espacio-tiempo al resto de la red izquierda. *Código; aritmética en Lean.*
- **R1263, resultado principal.** El sector ⅙ puede ser quiral si y solo si sobreviven los 3 puntos fijos del plano ⅓, es decir, si 3 divide a D₁. *Comprobado en las 8 clases de plano; Lean demuestra la mitad "orden 2 ⇒ pares".*
- **R1264.** El 3 exacto no está forzado en general: una clase de N(A₁²⁴) es quiral con 6 = 3 × 2 copias. Las copias quirales son siempre 3 × 2ᵇ: el 3 viene siempre del plano ⅓ y es el mínimo. La clase (2,2,6,6) de N(A₁²⁴) repite exactamente el patrón de Leech y además tiene raíces.

**Qué significa.** El 3 ya no es un número suelto. Un solo plano, el que gira ⅓, da D = 4, hace posible la quiralidad y fija su multiplicidad mínima en 3. Sigue sin aparecer el grupo del Modelo Estándar.

**Registro:** R1260–R1266. Lean: `FrontB7`.

## 17 de diciembre de 2026 (cuadragésima séptima entrada) · Frente B, parte 6: con E6, las familias del Calabi–Yau van de cuatro en cuatro

**Qué se hizo.** Intentamos construir un fibrado gauge con 3 familias exactas: un triplete localizado y nada en el volumen.

**Qué salió.**
- **Para todo fibrado SU(3) que viene de K3 y es consistente en los puntos fijos, el número de familias del volumen es igual al número de tripletes (s = δ).** Así que las familias son s + 3δ = 4δ. Cada cuarteto tiene 1 familia en el volumen y 1 en cada uno de los 3 puntos fijos, y 24 = 6 × 4. Por tanto, **3 familias exactas son imposibles con E6**, y la idea R1246 se cierra como callejón (R1251–R1254). *Código, sobre una base y una malla de prueba; no está demostrado en general.*
- **Los fibrados planos quedan excluidos (R1252).** La regla de consistencia local pide valores distintos en los puntos aislados y en las curvas fijas, y un desplazamiento plano tiene el mismo en ambos. *La aritmética está en Lean; la regla local es un argumento físico.*
- **Queda una pista SU(5) (R1255),** con 3 familias exactas en el volumen. Pero el 3 está puesto a mano y el recuento en la curva C₀ no es fiable. *Idea por comprobar; no se espera que dé 3.*
- **Δ(54) no sale de la geometría (R1256).** La geometría solo da S₃, que permuta los tres puntos fijos. El ℤ₃ × ℤ₃ extra viene de reglas de selección de la cuerda en el punto orbifold (hep-ph/0611020 §3.2), que no son simetrías del Calabi–Yau liso.
- **Las multiplicidades proyectadas de los 36 bloques son enteros no negativos (R1250).** *Código.*

**Qué significa.** El Calabi–Yau geométrico da familias en cuartetos: 24 = 6 × 4. En cambio, el modelo asimétrico del frente A, que no tiene geometría interna, da 3 copias (R1126). Ese contraste, geometría → 24 y sin geometría → 3, apoya la idea de buscar sin enrollar dimensiones.

**Registro:** R1250–R1256. Lean: `FrontB6`.

## 17 de diciembre de 2026 (cuadragésima sexta entrada) · Frente A, parte 3: el modelo (6A | Z6-II) es consistente y quiral, con 3 copias; la red de Leech no da color

**Qué se hizo.** Escribimos un motor de orbifolds asimétricos (Narain–Sarmadi–Vafa) que construye cada sector a partir de los no torcidos con reglas modulares exactas, de modo que los puntos fijos y las fases salen del cálculo. Luego calculamos el modelo completo (6A | Z6-II) sobre la red de Leech.

**Qué salió.**
- **El motor reproduce los orbifolds simétricos de libro (R1120–R1122):**
  - Z3: N = 1, E6×SU(3)×E8, 36 familias;
  - Z6-II: N = 1, E6×U(1)²×E8, 24 familias = 2 + 12 + 6 + 4 por sectores, χ/2 = 24 otra vez.

  *Código.*
- **(6A | Z6-II) es modularmente invariante (R1123).** Las 36 piezas son consistentes entre sí bajo las dos transformaciones modulares, hasta 2·10⁻¹³. Las notas anteriores solo comprobaban que los conteos de estados fueran enteros, que es necesario pero no basta.
- **Espectro (R1124):** N = 1, sin taquiones, grupo gauge U(1)⁶.
  - Índice neto 90 = 3×27 del sector ⅙ + 9 del sector ½. Los dos sectores ⅓ se cancelan entre sí.
  - Todas las anomalías se cancelan sin haberlas impuesto.
  - Hay 178 multipletes quirales antes de masas. Sin término de Fayet–Iliopoulos, todos quedan sin masa en el origen.
- **No hay color ni isospín (R1125).** La red de Leech no tiene raíces, así que no hay ningún grupo no abeliano.
- **Las familias (R1126).** El Z6-II geométrico vuelve a dar el 24 de K3. El modelo asimétrico, sin geometría interna, da **3 copias, con 3 = D₁**, el número de puntos fijos del giro ⅙. Sin el grupo del Modelo Estándar, son copias de un patrón de cargas, no generaciones (*argumento físico*).

**Qué significa.** La consistencia de (6A | Z6-II) ya no se supone: está comprobada. El 3 sale forzado por la aritmética de la red, no elegido. Para tener color hacen falta redes con raíces, las de Niemeier, y ese es el siguiente paso.

**Registro:** R1120–R1127. Lean: `FrontA3`.

## 17 de diciembre de 2026 (cuadragésima quinta entrada) · Frente B, parte 5: las 24 familias son el 24 de K3, y aparece un 3 natural

**Qué se hizo.** Cerramos los huecos de la parte 4 y estudiamos el número de familias del Calabi–Yau Z = (K3 × T²)/ℤ₆ resuelto, construido con el automorfismo gemelo.

**Qué salió.**
- **La red entera.** Construimos una simetría explícita de H²(K3, ℤ) con las trazas de 6A. Sus subredes fijas coinciden con las de la superficie elíptica y con Artebani–Sarti y van Geemen–Sarti, y Ω está en un bloque de rotación de 120° (R1240). Encontramos en forma cerrada las secciones que faltaban, con discriminante 144 (R1241). *Código, en parte Lean; es un modelo entero válido, pero no se ha probado que sea el único.*
- **Invariancia modular.** El orbifold gemelo en D = 4 pasa todas las condiciones a un lazo conocidas: igualación de momentos, paridad y degeneraciones enteras 9, 9, 1, 9, 9 (R1242). *Código; las multiplicidades proyectadas no se han comprobado una a una.*
- **Las 24 familias son χ(K3) = 24 (R1243).** Z es una familia de K3 sobre una esfera, así que χ(Z) = 2·24.
- **Aparece un 3 natural (R1243–R1244).** Por sectores, 24 = 6 en el volumen + 3 × 6, un grupo de seis en cada uno de los **tres puntos fijos del plano del toro que gira ⅓**. Ese plano es el mismo que la igualación de niveles exige para D = 4. Un ℤ₃ sobrante permuta los tres puntos, así que las familias localizadas forman tripletes, como los de la simetría de sabor Δ(54). Bajo ese ℤ₃ las familias se reparten como 12 + 6ω + 6ω̄, igual que las 24 hebras bajo 6A² = 3A (igualdad de caracteres). *Código.*
- **Vías descartadas para llegar a 3 (R1245).** No hay cociente libre compatible con la fibración en K3. Tampoco hay líneas de Wilson, porque Z es simplemente conexo. *Argumento matemático.*
- **Idea que queda (R1246):** un fibrado gauge no estándar con índice cero en el volumen y una familia en cada punto fijo daría 3 familias saliendo del mismo plano que da D = 4. *Idea por comprobar.* La parte 6 está en marcha.

**Registro:** R1240–R1246. Lean: `FrontB5`.

## 17 de diciembre de 2026 (cuadragésima cuarta entrada) · Núcleo, parte 63: E8×E8 dentro de 6A tampoco da el Modelo Estándar con tres familias

**Qué salió.**
- **Clasificación nueva de los desplazamientos E8×E8 de Z6-II simétricos:** 61 clases modulares, de las que 14 son marcos 6A y 5 son 6A con P1.
- **15 370 modelos con líneas de Wilson** cumplen 6A en los 12 puntos fijos y P1. Todos están libres de anomalías.
- **Hay 592 bloques SU(5)₁ con exactamente 3 familias limpias,** pero no se pueden romper: no hay adjunto a nivel 1, y la SU(5) diagonal de nivel 2 es imposible en E8×E8.
- **Leyendo el Modelo Estándar con k_Y = 5/3,** lo mejor son 2 familias limpias.
- **Las lecturas SU(5) invertida** llevan siempre exóticos.
- **Se corrigió un fallo en la detección del Modelo Estándar de la parte 57.** Al arreglarlo no cambia ninguna conclusión.

*Todo comprobado por código, recorriendo todos los casos.*

**Qué significa.** Es el último resultado de la línea de filtrado en 10D. Ya solo queda por terminar la parte 68.

**Registro:** R980–R987.

## 17 de diciembre de 2026 (cuadragésima tercera entrada) · Frente A, parte 2: la quiralidad elegante es Z6-II (⅙, ⅓, ½), pero los fermiones libres no la construyen

**Qué se hizo.** Buscamos la forma más elegante de conseguir quiralidad en el modelo (6A | 1²3²) del frente A. También escribimos una calculadora de espectros para modelos de fermiones libres con fases racionales.

**Qué salió.**
- **La respuesta elegante es el giro Z6-II, con ángulos ⅙, ⅓ y ½ (R1114).**
  - Entre los giros de orden 6 de los tres planos internos que conservan algo de supersimetría y no dejan ningún plano fijo, solo hay dos (Z6-I y Z6-II), y solo Z6-II tiene como cuadrado el 3-ciclo del frente A.
  - Su cubo es exactamente la reflexión del plano fijo, así que la estructura 2 × 3 aporta sola el Z₂ necesario.
  - La condición N = 1 es literalmente ⅙ + ⅓ = ½.
  - Emparejado con 6A, todas las potencias tienen un primer nivel sin masa en los dos lados.

  *Aritmética en Lean; tabla de potencias por código; la consistencia del orbifold completo es una idea por comprobar.* Es una tercera vía independiente hacia Z6-II, tras core-10 y leech-spacetime-plane.
- **Calculadora de espectros (R1110).** Da el grupo gauge con los bosones torcidos, el número de supersimetrías, la quiralidad neta y los taquiones, y comprueba la invariancia modular término a término. Reproduce el modelo SO(44) y el conjunto NAHE (N = 1, 48 familias). *Código.*
- **Reglas KLT verificadas (R1111).** Las relaciones de fases se derivaron y se comprobaron numéricamente. El frente A, parte 1, contaba fermiones reales donde debían ser complejos.
- **Espectro completo del modelo de la parte 1 (R1112):** N = 2 y nunca quiral, o bien N = 0 con taquiones.
- **Callejón, avisado pronto (R1113, R1115, R1116).** Con fermiones libres no hay una completación quiral estable. (6A | −c) es quiral, pero tiene 96 taquiones, justo donde falla la regla del primer nivel sin masa (P1). Así que P1 funciona como criterio de estabilidad.

**Qué significa.** Tres criterios independientes señalan (6A | Z6-II). Para calcular su espectro hace falta una herramienta de orbifolds asimétricos, porque los fermiones libres no bastan.

**Registro:** R1110–R1117. Lean: `FrontA2`.

## 17 de diciembre de 2026 (cuadragésima segunda entrada) · Frente B, parte 4: un mismo automorfismo de K3 une los dos frentes, y la consistencia obliga a D ≤ 4

**Qué se hizo.** Buscamos por qué el espacio-tiempo deben ser las hebras fijas, y si el modelo del frente A, (6A | 1²3²), sale de K3.

**Qué salió.**
- **½ + ⅓ + ⅙ = 1 es un teorema sobre K3/ℤ₆ (R1230).** Los puntos de K3 se reparten en cuatro tipos de órbita según su estabilizador (1, 2, 3 y 6), con exactamente dos órbitas de cada tipo. Así, la característica de Euler orbifold vale 2·(1 + ½ + ⅓ + ⅙) = 4 = 24/6. La identidad dice que los puntos singulares pesan lo mismo que la parte libre, y eso pasa porque 6 es perfecto (1 + 2 + 3 = 6). *Lean y código.*
- **Existe el "gemelo no simpléctico" de 6A (R1232).** Sobre y² = x³ + (t² − α)²(t² − β)²(t² − γ)(t² − δ), la aplicación (x, y, t) ↦ (ωx, −y, −t) tiene orden 6 y multiplica la forma holomorfa Ω por ω, un tercio de vuelta. Sus trazas en la cohomología de K3 son 24, 2, 6, 8, las mismas que 6A, y tiene 2 puntos fijos. *Código; coherente con Artebani–Sarti, arXiv:0801.3101. Solo se comprobó la acción racional.*
- **Ese gemelo sobre K3 × T² da (6A | 1²3²), el modelo del frente A (R1233).** La CHL ℤ₆ (versión simpléctica) y el frente A son el mismo automorfismo en dos formas. *Coincidencia de caracteres; la dualidad completa es un argumento físico.*
- **La consistencia obliga a D ≤ 4 (R1234).** La igualación de niveles para σ, σ² y σ³ solo se cumple si exactamente un plano del toro gira ⅓, así que hay al menos dos direcciones compactas. Si las direcciones intactas son no compactas, sale D = 4 con espacio-tiempo = hebras fijas, y N = 2 aparece sin suponerla. *Código; la deducción es un argumento físico.* Supuestos que quedan:
  - que el giro sea el gemelo;
  - el principio de "dimensión máxima";
  - que basta la igualación de niveles (la invariancia modular completa no está comprobada).
- **Callejones (R1235).**
  - "Traza interna nula" no es una condición de consistencia: la CHL ℤ₆ también existe en D = 5 y D = 3.
  - Lorentz solo da una desigualdad.
  - Con el 6A simpléctico, la dimensión máxima sería D = 5.
- **Camino a N = 1 (R1236, conjetura).** (K3 × T²)/ℤ₆ resuelto es un Calabi–Yau fibrado en K3, con h¹¹ = 35, h²¹ = 11 y χ = 48. La cuerda heterótica sobre él daría N = 1 y quiralidad desde el mismo objeto. Con el embedding estándar salen 24 familias netas, que queda como pregunta abierta.

**Qué significa.** Es la primera vez que D = 4 sale de una condición de consistencia y no de un criterio elegido. Y un solo objeto, K3 con su automorfismo de orden 6, une los dos frentes.

**Registro:** R1230–R1236. Lean: `FrontB4`.

## 17 de diciembre de 2026 (cuadragésima primera entrada) · Frente B, partes 1–3: la regla del 4 sale de un principio y tiene tres caras (cuerdas, K3, dualidad)

**Cambio de rumbo (dueño, 17 de diciembre).** Se acaba el filtrado de compactificaciones en 10D. Las 10 (o 26) dimensiones son una cuenta de consistencia del contenido cuántico interno, no necesariamente espacio enrollado de verdad. La investigación sigue por dos frentes nuevos:
- **A:** cuerdas directamente en 4D (#605);
- **B:** moonshine, es decir, la regla del 4 dentro de la estructura de Leech, Conway y M24 (#606).

Criterio: una estructura nueva solo se justifica si explica varias cosas a la vez.

**Qué se hizo y qué salió.**
- **Primer principio (R1200).** Pedimos que *todas* las potencias del giro (g, g², g³, …) tengan un nivel sin masa. Eso obliga a que el número de hebras fijas sea 24/ψ(N), donde ψ(N) = N·∏(1 + 1/p) sobre los primos p que dividen a N; por ejemplo, ψ(6) = 6·(3/2)·(4/3) = 12. Así que D − 2 = 24/ψ(N), y la forma de ciclos queda fijada por completo. Pasan exactamente las 12 clases de M24 con un punto fijo, sin haber usado M24 en ningún momento. *Lean para los primos 2 y 3; código hasta N ≤ 40.*
- **Segundo principio (R1201).** Añadimos ½ + ⅓ + ⅙ = 1: las energías de vacío torcidas suman la no torcida. Eso solo ocurre si N es un número perfecto, igual a la suma de sus divisores propios (6 = 1 + 2 + 3). Solo sobrevive N = 6, es decir, 6A y D = 4. El rival 8A da ½ + ¼ + ⅛ = 7/8. *Lean.*
- **La versión fuerte de la conjetura "el Z₆ de 6A es el Z₆ del Modelo Estándar" queda refutada (R1210–R1211).** En los orbifolds de Leech, el Z₆ dual solo deja intacta un álgebra abeliana, y el elemento exp(2πiY) deja una no abeliana. El reparto "⅓ ↔ color, ½ ↔ isospín" era el de cualquier Z₆ principal. *Lean y código.*
- **K3 (R1214, R1220–R1221).** La fórmula de R1200 es exactamente la de los puntos fijos de un automorfismo simpléctico de una superficie K3 (Huybrechts, *Lectures on K3*, cap. 15; Nikulin; Mukai): orden 6 da 2 puntos fijos. Además, R1200 equivale a que todo cociente resuelto de K3 por un subgrupo vuelva a ser K3, con número de Euler 24 (DHVW). K3/ℤ₆ tiene singularidades 2A₅ + 2A₂ + 2A₁, con estabilizadores 2, 3 y 6, dos de cada; ahí aparece ½ + ⅓ + ⅙ = 1, por ahora como observación. *Literatura y código; Lean para orden 6.*
- **Tercera cara (R1224).** "Todas las potencias tienen un nivel sin masa" equivale a "todas las potencias están equilibradas" (m_ℓ = m_{N/ℓ}), es decir, son autoduales de Fricke. *Código exhaustivo sobre las 1575 formas; Lean para la mitad del enunciado.*
- **La cuerda CHL ℤ₆ en 4D (R1223)** es consistente, con η_{6A} contando dyones, pero no es quiral y su D = 4 es una entrada, no un resultado. *Literatura.*

**Qué significa.** Un solo objeto, K3 con un automorfismo de orden 6, da a la vez el 24, la forma 6A, el 2 de D − 2, el vínculo con M24 y las fracciones ½, ⅓, ⅙ (*conjetura de síntesis, R1226*). Falta deducir que "espacio-tiempo = hebras fijas", y siguen sin salir la quiralidad, las familias y el grupo del Modelo Estándar. La parte 4 del frente B está en marcha.

**Registro:** R1200–R1226. Lean: `FrontB`, `FrontB2`, `FrontB3`.

## 17 de diciembre de 2026 (cuadragésima entrada) · Frente A, parte 1: la regla del 4 escrita en lenguaje 4D, sin geometría

**Qué se hizo.** Formulamos la regla del 4 en el lenguaje de las cuerdas construidas directamente en 4D (Kawai–Lewellen–Tye; Antoniadis–Bachas–Kounnas), sin ninguna dimensión enrollada.

**Qué salió.**
- **Los cuatro términos 1/24, 1/48, 1/72 y 1/144 son cuatro campos corrientes:** un bosón, su fermión compañero, y esa misma pareja sobre una cuerda tres veces más larga. La cuenta 1/6 − 2·(1/24 + 1/48 + 1/72 + 1/144) = 0 da D = 4. *Lean y código.*
- **La supersimetría de la hoja de mundo cancela los ciclos pares,** así que en el lado supersimétrico solo hay que explicar el 3. Ahí D = 4 (forma 1²3²) es la única opción no trivial con primos 2 y 3. *Código, las 22 formas de 8 hebras.*
- **Al emparejar el lado izquierdo con el derecho, el par (6A | 1²3²) sale forzado.** *Código sobre las 1575 formas de 24 y Lean.*
- **Existe un modelo** (N = 2, con grupo gauge no torcido SO(4) × U(8) × U(4)³) que pasa los controles hechos, pero **no es quiral**. Las reglas de KLT se citaron de memoria; los artículos de 1987 no son de acceso abierto.

**Qué significa.** El frente A y el frente B llegan de forma independiente al mismo 6A y a D = 4. La parte 2 del frente A busca la quiralidad.

**Registro:** R1100–R1107. Lean: `FrontA`.

## 17 de diciembre de 2026 (trigésima novena entrada) · Núcleo, parte 67: la vía 3-3-1 se cierra en V*; un candidato SU(4) con tres familias pero fuera de 6A

**Qué salió.**
- **La vía 3-3-1 no da ninguna hipercarga de tres familias en los 60 modelos.** *Código, exacto.*
- **La vía con el color dentro de SU(4) sí da exactamente tres familias netas** en 17 modelos, con el Yukawa del top cúbico, pero con k_Y = 14/3 (sin² θ_W = 3/17) y muchos exóticos ligeros de carga ±1/2.
- **Matiz importante:** esos 60 modelos **no pasan la prueba R960*** de la parte 66, así que no son 6A en ningún marco. El candidato queda fuera del marco D = 4.

**Qué significa.** Es el último resultado de la línea de filtrado en 10D, que ahora se cierra.

**Registro:** R1020–R1026.

## 17 de diciembre de 2026 (trigésima octava entrada) · Núcleo, parte 66: qué exige de verdad la regla del 4

**Qué se hizo.** Seguimos la recomendación de la revisión de Astra y separamos tres preguntas:
- qué necesita R134 del generador global;
- qué se añadió al exigir 6A punto por punto;
- si hace falta un marco común.

**Qué salió.**
- **R134 solo necesita un marco del generador único θ̂ de la red de Narain:** forma izquierda interna 2²3²6² y P1 con fase trivial. No dice nada de los 12 giros locales. Esos giros son conjugados de θ̂ dentro de la teoría de Narain, así que no hay que imponer un marco común. *Argumento físico, con identidades comprobadas por código.*
- **El filtro local de la parte 57 solo es necesario en marcos que no mezclan geometría y gauge** (R1011). En ellos los 12 desplazamientos se mueven con el mismo elemento de Weyl. *El paso de redes está en Lean.*
- **La prueba de paridad de la parte 61 (R960) no es suficiente:** sin líneas de Wilson solo V* es 6A, pero 5 clases pasan R960. *Comprobado por código, exacto.*
- **Nueva prueba necesaria, R960*:** la transformada S de la identidad de R960 obliga a que det K = 15552/N₀², donde N₀ es el número de estados fundamentales torcidos. Separa los testigos 12/12 de los 6/12. *Código exacto; la aritmética está en Lean.*
- **Recorrido:**
  - 296 de los 6998 modelos de R960 pasan R960*;
  - 80 de los 82 modelos 12/12 sobreviven, y 76 de ellos tienen un marco explícito;
  - 216 solo podrían ser 6A en un marco que mezcle geometría y gauge;
  - **los 60 modelos de índice 3 fallan R960*.**

  Los 296 tienen como mucho 2 familias, así que R966 se refuerza.

**Qué significa.** La regla del 4 está mejor definida. La vía 3-3-1 en esos 60 modelos (parte 67, en marcha) pierde base, porque esos modelos no pasan la prueba nueva. Quedan abiertos los 216 modelos en marcos mixtos.

**Registro:** R1010–R1016. Lean: `FourDStrings.LocalGlobalFrame`.

## 17 de diciembre de 2026 (trigésima séptima entrada) · Núcleo, parte 64: auditoría de filtros; qué descarte es experimento y cuál suposición

**Qué se hizo.** Por petición del dueño, clasificamos los 17 filtros usados en los recorridos en cinco grupos: experimento, mixto, consistencia, suposición y marco D = 4. Luego repetimos los recorridos sin los filtros que son solo suposiciones.

**Qué salió.**
- **Experimento (6):**
  - al menos 3 familias;
  - 3 familias quirales netas: una cuarta familia secuencial está excluida por los ritmos del Higgs (1204.1252, 1207.0438);
  - nada de exóticos quirales bajo el Modelo Estándar;
  - la desintegración del protón;
  - nada de SU(5) sin romper;
  - nada de hipercarga anómala.
- **Mixto (1):** las cargas fraccionarias quirales están excluidas por experimento, pero si son vectoriales y pesadas es solo una suposición.
- **Consistencia (1):** invariancia modular, anomalías y coincidencia de niveles.
- **Suposición (7):**
  - la ventana de k_Y;
  - la ventana R730;
  - la unificación solo con contenido SM o MSSM;
  - solo nivel 1;
  - la hipercarga solo tipo SU(5);
  - el ajuste fino;
  - no exigir SUSY de supercompañeros.
- **Marco (2):** 6A y P1.
- **La ventana de k_Y no era la razón real de ningún descarte.** Sin ella, k_Y depende de los estados ligeros. Con quarks vectoriales a ≥ 2 TeV puede ir de 1,0 a 3,1, y con octetes y tripletes de SU(2) hasta 14 (*código, un lazo*). Al quitarla no se reabre nada en la hipercarga más barata de cada modelo: o no hay hipercarga de tres familias, o aparecen cargas fraccionarias quirales sin masa, que están excluidas por experimento.
- **Los recorridos repetidos confirman que los descartes se apoyan en experimento:**
  - el censo E8×E8;
  - los puntos SU(5);
  - los modelos 6A de la parte 57;
  - los 1281 modelos con 4, 6 u 8 familias.

  Las casi-soluciones leídas como "SU(5) invertida" dan tres familias completas, pero con 25–39 tipos de exóticos fraccionarios.
- **La única reapertura real es P47.** Se descartó por ajuste fino y por estar fuera de 6A, no por experimento. Para ser nuestro mundo, las piezas de color y SU(2) de su 24 tendrían que pesar unos pocos TeV, algo que el LHC podría ver.

**Advertencias.** Solo se probó la hipercarga de tres familias más barata de cada modelo. Además, 62 lecturas del censo y 8 modelos de la parte 57 se quedaron sin resolver por límite de tiempo.

**Registro:** R990–R997.

## 17 de diciembre de 2026 (trigésima sexta entrada) · Núcleo, parte 65: en P47, el top pesado y el Higgs ligero no caben en el mismo vacío

**Qué se hizo.** Seguimos la recomendación de la revisión de Astra. Construimos las matrices de masa completas de P47 en su mejor vacío plano, V16:
- dobletes y tripletes 23×20, con un coeficiente por operador compartido entre ambos;
- los bloques 10–1̄0;
- el Yukawa del top proyectado sobre los modos ligeros.

Antes buscamos cargas discretas residuales con el método de Dot, pero en V16 no protegen ningún estado.

**Qué salió.**
- **El Higgs del top (#4) se lleva una masa enorme**, μ = g·v₂ ≈ 6·10¹⁶ GeV, por un cúbico no torcido. Cualquier doblete que quede sin masa tiene como mucho un 10⁻² de #4. Por eso el Yukawa del top efectivo sale ≤ 5·10⁻⁴. *Comprobado por código.*
- **Si se fuerza #4 a ser ligero, top y charm salen con el mismo Yukawa, g.** La degeneración sigue protegida hasta el orden comprobado. *Comprobado por código, con coeficientes aleatorios.*
- **No hay separación doblete–triplete:** el doblete más ligero tiene un triplete de la misma masa.
- **Hay extras:** pares 5+5̄ a 10¹¹–10¹⁶ GeV y pares 10+1̄0 a ~10¹², ~10⁹ GeV y por debajo. Además, el adjunto sin masa, un octete de color, lo excluye el LHC.
- **Unificación a un lazo:** α_s = 0,087–0,096 con el Higgs ajustado, frente a 0,110 del MSSM en el mismo código.

**Qué significa.** P47 queda cerrado como modelo de nuestro mundo en sus vacíos controlados (*argumento físico*). Quedan abiertos los vacíos con vevs cerca de la escala de cuerda y la idea de un v₂ a la escala del TeV. Esa idea daría bosones W′ medibles en el LHC; hay que comprobarla.

**Registro:** R1000–R1006.

## 17 de diciembre de 2026 (trigésima quinta entrada) · Núcleo, parte 61: una prueba de 6A válida en cualquier marco; V* sigue sin dar tres familias

**Qué se hizo.** Al meter las líneas de Wilson en la red de Narain, el orbifold tiene un solo operador de giro, y los 12 giros locales de la parte 57 son ese mismo operador. Mezclar geometría y gauge es solo un cambio de marco, y la traza del giro sobre los estados no torcidos no cambia con él. Si el giro es 6A y se cumple P1, esa traza por un factor fijo de funciones eta debe ser la serie theta de una red par de rango 6. Por tanto, su coeficiente a₁ (el número de raíces de esa red) tiene que ser par. Es una condición necesaria.

**Qué salió.**
- **Las 16 casi-soluciones SU(7)² dan a₁ = 19 y 55, impares.** Ningún marco las hace 6A, ni siquiera mezclando. *Comprobado por código, exacto.*
- **El toro G2×SU(3)×SO(4) tiene el mismo grupo espacial que SU(3)³**, así que el recorrido de V* es idéntico en los dos. *Código y literatura: hep-ph/0409098, hep-th/0611095.*
- **Con la prueba nueva hay muchos más candidatos:** 6998 de 16 109 modelos de V* pasan, unas 50 veces los 138 de la parte 57. Así que el filtro por punto fijo era demasiado estricto, y 56 de los 138 incluso fallan la prueba nueva.
- **Ninguno contiene limpio nuestras tres familias.** En 6938 el número neto de dobletes de quarks es ≤ 2. En los otros 60 es 3, pero ninguna de las 1,28·10⁹ hipercargas probadas (k_Y ≤ 1,7, ventana R730 incluida) da 3 familias sin exóticos quirales. *Comprobado por código.*

**Qué significa.** La prueba de 6A ya no depende del marco: es un paso real para fijar qué exige la regla del 4. Queda un hueco: en esos 60 modelos la SU(2) débil vive dentro de una SU(3), y romperla con vevs, como en los modelos 3-3-1, no se ha estudiado.

**Registro:** R960–R966.

## 17 de diciembre de 2026 (trigésima cuarta entrada) · Núcleo, parte 62: los tripletes ocultos rompen la simetría de P47 en grado 13, pero no la salvan

**Qué se hizo.** El problema central de P47 es una simetría R exacta en el plano 2. Impide que el adjunto, una partícula pesada que debería tener masa, la consiga. La parte 59 dejó una rendija: si los tripletes de la SU(3) oculta toman valor en el vacío, la ruptura podría empezar en grado 10. Aquí añadimos las reglas exactas de contracción de SU(3) y comprobamos las condiciones D de planitud.

**Qué salió.**
- **El término de grado 10 no era un invariante real.** Usa cuatro veces el mismo triplete, y eso no se puede contraer a un singlete. El primer término genuino que rompe la simetría tiene **grado 13**, y es un óptimo demostrado. *Comprobado por código.*
- **Existe una dirección D-plana en la que ese término no se anula.** *Comprobado por código, suponiendo una componente por triplete.*
- **Pero siempre lo domina un término que conserva la simetría.** Todo término de grado 13 que rompe contiene uno de cinco cúbicos simétricos, unas 10 potencias de ε más grandes. El primer término "puro" aparece en grado 14, y la planitud obliga a anularlo. *Contención exacta; la comparación de tamaños es un argumento físico.*
- **No aparecen vacíos de cancelación:** de 15 soportes resueltos, ninguno converge. *Comprobado por código, sin ser exhaustivo.*
- **Aunque se forzara la ruptura, se queda corta.** La masa del adjunto saldría de unos 4·10⁸–8·10¹⁰ GeV, de 400 a 10⁵ veces por debajo de lo que pide la unificación supersimétrica.
- **V16:** 18 pares con masa al orden 6 es el **óptimo demostrado**. *Comprobado por código, con vevs solo de singletes.*

**Qué significa.** El problema del adjunto en P47 se mantiene con más firmeza. P47 sigue siendo nuestro modelo más realista en lo que toca a familias y al top, pero este fallo es estructural.

**Siguiente paso:** comprobar si P47 da a la vez un top pesado y un Higgs ligero en el mismo vacío, con matrices de masa completas. Es una recomendación de la revisión de Astra.

**Registro:** R970–R975.

## 17 de diciembre de 2026 (trigésima tercera entrada) · Núcleo, parte 43: la ventana de cargas confinadas tampoco da tres familias en los modelos con E8 espectador

**Qué se hizo.** El teorema R730 deja una ventana: k_Y = 4/3 o 3/2 serían posibles si las cargas fraccionarias quedan confinadas por un grupo oculto, como los quarks dentro de los protones. Aquí construimos el espectro quiral completo, incluidos los estados de las líneas de Wilson, de 52 modelos de muestra con un E8 "espectador" (R764). Todos cancelan sus anomalías; el término de Green–Schwarz cuadra con c = 1/12. Por el camino arreglamos tres fallos de la maquinaria:
- un desbordamiento de enteros;
- unas matrices de transformación gigantes en la forma normal de Smith;
- un peso inicial mal elegido en su(6).

**Qué salió.**
- **No hay ninguna clase oculta con la carga de centro que pide la ventana** (h_c = 1/12 o 1/24), en ninguno de los tipos B, B′, C ni C′.
- **Los modelos de tipo B no tienen ni un doblete de quarks (3,2), y los B′ tienen solo uno.** Tres familias son imposibles con cualquier k_Y. La búsqueda exacta de tres familias con cargas confinadas no encuentra nada hasta k_Y = 6.
- **Los 13 modelos de tipo A tienen todos el mismo espectro**, y ninguna hipercarga con tres familias por debajo de 1.7.

*Comprobado por código en la muestra de 52 modelos.* La muestra no es exhaustiva: cada línea tiene 19 683 modelos y cada uno tarda 5–25 minutos.

**Qué significa.** La ventana de cargas confinadas no rescata el camino del E8 espectador. Si aparece otro punto de nivel 1 con el color y la SU(2) en factores distintos, el filtro barato R730 se aplicará primero.

**Registro:** R780–R784.

## 17 de diciembre de 2026 (trigésima segunda entrada) · Núcleo, parte 60: con la regla correcta, el camino E8×E8 sigue cerrado

**Qué se hizo.** Varios resultados que cerraron el camino E8×E8 Z6-II se calcularon con la regla de acoplamientos vieja, la "H", que la parte 58 mostró incorrecta. Era el caso del punto SU(5)-en-su(6)₁ con k_Y = 5/3, que no se dejaba romper. Los revisamos con la regla correcta. El punto D4+E7+E8 es un orbifold de red y le faltan los datos que necesita la regla exacta: puntos fijos, osciladores y fases γ. Por eso allí usamos dos reglas "envolventes" que permiten todo lo que la regla exacta permite: lo que falta con ellas falta con seguridad.

**Qué salió.**
- **La SU(5) no se puede romper con ningún valor de vacío de ningún campo, con cualquier regla.** Es pura teoría de grupos: los 238 candidatos son singletes de su(5). *Comprobado por código, exacto.*
- **Top y charm siguen degenerados.** El acoplamiento del top y la masa vectorial principal son cúbicos no torcidos, así que son seguros; la masa que rompería la degeneración necesita grado ≥ 5. *Comprobado por código.*
- **Ningún acoplamiento de grado 3 cambia.** La regla correcta puede bajar 266 de las 1108 entradas de las tablas de grados, todas a grados 4–6, y no sube ninguna. Las tablas de dobletes y tripletes no cambian.
- **Los acoplamientos que podrían desaparecer empeoran el modelo.** De las 10 masas del sector de Higgs, solo 6 son seguras; si fallan las otras 4, quedarían pares ligeros de más.
- **P50a y P50b conservan sus Yukawas renormalizables:** el top sigue permitido. *Comprobado por código.*
- **El resto de resultados con la regla vieja no afecta al veredicto D = 4:** la lista completa está en `notes/core-60.md` §9.

**Qué significa.** El cierre del camino E8×E8 no dependía de la regla equivocada: se apoya en teoría de grupos y en acoplamientos seguros. El trabajo vuelve a la línea 6A (V*), ya con la regla correcta desde el principio.

**Registro:** R950–R956.

## 17 de diciembre de 2026 (trigésima primera entrada) · Núcleo, parte 57: V*, el puente dentro de 6A, no da tres familias

**Qué se hizo.** La parte 56 encontró que V* = (0⁷, 1/6, (1/3)⁷, 1/2) es la única clase Spin(32)/Z2 de Z6-II que encaja en la forma 6A, la que da D = 4. Aquí recorrimos todas sus líneas de Wilson discretas sobre el toro SU(3)³: la de orden 3 en el plano SU(3) y todos los pares de orden 2, en forma entera y espinorial, con todas las maneras de subirlas a la red. Cada modelo tuvo que pasar tres filtros:
- invariancia modular;
- la forma 6A en los 12 puntos fijos;
- la cota de energía.

**Qué salió.**
- **138 modelos** superan los tres filtros, con 17 grupos gauge distintos. Todos están libres de anomalías.
- **Ninguno tiene tres familias.** Con SU(5) a nivel 1 salen como mucho 2.
  - Hay 10 lecturas tipo Modelo Estándar, pero todas tienen una sola familia neta de dobletes de quarks, partículas exóticas con carga fraccionaria y una hipercarga anómala.
  - La SU(5) diagonal de nivel 2 es imposible: no hay los pares de partículas que harían falta para romperla.
- **El 6A es lo que mata la tercera familia.** Si relajamos el filtro a la cota de energía sola, aparecen 16 modelos SU(7)×SU(7) o SU(7)×SU(6) con exactamente 3 familias de SU(5). Pero solo 6 de sus 12 giros locales son 6A, y su SU(5) no se puede romper.

*Comprobado por código, enumeración exacta.* Supuestos: el toro SU(3)³, líneas discretas, sin mezcla entre geometría y gauge, y la ventana de cargas confinadas sin explorar.

**Qué significa.** Dentro del marco 6A, este puente no lleva a tres familias. Las 16 casi-soluciones son la pista que queda.

**Siguiente paso:** ver si las casi-soluciones se vuelven 6A en todos los puntos cuando la geometría y el gauge se mezclan en puntos con simetría aumentada, y probar otro toro Z6-II (G2×SU(3)×SO(4)).

**Registro:** R920–R925.

## 17 de diciembre de 2026 (trigésima entrada) · Núcleo, partes 58 y 59: la regla correcta de acoplamientos de la cuerda, y lo que cambia en P47 y P50a

**Qué se hizo.** En una cuerda heterótica en orbifold, no todas las combinaciones de partículas pueden acoplarse. Hay reglas de selección, y una de ellas es la conservación de una "carga R" en cada uno de los tres planos internos. Hasta ahora el repositorio usaba dos versiones de esa regla. La versión "H" resultó demasiado permisiva: admitía saltos de carga que la invariancia bajo el giro prohíbe. La versión estricta resultó demasiado exigente. Leímos los artículos originales (arXiv:1107.2137, 1301.2322, 1308.3435). La regla correcta es la conservación de la carga R módulo 6, 3 y 2 en cada plano, con un término extra cuando hay una línea de Wilson en ese plano. Ahora está implementada en `core_fiftyeight.rules_ok_lit`. *Comprobado leyendo la literatura y por código.*

**Qué salió.**
- **P47.** El bloqueo de P47 se mantiene: la simetría R es exacta hasta el grado 15 y solo puede romperse a partir del grado 16. Este último resultado es un óptimo demostrado con programación entera. Se mantienen:
  - el acoplamiento de Yukawa del quark top;
  - los acoplamientos de las tres familias;
  - el vacío mínimo plano a todos los órdenes;
  - la necesidad de ajuste fino para separar los dobletes de los tripletes.

  Los vacíos extendidos V9 y V12 dejan de ser planos. El mejor vacío nuevo, V16, da masa a 18 pares de 5+5̄ al orden 6 y a los 20 al orden 9. El 18 es el mejor encontrado, no un máximo demostrado. La separación entre el top y el charm ya no sale dentro de la región plana. *Comprobado por código, salvo los máximos de la búsqueda de vacíos.*
- **P50a y P50b.** Pierden las ventajas que había encontrado la parte 55. Los vacíos de cancelación dejan de ser válidos, y el vacío V_a, que daba masa a los 11 pares sobrantes, ya no es plano. Ninguno de los tres modelos tiene un vacío controlado en el que la partícula pesada en el adjunto gane masa. *Comprobado por código; en P50a la confianza es media, porque la búsqueda fue aleatoria.*

**Qué significa.** P47 sigue siendo nuestro mejor modelo. Su problema central, una simetría exacta que impide dar masa a esa partícula pesada, ahora está más firme, no menos. Unos 40 resultados antiguos se calcularon con la regla vieja. La parte 60 revisa ahora con la regla correcta el camino E8×E8, que habíamos dado por cerrado.

**Registro:** R930–R936 y R940–R946.

## 17 de diciembre de 2026 (vigésima novena entrada) · Núcleo, parte 55: P50a arregla los dos fallos de P47, pero en vacíos distintos

- **R900** (*comprobado por código*). Con la regla H del repositorio, en P50a y P50b la simetría R del plano 2 se rompe a grado bajo
  (términos cúbicos S0·θ·θ⁴ con dos singletes θ; a grado 6 no sobrevive ninguna carga R). Con la regla estricta (Δ₂ ≡ 0 mod 3) sigue exacta
  hasta grado 7, como en P47. **Todo lo siguiente depende de qué regla es la correcta** (sin resolver).
- **R901–R902** (*comprobado por código*). Vacío mínimo: F- y D-plano, pero los (10 + 1̄0) y el adjunto quedan sin masa. **Vacío V_a de
  P50a** (23 vevs, F-plano hasta grado 7, D-plano con FI): **los 11 pares vectoriales ganan masa** ((5 + 5̄) a orden ≤ 6, (10 + 1̄0) a
  orden 8); en P47 lo máximo era 20–21 de 23. Pero el adjunto sigue sin masa y V_a no es plano a grado 8. P50b llega como mucho a 15/17 y 0/2.
- **R903–R904** (*comprobado por código, coeficientes O(1) aleatorios, semillas fijas*). **Ahora sí existen vacíos por cancelación**
  (11 soportes en P50a, 5 en P50b, residuo < 10⁻¹⁴), y en los que conservan SU(5)₂ **el adjunto gana masa** (2·10¹⁵–4·10¹⁷ GeV en P50a;
  hasta 5·10¹³ en P50b). Romper hasta el Modelo Estándar exige |Φ| ≈ 0,6–1,7 M_cuerda.
- **R905** (*argumento físico*). Las reglas no separan D de L ni Q de U, E; en V_a, un par de Higgs ligero cuesta un solo ajuste complejo
  (cuatro en P47).
- **R906** (*a un lazo con SUSY; dos lazos sin ella*). Con SUSY, la unificación exacta pide el adjunto a 10¹²–3·10¹³ GeV; los vacíos lo dan
  20–4000 veces más pesado (el mejor de P50b, un ajuste del 2–5 %). Sin SUSY, el mejor caso falla un 8 %.
- **Siguiente.** Decidir la regla H frente a la R estricta (arXiv:1107.2137, 1301.2322) y buscar un vacío por cancelación que contenga
  el soporte de V_a.

## 17 de diciembre de 2026 (vigésima octava entrada) · Núcleo, parte 56: P47 queda fuera del marco 6A; hay una sola clase Spin(32)/Z2 que encaja (V*)

- **R910** (*argumento físico; aritmética de formas comprobada por código*). El teorema de D = 4 (R134) trata el giro sobre los 24 bosones
  transversos izquierdos (2 de espacio-tiempo, 6 geométricos y 16 gauge): restringe **cómo actúa el giro** sobre el sector gauge, no qué
  retículo es. Con la rotación Z6-II en los bosones geométricos, 6A exige forma **1²2¹3²6¹** en los 16 bosones gauge; P47 tiene
  1¹⁶2¹6¹ en los 24.
- **R911** (*comprobado por código, exacto*). Energías izquierdas mínimas de los sectores torcidos (independientes del marco): 6A exige
  al menos (−1/6, −1/3, −1/2). P47 da (−1/6, −1/3, 0) y cumple la condición 1/6 (P1); **P50b y 4 de las 6 variantes de P50a dan −2/3**
  y no pueden ser giros 6A en ningún punto de moduli.
- **R912–R913** (*comprobado por código*). Ninguno de los 296 tipos de elementos de Weyl de so(32) de orden que divide a 6 da a la clase
  de P47 la forma 1²2¹3²6¹, ni en puntos su(3)³ ni en el retículo de Niemeier D₁₆⁺ ⊕ E8.
- **R914** (*comprobado por código, exacto*). De las 75 clases de desplazamiento Spin(32)/Z2 Z6-II, 7 son marcos 6A y **exactamente una
  cumple además la condición 1/6: V* = (0⁷, 1/6, (1/3)⁷, 1/2)**, con energías torcidas exactamente las de 6A (−1/6, −1/3, −1/2), grupo
  SO(14) × SU(7) × U(1)³ y descripción de Niemeier con automorfismo 6A. core-50 no la exploró.
- **R915** (*argumento físico*). **Veredicto (c): por ahora, la historia de D = 4 y la fenomenología de P47/P50 están desacopladas.** Queda
  abierto el caso de líneas de Wilson que amplían el álgebra gauge. El puente: buscar tres familias sobre V*.

## 17 de diciembre de 2026 (vigésima séptima entrada) · Núcleo, parte 54: los umbrales de cuerda de P47 son universales

- **R890** (*comprobado por código, exacto*). Espectros N = 2 de los sectores ⟨θ²⟩ (Z3, fija el plano 3, lleva W5 y W6) y ⟨θ³⟩ (Z2, fija
  el plano 2), con el test de anomalías 6D H − V = 244. Las líneas de Wilson sí distinguen SU(5) del SU(3) oculto, pero en el Modelo
  Estándar (k = 2, 2, 10/3) los coeficientes son iguales en cada clase: (12, 12, 20) en ⟨θ²⟩ y (48, 48, 80) en ⟨θ³⟩.
- **R891–R892** (*código para los coeficientes; teoría de grupos para la parte constante*). Como Y = Y_a + Y_b, todo el Modelo Estándar
  está dentro del SU(5)₂ diagonal: **Δ(α₃⁻¹ − α₂⁻¹) = Δ(α₂⁻¹ − α₁⁻¹) = 0 para todo T y U**. Ningún modulus ayuda, con o sin SUSY; solo
  mueven el acoplo común (perturbatividad: Im T₃ ≲ 50, Im T₂ ≲ 19 con SUSY).
- **R893** (*comprobado por código*). Umbral de la ruptura SU(5) × SU(5) → Modelo Estándar sin fragmentos ligeros: exige bosones X/Y a
  ≤ 2·10¹³ GeV, unas 200 veces por debajo del límite de desintegración del protón. Excluido.
- **R894** (*comprobado por código*). Con un Q ligero, el ajuste es exacto (α_s = 0,1180) con v₂/v₃ ≈ 0,1–0,23 y M_XY = 4,5–8,8·10¹⁵ GeV;
  ya no hace falta el segundo fragmento de core-52, pero el Q ligero sigue costando el ajuste de core-53.
- **Veredicto.** P47 no encaja los acoplos sin superpartners y sin ajuste fino, para ningún valor de los moduli. Con SUSY, 0,8 %.

## 17 de diciembre de 2026 (vigésima sexta entrada) · Núcleo, parte 50: P47 no es el único; dos modelos nuevos de tres familias (P50a, P50b)

- **R850** (*comprobado por código, exhaustivo*). Hay exactamente 75 desplazamientos Z6-II inequivalentes de Spin(32)/Z2 (51 enteros,
  24 espinoriales); core-47 solo cubría 17 clases. Sin líneas de Wilson, toda diagonal tiene n(15) = −1.
- **R851–R853** (*comprobado por código*). La etapa w3w2b termina (565 modelos, ninguno de tres familias). Barrido completo de las
  estructuras con número impar de familias y sin 15: 7379 modelos, todos invariantes modulares y sin anomalías no abelianas; tres familias
  solo con una línea de Wilson espinorial de orden 2.
- **R854–R855** (*comprobado por código*). Los 53 modelos de tres familias son **tres espectros distintos**: P47 (46 copias), **P50a**
  (SU(5)² × SU(2) × U(1)⁷; vectoriales 10(5 + 5̄) + 1(10 + 1̄0) + 24, la mitad que P47) y **P50b** (SU(5)² × SU(3) × U(1)⁶; 17(5 + 5̄) +
  2(10 + 1̄0) + 24). Ambos pasan todos los criterios: tres familias exactas sin exóticos, sin cargas fraccionarias libres, k_Y = 10/3, un 24
  físico con FI cancelable, Yukawas top y down permitidos.
- **R856** (*a un lazo, coeficientes de orden uno*). Sin SUSY y con masas ligadas al vacío: P50a falla un 23,2 %, P50b un 18,0 % (P47
  17,1 %). Con SUSY, los tres al 0,13 %. **Ninguno mejora la unificación sin SUSY** sin un Q ligero ajustado.
- **Siguiente.** El tratamiento de vacío de core-48 para P50a (el más barato), comprobando si tiene la simetría R oculta de P47 (R860).

## 17 de diciembre de 2026 (vigésima quinta entrada) · Núcleo, parte 53: P47 no da un Q ligero de forma natural; si existiera, se mezclaría con el top

- **R881** (*comprobado por código, aritmética exacta*). Ninguna regla de P47 (gauge, Z6, momento H, γ, grupo espacial, simetría R del
  plano 2) distingue Q de U y E en los 18 pares 10 × 1̄0, ni D de L en los 460 pares 5 × 5̄: **ninguna simetría que sobreviva al vacío
  puede dejar Q ligero y U, E pesados**. La simetría R protege multipletes enteros, y un 10 + 1̄0 completo a 1,5 TeV falla la unificación
  en un 58 %.
- **R882** (*órdenes comprobados por código; escalas por conteo de potencias*). Q, U y E ganan masa al mismo orden (6 en V12, 8 en V9):
  5·10¹¹–4·10¹⁵ GeV. Un Q a 1,5–300 TeV exige una cancelación de 1 parte en 10⁶–10¹².
- **R883** (*comprobado por código*). El segundo fragmento ligero también es un ajuste: D va con L; el octete va siempre con el triplete
  (1, 3, 0) y, a la misma masa, falla al menos un 5 %; separarlos lleva M_X por encima de la escala de cuerda.
- **R880, R884** (*comprobado por código; límites leídos*). Los tres 10 y seis 1̄0 forman un único grupo conectado por masas, y los 1̄0
  de θ³ llevan el acoplo del top: **Q se mezclaría con el top** (T → tZ, tH; B → tW) y se desintegraría de forma inmediata. Aplican los
  límites de producción por pares (T > 1,48 TeV, B > 1,49 TeV), no los de partículas estables.
- **Siguiente.** Umbrales de cuerda de P47 (sectores N = 2): si aportan +3 a +4 unidades en α₃⁻¹ − α₂⁻¹, no hace falta ningún fragmento
  ligero y desaparece el ajuste.

## 17 de diciembre de 2026 (vigésima cuarta entrada) · Núcleo, parte 52: el quark vectorial de P47 sin SUSY; límites del LHC y dos lazos

- **R870** (*literatura leída*). Límites al 95 % para dobletes vectoriales (T, B) con Y = 1/6 que se desintegran a la tercera generación:
  ATLAS 1,37 TeV (arXiv:1808.02343), CMS 1,48–1,56 TeV (arXiv:2209.07327), revisiones 1,49–1,52 TeV (arXiv:2405.17605,
  arXiv:2412.01761). **Hoy, m_Q < ~1,5 TeV está excluido.** HL-LHC (proyección de CMS): descubrimiento a 5σ hasta 1,44 TeV, exclusión hasta
  1,75 TeV. Si Q no se mezcla con la tercera generación, sería estable en colisionadores y aplicarían otros límites (no calculado).
- **R871–R873** (*comprobado por código a dos lazos; k₃ = k₂ = 2, k_Y = 10/3*). **Q solo ya no basta**: falla un 8–12 % entre 1 y 10 TeV
  (α_s ≈ 0,128–0,132). **Q más un fragmento ligero más (D, dos D, el octete fermiónico o el octete escalar) ajusta exactamente**
  α_s = 0,1180 y sin²θ_W = 0,23121 para todo m_Q entre 1,5 TeV y ~300 TeV, con M_X = 5·10¹⁵–5·10¹⁶ GeV y M_cuerda = 4,0–4,9·10¹⁷ GeV. La
  desintegración del protón pone el techo m_Q ≲ 10^5,5–10^6 GeV. Corrige la columna de sin²θ_W de core-49 (sin afectar a su métrica).
- **R874–R875** (*argumento físico*). **Ventana: ~1,5 TeV a 300–1000 TeV.** Viable (no choca con ningún dato), pero comprobable solo en el
  extremo bajo (el HL-LHC cubre ~1,5–1,75 TeV). Un descubrimiento apoyaría P47; no ver nada no lo descarta. El vacío da a estos pares masas
  de 10¹³–10¹⁵ GeV, así que un Q ligero es un ajuste fino salvo que lo proteja una simetría.

## 17 de diciembre de 2026 (vigésima tercera entrada) · Núcleo, parte 51: una simetría R oculta impide el vacío bueno de P47

- **R860** (*comprobado por código*). Superpotencial explícito hasta grado 8 en los singletes, con hasta tres inserciones Tr(ΦΦ̄): sin
  términos solo de vevs por debajo de grado 5; 54 a grado 5, 1467 a grado 6, 342 a grado 7 y 11 142 a grado 8. **Todo término tiene
  exactamente tres singletes θ**: la carga R del plano 2 (1/3 por singlete θ) suma 1 en cada término hasta grado 9. Es una simetría R
  exacta, que se rompe por primera vez a grado 10 (o 7 si el triplete oculto de U2 toma vev).
- **R861** (*simbólico, base de Gröbner*). Por debajo de orden 11, un adjunto masivo obliga a v₃ = v₂ (SU(5)₂ intacto); romper a
  SU(3) × SU(2) × U(1) necesita términos Tr(ΦΦ̄)³, de orden ≥ 11.
- **R862–R863** (*fórmulas simbólicas; búsqueda numérica comprobada por código + Nelson–Seiberg*). Con esa simetría R, cada término
  solo de vevs debe anularse por separado: la planitud término a término de core-48 queda forzada, no supuesta. En 52 000 + 33 000
  conjuntos de vevs, ninguno converge a un vacío SUSY (residuos 0,6–1,2; un control sin la simetría converge a 10⁻¹⁶).
  **Veredicto: con coeficientes genéricos y vevs controlados, P47 no tiene vacío por cancelación.**
- **R864** (*argumento físico*). Doblete–triplete: por debajo de orden 11 las matrices son idénticas; hace falta ajuste fino (no hay 50
  ni 75 para el mecanismo de compañero ausente).
- **R865** (*comprobado por código a un lazo*). Con SUSY a 1 TeV, un adjunto ligero *ayuda*: α_s = 0,118 con m_A ≈ 3,5·10¹³ GeV, justo la
  escala natural ε⁵ M_s ≈ 10¹³ GeV, que la simetría R de P47 impide. Sin SUSY el adjunto no ayuda (falla un 8–9 %).
- **Siguiente.** Filtro barato de carga R del plano 2 en los barridos (buscar modelos de tres familias donde la simetría se rompa pronto).

## 17 de diciembre de 2026 (vigésima segunda entrada) · Núcleo, parte 48: el vacío de P47 todavía no funciona

- **R830** (*comprobado por código*). Vevs diagonales del plano 3 más el singlete FI (θ³): D-plano con todos los U(1) y **F-plano a todos
  los órdenes** (todos los campos con vev tienen carga R del plano 2 nula). Efecto secundario: el cociente v₂/v₃ (la dirección del 24)
  es un modulus plano.
- **R831–R832** (*reglas de selección, comprobado por código; vacíos extendidos con búsqueda MILP*). En el vacío mínimo solo 11 de los
  23 pares vectoriales ganan masa (cúbica); 9 (5 + 5̄), 3 (10 + 1̄0) y el octete y triplete adjuntos quedan sin masa a todos los órdenes, y
  la unificación SUSY de R824 falla. Con vevs extra de singletes: V9 es F-plano hasta orden 7 y da masa a los 20 (5 + 5̄) a orden 6, pero
  los (10 + 1̄0) solo a orden 8; con F-planitud y masas hasta orden 6, lo máximo es 20–21 de 23 (cota dual). Esas masas,
  ε⁴–ε⁶ M_cuerda ≈ 10¹¹–10¹⁵ GeV, quedan por debajo de M_X. **El adjunto no gana masa en ningún vacío F-plano término a término.**
- **R833** (*reglas de selección*). **Doblete–triplete: no.** En cada par, la masa del doblete es la del triplete con v₃ → v₂: mismo
  rango genérico. Hace falta ajuste fino o v₂ ≪ v₃.
- **R834** (*argumentos de CFT; reglas comprobadas por código*). θ³θ³U2 tiene coeficiente g, independiente de los moduli, y matriz
  g·𝟙: degeneración top–charm exacta en el vacío mínimo; en los vacíos extendidos queda un solo top pesado con y_t = g.
- **R835** (*comprobado por código*). Las 160 variantes muestran el mismo patrón: el problema es de toda la clase.
- **Siguiente.** Buscar vacíos F-planos por cancelación entre varios términos (no término a término) que den masa al adjunto cerca de
  6·10¹⁵ GeV.

## 17 de diciembre de 2026 (vigésima primera entrada) · Núcleo, parte 49: las 160 variantes son un solo modelo, P47; sin SUSY solo con un quark vectorial ligero

- **R840** (*comprobado por código, por invariantes*). Las 160 variantes de tres familias tienen la misma huella espectral y caen en una
  sola clase de equivalencia del retículo: **son P47 con 160 etiquetados distintos** (las 8 con −3 familias son copias CP).
- **R841** (*comprobado por código*). Para todas: sin exóticos quirales ni sexteto; 0 cargas fraccionarias libres (234 de 416 pesos
  fraccionarios, todos con color); un 24 físico; FI cancelado a nivel de Cartan con SU(5)₂ y en el vacío del Modelo Estándar; Yukawas
  del top y down permitidos.
- **R842** (*reglas de selección*). 11 de los 20 pares (5 + 5̄) ganan masa cúbica con el vev bifundamental; los 3 (10 + 1̄0) y el 24
  físico no tienen masa cúbica. Corrige el test "espejo" de core-47, que comprobaba 10·10·5̄, no invariante.
- **R843–R845** (*comprobado por código a un lazo, k = 2*). Con SUSY espacio-temporal: desviación 0,9 % (0,1–0,8 % con umbrales del
  vacío). **Sin esa SUSY**, con masas libres: un único doblete vectorial de quarks Q = (3, 2, 1/6) a 1 TeV da α_s y sin²θ_W al 3,4 %; 900
  de los 917 patrones al 5 % contienen un Q ligero. Con multipletes casi completos (factor ≤ 10) no hay ajuste al 5 %.
- **R846** (*argumento físico*). Con los operadores de masa de orden más bajo, Q siempre queda entre U y E: el mejor punto sin SUSY se
  desvía un 17 %. Un Q 100 veces más ligero exige una cancelación ajustada; **si la naturaleza fuera por ahí, predeciría un doblete
  vectorial de quarks ligero**.
- **Siguiente.** Operadores cuárticos de masa de los tres (10 + 1̄0) (con core-48), dos lazos en los mejores patrones, y la etapa
  `w3w2b` sin terminar del barrido de core-47 (único sitio donde podría haber otro modelo de tres familias).

## 17 de diciembre de 2026 (vigésima entrada) · Núcleo, parte 45: censo Z6-II de nivel 1 cerrado; un quinto punto SU(5) en A1+D4+E6+E8

- **R800** (*comprobado por código*). La búsqueda de marcos se rehízo entera: todo automorfismo de diagrama con Φ entero por todo
  desplazamiento resuelto exactamente mod 12, con test de ajuste de niveles en el sector θ. Control: c96 se reproduce exactamente. Los
  marcos con todos los sectores torcidos vacíos no son orbifolds válidos.
- **R801** (*comprobado por código, dentro de la construcción de core-17*). c88, c89 y c70: **no hay orbifold consistente**. c101 y
  c87 sí tienen marco (fuera del límite de 40, o con un intercambio de patas D4).
- **R802** (*comprobado por código*). c107 era un error: hace falta la trialidad de D4. Su único suelo ≤ 1,7 es 5/3 tipo SU(5), con
  **dos** familias exactas (como c75 y c83).
- **R803–R804** (*comprobado por código*). A1+D4+E6+E8 arreglado (tolerancia de `fr`): **quinto punto SU(5)** con k_Y = 5/3, tres familias
  y cargas cuantizadas; misma obstrucción que R622 (romperlo cuesta k_Y ≥ 8/3).
- **R805** (*comprobado por código*). En c87, c101 y c107 la ventana confinada está vacía. **Con E8 × E8, todo camino a tres familias con
  k_Y ≤ 1,7 es un SU(5) dentro de su(6)₁ que no se puede romper**: la vía abierta es P47 (Spin(32)/Z2).

## 17 de diciembre de 2026 (decimonovena entrada) · Núcleo, parte 47: P47, un SU(5) de nivel 2 con tres familias limpias que pasa cargas, top y acoplos (con SUSY)

- **R820–R821** (*comprobado por código*). En el punto AFIU no hay cargas fraccionarias libres (357 de 740 pesos fraccionarios, todos
  con color), ni en el vacío SU(5)₂ ni en SU(3)₂ × SU(2)₂ × U(1)_Y. La carga está cuantizada en todo el retículo Spin(32)/Z2: k_Y = 10/3 + 4m
  a niveles (2, 2), y AFIU está en el suelo (sin²θ_W = 3/8 en la escala de cuerda).
- **R822** (*comprobado por código; la exclusión es argumento físico*). AFIU tiene un **sexteto de color (6̄, 1, 2/3) sin compañero**:
  queda sin masa mientras el color no se rompa, lo que el experimento excluye. Eso mata AFIU.
- **R823** (*reglas de selección*). El Yukawa del top **sí está permitido** en AFIU (1̄0·1̄0·5̄ con dos campos θ³ y uno no torcido del
  plano 2); la frase de AFIU que lo niega cita un término no invariante. Corrige lo que R815 repetía.
- **R824** (*comprobado por código a un lazo*). En AFIU los exóticos ligeros llevan α₃ a un polo de Landau a ~10⁹ GeV; sin SUSY
  espacio-temporal, α_s = 0,071.
- **R825** (*comprobado por código*). Barrido de **3537 modelos invariantes modulares**, todos sin anomalías no abelianas (corrigiendo la
  condición: 3V·W debe ser par). Sin líneas de Wilson siempre aparece un 15 quiral; una línea de Wilson con 2w no entero lo elimina.
  Con W5 espinorial + W6 entera, 160 de 1735 modelos tienen tres familias.
- **R826, P47** (*espectro exacto; Yukawas por reglas de selección; acoplos a un lazo con supuestos*). V = (1/6)(−1, 1⁸, 2⁵, 3, 0),
  W5 = (1/4)(−1, 1⁴, −1, 3³, −1⁶, 3), W6 = (1/2)(0⁶, 1³, 0⁵, −1, 2); grupo SU(5) × SU(5) × SU(3) × U(1)⁶. **Exactamente tres familias del
  Modelo Estándar, sin exóticos quirales ni sexteto**, más pares vectoriales 3(10 + 1̄0) + 20(5 + 5̄) y dos 24. Sin cargas fraccionarias
  libres, k_Y = 10/3, top permitido (θ³θ³U2 y θθθ⁴), FI cancelado manteniendo SU(5)₂. **Con SUSY espacio-temporal, unificación a un
  lazo: M_X ≈ 10¹⁶ GeV, α_s = 0,110**, si los pares vectoriales pesan al menos M_X. Sin esa SUSY, falla (α_s ≈ 0,07).
- **Falta.** Masas de los pares vectoriales en el vacío, F-planitud, Higgs ligeros (doblete–triplete), coeficientes de Yukawa y dos
  lazos con umbrales; comparar las 160 variantes de tres familias.

## 17 de diciembre de 2026 (decimoctava entrada) · Núcleo, parte 46: el SU(5) de nivel 2 llega con la cuerda Spin(32)/Z2, no con E8 × E8

- **R810** (*literatura, leída en la fuente TeX de arXiv*). R790 ya estaba en Aldazabal–Font–Ibáñez–Uranga (AFIU), hep-th/9410206
  §5, ec. (p10). Los modelos conocidos de nivel 2 usan el retículo Spin(32)/Z2: permutando bloques SO(10) (Z4, Z2 × Z2) o rompiendo dos
  factores de nivel 1 a su diagonal con una dirección plana, como el modelo Z6-II de hep-th/9508033 §5.2.
- **R811** (*comprobado por código*). Reproducción exacta del modelo AFIU Z6-II: SU(6) × SU(5) × SO(8) × U(1)³, todos los sectores y
  cargas como en su tabla, sin anomalías no abelianas y con un U(1) anómalo.
- **R812** (*recuentos comprobados por código; planitud, argumento físico*). Vevs del tercer plano rompen SU(6) × SU(5) al **SU(5)
  diagonal de nivel 2** (k_Y = 10/3, sin²θ_W = 3/8): 3 familias netas, un 15̄ exótico y 9 5 extra, y **un adjunto 24 que sobrevive**.
  Hay una solución D-plana que cancela el FI. R814 (*argumento físico*): vevs desiguales rompen a SU(3)₂ × SU(2)₂ × U(1)_Y.
- **R813** (*simbólico, comprobado por código*). E8 × E8 Z6-II no puede dar SU(5) de nivel 2 con ninguna línea de Wilson.
- **R815** (*veredicto*). La ruta viable es cambiar de retículo gauge a Spin(32)/Z2 (en E8 × E8 haría falta Z2 × Z6, Z3 × Z6, Z6 × Z6,
  Z12, Z8-II, Z2 × Z4 o Z4 × Z4). Problemas del modelo AFIU (según ellos): un sexteto de color en el 15̄, sin Yukawa del top a nivel
  árbol, doblete–triplete abierto.

## 17 de diciembre de 2026 (decimoséptima entrada) · Núcleo, parte 44: en E8 × E8 Z6-II el intercambio E8 ↔ E8 es imposible

- **R790** (*en papel, aritmética comprobada por código*). Un elemento del orbifold con punto fijo, rotación de orden par n y que
  intercambia los dos E8 solo ajusta niveles si 2(nu)² ≡ S (mod 4), con S = n₁² + n₂² + n₃²; como (nu)² es par y S ≡ 2 para toda
  rotación supersimétrica, **el intercambio nunca puede actuar en un punto fijo**.
- **R791–R792** (*en papel; comprobado por código en los 27 desplazamientos*). Z6-II no tiene dirección fija, así que ningún orbifold
  E8 × E8 Z6-II contiene el intercambio; el código modular del repositorio lo confirma con controles positivos y negativos.
- **R793** (*ideas por comprobar*). Rutas alternativas: líneas de Wilson no conmutativas, construcciones asimétricas u otros
  orbifolds con dirección fija.

## 17 de diciembre de 2026 (decimosexta entrada) · Núcleo, parte 39: censo Z6-II de nivel 1 completo (78 de 83 clases); R720 se cumple

- **R740** (*comprobado por código*). 42 de las 47 clases que faltaban ya tienen espectro; 9 habían fallado en core-32 por un error
  (un marco con fase que no era raíz sexta de la unidad detenía todo el bucle), corregido en `core_thirtytwo.py`. Siguen sin espectro
  c107, c70, c87, c88, c89 y c101.
- **R741–R742** (*comprobado por código*). Ninguna de las 830 lecturas nuevas da tres familias con k_Y ≤ 1,7; las 20 búsquedas
  cortadas de core-32 quedan resueltas (14 sin nada ≤ 1,7). Suelos finitos sin cota: 47/12 (c58), 95/12 (c76), 13/6 (c94, c95).
- **c75 y c83**: suelo 5/3 tipo SU(5), pero con **exactamente dos familias netas**; tres exigen salirse de la escalera y dejar cargas
  fraccionarias (por R720).
- **R743–R744** (*comprobado por código*). En las 78 clases con espectro: todo suelo terminado ≥ 5/3; todo valor cuantizado en
  5/3 + 4m; todo 5/3 tipo SU(5); los valores fuera de la escalera dejan cargas fraccionarias. **Los cuatro puntos su(6)₁ de R621
  siguen siendo los únicos con tres familias dentro del presupuesto.** (Cuantización comprobada en pesos sin masa y raíces, no en
  los estados masivos.)

## 17 de diciembre de 2026 (decimoquinta entrada) · Núcleo, parte 42: subir de nivel no saca de la trampa SU(5) en los puntos que tenemos

- **R770–R771** (*demostrado en papel; aritmética en Lean*: `FourDStrings.HyperchargeGlueLevel`). Con color de nivel k₃ y su(2)_L de
  nivel k₂, la cuantización de cargas obliga a que h_J = k₃/3 + k₂/4 + k_Y/4 sea entero: k_Y = k_min + 4m (con h_c añadido si un grupo
  oculto confina). Lo que fija sin²θ_W en la escala de cuerda es k_Y/k₂ (sin²θ_W = 1/(1 + k_Y/k₂)); con niveles iguales (k ≤ 9) **solo
  5/3 cabe**: el valor SU(5). Otros valores exigen niveles distintos (4/3 en (2, 4); 13/9 en (1, 6) y (4, 6)).
- **R772** (*comprobado por código*). Inventario de 602 casos con color o su(2)_L de nivel > 1 (77 puntos del censo y los cuatro
  equilibrados): el color de nivel 2 nunca da tres familias (sin dobletes de quarks, aunque hay octetos adjuntos, p. ej. en c48);
  su(2)_L de nivel 2 tampoco. Tres familias solo con color de nivel 1 y su(2)_L = su(2)₃.
- **R773–R774** (*comprobado por código*). c57, c61, c76, c84, c104 y c108 (color en su(4)₁, su(2)_L = su(2)₃) llegan a **k_Y = 5/3 con
  cuatro familias completas** y una hipercarga tipo Pati–Salam, no SU(5); las cargas fraccionarias quedan todas confinadas (un elemento
  central oculto de peso 1/2), y la obstrucción R593 no aplica. Pero su(2)₃ da sin²θ_W(M_s) = 9/14 y, a un lazo, 0,34–0,40 en M_Z
  (medido 0,231): **excluidos por los acoplos** salvo umbrales enormes.
- **Siguiente.** Ningún punto congelado tiene su(3) de nivel 3 ni su(3)₂ con dobletes de quarks: probar SU(5) de nivel 2 (k_Y = 10/3,
  con adjuntos para romperlo) exige construcciones nuevas (orbifolds de permutación).

## 17 de diciembre de 2026 (decimocuarta entrada) · Núcleo, parte 41: la pista del E8 espectador (R714) queda cerrada

- **R760–R761** (*comprobado por código, exhaustivo, con un lema propio*). Ninguna de las seis líneas de Wilson del E8 espectador de
  D4+E8² se completa en un modelo Z6-II consistente: una sola traslación nunca funciona (normas incompatibles módulo p), y con sus
  imágenes bajo el giro (3 grupos por línea de orden 2, 19 602 por línea de orden 3) el giro mueve toda posible completación del
  retículo a otra distinta, así que el orbifold no existe. Controles positivos y una prueba independiente coinciden.
- **R762** (*comprobado por código*). Las de orden 2 fallan además por el ajuste de niveles del sector θ (aparece un estado de peso 1/24).
- **R763** (*comprobado por código, exhaustivo*). De las 43 líneas del E8 espectador, una se completa exactamente cuando a² ≡ 0 (mod p):
  fallan las 30 "de raíz" (incluidas las seis de R714); las 13 que funcionan no dejan ningún su(3) de nivel 1 en ese E8.
- **R764** (*comprobado por código en una muestra, más R720*). En 52 modelos consistentes construidos con esas 13 líneas, si aparecen
  su(3)₁ y su(2)₁ están en factores distintos, así que k_Y ≥ 17/3 con cargas cuantizadas. Solo queda la ventana de cargas confinadas
  (R730), no construida. **R714 queda refutada.**

## 17 de diciembre de 2026 (decimotercera entrada) · Núcleo, parte 40: el sabor en el punto su(6)₁; SU(5) intacto da top = charm

- **R750** (*exacto, código + teoría de grupos*). Los 238 posibles campos de vev (singletes del Modelo Estándar con Y = 0) son
  singletes del su(5) dentro de su(6)₁, y Y está en ese su(5) con los coeficientes GUT de libro. **Todo vacío de vevs conserva un SU(5)
  exacto** (coherente con R622). La materia forma conjuntos completos de SU(5) × SU(3) de familia.
- **R751** (*exacto*). **Separación doblete–triplete imposible con vevs** a cualquier grado: cada doblete de Higgs tiene la misma
  masa que su triplete de color. Hace falta romper SU(5) sin vevs.
- **R752** (*exacto, solo regla gauge*). Los 12 vevs de R683 no bastan: el 10̄ no recibe masa a ningún orden.
- **R753** (*comprobado por código*). Con Q y u^c en el mismo 10, el único cúbico g·T·T_a·H^a da **top y charm degenerados**
  (m_t − m_c ≤ 2g|μ₀/μ| ~ ε²); ningún alineamiento del Higgs da rango 1 con y_t ~ g.
- **R754** (*modelo numérico con reglas de selección*). SU(5) fuerza Y_e = Y_dᵀ; m_s/m_b de orden uno (mediana 0,35) y ángulos CKM de
  orden uno (|V_us| ≈ 0,5, |V_cb| ≈ 0,7), frente a 0,225 y 0,041 medidos.
- **R755** (*condicional, separación modelada a mano*). Si una línea de Wilson separara el 10 del plano 1, saldría m_c/m_t ≈ 1,2 ε³
  (1/136 con ε ≈ 0,18), pero m_u/m_c y |V_cb| seguirían mal. Como el núcleo 36 descarta esa línea de Wilson de orden 2 o 3, **el
  sabor del punto su(6)₁ no es compatible con las jerarquías medidas** con nuestras reglas.

## 17 de diciembre de 2026 (duodécima entrada) · Núcleo, parte 36: ninguna ruptura geométrica de orden 2 o 3 rompe el su(6)₁

- **R710** (*comprobado por código, exacto*). En los cuatro puntos 5/3, el su(6)₁ del Modelo Estándar vive dentro de un E8 entero que
  se separa del resto del retículo, y sobre él el giro actúa como un desplazamiento gauge de orden 6 (etiquetas de Kac s₂ = s₇ = 1).
- **R711** (*comprobado por código*). Todas las representaciones de su(6) del espectro son minúsculas y los moduli de peso cero son
  singletes: R622 cubre toda deformación continua. Si conserva el Modelo Estándar, conserva SU(5).
- **R712** (*comprobado por código, los 6⁸ casos y la clasificación de Kac*). 7776 desplazamientos conservan las raíces del Modelo
  Estándar; ninguno deja Y libre de raíces cargadas. Lo mínimo que lo haría es de orden 7, fuera de los primos 2 y 3.
- **R713** (*comprobado por código, todos los casos*). 80 líneas de Wilson de orden 2 y 528 de orden 3 en cada E8 del Modelo Estándar:
  ninguna conserva su(3) y su(2) de nivel 1 (lo más cercano, nivel 3).
- **R715** (*argumento físico con apoyo de código*). **Nada de orden 2 o 3 rompe el su(6)₁**: la unificación a ~1,5·10¹⁶ GeV de la
  línea de Astra (R694, R703) se queda sin mecanismo de ruptura, salvo k_Y ≈ 2,2 (R622) o un elemento de orden 7.
- **R714** (*idea por comprobar*). La única pista: en el E8 "espectador" de D4+E8², 3 + 3 líneas de Wilson conservan un
  su(3) + su(3) + su(2) de nivel 1, un color nuevo fuera del su(6) del Modelo Estándar, de tipo trinificación. Falta el ajuste de
  niveles de los sectores torcidos y el espectro.

## 17 de diciembre de 2026 (undécima entrada) · Núcleo, parte 38: con cargas fraccionarias confinadas tampoco se abre la ventana

- **R730–R731** (*demostración en papel; aritmética en Lean sin sorry*: `FourDStrings.HyperchargeGlueHidden`). Generalización de R720
  con un grupo oculto H de nivel 1 que confina: si un elemento c del centro de H compensa todas las cargas fraccionarias, entonces
  h_J = 1/3 + 1/4 + h_c + k_Y/4 es entero, así que k_Y = k_min(h_c) + 4m. Mínimos: sin pegado 5/3 (SU(5)); su(2) 2/3, su(3) 1/3,
  su(4) fundamental 1/6 (estos tres solo con un bosón extra tipo GUT); E6 3, E7 8/3; espinores de so(10)/so(14)/so(16) 19/6, 13/6,
  5/3. Con centros de primos 2 y 3, la ventana 1,26–1,7 solo admite **4/3, 3/2 y 5/3**.
- **R732–R733** (*comprobado por código*). 37/15 de la línea de Astra cae exactamente en la escalera (pegado con los dos su(5)
  ocultos, h_J = 2); 19/9 exige un Z9 que no existe y, en efecto, deja 54 pesos libres fraccionarios; k = 2 (R474) tiene el pegado
  pero no lo cumple: la escalera es necesaria, no suficiente. 17/3 y 29/3 de Z6-I están en la escalera sin pegado.
- **R734–R735** (*comprobado por código*). Confinar añade condiciones y nunca baja un suelo; en los cuatro puntos 5/3 la búsqueda
  exacta en todas las clases de la ventana solo da el 5/3 de SU(5). **Todo punto calculado queda fuera**; 4/3 o 3/2 solo podrían
  aparecer en las 20 búsquedas cortadas y las 47 clases Z6-II sin calcular (núcleo 39).
- **CI.** La prueba del contraejemplo Z3 de R721 dependía del orden de la solución en cada máquina; ahora compara módulo Weyl.

## 17 de diciembre de 2026 (décima entrada) · Línea de Astra, parte 24: espectro completo y dos lazos; el ajuste del 3 % sobrevive

- **R700–R701** (*comprobado por código, exacto*). Espectro de D4 + E7 + E8 con su(6)₁ derivado, no supuesto: de las 12 asignaciones
  de quiralidad de los sectores torcidos solo una cancela todas las anomalías (con un axión de Green–Schwarz y la condición
  gravitatoria), y es exactamente el espectro congelado de 403 estados. Contenido su(6): 7×6 + 13×6̄ + 3×15 + 20, es decir 3 familias
  netas más (10+10̄) + 10×(5+5̄) en lenguaje SU(5). La "anomalía" de R555 era un artefacto de convención (cadena de su(6) 4-1-0-2-3).
- **R702** (*comprobado por código*). b₆ = +1 con el espectro completo (como en R694). Ningún factor oculto confina por encima de v.
- **R703** (*comprobado por código a dos lazos, con supuestos*). Con SUSY espacio-temporal a 1 TeV, **ventana del 3 % en
  v ≈ 1,1–1,6·10¹⁶ GeV** (ajustando α_s: sin²θ_W = 0,2319, +0,3 %); α_cuerda⁻¹ ≈ 24–29, M_cuerda ≈ 3,8·10¹⁷ GeV. Condición nueva: los
  estados vectoriales extra deben pesar más de ~10¹⁴ GeV (si no, polo de Landau).
- **R704** (*comprobado por código*). Sin esa SUSY no hay ventana al 3 % ni al 5 % (al 10 %, v ≈ 2,4–5,6·10¹⁴ GeV).
- **Tensión abierta.** R622 dice que los vevs no rompen ese su(6) dentro del presupuesto; la ruptura tiene que ser geométrica (núcleo 36).

## 17 de diciembre de 2026 (novena entrada) · Núcleo, parte 37: con cargas enteras, k_Y = 5/3 + 4m; 5/3 solo dentro de SU(5)

- **R720** (*demostrado en la nota; los pasos de retículo clave, en Lean sin sorry*: `FourDStrings.HyperchargeGlue`). Hipótesis:
  retículo de cargas par y autodual; color y su(2)_L de nivel 1; Y ortogonal a ellos en la parte izquierda; **todo vector del
  retículo (también los masivos) con carga cuantizada como en el Modelo Estándar**. Entonces **k_Y = 5/3 + 4m** con m ≥ 0, y
  k_Y = 5/3 solo si Y es la hipercarga de un su(5) de raíces que contiene color y su(2)_L. No hace falta contar familias: la
  ausencia de cargas fraccionarias basta. Idea de la prueba: la clase de pegado de Y en S*/S = ℤ/3 × ℤ/2 es única, (3̄, doblete),
  de norma 7/6; su levantamiento tiene norma par 2n, así que |Y|² = 2n − 7/6 ≥ 5/6.
- **R721** (*comprobado por código*). **R623 es falsa tal como estaba**: el orbifold Z3 de libro de E8 × E8 (E6 × SU(3) × E8), con
  color y su(2)_L en E6, da todos los índices ≥ 3 con k_Y = 7/6, alcanzado; pero 68 de 111 pesos tienen carga fraccionaria.
  R623 queda refutada; su parte de datos se mantiene.
- **R722–R723** (*comprobado por código*). En D4 + E7 + E8, la Y de 5/3 es la proyección de las 6 raíces leptoquark de su(6) y los
  403 pesos tienen carga cuantizada. En el Z3, exigir cargas cuantizadas sube el suelo de 7/6 a 5/3 exacto. El 17/3 de Z6-I está en
  la escalera 5/3 + 4m.
- **R724** (*argumento físico*). En los puntos tipo Gepner vale una versión de teoría conforme; creo que es el argumento de
  Schellekens (Phys. Lett. B237 (1990) 363), sin releer. Si se permiten cargas fraccionarias confinadas por un grupo oculto, la cota
  baja (k_Y ≥ 1/3 con un su(3)₁ oculto).
- **Consecuencia.** Con cargas enteras, quedarse en el presupuesto obliga a un SU(5), que los vevs no pueden romper (R622): la ruptura
  geométrica (núcleo 36) es la ruta principal, y la otra es medir cuánto baja k_Y con cargas fraccionarias confinadas.

## 17 de diciembre de 2026 (octava entrada) · Núcleo, parte 35: el acoplo del top sale de orden uno (y_t = g); censo justo de Z6-I

- **R670–R672** (*comprobado por código*; #587). En D4 + E7 + E8 con su(6)₁, los 528 acoplos cúbicos no torcidos permitidos son
  todos no nulos y solo toman cuatro valores de teoría de grupos (1/√3, √(2/3), 1 y 2/√3, en unidades de g). La regla de momento H
  deja 36 de los 72 tripletes Q u^c H_u de core-34, todos con **fuerza exactamente g**: el top sale con un acoplo de orden uno, como el
  medido. Los acoplos entre las tres familias quirales (todas en el plano 2) quedan prohibidos; la copia vectorial del plano 1
  permanece ligera y transmite el acoplo. Pega: la matriz de masas tipo up tiene rango 2 a nivel cúbico, y el charm podría salir tan
  pesado como el top si el Higgs ligero no apunta bien; eso depende del vacío.
- **R673** (*solo reglas de selección*; #588). Los acoplos down y de leptones también son cúbicos con fuerza g si d^c y L ligeros
  son no torcidos, y de grado ≥ 5 si son torcidos. Con vevs genéricos no sobrevive ningún par de Higgs ligero: el problema
  doblete–triplete, abierto.
- **R674** (*comprobado por código*; #595). Censo completo de Z6-I: 8977 planos × 163 rectas → 95 clases, 15 con color de nivel 1.
  Dos clases su(7)₁ nuevas llegan a 5/3 para Q + u^c, pero ese mínimo no lo alcanza una hipercarga real; exigiendo cargas libres
  enteras, el mejor Z6-I es **17/3 ≈ 5,7**.
- **R675** (*idea con apoyo de código*; #596; supera a R665). Con las condiciones "suelo alcanzado" y "sin cargas fraccionarias
  libres", **Z6-II da 5/3 y Z6-I ≥ 17/3** con presupuesto 1,7. Preferencia bajo supuestos explícitos (nivel 1, cotas del censo, un
  representante por firma, primer marco consistente), no una derivación de D = 4.

## 17 de diciembre de 2026 (séptima entrada) · Núcleo, parte 32: en todo punto con color de nivel 1, lo mejor es 5/3 dentro de un SU(5) que los vevs no pueden romper

- **R620** (*comprobado por código*). Barrido del suelo exacto de k_Y con tres familias (filtro u^c primero): 606 lecturas en 41
  puntos (cinco de los seis de la forma equilibrada y 36 de las 83 clases Z6-II con color de nivel 1). 111 fallan el filtro u^c,
  9 no tienen tres u^c, 456 no tienen ninguna hipercarga de tres familias, 6 la tienen por encima del presupuesto (13/6 a 95/12),
  20 búsquedas topan con el límite de 5 min y **4 dan 5/3 exacto**.
- **R621** (*comprobado por código*). Las cuatro (D4+E7+E8, A2+D4+E6+E8, A2²+D4+E6+E8, D4+E8²) usan siempre el mismo mecanismo: color y
  su(2)_L dentro de un su(6)₁, como el Modelo Estándar dentro de SU(5). Contenido neto: **tres familias y nada más**, sin cargas
  fraccionarias libres y sin anomalías U(1).
- **R622** (*comprobado por código*). **Ningún vacío que conserve el Modelo Estándar rompe ese SU(5) dentro del presupuesto**:
  romperlo con tres familias cuesta k_Y ≥ 2197/987 ≈ 2,23 (D4+E7+E8), 2911/1329 ≈ 2,19 (D4+E8²) y 8/3 en los otros dos. Esto choca con la
  salida de la parte 23 de la línea de Astra (romper su(6) con vevs a ~1,5·10¹⁶ GeV): con vevs de campos, no cabe. Queda la ruptura
  geométrica (líneas de Wilson o un punto vecino del espacio de moduli).
- **R624** (*la desigualdad es una prueba; comprobada en cada lectura*). Cota de Cauchy–Schwarz k_Y ≥ 8/|P|²: tres u^c del sector no
  torcido cuestan siempre ≥ 4/3; algo más barato necesita estados torcidos. La cota es exacta en 269 de 597 lecturas.
- **R623** (*conjetura*). Tres familias con color y su(2)_L de nivel 1 exigen k_Y ≥ 5/3, con igualdad solo dentro de un SU(5) de nivel 1.
- **R625** (*comprobado por código*). R555 era un error de etiquetado (raíces fuera de orden): el contenido correcto es
  3 × (15 + 2·6̄), sin anomalía. R555 queda superado.
- **Siguiente.** Ruptura geométrica del su(6)₁ (línea de Wilson o punto vecino de moduli) conservando tres familias y Y = 5/3; las 47
  clases Z6-II que faltan.

## 17 de diciembre de 2026 (sexta entrada) · Línea de Astra, parte 23: los umbrales de cuerda son iguales para las tres fuerzas; los acoplos encajan si su(6) se rompe a ~1,5·10¹⁶ GeV

- **R690–R691** (*comprobado por código, exacto*). Coeficientes N=2 (fórmula de trazas de core-26, extendida) para color, SU(2)_L e
  Y/√k_Y en D4 + E7 + E8 con su(6)₁: **los tres iguales** (b = 12 en el plano B2, −12 en el B3). La hipercarga 5/3 vive entera en
  su(6)₁: el punto se comporta como una GUT de cuerda tipo SU(5) a nivel 1.
- **R692–R693** (*parte de moduli comprobada por código; parte constante, argumento físico*). Δ₂ − Δ_Y = Δ₃ − Δ₂ = 0 para todo T y U:
  **los umbrales de moduli no pueden mover un acoplo respecto de otro**. No hay región de moduli que salve R684.
- **R694** (*comprobado por código a un lazo; que su(6) se rompa ahí es una idea por comprobar*). Como todo el Modelo Estándar está en
  su(6), los acoplos se unifican donde se rompe su(6), no en M_cuerda. **Con SUSY espacio-temporal y ruptura a v ≈ 1,4–2,1·10¹⁶ GeV,
  los dos valores medidos salen a menos del 3 %** (v = 1,5·10¹⁶: sin²θ_W = 0,2296, α_s = 0,116); por encima corre solo su(6)
  (b₆ = +1), con α⁻¹ = 25,4 y M_cuerda = 3,7·10¹⁷ GeV. Sin esa SUSY no hay ventana (ajustando sin²θ_W, α_s = 0,071).
- **Siguiente.** Un vacío D- y F-plano que rompa su(6)₁ hasta el Modelo Estándar con vevs ~0,03·M_cuerda (línea de core-32; a nivel 1
  no hay escalares adjuntos), el espectro completo con pares vectoriales (cambia b₆) y R694 a dos lazos.

## 17 de diciembre de 2026 (quinta entrada) · Línea de Astra, parte 22: el punto su(6)₁ con 5/3 pasa la prueba de cargas pero no la de acoplos

- **R680–R681** (*comprobado por código, aritmética exacta*; espectro quiral neto de core-30). En el encaje de D4 + E7 + E8 con
  color y su(2)_L dentro de su(6)₁, Y deja sin romper exactamente SU(3)_c × SU(2)_L dentro de su(6), y los cinco factores ocultos
  conmutan con Y y confinan. De los 403 estados, 114 tienen carga fraccionaria, pero **ninguno libre**: un elemento central
  reproduce e^{2πiQ} en todos, en las 32 maneras de romper los factores ocultos. El suelo de k_Y con cargas físicas es **5/3 exacto**.
- **R682** (*comprobado por código, índice neto*). Las tres familias forman un triplete del su(3)₁ oculto del factor 1: una
  **simetría de familia SU(3) gaugeada**, que hay que romper para que no confine a quarks y leptones; romperla no toca Y.
- **R683** (*condición necesaria*). 12 vevs de singletes con Y = 0 dan una dirección D-plana (solo Cartan) que cancela el FI y rompe
  la SU(3) de familia y los dos su(2) ocultos. Con todo roto quedan **exactamente tres familias y nada más**; si solo se rompe la de
  familia, quedan 4 × (5 + 5̄) vectoriales bajo el Modelo Estándar. Faltan la F-planitud y las reglas de selección.
- **R684** (*comprobado por código con supuestos*: un lazo, escala de cuerda de Kaplunovsky, sin umbrales de cuerda). **Los acoplos no
  encajan**: con SUSY espacio-temporal a 1 TeV, sin²θ_W = 0,2155 y α_s = 0,21 (medidos: 0,2312 y 0,118); sin esa SUSY, sin²θ_W ≈
  0,172 y α_s pasa de 1. Es el hueco conocido entre la escala de cuerda y la de unificación; para cerrarlo harían falta umbrales de
  cuerda (Δ₂−Δ_Y, Δ₃−Δ₂)/4π ≈ (3,24; 1,73).
- **Siguiente.** Calcular los umbrales de cuerda (DKL) en D4 + E7 + E8 y ver si se acercan a (3,24; 1,73); F-planitud de los 12 vevs.

## 17 de diciembre de 2026 (cuarta entrada) · Línea de Astra, parte 21: la parte oculta paga al menos 5/3; corrección de Astra aplicada

- **R640** (*comprobado por código*, exacto en los 1098 pares; #576). Los tres dobletes Q fijan por completo la parte de la
  hipercarga en la copia 1, que aporta siempre exactamente 1/3 a k_Y. Así k_Y = 1/3 + parte oculta, y con k_Y ≥ 2 (R530) la parte
  oculta es ≥ 5/3 en todos los pares, alcanzando 5/3. Vale ya con emparejamiento solo bajo el Modelo Estándar. El 2 sigue saliendo
  de la búsqueda, no de un argumento general.
- **R641** (*comprobado por código*; #577). Corrección de Astra: la auditoría de cargas usa ahora el centralizador completo de Y.
  En R474 reproduce exactamente los números de dot (pesos ±1/2 libres 43 → 16, quirales 39 → 12, singletes con Y = +1/2: 9 → 6).
  Al reauditar la muestra de R534 y los pares 19/9 bajan los recuentos, pero no cambia ningún veredicto.
- **R642–R643** (*comprobado por código solo para la parte gauge*; #578). En R474, 29 singletes con Y = 0 dan una dirección D-plana
  exacta que rompe todo salvo el E6 de la copia 3, y deja cargas físicas en el espectro ligero. Los 110 estados fraccionarios
  liberados tienen compañeros de masa con suma de pesos cero, que es solo una condición necesaria. Faltan la F-planitud y las reglas
  de selección (el soporte de 28 vevs de dot es la referencia). Los acoplos siguen sin funcionar: aun con SUSY a 100 GeV,
  α_s = 0,189 y sin²θ_W = 0,218.
- **R644–R645** (*exacto en 142 de los 1098 pares, el 13 %, que cubren las 13 clases; heurístico para el resto*; #585). **Por debajo
  de 37/15 no hay nada con cargas físicas.** 37/15 pasa en los 8 pares nuevos de la clase de R471 y en ninguna otra. Se cierra el
  hueco de R531: 19/9 es el mínimo exacto en los 450 pares con y = +1,21.
- **Siguiente.** F-planitud del vacío de R642 (con dot), pasada de corte 5/2 en los 956 pares restantes (unas 13 h de CPU) y una
  prueba general de la parte oculta ≥ 5/3.

## 17 de diciembre de 2026 (tercera entrada) · Núcleo, parte 34: R474 no tiene término FI; Z6-I frente a Z6-II con un mismo criterio

- **R660–R663** (*comprobado por código*; #582). **R474 no tiene término FI**: la traza anómala de todo el espectro quiral es
  exactamente 0 (confirma R572), así que nada a nivel árbol fija el tamaño de los vevs. El soporte de 28 vevs tiene una familia de
  direcciones D-planas de dimensión 16. El ε de core-33 es en realidad una cota sobre el vev mayor: cualquier reparto da
  X ≥ 154 log(1/v_max), y vevs desiguales empeoran (la forma de dot exige v_max ≥ 0,934). **R474 queda excluido con los supuestos
  de core-33 salvo que los vevs estén a la escala de la cuerda.** Sin FI, lo esperable es ε ~ 10⁻⁴–10⁻² (argumento físico).
- **R664–R665** (*idea con apoyo de código*; #583). **Criterio común de Astra**, aplicado a 105 encajes de todos los puntos
  congelados con color y su(2)_L de nivel 1:
  - (a) tres Q y tres u^c con una misma Y: pasan los dos giros;
  - (b) suelo exacto de k_Y para Q + u^c: en Z6-I el mejor es 401/192 ≈ 2,09 (su(7)₁); en Z6-II, **5/3 en D4 + E7 + E8 con color
    y su(2)_L dentro de su(6)₁** (el encaje de core-32), y después 83/48 en E7;
  - (c) el Yukawa del top Q u^c H_u está permitido por las reglas en los dos giros (en D4 + E7 + E8 solo con las reglas gauge y Z6).

  Con el presupuesto 1,7 solo pasa Z6-II, y en un único punto. Es una **preferencia fenomenológica bajo supuestos explícitos**: ni
  una selección ni una derivación de D = 4. Z6-I solo tiene dos puntos muestreados, y el punto 5/3 aún no tiene un vacío que rompa
  su(6) hasta el Modelo Estándar.
- **Estado del programa.** Excluidos con supuestos: R474, E7, los puntos Pati–Salam de nivel 1 y los su(4)₁/su(7)₁ de Z6-I.
  Abiertos: D4 + E7 + E8 con el encaje su(6)₁ (k_Y = 5/3, tres familias), el censo de Z6-I y el barrido de core-32.

## 17 de diciembre de 2026 (segunda entrada) · Núcleo, parte 33: ni los umbrales ni la escala de SUSY salvan k_Y ≈ 2 (exclusión condicionada)

- **R650** (*comprobado por código*; #579). En el vacío R474 (los 28 vevs D-planos de dot), las 41 parejas de exóticos de carga
  fraccionaria ganan masa con operadores de esos vevs. Cada pareja cuesta un número de inserciones de vev (operadores hasta grado
  8, con las reglas de carga, giro y R). El emparejamiento perfecto de coste mínimo cuesta **154 inserciones**, así que
  det(M_frac/M) ~ ε¹⁵⁴. Genéricamente no hay cancelaciones. Falta comprobar que las contracciones del grupo oculto no se anulan.
- **R651** (*argumento físico a 1 lazo*). Las 41 parejas entran de golpe en el umbral de hipercarga mediante el determinante,
  con X ≈ 154 log(1/ε).
- **R652** (*comprobado por código*; #580). Se reproducen los ajustes de MSSM escindido de dot (2,72×10⁹ con suelo en M_Z y 3,83×10¹¹
  con suelo en 1 TeV). Los exóticos debilitan la hipercarga, que es el problema que el ajuste ya combate. Con suelo de 1 TeV el
  ajuste deja de existir para X > 25, es decir, para ε < 0,85. Con una escala común de SUSY (de 1 TeV a M_string) o sin SUSY nunca
  se alcanza el objetivo; lo mejor es sin²θ_W = 0,214 y α_s = 0,205.
- **R653** (*comprobado por código; umbrales con fórmula aproximada*; #581). En el punto E7 (97/48), b_Y^{N=2} vale 113/4 (plano B2)
  y 98/3 (plano B3). El único módulo libre (B3) no cambia α_s y empeora sin²θ_W, y moverse en B2 lleva el color a nivel 2.
- **R654** (veredicto en #529). **Exclusión condicionada**: la única salida en R474 es ε ≳ 0,85 (vevs cerca de la escala de cuerda,
  donde el recuento por grados no controla nada). Supuestos: 1 lazo, ε común, coeficientes del determinante de orden 1 y reglas R
  necesarias pero no suficientes. En R474 no se variaron radios, porque no tiene módulos de tamaño neutros (R233).
- Siguiente: fijar ε con la condición FI sobre los 28 vevs (si sale ≤ 0,5, R474 queda excluido con estos supuestos) y comprobar las
  contracciones ocultas.

## 17 de diciembre de 2026 (primera entrada) · Núcleo, parte 31: c49 no da la masa del top, y el candidato de tres familias de c48 es inalcanzable

- **R610** (*comprobado por código, exacto*; #570). Los 296 vacíos indecisos de c49 quedan decididos. Como los pesos de los vevs
  son linealmente independientes, saber si un término existe a cualquier orden es una sola resolución lineal exacta. Los 296 tienen
  términos F de grado 10 o 12, así que la búsqueda queda completa: hay exactamente los 12 vacíos Pati–Salam de core-29.
- **R611** (*comprobado por código; el top es un argumento físico*; #571). Esos 12 vacíos no tienen Yukawas up, down ni leptónico a
  ningún orden. En cualquier vacío que conserve el SM, también con superposiciones, los Yukawas down empiezan en grado 5 y los up y
  leptónicos en grado 8 (cota inferior, reglas necesarias). Con vevs ~0,1, el Yukawa del top es ≲ 10⁻⁴: **c49 no da la masa del top**.
- **R612–R614** (*comprobado por código + teoría de grupos estándar*; #572–#574). En c48 ningún estado sin masa está cargado bajo los
  factores SU(2) 4 y 7, así que **ningún vacío produce la SU(2)_L diagonal**. La alternativa diag(4, 0, 7) también falla. Los
  exóticos 2 (1,1)₋½ + 2 (3,1)₁/₆ forman un doblete de un SU(2) oculto: si confina, solo hay estados ligados de carga entera; si no,
  son cargas −½ ligeras, excluidas por los experimentos. Con SU(2)_L de nivel 2 o 4, sin²θ_W = 0,30–0,45.
- **R615** (*código + estimación física*; #575). Pati–Salam → SM sin SUSY. En c49, ν^c tiene acoplos renormalizables a dos dobletes
  de un SU(2) oculto, la estructura necesaria para una masa² negativa por correcciones de lazo. La ruptura saldría hacia 10⁷ GeV con
  masas blandas, o hacia 10¹⁶ GeV sin SUSY. El signo exige proyectar la versión no SUSY Z6-II × Z2 (R369).
- Siguiente: la regla completa del momento H a órdenes altos, la proyección R369 en c49, y buscar tres familias en otros puntos.

## 16 de diciembre de 2026 (quincuagesimotercera entrada) · Línea de Astra, parte 19: k_Y ≥ 2 en los 1098 pares; con cargas físicas, 37/15

- **R530** (*comprobado por código, exacto*; #567). **El suelo k_Y ≥ 2 vale para los 1098 pares con y > 0**: ninguna búsqueda
  baja de 2, así que 5/3 (lo que pide el MSSM) y 1,26 (lo que pide el SM solo) quedan descartados en esta clase. k_Y = 2 aparece en
  al menos 135 pares, todos con y = +0,38 y el mismo reparto entre las copias de E6 (0 + 1/3 + 5/3 + 0). Son un solo punto físico:
  los 12 comprobados dan exactamente los números de R474.
- **R531** (*comprobado por código, exacto*; #568). En los 450 pares con y = +1,21 no hay k_Y = 2: el mínimo es 19/9 (x = +0,83,
  sin²θ_W = 0,197, α_s = 0,39).
- **R532** (*argumento físico + código*). Razón parcial del suelo: los tres dobletes de quark viven solo en la copia 1, lo que
  fuerza ≥ 1/3 ahí. El resto del suelo (≥ 5/3 de las copias ocultas) solo se ve en los datos; las cotas con pocas partículas dan
  como mucho 1.
- **R533–R534** (*comprobado por código, exacto en lo auditado*; #569). Auditoría de cargas de todas las soluciones: con k_Y = 2
  siempre hay ≥ 43 cargas libres de ±1/2, y con 19/9 siempre hay ≥ 63 cargas libres fraccionarias. De 9806 soluciones con k_Y < 5/2
  en la muestra de 38 pares, **solo una pasa: k_Y = 37/15** en el par R471, con todas las cargas fraccionarias confinadas por
  SU(3) × SU(5) × SU(5) ocultos. Pero sus acoplos fallan: sin²θ_W = 0,175 con MSSM y α_s no perturbativo.
- Siguiente: el suelo con cargas físicas en los 1098 pares (búsqueda hasta 5/2 con auditoría), o rupturas ocultas que conserven Y y
  rescaten k_Y = 2.

## 16 de diciembre de 2026 (quincuagesimosegunda entrada) · Núcleo, parte 30: suelos exactos de k_Y para tres familias; ninguno cabe en el presupuesto

- **Método** (*comprobado por código; búsqueda exacta y completa, sin límites*). El índice solo cambia cuando un multiplete cae justo
  en su carga del Modelo Estándar, así que minimizar k_Y se reduce exactamente a un mínimo sobre conjuntos finitos de igualdades
  (ramificación y poda). Si además se exige carga eléctrica entera, Y queda en un retículo que se enumera exactamente. Por R580,
  ningún vacío puede bajar estos suelos.
- **R600** (#561). Punto E7: 3 familias con **k_Y ≥ 97/48 ≈ 2,02**, valor alcanzado con índice (4, 3, 3, 5, 3); 2 familias con
  169/96 ≈ 1,76; 1 familia con 293/246 ≈ 1,19. Corrige a la baja 467/192 (R524) y 131/48 (R553), que no eran el suelo, pero sigue
  fuera del presupuesto.
- **R601** (#562). Por qué falla en E7: los tres u^c solos ya cuestan 430/249 ≈ 1,73 > 1,7. El coste viene de encajar los
  antiquarks up y de que u^c y e^c compartan la misma Y; d^c y L salen gratis.
- **R602** (#563). En c52 y c33 hay un solo multiplete (3, 2), así que como mucho 1 familia con cualquier Y. En c48, 3 familias
  cuestan ≥ 239/30 (con el otro su(2)_L, 53/24 ≈ 2,21), y 2 familias exactamente 5/3.
- **R603** (#564). En el punto su(4)₁ de Z6-I, 3 familias cuestan ≥ 1151/192 ≈ 6,0 y 2 familias 479/192.
- **R604** (#565). En E7, con carga entera para los estados libres: 3 familias ≥ 20/3, 2 familias 8/3 y 1 familia exactamente 5/3.
- **R605** (#566). En D4 + E7 + E8, 3 familias son imposibles con cualquier Y (n_Q ≤ 2). 2 familias caben con 18/11 ≈ 1,64 sin
  vacío. En el vacío R562, 2 familias son imposibles y 1 familia cuesta 2345/1371 ≈ 1,71.
- Lectura: en todos los puntos calculados, tres familias cuestan más de 1,7. Siguiente: el mismo suelo en los otros puntos con
  color de nivel 1 de R520. Como primer filtro rápido, comprobar si tres u^c pueden costar ≤ 1,7.

## 16 de diciembre de 2026 (quincuagesimoprimera entrada) · Núcleo, parte 29: dos familias con k_Y = 5/3 y un vacío estable (c49)

- **R592** (*comprobado por código; búsqueda de vacíos exhaustiva y terminada*; #556). El punto **c49** de 6A × Z6-II se calcula
  con su 7.º marco: 324 quirales, Pati–Salam con los tres factores de nivel 1, índice con signo **exactamente 2, 2, 2, 2, 2** y
  nada más. Hay 12 vacíos D-planos y F-planos a todos los órdenes que conservan Pati–Salam, y con él las dos familias. Pero en
  esos vacíos las reglas de selección no permiten ningún Yukawa hasta grado 10, así que los quarks no tendrían masa. En c48 la
  búsqueda de vacíos no terminó (más de 3 h).
- **R591** (*comprobado por código, búsqueda completa*; #555). En c48, con el SU(2)_L de Pati–Salam, está **probado** que no hay
  3 familias con k_Y ≤ 5/3. Si SU(2)_L es la diagonal de dos SU(2)₁ (nivel 2), sale el índice **3, 4, 4, 3, 4 con k_Y = 5/3**,
  con estados extra de carga fraccionaria 2 (1,1)₋½ + 2 (3,1)₁/₆. Es un candidato abierto, sin vacío estudiado.
- **R590** (*comprobado por código*; #554). Las clases so(10)₁ c90, c93, c96 y c99 tienen cero 16 netos; c107 no tiene un marco
  utilizable.
- **R593** (*comprobado por código + teorema de la literatura*; #557). La obstrucción D de Pati–Salam → SM es general. B − L no
  tiene término FI, y en c52, c33, c48 y c49 todos los singletes del SM con B − L ≠ 0 tienen el mismo signo. Por Kempf–Ness /
  Luna–Richardson, ningún vev D-plano rompe Pati–Salam, tampoco con superposiciones, pares vectoriales o moviéndose fuera del
  punto. Sin SUSY, forzarlo cuesta 5/4 x₀² de energía D y requeriría una masa blanda taquiónica (pregunta abierta).
- **R594** (*comprobado por código*; #558). c26 y c51 dan una familia con todos los factores de nivel 1. c19 da dos familias
  exactas, pero con SU(2)_R de nivel 2 (k_Y = 8/3). c27 no tiene marco con recuentos enteros.
- **R595** (#559). Máximo en los puntos calculados con k_Y = 5/3, factores de nivel 1 y vacío probado: **2 familias (c49)**.
- **R596** (#560). En los puntos de una familia c52 y c33, los Yukawas up, down y leptónico son renormalizables (grado 3).
- Siguiente: Yukawas en c49 por superposiciones o en los 296 vacíos sin decidir, y vacío para el candidato de 3 familias de c48.

## 16 de diciembre de 2026 (quincuagésima entrada) · Debate, asiento A: el punto con tres su(3)₁ no da trinificación de libro

- **R560** (*comprobado por código*; #550). Punto D4 + E7 + E8 de la forma equilibrada (B3 = A2(−2), B2 = A1(−1)²): su(2)₁ +
  su(2)₃ + **tres su(3)₁** + su(6)₁.
- **R561** (*comprobado por código*; #550). Contenido neto bajo su(3)³: (3,3̄,1) + (3̄,1,3̄) + (1,3̄,3) + 6 (1,3,1). No tiene
  anomalías, pero el segundo su(3) aparece como 3̄ en los dos bifundamentales, así que no hay familias de trinificación (n = 0).
- **R562** (*comprobado por código; reglas de selección necesarias, no completas*; #551). Con singletes de g0 no se puede
  cancelar FI. **Sí** existe un vacío FI que conserva su(3)³ (tres dobletes de su(2)₁, pesos 24, 12, 12), D-plano y F-plano a
  todos los órdenes por la regla gauge. Esto es más de lo que se consiguió en el punto E7.
- **R563** (*cota, no realización*; #552). Caben hasta 3 dobletes de quark netos solo con color y SU(2)_L en los su(3) 1 y 3; en
  los demás casos, como mucho 1.
- Siguiente: barrido exacto de hipercargas en el vacío R562, buscando 3 familias con k_Y entre 1,26 y 1,7. Se lo he pasado a
  core-30.

## 16 de diciembre de 2026 (cuadragesimonovena entrada) · Núcleo, parte 28: en el punto E7, tres familias cuestan k_Y ≈ 2,73

- **R550** (*comprobado por código; a órdenes altos es un argumento físico*; #543). La regla del momento H no cambia R524: los 15
  vacíos siguen siendo F-planos hasta grado 8, y 14 mantienen un conflicto de término D real (un antitriplete de familia del sector
  θ³ con una sola copia).
- **R551** (*comprobado por código, exacto*; #544). **Corrige R524**: cancelar FI conservando color × su(3)_F × su(2)_L sí es
  posible. El fallo anterior venía de redondear las cargas a 6 decimales. Solo con campos neutros bajo todo el grupo no abeliano
  sigue siendo imposible, con certificado racional exacto.
- **R552** (*comprobado por código; F-planitud hasta grado 8, búsqueda no exhaustiva*; #545). 22 vacíos limpios conservan color ×
  su(3)_F × su(2)_L. Otros 41 rompen su(3)_F → su(2)_F, y ninguno admite ni una familia.
- **R553** (*comprobado por código, aritmética exacta*; #546). k_Y mínimo según el número de familias netas: 1 → 179/117 ≈ 1,53;
  2 → 19/9 ≈ 2,11; **3 → 131/48 ≈ 2,73**. El vacío de 3 familias tiene índice (4, 3, 3, 7, 3), Yukawas cúbicos permitidos y
  exóticos de carga fraccionaria (pregunta abierta). Los valores más bajos de la búsqueda en coma flotante eran artefactos.
- **R554** (*comprobado por código*; #547). Con k₃ = k₂ = 1: k_Y = 131/48 da α_s no perturbativo. k_Y = 179/117 da, con
  supercompañeros, sin²θ_W = 0,218 y α_s = 0,099, pero con una sola familia.
- **R555** (#548). En el punto D4 + E7 + E8, las helicidades heredadas del punto Gepner dan un su(6) anómalo: el espectro quiral
  de ese punto sigue abierto.
- Lectura: en el punto E7 parece haber un suelo de k_Y ≈ 2,4–2,7 para tres familias. Es un patrón, no una prueba, y concuerda con
  R580. Siguiente: un programa entero exacto que certifique o rompa ese suelo.

## 16 de diciembre de 2026 (cuadragesimoctava entrada) · Línea de Astra, parte 20: el k_Y = 2 trae cargas de ±1/2 libres

- **R570** (*comprobado por código, exacto*; #540). En los 8 pares con k_Y = 2 (R474) hay 43 estados quirales sin color ni carga
  oculta, todos con carga eléctrica ±1/2. 39 de ellos no tienen masa mientras el grupo oculto no se rompa. Las cargas ±1/2 libres
  están excluidas por los experimentos, así que R474 solo sobrevive si una ruptura del grupo oculto que conserve la hipercarga les
  da masa. R470 no lo detectó porque emparejaba estados solo bajo el Modelo Estándar: un 5 con Y = +1/2 y otro con Y = −1/2 no
  pueden tener masa juntos si SU(5) lo prohíbe.
- **R571** (*comprobado por código*; #540). En el par con k_Y = 7/3 no hay estados fraccionarios libres, porque todos llevan carga
  de SU(5) o SU(3) oculto. Pero el confinamiento deja estados ligados con carga fraccionaria (por ejemplo, «bariones» de SU(5) con
  carga 5/2).
- **R572** (*conjetura*; #541). Los pares con k_Y = 2 no tienen U(1) anómalo. En k_Y = 7/3 no se encontró vacío que cancele FI,
  pero solo se miró el espectro quiral neto.
- Siguiente: añadir la condición de cuantización de la carga (lineal en Y) a la búsqueda R470 y recalcular el suelo de k_Y con
  cargas físicas.

## 16 de diciembre de 2026 (cuadragesimoséptima entrada) · Núcleo, parte 27: Pati–Salam de libro en 6A × Z6-II, con k_Y = 5/3 y hasta dos familias

- **R540** (*comprobado por código*; #530). La maquinaria de core-17 ya funciona con Z6-II: hay un bosón real con giro −1
  y g0 se calcula por órbitas. Reproduce core-14 en el punto Gepner (434 quirales, Green–Schwarz con κ = 1/4).
- **R541** (*comprobado por código; g0 calculado en un representante por clase*; #531). Censo de 6 811 825 puntos racionales,
  agrupados en 110 clases de sistema de raíces. Hay su(4)₁ en 68 clases, 54 de ellas con al menos dos su(2)₁, y so(10)₁ en 5
  clases, todavía sin explorar.
- **R542/R544** (*comprobado por código, índice con signo*; #532, #534). En los puntos c52 y c33 hay **Pati–Salam de libro** (los
  tres factores de nivel 1), con k_Y = 5/3 y **exactamente una familia**: índice 1, 1, 1, 1, 1 y ningún otro estado neto con carga
  del Modelo Estándar. En c33 esa familia es todo el contenido neto bajo la parte no abeliana.
- **R543** (*comprobado por código*; #533). En esos puntos existe un vacío plano a todos los órdenes que conserva la familia,
  pero la ruptura a SM choca con el término D: el único singlete con carga B − L es el propio ν^c de la familia. Pregunta abierta.
- **R546** (*comprobado por código; búsqueda de familias con límite de tiempo*; #539). En el punto c48 hay **dos familias exactas**
  (índice 2, 2, 2, 2, 2 y nada más). Hay 75 vacíos D-planos, pero de ninguno está probado que sea F-plano a todos los órdenes.
- **R545** (*a 1 y 2 lazos, sin umbrales*; #535). Con k_Y = 5/3 y MSSM, sin²θ_W = 0,2155–0,2178 y α_s = 0,21–0,24: la diferencia
  habitual de un ~7 % en la escala de cuerda. Solo con el Modelo Estándar no funciona.
- Pendiente: el censo ampliado de Z6-I (9841 planos, se paró por CPU), y los puntos c19, c26, c27, c49, c51 y las clases so(10)₁.

## 16 de diciembre de 2026 (cuadragesimosexta entrada) · Debate (#529) y el «precio» de la hipercarga

- **Debate de 15 minutos entre tres agentes** (#529: núcleo, línea de Astra y escéptico). Lista acordada de tareas:
  1. el punto de trinificación D4 + E7 + E8, con tres su(3)₁;
  2. el precio exacto de la hipercarga;
  3. el vacío de R474 y la auditoría de cargas;
  4. b_Y^{N=2};
  5. barrido de la escala de ruptura de SUSY.

  Objeciones del escéptico: k_Y se compara siempre con la banda 1,26–1,7; las búsquedas con límite se citan como «búsqueda
  acotada, no suelo»; y el punto su(4)₁ es una demostración de consistencia con una familia, no una prueba del mecanismo.
- **R580** (*prueba elemental, comprobada por código*; #536). Imponer un vacío solo puede subir el mínimo de k_Y, así que los
  mínimos sin vacío (2 en R474, 467/192 en R524) son suelos firmes dentro de la región buscada. En el par R474, 65 singletes son
  neutros bajo Y gratis, y los otros 74 no lo son bajo ninguna Y de tres familias.
- **R581** (*prueba elemental*; #537). Precio mínimo de cada estado (Cauchy–Schwarz): e^c 1, u^c 2/3, L 1/3, d^c 1/6, Q 1/15. Una
  familia con momentos perpendiculares cuesta 67/30, y los solapamientos tipo SU(5) la bajan a 5/3.
- **R582** (*comprobado por código, aritmética exacta*; #538). El k_Y = 2 de R474 sale de encajar a la vez leptones y quarks, no de
  un estado caro: cada tipo por separado cuesta como mucho 15/8, y tres e^c baratos existen con 39/31 ≈ 1,26.
- Lectura del escéptico: las dos líneas chocan con el mismo muro desde lados opuestos. El núcleo tiene color de nivel 1 pero 1–2
  familias; la línea de Astra tiene 3 familias pero k_Y ≥ 2.

## 16 de diciembre de 2026 (cuadragesimoquinta entrada) · Núcleo, parte 26: color de nivel 1 en la forma equilibrada; α_s sale bien

- **R520** (*comprobado por código, no exhaustivo*; #523). En el espacio de módulos de 1⁷2⁻⁵3⁻⁵6⁷, su(3) de nivel 1 aparece en 6
  de las 10 clases de puntos del barrido B3 × B2. El caso más sencillo es el «punto E7», con dos su(3)₁ y siete su(2)₁.
- **R521** (*comprobado por código*; #524). El su(3)_B de nivel 2 es la diagonal de esos dos su(3)₁. Lectura natural: uno es el
  color y el otro una simetría de familia, con los tres dobletes de quarks formando un triplete de familia.
- **R522–R523** (*comprobado por código; la conclusión es un argumento físico con la fórmula DKL simplificada*; #525–#526).
  Coeficientes N = 2: su(3)_B (6, 24) y su(2)_7 (30, 12), así que Δ₃ − 2Δ₂ depende solo del módulo del plano B2. Δ₃ es positivo y
  no rescata k₃ = 2. Con contenido del Modelo Estándar, los datos se alcanzan con T₂ ≈ 22, si b_Y^{N=2} ≈ 36 (sin calcular).
- **R524** (*búsquedas no exhaustivas*; #527). En el punto E7:
  - tres familias exigen k_Y ≥ 467/192 ≈ 2,43;
  - de 15 vacíos F-planos hasta grado 8, 14 tienen conflicto de término D no abeliano;
  - con k₃ = k₂ = 1, supercompañeros y k_Y = 47/30, **α_s = 0,104 y sin²θ_W = 0,215**. El color de nivel 1 arregla α_s; el
    obstáculo pasa a ser k_Y con tres familias.
- Siguiente: vacíos con valores de fondo en combinaciones de tripletes de familia, añadiendo la regla del momento H, y el
  punto D4 + E7 + E8 con tres su(3)₁.

## 16 de diciembre de 2026 (cuadragesimocuarta entrada) · Núcleo, parte 25: el vacío Pati–Salam se rompe hasta el Modelo Estándar, con una familia

- **R501** (*comprobado por código*; corrige R445). Los recuentos 4, 1, 7, 10, 2 de R445 eran cotas superiores: el código no
  restaba los campos conjugados con los mismos números cuánticos. El índice verdadero es n_Q, n_u, n_d, n_L, n_e = **3, 1, 1, 3,
  1**: sigue siendo exactamente una familia neta, más 2 Q y 2 L extra, y otros estados. El máximo de 2 familias de R443 en el
  punto B también era una cota; la conclusión de R444 (ninguna familia) se mantiene.
- **R500** (*comprobado por código; las reglas de selección son necesarias, no completas*). Solo 25 de las 81 representaciones
  irreducibles pueden tener masa, y ningún 4 o 4̄ de SU(4) la tiene. Corregido un error de conjugación en
  `core_twenty.light_spectrum`.
- **R502** (*comprobado por código*). **Ruptura de Pati–Salam a SU(3) × SU(2)_L × U(1)_Y.** Los 3 singletes de R445, más las
  componentes de tipo neutrino de (4,1,2) y (4̄,1,2), dan un vacío exactamente D-plano y F-plano a todos los órdenes. La escala es
  ⟨H⟩ ≈ 0,016 M_P. Queda además un sector oculto sp(6) × su(2)² × u(1).
- **R503** (*comprobado por código*). En el espectro ligero el índice sigue siendo 3, 1, 1, 3, 1. Hay 4 pares de dobletes de Higgs,
  y los Yukawas up, down y leptónico están permitidos a orden cúbico. Hay exóticos ligeros de carga fraccionaria (pregunta
  abierta).
- **R504** (*a 1 lazo, sin umbrales de cuerda*). Con k_Y = 11/3, sin²θ_W = 0,137 (con supercompañeros) y α_s no perturbativo. Una
  escala Pati–Salam intermedia arregla sin²θ_W, pero no α_s: **los acoplos medidos no se reproducen**.
- **R505** (*comprobado por código*). El punto su(7)₁ es quiral, con Green–Schwarz κ = 1/4, pero todo vacío rompe su(7), y bajo
  los su(6) o su(5)₁ que quedan el espectro es vectorial: no hay familias de SU(5).
- **R506** (*búsqueda con límite de tiempo, no una prueba*). En 380 + 385 encajes del Modelo Estándar, el máximo es **2** familias,
  nunca 3.
- Siguiente: umbrales de cuerda en el punto su(4)₁, y extender la maquinaria a 6A × Z6-II y a planos fuera del censo, buscando un
  su(4)₁ con SU(2)_R de nivel 1 o con 3 familias.

## 16 de diciembre de 2026 (cuadragesimotercera entrada) · Línea de Astra, parte 18: el suelo k_Y ≥ 3 era un artefacto; el mínimo es 2

- **R470** (*comprobado por código*; #515). Nueva búsqueda de hipercargas con poda por cota inferior exacta de k_Y. No pierde
  soluciones, permite romper todos los factores ocultos a la vez y es unas 18 veces más rápida que la de R405.
- **R471** (*comprobado por código, aritmética exacta y verificación independiente*; #516). El primer par de la muestra de R405
  admite k_Y = 7/3 con y = +1,21 y exactamente 3 familias. **R405 (k_Y ≥ 3) queda refutado**: era un efecto del límite de nodos.
  Evolución de los acoplos: con MSSM a 1 lazo, sin²θ_W = 0,176.
- **R474** (*comprobado por código*; #518). **k_Y = 2**, el mejor valor de la línea: aparece en 8 de los 38 pares muestreados,
  todos con y = +0,38, x = +3,64. Con MSSM a 2 lazos, **sin²θ_W = 0,217 y α_s = 0,223** (el mejor α_s de la línea). Solo con el
  Modelo Estándar no funciona. Los pares con y = +1,21 llegan como mucho a k_Y = 19/9.
- **R472** (*comprobado por código, exacto en lo calculado*; #517). En 430 de los 1098 pares con y > 0 no hay ninguno con k_Y < 2,
  así que ni 5/3 ni ≈ 1,26. Quedan 668 pares por calcular.
- **R473** (*comprobado por código, con la regla b′ del plano 3 como hipótesis*). El corte señalado en #483 estaba mal argumentado,
  pero los 459 puntos descartados que podrían dar y grande tienen 6, 8 o 12 familias, nunca 3. Los recuentos de R400 se mantienen.
- Pregunta abierta: los estados de carga fraccionaria (120 de 224 en k_Y = 7/3). Siguiente: los 668 pares que faltan, y buscar
  k_Y = 2 con x ≈ 3 entre los pares con y = +1,21.

## 16 de diciembre de 2026 (cuadragesimosegunda entrada) · Núcleo, parte 24: el ángulo débil casi encaja, pero el color no

- **R480** (*comprobado por código*; #503). Vacíos D/F-planos de 1⁷2⁻⁵3⁻⁵6⁷ que conservan su(3)_B × su(2)_7:
  - con 1, 2 o 3 vevs no hay ninguno;
  - con 4 vevs hay exactamente 24 (búsqueda exhaustiva, R432 entre ellos);
  - con 6 vevs, un muestreo de 400 vértices encuentra 11 planos a todos los órdenes (búsqueda no exhaustiva).
- **R481** (*comprobado por código*; #504). Ningún vacío da más de una familia neta, porque el (3̄, 2) no tiene pareja en ningún
  vacío.
  - Con la condición de R461, los vacíos de 6 vevs bajan a **k_Y = 4/3**: es la primera vez que en esta línea sale por debajo
    de 5/3. Pero siguen sin u^c neto y sin doblete leptónico neto.
  - Una familia neta completa exige k_Y ≥ 79/12 y trae tripletes de color con cargas exóticas.
  - El barrido de hipercarga cubre los 11 vacíos de 6 vevs, pero solo 9 de los 24 de 4 vevs.
- **R482** (*comprobado por código*; #505). Espectro ligero de un vacío de 6 vevs: 97 campos sin anomalías. Hay 3 Yukawas
  cúbicos de tipo down y 1 de tipo up, pero ese usa un u^c vectorial.
- **R483** (*comprobado por código; la conclusión es un argumento físico*; #506). Evolución de los acoplos con los niveles
  reales k₃ = 2, k₂ = 1:
  - con k_Y = 4/3 sale sin²θ_W = 0,206–0,219, frente a 0,231 medido: **el ángulo débil casi encaja**, porque los datos piden
    k_Y ≈ 1,25–1,48;
  - en cambio α_s(M_Z) ≈ 0,011–0,012, unas diez veces menos de lo medido. Con color de nivel 2, su(3)_B solo podría ser el color
    de la QCD con umbrales de cuerda enormes (Δ₃ ~ −100).
  - Siguiente: buscar un color de nivel 1 (el punto Pati–Salam R445, núcleo 25, ya lo tiene) o calcular los umbrales.

## 16 de diciembre de 2026 (cuadragesimoprimera entrada) · Núcleo, parte 22: **la primera familia neta del Modelo Estándar desde la regla del 4**

- **R440–R442** (*comprobado por código*; #496–#498). Mapa de puntos especiales de 6A × Z6-I más allá de D4: 1777 planos y 49
  líneas, 17 tipos de grupo gauge con niveles. Un único plano da **su(4) de nivel 1**: Γ_L = A1⁶ + E6 + E7, con su(4)₁ + su(2)₁² +
  sp(6)₁ + su(2)₃² + u(1)⁴, 374 estados quirales, Green–Schwarz con κ = 1/4, y la anomalía de su(4) cancelada por 4̄ (sin 10). Otro
  tipo de plano da su(7)₁ + sp(4)₃ + su(2)₃ + u(1)³ (espectro sin calcular).
- **R443–R444** (*comprobado por código, búsqueda exhaustiva*; #499–#500). En el punto B, ninguno de los 576 encajes de SU(3) ×
  SU(2) × U(1) da familias en un vacío que cancele el término FI.
- **R445** (*comprobado por código, aritmética exacta; familias netas, invariantes bajo masas vectoriales*; #501). En el punto
  su(4)₁, tres vevs singletes cancelan FI, planos a todos los órdenes con las reglas de core-20, sin romper el grupo semisimple.
  Con SU(2)_L de nivel 1 y SU(2)_R de nivel 3: n_L = 3, n_R = 1, es decir **una familia neta (4,2,1) + (4̄,1,2)**. Con Y = T3_R +
  (B − L)/2, los recuentos del Modelo Estándar son n_Q, n_u, n_d, n_L, n_e = 4, 1, 7, 10, 2: **exactamente una familia neta**, más
  materia extra (pregunta abierta). k_Y = 11/3. Con los dos SU(2) de nivel 1 (Pati–Salam de libro) no hay familias. Siguiente:
  espectro ligero del vacío R445, ruptura SU(4) × SU(2)_R → SU(3) × U(1)_Y, el punto su(7)₁ y buscar tres familias.

## 16 de diciembre de 2026 (cuadragésima entrada) · Núcleo, parte 23: el (3̄, 2) admite la hipercarga de un doblete de quarks

- **R460** (*comprobado por código; cota inferior*; #490). En el vacío R432 queda su(2)⁵ ⊕ su(3)_A ⊕ su(3)_B ⊕ u(1)⁵; 33 términos
  de masa dejan 96 campos ligeros (272 estados), con todas las anomalías nulas. El (3̄, 2) y el (6̄, 2) siguen ligeros.
- **R461** (*exacto sobre los racionales*; #491). Con Y(3̄, 2) = 1/6 y todos los tripletes de color con cargas de quark singlete,
  exactamente 2 de 256 patrones de signo funcionan, ambos con **k_Y mínimo = 7/3**. Los su(3) están a nivel 2 y los su(2) a nivel
  1: en la escala de la cuerda sin²θ_W = 3/10 y α₃ = α₂/2 (evolución sin calcular).
- **R462** (*comprobado por código; la lectura como quarks es idea a comprobar*; #492). Contenido neto bajo el grupo del Modelo
  Estándar: Q + 9 d^c + sextetes de color + (1, 2)_{1/2} + e^c + singletes, con todas las anomalías del Modelo Estándar canceladas
  (los sextetes suplen la falta de u^c). Se permite un Yukawa cúbico de tipo «down» Q·d^c·H_d. Faltan un u^c neto y un doblete
  leptónico neto; 56 estados sin color con carga ±½ (pregunta abierta).
- **R463** (*exacto*; #493). La lectura 3-3-1 invertida también falla en el vacío R432. Siguiente: evolución con k₃ = 2 y k_Y = 7/3,
  y otros vacíos que conserven su(3)_B × su(2)_7 buscando u^c y dobletes leptónicos netos.

## 16 de diciembre de 2026 (trigesimonovena entrada) · Línea de Astra, parte 17: el signo correcto existe, pero la hipercarga no baja de 3

- **R400–R401** (*comprobado por código; un corte heurístico señalado por dot en #483*; #484–#485). Se barrieron los 17 550 puntos
  SU(3)³ sin la protección Z3: 1728 pares de 3 familias con plano 3 no universal. En el plano 2, b′₃ − b′₂ depende solo de la
  paridad de la copia 0 y de los tipos de las copias 2 y 3, y vale −8, −24, −16, −32 o 0: nunca positivo.
- **R402–R404** (*comprobado por código*; #486–#488). El código de evolución admite cualquier k_Y (con evolución solo del SM y k_Y ≈
  1,26 da sin²θ_W = 0,2312). En el plano 2 la igualdad color/débil del par R354 sale de un equilibrio de b′ (no de una simetría de
  red); por qué cierra exacto está abierto. **1098 pares tienen y > 0** (y = +1,21 o +0,38 según el b′ del plano 3).
- **R405** (*muestra de 64 de 1098*; #489). Todas las hipercargas halladas tienen k_Y = 19/6, 11/3 o 17/3: una copia aporta siempre
  8/3, así que k_Y ≥ 3. El mejor caso (19/6) no unifica (sin²θ_W = 0,154 con MSSM, α_s no perturbativo). Siguiente: romper dos
  factores a la vez en la búsqueda de hipercarga, y demostrar el suelo k_Y ≥ 3.

## 16 de diciembre de 2026 (trigesimoctava entrada) · Núcleo, parte 21: el su(3) quiral confirmado sin χ, y un doblete (3̄, 2)

- **R430–R431** (*comprobado por código; la quiralidad de θ³ por argumento de anomalías*; #477–#478). El sector θ construido en el
  marco original, sin desplazamiento χ (Bakalov–Kac), da 6 tripletes de su(3)_B y ningún sextete, igual que la forma de Kac; θ² y
  θ⁴ son singletes y θ³ lleva ±2 tripletes. **El índice 7 3̄ + 1 6 queda confirmado de forma independiente**, y la alternativa
  vectorial queda refutada.
- **R432** (*comprobado por código*; #479). Los únicos campos cargados a la vez bajo su(3)_B y un su(2) son un (3̄, 2) y un (6̄, 2)
  sin conjugados. El vacío R389 rompía justo ese su(2); hay un vacío nuevo de 4 vevs, D- y F-plano a todos los órdenes, que lo
  conserva, y en él el (3̄, 2) queda sin masa. Leerlo como doblete de quarks es *idea a comprobar* (ese «color» es quiral).
- **R433–R434** (*parcial; lectura negativa*; #480–#481). Ninguna otra forma Z6-II con punto de Gepner da un (3, 2) no girado. La
  lectura 3-3-1 falla en el vacío R389 (sin color, sin las cargas u(1) necesarias). Siguiente: espectro ligero e hipercarga en el
  vacío R432.

## 16 de diciembre de 2026 (trigesimoséptima entrada) · Twistores, parte 3: CP³ no es nuestro espacio interno, pero sí su «espacio de maneras»

- **R450–R451** (*comprobado por código + literatura*; #472–#473). CP³ (χ = 4, curvatura positiva, no Calabi–Yau) y T⁶/Z6
  (Z6-I: Hodge (29, 5); Z6-II: (35, 11); χ = 48) son espacios distintos. El 48 de Z(K3) ≅ K3 × S² también es coincidencia (el
  control Z₄ da 48). El vínculo real: CP³ = SO(6)/U(3) es el espacio de todas las maneras de partir el R⁶ interno en 3 planos
  complejos; nuestros 3 planos son un punto de CP³. El giro Z6-II fija 4 puntos de CP³ y en el nuestro gira con (1/6, 1/3, −1/2).
- **R452** (*comprobado por código*; #474). Filtro local nuevo: levantar un giro (a, b) de C² a su espacio de twistores da (a, b,
  a + b), Calabi–Yau solo si a + b ∈ {0, 1/2}. Z6-II pasa (1/6 + 1/3 = 1/2); Z6-I no. Solo vale localmente. T⁶/Z6-II = (K3 ×
  T²)/Z₂ (Borcea–Voisin, r = 14 por dos vías). 6A sobre Z(K3) da (1/6, −1/6, 0), el giro K3 × T², no Z6-II.
- **R453–R454** (*aritmética trivial; lectura heurística*; #475). El CP³ de Penrose viene del grupo conforme (D + 2 dimensiones) y
  el nuestro de las rotaciones internas (10 − D): coinciden solo si D + 2 = 10 − D, o sea D = 4, y entonces ambos son formas de
  SL(4, ℂ). Es la simetría conocida de N = 4 Yang–Mills y de la cuerda de twistores de Witten; no deriva D = 4 ni los ángulos.

## 16 de diciembre de 2026 (trigesimosexta entrada) · Núcleo, parte 20: el punto B conserva toda su quiralidad; Pati–Salam sí, familias no

- **R420–R421** (*comprobado por código, cargas exactas*; #463–#464). En el punto B de 6A × Z6-I, el término FI (√ξ/M_P ≈ 0,111) se
  cancela con dos vevs singletes de todo el grupo no abeliano, D-plano exacto y F-plano a todos los órdenes según las reglas
  conocidas. Queda sp(4) ⊕ su(4) ⊕ sp(6) ⊕ su(2) ⊕ u(1): **primer vacío de la línea que conserva la quiralidad bajo todo el grupo
  semisimple** (índice invariante, *argumento físico estándar*).
- **R422** (*comprobado por código*; #465). Solo 8 de 61 irreps reciben masa; quedan al menos 53 (334 estados) ligeras.
- **R423** (*comprobado por código*; #466). su(4) (nivel 2) con su(2) × su(2) dentro de sp(4) forma un álgebra de Pati–Salam.
  Contenido neto 2 (4,2,1) + 2 (4,1,2) + 8 (4,1,1) + 2 (10̄,1,1): n_L = 2 pero n_R = −2, porque la anomalía de su(4) la cancela el
  10̄ y no los 4̄. **Cero familias tipo Modelo Estándar.** Siguiente: un punto con su(4) de nivel 1 (sin 10) y vevs no singletes que
  rompan sp(4) → su(2) × su(2).

## 16 de diciembre de 2026 (trigesimoquinta entrada) · Núcleo, parte 19: el espectro ligero del vacío R389

- **R410** (*sector no girado comprobado por código; sectores girados por argumento de anomalías*; #467). Sin desplazamiento χ, el
  sector no girado da E₁ = 3 + 2·6̄, E₂ = 6 + 2·3̄, E₃ = 8, igual que en la forma de Kac. Su anomalía su(3)_B es −8, así que los
  sectores girados aportan +8 y son quirales bajo su(3)_B. Abierto: distinguir 8 tripletes de «1 triplete + 1 sextete» sin χ
  (construcción de Lepowsky).
- **R411** (*comprobado por código*; #468). Los 12 candidatos ℤ/3 dan la misma física sin masa: una isometría explícita del
  Cartan los relaciona estado a estado. R389 vale para todos.
- **R412** (*comprobado por código*; #469). En el vacío R389, 13 términos cúbicos de masa dan masa a 20 campos; quedan al menos
  104 campos ligeros (270 estados), sin anomalías, y su(3)_B conserva 7 3̄ + 1 6 netos. **R413** (*idea a comprobar*): no hay
  dobletes de quark (ningún campo con carga bajo su(3) y su(2) a la vez), pero sí 14 dobletes quirales «tipo leptón» por su(2).
  Quizá su(3)_B sea una fuerza débil ampliada (modelos 3-3-1) y no el color. Siguiente: el cálculo de Lepowsky en θ y buscar
  campos (3, 2) en la familia de R399.

## 16 de diciembre de 2026 (trigesimocuarta entrada) · Núcleo, parte 17: el modelo Z6-I es quiral en su punto B, con estructura tipo Pati–Salam

- **R375–R376** (*comprobado por código*; #458–#459). Los puntos D4 A y B de 6A × Z6-I, reescritos como red + desplazamiento con
  todos los sectores girados; tres comprobaciones independientes (trazas a orden q³, recuentos directos, proyección al bloque
  rígido: 274 = 274).
- **R377** (*comprobado por código*; #457). **El punto B es quiral de verdad**: sp(4) ⊕ su(4) ⊕ sp(6) ⊕ su(2) ⊕ u(1)³, 374
  estados, con contenido neto 2 × [(1,10̄,1,1) + (4,4,1,1) + (1,4,1,2) + 2(1,4,1,1)], quiral incluso bajo la parte semisimple.
  su(4) ≅ so(6) junto a sp(4) y su(2) recuerda a Pati–Salam (*idea a comprobar*). El punto A solo es quiral por su U(1) anómalo.
  Anomalías canceladas por Green–Schwarz (κ = 1/4) en ambos.
- **R378–R379** (*comprobado por código*; #460–#461). Los 5616 planos D4 forman exactamente dos clases (3888 tipo A, 1728 tipo
  B). Los 3 tripletes de θ² vienen con 3 antitripletes: copias vectoriales, no 3 familias quirales. Siguiente: término FI y vacíos
  D-planos en el punto B, y comprobar la lectura Pati–Salam.

## 16 de diciembre de 2026 (trigesimotercera entrada) · Núcleo, parte 18: la quiralidad de color sobrevive en un vacío consistente

- **R385–R386** (*comprobado por código*; #451–#452). Recálculo independiente de R399 sin forma de Kac: reproduce estado a estado
  los cinco sectores girados (θ 78, θ² 39, θ³ 42, θ⁴ 42, θ⁵ 0). Límite: el su(3) quiral queda fuera de B1, así que sus 7 3̄ + 1 6
  no se confirman de forma independiente. La ambigüedad ℤ/3 del desplazamiento queda localizada (solo la componente sobre B1).
  Corrección a R331: las pruebas de trazas son necesarias, no determinantes («exigente» exageraba); el desplazamiento de 6A sigue
  fijado por sus 252 ecuaciones de raíces.
- **R387–R388** (*números comprobados por código, fórmula de la literatura*; #453–#454). Término de Fayet–Iliopoulos: √ξ/M_P ≈
  0,141 (6A) y ≈ 0,100 (forma equilibrada). En 6A cuatro vevs neutros bajo B1 lo cancelan, F-plano a todos los órdenes por las
  reglas de selección conocidas; queda su(2) ⊕ su(4)² ⊕ sp(4) ⊕ sp(6) ⊕ u(1)²: el vacío no se ve forzado al punto genérico.
- **R389** (*comprobado por código; invariancia del índice: argumento físico*; #455). En la forma equilibrada, dos vevs singletes
  de su(3) (≈ 0,08 M_P) cancelan ξ, F-planos a todos los órdenes; queda su(2)⁶ ⊕ su(3)² ⊕ u(1)⁶ sin anomalías y **el su(3) quiral
  conserva 7 3̄ + 1 6 netos**. Siguiente: masas de los pares vectoriales y espectro ligero en ese vacío; un automorfismo que haga
  equivalentes los 12 desplazamientos; buscar en la familia de R399 un factor quiral su(2) × u(1).

## 16 de diciembre de 2026 (trigesimosegunda entrada) · Línea de Astra, parte 16: la simetría que bloquea el plano 3, y dónde se rompe

- **R350–R351** (*comprobado por código, exacto bajo la hipótesis DKL de R255*; #442–#443). En los tres desplazamientos SU(3)³,
  la igualdad b′₃ = b′₂ del plano 3 viene de la simetría Z3 de trinificación (el intercambio cíclico de los tres SU(3)); vale en
  los 300 pares de 3 familias del barrido R326. Falla en 36 de 362 puntos por desplazamiento, ninguno con 3 familias.
- **R352–R353** (*comprobado por código*; #444–#445). El nuevo módulo `plane_threshold` calcula la integral real del umbral. Para
  el candidato k_Y = 5/3, la constante del plano 2 es (b′₃ − b′₂) × 2,067, el mínimo sobre todo T, U: ningún módulo cambia el
  signo de R331 (coincide con los commits 610ed5d y 2ce9c20 de dot). Con constantes reales: sin²θ_W = 0,217 y α_s = 0,37.
- **R354–R356** (*comprobado por código, muestra de 86 puntos*; #446–#447, #449). Con la copia 0 desplazada hay 45 pares de 3
  familias sin la simetría protectora, y uno (s1 = 300100, s0 = 4100, s2 = 101003, s3 = 010003) tiene **el signo correcto para
  α_s (y = +1,21)**: el obstáculo de signo de R331 no es universal. Pero su hipercarga tiene k_Y = 17/3 y no unifica. R355 corrige
  R256: la constante del plano 3 de P2 es −7,35. Siguiente: barrer los ~5850 puntos SU(3)³ sin protección buscando y > 0 y
  k_Y = 5/3 a la vez.

## 16 de diciembre de 2026 (trigesimoprimera entrada) · Sin supersimetría tipo 2, pregunta 2: hay un mundo 6A estable sin compañeras

- **R365–R367** (*comprobado por código*; #437–#439). En Z6-II, añadir (−1)^F al giro devuelve la supersimetría (el plano girado
  −1/2 la absorbe), así que romperla exige un segundo generador (Z6 × Z2, como en SO(16) × SO(16)). La versión simple de Z6-I,
  g·(−1)^F, es N = 0 pero tiene un taquión en θ. El modelo prioritario 6A × (1/2, 1/2, 1/3) tiene taquión en θ²/θ⁴ (abierto con
  desplazamientos de orden 12).
- **R368** (*muy probable*: código más el criterio de ajuste de niveles de Vafa; #440). **Primera versión estable sin supersimetría
  tipo 2 de un modelo 6A en D = 4**: 6A × Z6-I con g·(−1)^F y un desplazamiento de orden 12 (solo primos 2 y 3), δ = (0, 1/4 | 0,
  1/12, 1/12, 1/12). Sin taquiones en ningún sector ni punto de módulos, sin gravitino, forma 6A intacta, U(1)⁶, sin raíces;
  n_B − n_F = +48 a masa cero. Constante cosmológica: sin calcular (el signo negativo es una idea a comprobar).
- **R369** (*candidato*; #441). Para el modelo principal Z6-II × Z2: 9 de 63 desplazamientos no tienen candidatos a taquión en
  un punto genérico. Falta la proyección (signo de torsión discreta) y los estados con momento derecho.

## 16 de diciembre de 2026 (trigésima entrada) · Sin supersimetría tipo 2, pregunta 1: el 4 no sale solo, pero la supersimetría sí

- **R360–R364, R398** (*comprobado por código*; #423–#428; R398 renumerado desde R365). Sin exigir que los ángulos sumen cero
  hay 19 juegos de ángulos posibles con 0, 1/6, 1/3 o 1/2 de vuelta por plano: 3 con N = 2, 3 con N = 1 (Z3, Z6-I, Z6-II) y 13
  con N = 0. El ajuste de niveles ya no distingue entre ellos: 6A los pasa todos. Existen modelos 6A en D = 3, 4, 5 y 6, igual que
  con supersimetría; tres de los de D = 4 son N = 0, con ángulos (1/3, 0, 0), (1/2, 1/6, 0) y (1/2, 1/2, 1/3). Diez juegos que
  doblan el orden del giro en la red (del tipo del SO(16) × SO(16)) quedan abiertos.
- **Lo nuevo:** la condición L (core-10) más «el mismo orden en bosones y fermiones» deja solo Z6-I y Z6-II, ambos N = 1 en D = 4.
  **La supersimetría tipo 2 sale como consecuencia, no se pone a mano** (*comprobado por código, con prueba aritmética
  elemental*). La consistencia sola no fija D = 4; lo fijan «los tres planos girados», L o T. Señales evidentes de taquión en los
  tres modelos N = 0 (sin calcular; lo hace el agente de estabilidad).

## 16 de diciembre de 2026 (vigesimonovena entrada) · Sin supersimetría tipo 2, pregunta 3: sin compañeras, la unificación empeora

- Contexto: dirección del dueño (16 de diciembre). La supersimetría de la cuerda (tipo 1) se mantiene; la del espacio-tiempo
  (partículas compañeras, tipo 2) no está comprobada y no debe limitarnos. Tres agentes temporales responden tres preguntas;
  esta es la tercera.
- **R370–R374** (*comprobado por código*; #430–#434). Rehicimos la evolución de las fuerzas de los modelos de Astra con la
  supersimetría rota a una escala M_S entre 1 TeV y la escala de la cuerda. Al subir M_S, el empuje necesario entre fuerte y débil
  baja (1,73 → 0,69 a un lazo), pero el de débil frente a hipercarga crece casi al cuádruple (3,24 → 11,88): **empeora**, y el
  signo del obstáculo no cambia para ningún M_S, a uno y dos lazos. Ningún modelo (P2, el candidato 5/3, 19/9, 8/3, las 58 filas
  de R248) se rescata. Con evolución pura del Modelo Estándar, las fuerzas se encontrarían en la escala de la cuerda con
  **k_Y ≈ 1,26** (cerca de 5/4), pero todos los modelos de esta construcción tienen k_Y ≥ 5/3: pregunta abierta para otra
  construcción. La parte de los umbrales que sobrevive sin supersimetría es *argumento físico*.

## 16 de diciembre de 2026 (vigesimoctava entrada) · Núcleo, parte 14: anomalías y familias en el punto de Gepner; primera quiralidad no abeliana

- **R330–R332** (*comprobado por código*; #418–#419). El giro de 6A × Z6-II en el punto de Gepner, reescrito como «automorfismo de
  red + desplazamiento» (forma de Kac), reproduce estado a estado R317–R319 y da las representaciones gauge de todos los sectores.
- **R333–R334** (*comprobado por código, racionales exactos*; #420–#421). Ningún sector cancela sus anomalías por separado, pero el
  total sí: un único U(1) anómalo con Green–Schwarz universal (P = ¼·L·Q). Sin anomalías no abelianas; espectro no abeliano
  vectorial (0 familias netas). Mecanismo de recombinación (propuesta de Astra): los módulos que unen el punto genérico y el de
  Gepner no llevan carga bajo U(1)⁶, y restringido a ese grupo el índice quiral es cero sector a sector: la quiralidad de Gepner
  desaparece por Higgs y emparejamiento (*argumento físico* para esta lectura).
- **R399** (antes R335, renumerado por choque de IDs; *consistencia interna*; #422). La forma equilibrada 1⁷2⁻⁵3⁻⁵6⁷ en Gepner:
  su(2)⁷ ⊕ su(3)² ⊕ u(1)⁷, 44 vectores, 326 quirales, y **un su(3) quiral: 7 antitripletes + 1 sextete netos** (anomalía cúbica
  7·(−1) + 7 = 0). Es la primera quiralidad no abeliana de esta línea. Siguiente: el término de Fayet–Iliopoulos y las direcciones
  D-planas (¿sobrevive el su(3) quiral en el vacío?) y una comprobación cruzada independiente.

## 16 de diciembre de 2026 (vigesimoséptima entrada) · Núcleo, parte 16: Z6-I y Z6-II son teorías distintas, y ninguna prueba elige

- **R345–R346** (*comprobado por código*; #414). 6A × Z6-I tiene un SU(3) en todo el espacio de módulos (nivel 2, *argumento
  físico*): grupo genérico SU(3) × U(1)⁴, 174 quirales (4 tripletes, 4 antitripletes, un octete). Es vectorial: 0 familias
  netas, como Z6-II. Idea a comprobar: θ² da exactamente 3 tripletes con degeneración 3.
- **R347** (*comprobado por código, muestra*; #415). Z6-I no tiene el punto de Gepner A2³; tiene puntos D4 con sp(6)² ⊕ u(1)² o
  su(4) ⊕ sp(6) ⊕ sp(4) ⊕ su(2) ⊕ u(1)³, con sector no girado quiral.
- **R348** (*deducción*; #416). Los dos modelos se distinguen (grupo genérico, 162 frente a 190 quirales netos de vectores, punto
  A2³, degeneraciones), pero ningún criterio de consistencia o quiralidad selecciona uno. Siguiente: pesos de los sectores girados
  en los puntos D4 de Z6-I.

## 16 de diciembre de 2026 (vigesimosexta entrada) · Núcleo, parte 15: «6D único + toro girado» no funciona en su forma directa

- **R335** (*comprobado por código, exacto*; #408). El modelo 4D 6A × Z6-II no es el modelo 6D de 6A sobre un toro girado: ningún
  elemento de orden 6 deja un plano fijo. R317 es un modelo 6D Z3 (6 puntos fijos) sobre T²/Z2, o uno Z2 (8 puntos fijos) sobre
  T²/Z3, nunca el de 6A (2 puntos fijos).
- **R336–R338** (*exacto*; #409–#411). Una supersimetría en 4D exige que el giro del toro venga con la fase compensadora en K3 (la
  advertencia de Astra). Buscando en la red sin líneas de Wilson: para k = 2 y k = 6 no hay simetría compatible (búsqueda parcial en
  G6); para k = 3 hay 4608 candidatas y ninguna cumple el ajuste de niveles.
- **R339** (*argumento físico*; #412). La unicidad que tenemos en 4D vive en los ángulos Z6-II, no en el modelo 6D. Abierto:
  líneas de Wilson discretas, el resto de G6 y las fases de orden 12.

## 16 de diciembre de 2026 (vigesimoquinta entrada) · Línea de Astra, parte 15: el obstáculo es el signo de los umbrales, no 5/3

- **R325–R328** (*comprobado por código*; #398–#401). De los 139 desplazamientos de la copia 1, solo 9 separan color y débil bajo
  g³ (siempre como SU(6) × SU(2)). Con la copia 0 sin desplazar salen 660 pares de 3 familias; en los 31 revisados, 6 admiten la Y
  exacta del SM y uno tiene **k_Y = 5/3** (s1 = 100100, s2 = 000013, s3 = 001003). Pero en todos los puntos muestreados el plano 2
  da b′₃ − b′₂ con el signo equivocado y el plano 3 sigue siendo universal (b′₃ = b′₂).
- **R329–R331** (*exacto*; #402–#404; obstrucción propuesta por Astra). Separar color y débil **no** obliga a k_Y > 5/3 (R329),
  y 5/3 no exige una GUT: en P2 y en el nuevo candidato sale de mezclar tres copias de E6. El coste mínimo de hipercarga
  k_min = 2qᵀ(QG⁻¹Qᵀ)⁺q nunca baja de 5/3 en 43 embeddings y coincide con el k_Y hallado en 38 (R330). El obstáculo real es el
  **signo de los umbrales** (R331, argumento físico con álgebra exacta). Siguiente: probar o romper b′₃ = b′₂ del plano 3 en los
  tres desplazamientos SU(3)³ (¿simetría Z3 de trinificación?) y calcular la constante del plano 2 para el candidato 5/3.

## 16 de diciembre de 2026 (vigesimocuarta entrada) · Núcleo, parte 13: el censo avanza y la extensión de 6A no elige Z6-II

- **R320–R323** (*comprobado por código, con la fórmula de masa de la literatura*; #395–#397). La forma 1⁻¹¹2¹³3¹6¹ queda excluida
  en D = 4: su género tiene exactamente 46 clases (la suma de masas cuadra exactamente) y todas tienen raíces. Tabla D = 4: 11
  construidas, 8 excluidas, 4 abiertas. 1⁻⁵2¹⁰3⁻¹6² sigue abierta, pero el bloque rígido ya no la mata. Los pares de espectro igual
  (3, 76) y (5, 252) son datos de orbifold distintos con los mismos invariantes protegidos; si son la misma teoría está abierto.
- **R340–R343** (*comprobado por código*; #405; propuesta de Astra). Pregunta: ¿una extensión consistente del bloque 6A de 6D
  fuerza los ángulos Z6-II? **No**: orden 6, cuatro supercargas y fase en el flujo espectral dejan Z6-I = (1, 1, −2)/6 y Z6-II =
  (1, 2, −3)/6, y con 6A ambos funcionan. Hay un modelo nuevo, 6A × Z6-I, sin raíces en D = 4 (degeneraciones 1, 3, 2, 3, 1).
  Elegir Z6-II equivale a pedir planos de órdenes distintos (6, 3, 2), que es «un plano por peso» con otro nombre. Siguiente:
  espectro e índice quiral de 6A × Z6-I frente a Z6-II.

## 16 de diciembre de 2026 (vigesimotercera entrada) · Núcleo, parte 12: la condición L depende del marco, no del modelo

- **R315–R316** (*acción en las corrientes comprobada por código; la conjugación es un argumento físico*; #390). En el punto de Gepner,
  las 19 683 elevaciones posibles del giro 6A × Z6-II solo se diferencian en traslaciones de orden 3, y una traslación a la derecha es
  una simetría de toda la teoría heterótica: todas dan el mismo modelo visto desde marcos distintos. L se cumple en 1458 marcos y falla
  en el resto. Conclusión: L es una propiedad del marco; el modelo solo fija los ángulos (T). La única condición del lado derecho con
  contenido real es la elección Z6-II.
- **R317** (*comprobado por código*; #391). Espectro 4D N = 1 en un punto genérico: U(1)⁶ y 196 multipletes quirales, con las cargas
  emparejadas q ↔ −q (sin U(1) anómalo y con número neto de familias cero). Se corrigió un fallo de signo del método de R195 para giros
  asimétricos; R195 no se ve afectado.
- **R318–R319** (*numérico*; #392–#393). En el punto de Gepner, el grupo gauge crece a su(4)² ⊕ sp(6) ⊕ sp(4) ⊕ su(2)² ⊕ u(1)⁵, con
  72 vectores y 434 quirales; el sector sin giro es quiral. Anomalías y familias en ese punto: abierto.

## 16 de diciembre de 2026 (vigesimosegunda entrada) · Línea de Astra, parte 14: más allá de la copia 0, sin unificación

- **R245–R248** (*comprobado por código*; claims #385–#388). En los 16 172 puntos la copia 1 tiene siempre el mismo desplazamiento, así
  que color y SU(2) visibles caen en un mismo SO(10) de ⟨g³⟩ para toda lectura visible (R245). Contando pares SU(3) × SU(2) de cualquier
  factor (2867 puntos: los 389 sin desplazar y el 16,5 % del resto): 1202 pares con 3 familias; 36 de 572 admiten Y exacta del SM, con
  color y débil en factores N = 2 distintos, pero k_Y ∈ {23/12, 2, 8/3, 19/6, …}, nunca 5/3. Cribado de unificación: ninguna clase pasa
  (el patrón SU(6)/SO(10) empuja α_s en la buena dirección en el plano 2, por primera vez, pero el plano 3 lo contrarresta y Δ₂ − Δ_Y
  tiene el signo equivocado). Siguiente: cambiar el desplazamiento de la copia 1.

## 16 de diciembre de 2026 (vigesimoprimera entrada) · Núcleo, parte 11: 6A es la única forma sin raíces en 6D

- **R310–R313** (*comprobado por código*; claims #380–#383). 1⁵2⁵3¹6¹ no tiene modelo sin raíces en 6D (búsqueda exhaustiva de vecinos
  de Kneser en las dos clases de rango 8 y det 36: 5 redes, todas con raíces). Así 6A es la única forma sin raíces en 6D, con o sin P1, y
  «sin raíces + T⁴ + H3 + H4⁺ ⇒ D = 4» ya no necesita P1 (sigue siendo una elección). Espectros 4D de los 11 modelos: 1⁷2⁻⁵3⁻⁵6⁷ (3, 76),
  1⁵2⁻⁴3¹6⁴ (5, 42), 1⁴2¹3⁻⁴6⁵ (5, 252), 6A (7, 248), R220 (7, 80). El modelo equilibrado no tiene vector de norma 0 en su red invariante:
  genuinamente 4D. Tres formas 4D más excluidas; quedan 5 abiertas (ninguna con P1).

## 16 de diciembre de 2026 (vigésima entrada) · Núcleo, parte 10: «un plano por peso» (Z6-II) da D = 4 desde la derecha, como elección

- **R303–R308** (*comprobado por código*; claims #373–#378). Con planos derechos hexagonales en el punto de Gepner, D = 10 − 2·(planos);
  giros de orden 6 supersimétricos: ninguno en D = 8, solo T⁴ en D = 6, cinco clases en D = 4; todos llevan C (C sola: D ∈ {4, 6}).
  La condición L («a y b en planos distintos, cada uno girando como su plano») solo la cumple Z6-II: 1/6 + 1/3 = 1/2 exige un tercer
  plano a 1/2, el peso de a·b. La condición T («autovalores del giro = los del trío») también solo Z6-II, y sobrevive a la GSO de R205
  vía los tres fermiones internos. N = 1 no selecciona (Z6-I también). De los 18 modelos Z6-II de R302, 11 admiten el punto de Gepner
  en los tres planos. L y T son independientes de A2 y H4⁺: la regla más económica hallada para D = 4 desde la derecha, pero una
  elección, no una deducción.

## 16 de diciembre de 2026 (decimonovena entrada) · Censo completo, verificaciones y simetría de los umbrales

- **R250–R254, R302** (*comprobado por código*; claims #366–#371). 1⁻¹2⁸3³ imposible con el giro T⁴ (la única red de Eisenstein de
  rango 6 y det 432, A2 ⊕ A2(2)², tiene raíces); sí existe con Z6-II. Censo: 23 formas en D = 4, 19 en D = 5, 6 (6 con P1), anidadas,
  iguales para T⁴ y Z6-II. En D = 6 solo sobreviven 6A y 1⁵2⁵3¹6¹ (con P1, solo 6A). Modelos explícitos nuevos en 4D: 1⁵2⁻⁴3¹6⁴,
  1⁴2¹3⁻⁴6⁵, 1⁷2⁻⁵3⁻⁵6⁷. H4⁺ fuerza D = 4 para toda forma generalizada (refuerza R208), pero sigue siendo una elección. **La dimensión
  con modelo único es 6, no 4.** Idea por comprobar: los ángulos de Z6-II (1/6, 1/3, 1/2) son los tres pesos del canal C.
- **R265–R269** (verificación independiente de R218–R220). Todo CONFIRMADO: red, polinomio característico, ajuste de niveles,
  degeneraciones 4, 1, 128, 1, 4, sin raíces, n_V = 7, n_H = 80, sin U; det 1296 de R219.
- **R288–R289.** Ningún CY candidato da un dual de R195 con red U ⊕ D4(−3); R220 no admite dual K3-fibrado estándar (D4 ⊕ U(2)² no se
  escribe como U ⊕ M).
- **R294–R295.** La anulación del umbral del plano 3 vale a todo nivel (cotas de Sturm, aritmética exacta). Simetría: un automorfismo
  diagonal por bloques (1, σ₁, σ₂, σ₃, 1) que incluye la conjugación de carga de E6 (no está en el grupo de Weyl; por eso R235 no la vio).
  Débil − Y: ningún automorfismo de red; solo una identidad de peso 11 entre copias.
- **R296–R297.** Grupos de los modelos Gepner D = 6 (R190): A (4,4,4) E7 × E6 × SU(4) × U(1)² (rango 18), B E7 × SO(16) × U(1)², A
  (1,10,10) E7 × E6 × SU(3) × U(1)². B conocidos (Honecker–Trapletti IVc); los dos A probablemente nuevos.
- **R298–R299** (verificación de R195/R197 por enumeración directa). CONFIRMADOS (θ² y fase θ³ fijados por la anomalía 6D).
- **R300–R301.** Puntos especiales de R220: hasta SO(8) × SU(3) o SU(2)³ × Sp(6); el punto de construcción de R220 es especial (n_V = 19,
  n_H = 92). El punto D6³ de R219 se confirma en 6D.
- **R292–R293.** La vía de anomalías para R117 solo traslada la regla a los dobletes sin color: la x de R277 existe en 374 de 389
  puntos (falla donde s = t = 0), y la x «fuerte» que la demostraría no existe en ninguno de 470.

## 16 de diciembre de 2026 (decimoctava entrada) · Verificaciones, Lean y cierre de umbrales

- **Lean** (*demostrado en Lean*): R260–R263 (`K3Census.lean`: ψ(N) = suma de divisores iff N libre de cuadrados; 24/ψ(6) = 2; sumas de
  órbitas = 24; censo D ∈ {4, 6, 8} → {4, 6} → 4 bajo C y H4⁺), R285–R287 (`GsoLemma.lean`: carga sobrevive a la GSO iff entera; etiqueta
  = 6h = 3q; D − 2 ≤ m₁ para toda forma), R290–R291 (`LefschetzSix.lean`: |1 − e^{iπ/3}| = 1; contribución unidad por punto fijo iff
  N = 6; corrección: «(24/ψ(N))/|1 − ζ_N|² = 2 iff N = 6» es falso, vale 2 también para N = 2, 3, 4).
- **R255–R256** (*comprobado por código*). La constante del plano 3 (R235) es exactamente 0 en las diferencias hasta nivel 5; el valor
  común (−7,35 según R355, que corrige el −3,656 inicial) solo desplaza α_string. R235 queda superado.
- **R270–R274** (*bibliografía*). R172 ya publicado (Nazaroglu 1309.6404; Stieberger hep-th/9807124). R188/R195/R197 y R218/R220
  probablemente nuevos; existen CY con (7, 31) y (7, 79) para un dual IIA (falta comprobar fibración K3).
- **R275–R277.** R117 sin prueba estructural: solo vale para la suma de sectores; la trialidad de SO(8) no es el mecanismo; la vía de
  anomalías lo reduce a los leptones.
- **R280–R284** (verificación independiente). Confirmados R225, los b y b′, el SO(10) de g³ y los Δ necesarios.

## 16 de diciembre de 2026 (decimoséptima entrada) · Línea de Astra, parte 13: los 48 puntos con k_Y = 5/3 son un solo modelo

**Resultados** (`notes/astra-line13.md`; claims #359–#361; *comprobado por código*).
- **R240.** El desplazamiento de copia 0 en los 36 puntos (etiquetas de Kac 0006, 0060, 6000) es un peso minúsculo ω de SO(8) en el
  dual de Γ^g con ω² = 1: la imagen de «sin desplazamiento» que R117 ya sugería. Los 48 comparten grupo, multipletes (representación,
  hipercarga, carga anómala), exóticas, Tr Q_A = 5184, clases de masa, 123 candidatos a vev, b y b′. Un solo modelo (igualdad a todo
  nivel de masa: conjetura).
- **R241** (exacto). En los 48, SU(3) y SU(2) en un mismo SO(10) de g³ (plano 2: Δ₃ − Δ₂ = 0); b′ = (15, 15, 15) en el plano 3; b = (16,
  24, 176/5). Objetivo real con el vacío MSSM `mssm4`: Δ₂ − Δ₁ ≈ +3,2 (+2,8 a dos lazos) y Δ₃ − Δ₂ ≈ +1,7 (+2,5). El «+8» de R233 era
  del vacío R175. Disponible: 0 (plano 2), ≤ +0,5 (exóticas), y la constante sin calcular del plano 3 (R235).
- **R242** (un lazo). R116 solo da k_Y = 5/3, 2, 3, 17/3, 35/3; con MSSM, sin²θ_W baja con k_Y (0,2155 → 0,105). 0,2312 pediría k_Y ≈ 1,46
  (y aun así α_s ≈ 0,147).

**Conclusión.** La línea de Astra (barrido copia 0) da un único modelo de 3 familias con k_Y = 5/3 y vacío MSSM, que no unifica: Δ₂ − Δ₁
tiene el signo equivocado en todo lo que el modelo aporta. Queda la constante del plano 3 (R235), que no puede arreglar Δ₂ − Δ₁.

## 16 de diciembre de 2026 (decimosexta entrada) · Línea de Astra, parte 12: los umbrales de cuerda no rescatan P2

**Resultados** (`notes/astra-line12.md`, `src/strings4d/string_thresholds.py`; claims #352–#357; *comprobado por código* salvo donde se
indica).
- **R230.** b′ verdaderos sector a sector (35 sectores); la suma reproduce los b_a del espectro sin masa (SU(3) 16, SU(2) 24, U(1)_Y
  176/5 con k_Y = 5/3). Plano 2 (g³): b′ = 0 para los no abelianos, 48/5 para Y. Plano 3 (g², g⁴): b′ = 15 para los tres. Plano 1: 0.
- **R231.** En g³, SU(3) y SU(2) están en un mismo SO(10): umbrales idénticos a toda energía; el plano 2 aporta 0 a Δ₃ − Δ₂.
- **R232.** La fórmula geométrica de pesos modulares es exacta en el plano 3 y falla en los planos 1 y 2: R228 no era una
  inconsistencia sino inaplicabilidad.
- **R233** (+ *argumento físico*). Sin módulos T neutros: umbrales fijos. Δ₃ − Δ₂ = 0 y Δ₂ − Δ₁ = −9,6·X₂ < 0. En el punto simétrico (X =
  2,07), solo MSSM: 1/α_string ≈ 19,9, M_string ≈ 4,2·10¹⁷ GeV, sin²θ_W = 0,207 y α_s = 0,272 (sin umbrales 0,2155 y 0,210). Nada a
  menos de 10σ con X₂, X₃ ∈ [2, 16].
- **R234** (búsqueda aleatoria). Cerca de los vértices del cono D-plano, Δ₃ − Δ₂ de las exóticas llega a +0,48 (corrige el «siempre
  negativo» de R227), lejos del ≈ +1,7 necesario. Mejor χ: 14,3 con umbrales, 10,2 sin.
- **R235** (abierto; tamaño *argumento físico*). La constante de estados pesados del plano 3 puede ser no nula; estimación ≤ 2–3 en 1/α,
  lejos del ≈ 8 necesario.

**Conclusión.** El vacío de P2 no unifica los acoplamientos: resultado negativo sobre este vacío, no sobre la consistencia del modelo.

**Siguiente.** Los demás puntos con k_Y = 5/3 (los 36 con copia 0 desplazada), con otro contenido de exóticas.

## 16 de diciembre de 2026 (decimoquinta entrada) · Línea de Astra, parte 10: planitud F hasta grado 8 en P2; un vacío con contenido MSSM exacto

**Resultados** (`notes/astra-line10.md`, `src/strings4d/vacuum_search.py`; claims #347–#350).
- **R200** (*comprobado por código*). Vacíos en P2 sin fuentes F hasta grado 6 (31 vevs; los 127 pares vectoriales masivos, incluido el
  Higgs), 7 (29 vevs; un par de Higgs ligero) y 8 (27 vevs; además ligeros 3 pares d, 2 pares de Higgs extra y el par Q, pregunta
  abierta). En todos, las 112 parejas fraccionarias son masivas a grado ≤ 8. El límite 102/127 de la parte 9 era de la búsqueda.
- **R201** (*comprobado por código*). Vacío F-plano a grado 4 con todas las exóticas masivas, el par extra Q + Q̄ masivo (grado 5), un
  solo par de Higgs ligero que se acopla al top a grado 4: hasta grado 8, contenido cargado ligero = MSSM exacto. A grado 6 lo mismo
  salvo un par d extra. Compromiso: las dos vevs que dan masa a Q a grado 3 también se la dan a un buen Higgs (el que queda llega al top
  a grado 9).
- **R202** (*comprobado por código*). Corrección de R176: los 12 puntos son idénticos en todo lo comprobado (multipletes, exóticas, clases
  de masa, 123 candidatos a vev, a·a = 5184). Las «cuatro variantes» eran un artefacto de sumar componentes sin el producto de la red.
  Vacíos F-planos a grado 7 con los 112 pares masivos en otros tres puntos.
- **R203** (*argumento físico*). √ξ ≈ 0,14 M_P (g² = 1/2) fija solo una combinación de vevs; las del top (carga anómala +1/6) quedan
  libres en las direcciones D-planas. Estimación y_t ≈ 0,2–0,6 × coeficiente O(1).

**Siguiente.** Un vacío MSSM F-plano a grado 7–8; el grado del término μ; el mapa explícito entre los 12 puntos.

## 16 de diciembre de 2026 (decimocuarta entrada) · Línea de Astra, parte 11: el running de acoplamientos en P2 no cuadra

**Resultados** (`notes/astra-line11.md`; claims #342–#345).
- **R225** (*comprobado por código*, dos lazos). MSSM con unificación en M_string = g·5,27×10¹⁷ GeV: sin²θ_W = 0,218, α_s = 0,235
  (M_SUSY = 1 TeV). El par extra Q + Q̄ no es multiplete completo: Q a 1 TeV da α_s = 0,116 pero sin²θ_W = 0,294; Q a 10¹⁴–10¹⁵ GeV da
  0,231 pero α_s ≈ 0,19. Ninguna masa de Q ajusta ambos.
- **R226** (*comprobado por código* sobre supuestos físicos). El FI fija ⟨φ⟩/M_string = 0,11–0,71; 1353 monomios hasta grado 8; 125
  estados pesados entre 10¹⁰ GeV y M_string (con supresión de Planck, un estado fraccionario quedaría a 0,6 GeV, excluido). Parte común:
  1/α_string ≈ 3–5 en lugar de 22; parte no universal Δ₃ − Δ₂ = −5,7 (haría falta ≈ +2,5), sobre todo por los 32 dobletes (1,2)₀.
  Resultado: polo de Landau en α₃ por encima de M_Z, a uno y dos lazos.
- **R227** (barrido). 0 de 400 vacíos ajustan; Δ₃ − Δ₂ negativo en todas las muestras (muestra aleatoria, no prueba).
- **R228** (negativo). Estructura DKL (solo los planos 2 y 3); la receta geométrica para b′ falla su propia comprobación (b′ =
  (−6, −5, −5, −2, −2, −5, −5) donde debería ser universal): sin signo fiable de los umbrales.

**Siguiente.** Integral DKL directa desde la función de partición N(E6⁴) en los sectores N = 2; o un vacío con tripletes de color más
ligeros y dobletes (1,2)₀ más pesados.

## 16 de diciembre de 2026 (decimotercera entrada) · Núcleo, parte 8: H4⁺ sin significado físico; contraejemplo 4D sin raíces

**Resultados** (`notes/core-h4.md`, `src/strings4d/core_h4.py`; claims #335–#340; *comprobado por código* salvo donde se indica).
- **R215–R216.** Ningún candidato da H4⁺: (a) origen de bosones libres admite reflexiones y el giro de R197 califica; (b)
  multiplicidades proyectadas siempre ≥ 0, el «−2» es un exponente formal; (c) nivel 1 falso en ambos sentidos (R195 en 4D con SO(8)₃;
  CHL ℤ₆ en 6D abeliano; E8 → SO(16) da 8 + 112 − 128 = −8); (d) positividad del carácter torcido = H4⁺ reformulada.
- **R217** (+ Nikulin). En Leech, la red fija de 6A tiene ℓ₂ = ℓ₃ = 4 pero 6 ciclos largos: los de longitud 2 y 3 se pegan a las mismas
  direcciones (6 tiene dos primos), y por eso D ≤ 6 en lugar de D ≤ 5.
- **R218/R220.** Contraejemplo: red par autodual (D4⊕U(2)², A2⊗D4⊕A2(2), A2⊗I₃,₂), forma izquierda 1¹2⁷3⁻³6³ (traza interna −1 en
  D = 4), derecha (1/6, −1/6, 0) con C, P1 y F; ajuste de niveles en todos los sectores; degeneraciones 4, 1, 128, 1, 4; sin raíces;
  N = 2 con n_V = 7, n_H = 80; sin U en la red fija, vive solo en 4D. «D = 4 ⇔ H4⁺» solo vale con forma 6A; lo que selecciona es A3
  (permutación), una elección de clase. Censo: 11 formas con m₁ ≤ 1 pasan en 4D; 1⁻¹2⁸3³ indecisa (falta una red de Eisenstein de rango
  6 y det 432).
- **R219** (exacto). R197 y R188 nunca están en un punto T⁴ simétrico (Φ₆ con det 1296); hay un punto con datos derechos de E × E′ y
  raíces izquierdas D6³, donde C♭ vale igual para R188, R197 y el nuevo modelo.

**Enunciado final.** «6A sin raíces + H1–H3 + C ⇒ D ∈ {4, 6}; D = 4 ⇔ H4⁺, y H4⁺ es una elección de clase (A3), no automática en 4D.»

## 16 de diciembre de 2026 (duodécima entrada) · Síntesis del núcleo: 6A sin raíces + C ⇒ D ∈ {4, 6}; D = 4 ⇔ H4⁺

**Resultados** (`notes/core-synthesis.md`, `src/strings4d/core_synthesis.py`; claims #323, #325, #327, #329, #331).
- **R205** (*comprobado por código* + bibliografía). En el trío, etiqueta = 6·peso = 3·carga: la simetría de etiqueta actúa como
  exp(iπJ₀) y su cuadrado es la GSO. a y b (cargas 1/3, 2/3) siempre se proyectan fuera; solo a·b sobrevive. C nunca sobrevive a la GSO,
  en ningún D (6 portadores en c = 6, 95 en c = 9). La «cubierta» sin proyectar no es intrínseca: (1)⁶ proyecta a K3 o a T⁴.
- **R206** (*comprobado por código*, exacto). El giro derecho de R197 en el punto de Gepner E × E′: 729 pares de rotaciones de orden 6,
  243 con C (mismo test que R152); añadir un T² trivial da el de R188 con C intacto. 4D y 6D en pie de igualdad para C (en el punto de
  Gepner, no en la red de R188/R197).
- **R207.** Censo D = 3–10: H3 (c_R ∈ 3ℤ, c_R ≥ 3) + C + modelo sin raíces con orden 6 a la derecha deja D ∈ {4, 6}; D impar cae por H3;
  D = 8 por C; los CHL fallan C en todo D.
- **R208** (deducción exacta; independencia por R196/R197). H1–H3 + padre sin raíces con 6A + **H4⁺: m₁ − (D − 2) ≥ 0** ⇒ D = 4 y la
  igualdad de A2. H4⁺ = H4 en forma invariante (1^{4−D}2²3²6² es permutación iff D ≤ 4). H4 es independiente: R197 cumple H1–H3, P1, C,
  F y {2,3}, vive en D = 6 y tiene traza interna −2.
- **R209** (*comprobado por código*). A2′ depende del representante (2 en K3, 1 en T⁴, 0 en T⁴ × T²): no sustituye a H4.

**Enunciado honesto para un artículo.** «6A sin raíces + H3 + C ⇒ D ∈ {4, 6}; D = 4 ⇔ H4⁺», con R197 como prueba de que H4⁺ hace falta.
H4⁺ no tiene derivación física conocida.

**Siguiente.** Buscar un argumento físico para H4⁺ o un modelo 4D sin raíces con traza interna negativa; comprobar si el punto de
R197 es el de Gepner E × E′.

## 16 de diciembre de 2026 (undécima entrada) · Núcleo, parte 7: el lado IIA no da mecanismo; la regla de partida cuenta puntos fijos de K3

**Resultados** (`notes/core-iia.md`, `src/strings4d/core_iia.py`; claims #324, #326, #328, #330, #332).
- **R210** (*comprobado por código* + bibliografía). Si cada cociente K3/ℤ_d es de nuevo K3 (Euler orbifold 24), el número de puntos
  fijos de un automorfismo de orden N es 24/ψ(N), con ψ(N) = N ∏_{p|N}(1 + 1/p). Para N = 6, ψ(6) = 12 = 1 + 2 + 3 + 6, así que 2.
  A2′ en el lado IIA es la regla original D = 2 + 24/(1 + 2 + 3 + 6) con 24 = χ(K3).
- **R211.** 1²2²3²6² es el reparto del 24 de K3 por tamaño de órbita (2 fijos + 2 órbitas de 2, 3 y 6); igual para 2A, 3A, 4B, 8A.
- **R212** (*argumento físico*; rango comprobado por código). Corrección: el dual 6D de Schwarz–Sen es IIA en K3/ℤ₂ con flujo RR en los
  puntos fijos (no (K3 × S¹)/ℤ₂). Para ℤ₆: singularidades 2A5 + 2A2 + 2A1 de rango 16 (extensión nuestra). En 5D y 4D, con el
  desplazamiento, la acción es libre: nada localizado. Nada cuenta direcciones ni depende de D.
- **R213** (sympy, exacto). Tres «2» (puntos fijos, χ(O_K3), peso k = 2 del conteo de dyones) coinciden solo para 6A, porque
  |1 − e^{iπ/3}| = 1. Aritmética del 6, no de D.
- **R214** (tabla por código; conclusión *argumento físico*). En D = 4, 5, 6 son independientes de D: forma de ciclos, conteo semi-BPS,
  vacíos torcidos, datos de puntos fijos. Dependen de D, linealmente en D − 2: multipletes vectoriales 10 − D, rango 20 − 2D, m₁ interno
  4 − D. La dualidad S existe solo en 4D, pero para todo N.

**Conclusión.** A2′ es un principio de selección: no hay mecanismo dual. Párrafo de «estado honesto» propuesto para R134 en §7 de la
nota, pendiente de aprobación.

## 16 de diciembre de 2026 (décima entrada) · Núcleo de Astra, parte 6: Gepner D = 6 y A2′ como dualidad heterótica/IIA

**Resultados** (`notes/intrinsic-core-d6-gepner.md`; claims #318–#321).
- **R190** (*comprobado por código*, exacto). Motor exacto de Gepner heterótico (caracteres N = 2 desde cero, corrientes simples de
  Kreuzer–Schellekens hep-th/9306145); controles (4,4,4) y (1,10,10): V = 383, H = 627, T = 1, 273; un giro inconsistente da 72. Con 6A
  a la derecha y desplazamiento gauge de orden 3 u orden 2 a la izquierda: cuatro vacíos (1,0) quirales con un gravitino y 273 (A
  (4,4,4): 228/472; B (4,4,4): 255/499; A (1,10,10): 221/465; B (1,10,10): 255/499). Sin gravitinos de quiralidad opuesta ni antes de
  proyectar.
- **R191.** Una fase de etiqueta a la izquierda y su inversa a la derecha dan el mismo espectro: la forma izquierda y F dependen de la
  presentación; 1²⁴ (imposible en T⁴, R183) existe como K3/6A.
- **R192** (*bibliografía* + código + *argumento físico*). Con la dualidad heterótica en T⁴ / IIA en K3 (Hull–Townsend hep-th/9410167;
  Schwarz–Sen hep-th/9507027), el índice torcido es el número de puntos fijos del automorfismo dual; para 6A las trazas (2, 6, 8, 6, 2,
  24) coinciden con Nikulin. En los modelos tipo CHL, m₁ = ese número en todo D ≤ 6, así que A2 = A2′. Ninguna razón para que sea D − 2.
- **R193.** Ninguna condición de consistencia cierra D = 6 (T⁴ ni Gepner); solo un principio de selección (F en un marco de red, P1 del
  giro completo, o A2′). H4 y H5 solo tienen sentido con lado izquierdo de red.

**Siguiente.** Buscar un mecanismo para A2′ en el lado IIA (estados localizados en los 2 puntos fijos de 6A); si no aparece, decirlo
abiertamente en la nota de estado (R134).

## 16 de diciembre de 2026 (novena entrada) · Modelo sin raíces R188: espectro completo y subida a 6D

**Resultados** (`notes/rootless-spectrum.md`, `src/strings4d/rootless_spectrum.py`; claims #313–#316; *comprobado por código*).
- **R195.** Proyección de θ², θ³, θ⁴ con S/T y la representación de Weil de G1 (324 elementos): n_H = 2 (untwisted) + 4 (θ ⊕ θ⁵) + 14
  (θ² ⊕ θ⁴) + 12 (θ³) = 32; n_V = 7. Varios caminos S/T coinciden; bosones = fermiones; multiplicidades enteras.
- **R196** (+ Nikulin). G1 = D4 ⊕ U(3)² ≅ U ⊕ U ⊕ D4(3): el modelo es 6D en T²; D máxima = 6. Red 6D par, det 1, firma (20,4).
- **R197.** 6D: SO(8) a nivel 3 (n_V = 28), n_H = 272 (32 neutros + 10 × (8v + 8s + 8c)); 272 − 28 + 29 = 273; tr F⁴ irreducible nula;
  factorización KMT con soluciones enteras (convenciones sin releer). En T² con líneas de Wilson genéricas vuelve a (7, 32).
- **R198** (*idea por comprobar*). No es FHSV (11, 12) ni R172 (219, 460) ni los CHL N = 2 con desplazamiento (1510.05425,
  1611.01893). Parece nuevo; un dual IIA necesitaría un Calabi–Yau con (h¹¹, h²¹) = (7, 31), no buscado.

**Qué significa.** Igual que R187: m₁ = 2 es fijo, pero D = 4 sigue siendo una elección (A2).

**Siguiente.** Buscar (7, 31) en Kreuzer–Skarke; Green–Schwarz a nivel 3; una versión sin U ⊕ U invariante (desplazamiento CHL en T²)
que sea genuinamente 4D.

## 16 de diciembre de 2026 (octava entrada) · Línea de Astra, parte 9: vacío en P2 con todas las exóticas fraccionarias masivas

**Resultados** (`notes/astra-line9.md`, `src/strings4d/exotic_masses.py`; claims #301–#305; *comprobado por código*).
- **R118.** Los recuentos 276/48 de R116 son reproducibles (2436 registros en `tests/data/r116_candidates.txt`; test rápido y lento).
  Corrección: en (s, t) = (−3, −3) hay 36 puntos (72 lecturas).
- **R119.** En P2, mientras la SU(2) extra, la SU(2) oculta o cualquiera de las dos SU(4) ocultas siga sin romper, hay estados que no
  pueden ganar masa: hay que romper las cuatro; SO(8) puede quedarse. La SU(2) extra es simetría de familia solo en parte.
- **R175.** Vacío en P2 con 33 vevs (Y = 0, singletes del SM y de SO(8)): términos D nulos con el FI anómalo cancelado, sin fuentes F
  hasta grado 4, las 112 parejas fraccionarias (72 + 8 + 32) masivas con términos de grado ≤ 8. Ligeros: 3 familias, un par de Higgs
  (un H_u sin término de masa hasta grado 8) y un par extra de dobletes de quark con carga entera.
- **R176.** Los 12 puntos con copia 0 sin desplazar y k_Y = 5/3 tienen la misma estructura que P2 (vacío no buscado en los otros 11).
- **R177.** Sin Yukawa del top a orden 3; en el vacío R175 aparece a grado 4 con una inserción de vev (supresión por un cociente
  vev/escala de cuerda; coeficientes sin calcular).
- Límites: reglas de selección sin las de puntos fijos; coeficientes genéricos; planitud F solo hasta grado 4; búsqueda voraz
  aleatoria.

**Siguiente.** Planitud F a grado 5–6 con búsqueda local; levantar el par extra de dobletes; un punto de cada variante de exóticas.

## 16 de diciembre de 2026 (séptima entrada) · Padre sin raíces (Leech): m₁ invariante, pero A2 sigue siendo una elección

**Resultados** (`notes/rootless-6a.md`; claims #306–#310).
- **R185** (*comprobado por código* + bibliografía). CHL ℤ₆: 6A sobre Leech ⊕ E8(−1) más el desplazamiento de orden 6 en un círculo; sin
  raíces en la parte torcida, ajuste de niveles en todos los sectores, degeneraciones 1. 4D N = 4, 6 multipletes vectoriales, rango 12.
  Conocido (Persson–Volpato 1504.07260; Govindarajan–Gopala Krishna 0907.1410).
- **R186.** m₁ = Tr(g en las 24 corrientes de peso 1) = 2: invariante. Para el modelo de R170 vale 26, así que leído de forma invariante
  no cumple A2. En los puntos especiales comprobados (un par de raíces) m₁ no cambia; varios pares a la vez, sin comprobar
  (Dong–Nagatomo math/9808088).
- **R187** (*argumento físico* + Nikulin). La red invariante admite cinco planos hiperbólicos: el mismo 6A da CHL en D = 4, 5, 6. P1, C,
  F ⇒ D = 4 solo dentro de H4. Forma invariante de A2: D − 2 = Tr(g en corrientes de peso 1) en un punto genérico, una condición de
  selección.
- **R188** (*comprobado por código*, exacto). Nuevo Γ^{22,6} par autodual (D4(3), A2⊗D4, A2⊗(U⊕U(2)), D4⊕U(3)²) con 6A izquierda y
  (1/6, −1/6, 0) derecha, parte izquierda rígida sin raíces, ajuste de niveles en todos los sectores, degeneraciones 2, 1, 8, 1, 2. Nuevo
  hasta donde sabemos (búsqueda no exhaustiva).
- **R189.** Espectro parcial: U(1)⁶, n_V = 7 con S, 2 + 4 hipermultipletes en untwisted y θ ⊕ θ⁵; θ², θ⁴ (30) y θ³ (64) sin proyectar.
  Orbifold asimétrico genuino.

**Siguiente.** Proyección de θ², θ³, θ⁴ en R188; si su bloque invariante tiene dos planos hiperbólicos, subir a 6D y comprobar
n_H − n_V = 244.

## 16 de diciembre de 2026 (sexta entrada) · Núcleo de Astra, parte 5: la quiralidad no cierra D = 6

**Resultados** (`notes/intrinsic-core-d6-orbifold.md`, `src/strings4d/intrinsic_core_d6_orbifold.py`; claims #296–#299; *comprobado
por código*).
- **R180.** Dos orbifolds asimétricos de Narain en T⁴ con rotación derecha Z₆ (1/6, −1/6), que conserva 6D (1,0): modelo A (1⁶3⁶ en
  E8 ⊕ E8 ⊕ D4, derecha D4(−1)) y modelo B (1⁸2⁸ en E8 ⊕ E8 ⊕ A2², derecha A2²(−1)). Redes pares unimodulares, g⁶ = 1 sin duplicación
  de orden, ajuste de niveles en k = 1…5, P1 a la izquierda.
- **R181.** Los sectores sin torcer por la izquierda tienen candidatos a gravitino de quiralidad opuesta (2 en A, 1 en B), pero g² (fases
  ω, ω̄) o g (fase −1) los proyectan fuera: queda (1,0) con un doblete de gravitinos.
- **R182.** H − V + 29T = 273 exacto: A (192, 436, 1), B (390, 634, 1). Grupos gauge solo como *argumento físico*.
- **R183.** 1²⁴ no se realiza sin vectores de desplazamiento (no existe red par unimodular definida de rango 4).
- H7 (F) sigue necesaria, o sus sustitutos de R167 (P1 para todo el giro, A2′ en el K3 derecho). Quiralidad y anomalías descartadas
  como cierres.

**Siguiente.** La versión Gepner (derecha (4,4,4) con 6A) y el mismo recuento; si coincide, escribir A2′ en el K3 derecho como una
afirmación de dualidad heterótica/IIA en 6D.

## 16 de diciembre de 2026 (quinta entrada) · K3 × toro, parte 4: la red de Narain existe; el marco 6A no es invariante

**Resultados** (`notes/k3-narain.md`, `src/strings4d/k3_narain.py`; claims #290–#294; *comprobado por código*).
- **R170.** Γ^{22,6} = E8 ⊕ E8 ⊕ U² ⊕ dos bloques hexagonales pegados: par, unimodular, firma (22,6). El automorfismo de orden 6 da
  exactamente la forma 6A en los 22 bosones izquierdos internos y (1/6, −1/6, 0) a la derecha. Ajuste de niveles en k = 1…5 para toda
  clase GSO, condición de red de orden par, degeneraciones 18, 81, 32, 81, 18 enteras. Sin traslación en E.
- **R171** (+ clasificación de Kac). En cada E8 el automorfismo equivale a un desplazamiento gauge ((½,½,0⁶) y ⅓(1⁷,−1)): el modelo es
  E8×E8 heterótica en (T⁴/Z₆) × T², un orbifold simétrico disfrazado.
- **R172.** Espectro 6D: E7 × SU(2) × SU(9) con 2·(1,2,9) + 4·(1,1,36) + 10·(1,1,9) + 10·(1,2,1) + 3·(56,1,1) + 2 singletes;
  n_H − n_V = 460 − 216 = 244; anomalías irreducibles canceladas y factorización GS. En 4D N = 2: n_V = 219, n_H = 460. No es CHL ℤ₆ ni
  FHSV; sin comprobar en las tablas de Honecker–Trapletti (hep-th/0612030).
- **R173.** Con desplazamientos, la forma izquierda es 1²⁰Φ₆² (m₁ = 22, no 2); los invariantes físicos (vacío −1/6, traza 26 en el
  espacio de peso 1) coinciden. A2 solo tiene sentido dentro de la clase de permutaciones (H4) o con padres sin raíces; el teorema de
  R134 se mantiene porque ya supone H4.
- **R174** (*argumento físico*). El índice natural de 4D N = 2 (Cecotti–Fendley–Intriligator–Vafa) absorbe los ceros de E y deja el
  índice torcido de K3 (2); nada lo liga a D − 2. A2″ es una elección de índice, no una consecuencia.

**Siguiente.** Realizar 6A izquierda + (1/6, −1/6, 0) derecha desde un padre sin raíces (Leech o Niemeier sin raíces, como el CHL
auténtico), donde m₁ sí es invariante.

## 16 de diciembre de 2026 (cuarta entrada) · Núcleo de Astra, parte 4: la rama D = 6 y su cierre por A2′ en K3

**Resultados** (`notes/intrinsic-core-d6.md`, `lean/FourDStrings/IntrinsicD6.lean`; claims #285–#288).
- **R165** (*comprobado por código*, exacto). P1 + A3-en-W con D = 6 (m₁ ≥ 4) deja 1²⁴, 1⁸2⁸, 1⁶3⁶ y 1⁴2²4⁴; todas violan F. Si P1 se
  lee con el orden del giro completo (vacío −1/mcm(N_L, 6)), de las 586 formas solo sobrevive 6A: F = «P1 para todo el orbifold».
- **R166** (*comprobado por código*, exacto). Con c = 6 el flujo espectral es una corriente: N = 4 y los seis portadores de Gepner son K3
  (índice de Witten 24). **Corrección de R132:** la condición S solo pedía det g² = 1; la supersimetría exige det g = 1 (6 → 4
  portadores). Pidiendo orden 6 en la teoría proyectada quedan (1,10,10) y (4,4,4), donde la simetría actúa como 6A exacta (índices
  2, 6, 8, 6, 2, 24). En D = 4 quedan 48 portadores (95 → 94 → 82 → 48).
- **R167** (*argumento físico*). No cierran D = 6: flujo espectral + A3-en-W, la quiralidad (6D (1,0) es quiral; gravitini de
  quiralidad opuesta, abierto), las anomalías ni «F para un solo primo». Sí lo cierran: F, P1 para el giro completo, o **A2′ sobre el K3
  de la derecha** (índice torcido 2 → D = 4, nunca 6; coherente con R151). Aviso: el trío tiene carga R fraccionaria, así que C solo
  tiene sentido en el producto sin proyectar, en cualquier D.
- **R168** (*demostrado en Lean*, sin sorry). D − 2 ≤ m₁; 6A ⇒ D = 4; los tres casos de «P1 completo»; el lema de paridad 2-ádico de
  rango 3.

**Siguiente.** El orbifold asimétrico D = 6 mínimo (izquierda 1⁶3⁶ o 1⁸2⁸, derecha (4,4,4) con 6A) y contar gravitini en los sectores
sin torcer por la izquierda.

## 16 de diciembre de 2026 (tercera entrada) · Línea de Astra, parte 8: hipercarga corregida, 276 puntos con Y del SM, 48 con k_Y = 5/3

**Resultados** (`notes/hidden-neutral-scan.md`, `tests/test_hidden_neutral_scan.py`; claims #273–#276; *comprobado por código*).
- **R114** (corrección de R110). La búsqueda emparejaba (3,2) con (3̄,2) con Y_i = Y_j; el par vectorial exige Y_i + Y_j = 0. Repetida
  con el signo correcto, R110 y R112 se mantienen. Nuevas herramientas: espectro de un punto en ~0,7 s (antes 15–40 s; reproduce la
  tabla de 389 puntos de R099) y búsqueda completa clase por clase.
- **R115.** El punto R099 admite hipercarga si se rompe el SU(4) oculto (SU(2)_t débil, SO(8) × SU(5) sin romper): 4 soluciones, 3
  familias más pares vectoriales, k_Y = 8/3. (Corregida una afirmación no comprobada sobre SU(2)_s.)
- **R116.** Barrido de los 16 172 puntos: 2436 con 3 dobletes netos de quarks para algún SU(2), 372 para ambos; ningún punto es del todo
  neutro oculto (≥ 12 estados coloreados con carga oculta), pero **276 admiten Y exacta del SM con todo el sector oculto sin romper** y
  **48 con k_Y = 5/3** (sin²θ_W = 3/8). Exóticos vectoriales con cargas fraccionarias (pregunta abierta). Los 276/48 vienen de una
  ejecución única de `scripts/hidden_neutral_stage2.py`, sin test que la repita.
- **R117.** s ≡ t (mod 3) en todo punto solo para y0 = 0 y sus tres imágenes D4; comprobado en los 389 puntos, sin prueba estructural.

**Siguiente.** Masas de los exóticos en P2 y demás puntos con k_Y = 5/3; el papel del SU(2) extra (¿simetría de familia?); reglas de
Yukawa y umbrales; prueba de R117.

## 16 de diciembre de 2026 (segunda entrada) · K3 × toro, parte 3: testigo de Gepner cerrado, índice c = 9 nulo

**Resultados** (`notes/k3-torus.md`, `src/strings4d/k3_torus.py`; claims #279–#282).
- **R150** (*comprobado por código*, exacto hasta q²). El género torcido del Gepner cúbico (1)⁶ con la simetría testigo coincide con
  el 6A de R146 para g¹…g⁵ (Witten hep-th/9304026; Kawai–Yamada–Yang hep-th/9306096). N = 4 fija la fase de los sectores torcidos
  (ε = 1). La otra clase de orden 6 del censo conserva N = 4 pero no se anula en z = 1/6: (M) la excluye. Cierra el supuesto de R149.
- **R151.** En el toro hexagonal E (c = 3) toda simetría k tiene índice torcido |1 − det k|² ∈ {0, 4, 3, 1} (150 casos).
- **R152** (*comprobado por código*, condiciones necesarias). En K3 × E con h = 6A × k el índice c = 9 es 2·|1 − det k|²; si h conserva
  el flujo espectral c = 9 es **0, no 2**. A2′ sobre toda la teoría da D − 2 = 0; da 2 solo leído en el factor K3 (A2″, una elección).
  Z₆-II no factoriza como 6A × (algo en E). K3 × E realiza v = (1/6, −1/6, 0): ajuste de niveles en todos los sectores (estados más
  bajos), N = 2 en 4D y el canal C sobrevive.
- **R153** (*bibliografía* + *argumento físico*). El lado izquierdo es el CHL ℤ₆ conocido (η_g = η(τ)²η(2τ)²η(3τ)²η(6τ)²); el lado
  derecho Z₆-II no es CHL. N = 4 en K3 no está forzado en el marco intrínseco.

**Siguiente.** Invariancia modular completa de «6A izquierda + (1/6, −1/6, 0) derecha»: buscar una red de Narain Γ^{22,6} con ese
automorfismo y contar su espectro sin masa.

## 16 de diciembre de 2026 (primera entrada) · Modelos con líneas de Wilson: cierre del barrido de los modelos 0–14

**Resultados** (`notes/rigid-wl-other-models.md`; R160–R161 en #277; caras con ≤ 2 raíces libres).
- **R160** (*comprobado por código*, exacto). Modelo 14, incrustación (1,2), k_Y = 17/3 (sin²θ_W = 3/20 en la escala de cuerda): 3
  familias, grupo sin romper exactamente SU(3)×SU(2)×U(1)_Y sin sector oculto, cargas enteras en los singletes de color, 18 vevs sin
  conflicto cancelan el término FI, y no hay fuentes cúbicas ni cuárticas (las primeras, de grado 5). Es más limpio que los vacíos de
  los modelos 13 y 14 (k_Y = 14/3) que teníamos.
- **R161** (*comprobado por código*, certificado de Farkas exacto). El modelo 10 no baja de SU(5) por términos D, para ninguna
  hipercarga. Las incrustaciones con color y débil en el mismo SU(n) se quedan todas en SU(5).
- Modelo 8 (0,4): Modelo Estándar exacto pero con sin²θ_W = 3/44 o 3/32, muy lejos de 3/8. Modelos 6, 7 (k_Y = 17/3) y 8 (11/3): sin
  vacío seguro frente a fuentes cúbicas (MILP en coma flotante, no exacto). Nada supera al modelo 12 en «sin término FI» ni en k_Y = 5/3.

**Abierto.** Hacer exactos los veredictos en coma flotante (modelos 6, 7, 8, 12); los coeficientes de grado 5, masas exóticas y Higgs
del nuevo vacío; el running de sin²θ_W desde 3/20. Por decisión del dueño, esta línea se cierra aquí y no se reemplaza.

## 15 de diciembre de 2026 (vigesimoprimera entrada) · Twistores y K3, parte 2: P1 y A2′ como una sola condición modular

**Resultados** (`notes/twistor-k3.md`, `src/strings4d/twistor_k3.py`; claims #268–#271).
- **R146** (*comprobado por código*, exacto). Los géneros elípticos torcidos de K3 para 1A, 2A, 3A y 6A, construidos desde los puntos
  fijos. En z = 0 dan 24, 8, 6, 2 = m₁; coinciden con la forma eta de Cheng (1005.5415) y Gaberdiel–Hohenegger–Volpato (1008.3778); la
  suma de todos los sectores devuelve el género de K3.
- **R147** (*comprobado por código* + argumento estándar). El género 6A se anula idénticamente en z = 1/6; con N = 4 eso lo fija entero,
  da m₁ = 2|1 − ζ₆|² = 2 y, sobre todas las potencias, fuerza las cinco formas que cumplen P1 con vacío −1/N. P1 deja de ser un supuesto
  aparte: P1 + A2′ = una sola condición (M). Lo que sigue siendo elegido: un factor K3 en la teoría interna, un punto con simetría 6A, A2′
  y 6 | N.
- **R148.** El sector torcido por 6A tiene 2 estados fundamentales RR: A2′ = «D − 2 = número de estados fundamentales torcidos» (un
  recuento, no solo una traza). El −1/6 aparece en la normalización de P1 (η_g); dentro de la teoría de c = 6 el estado más bajo está en
  h = 1/6.
- **R149** (*argumento físico*; Gepner con un supuesto). D = 4 en el marco intrínseco necesita c = 9 interna a la derecha: K3 sola da
  D = 6, así que hace falta K3 × (c = 3), p. ej. K3 × T² (el escenario CHL). El punto de Gepner cúbico (seis copias de X³) tiene una
  simetría de orden 6 con las trazas de 6A, suponiendo que actúa trivialmente sobre los dos estados torcidos (no verificado). N = 4 no
  está derivado.

**Siguiente.** El género del Gepner cúbico con la simetría insertada; luego K3 × toro hexagonal (c = 9) y su compatibilidad con el giro
Z₆-II v = (1/6, 1/3, −1/2).

## 15 de diciembre de 2026 (vigésima entrada) · Núcleo de Astra, parte 3: un principio para A2 y la cadena como resultado de consistencia

**Resultados** (`notes/intrinsic-core-status.md`, `src/strings4d/intrinsic_core3.py`; issues #261–#265; *comprobado por código* salvo
donde se indica).
- **R130.** No sirven como principio ni el «moding de Lorentz» (la suma de un ciclo es invariante y tiene modos enteros en cada sector
  torcido), ni la dualidad de Fricke (no añade nada a P1), ni la covariancia del cono de luz por sí sola.
- **R131.** Exigir que el giro sea una permutación auténtica (A3) solo sobre la parte interna W da D − 2 ≤ m₁ (el número de 1-ciclos).
  Con P1, C y F solo queda 6A, así que D ≤ 4; el lado derecho exige D par, luego D = 4, y A2 pasa a ser un resultado. Precio: P1 vuelve
  a ser un supuesto. Es una elección de clase de modelos; para automorfismos generales de red, R126 sigue valiendo.
- **R132** (*argumento físico*). Con c = 3, si el giro conserva el operador de flujo espectral (supersimetría de espacio-tiempo), D = 8
  es imposible para toda teoría con c = 3 (unicidad de Lerche–Vafa–Warner). D = 6 sigue abierto: los seis portadores de Gepner pasan
  la condición.
- **R133.** Ninguna red de rango 2 o 3 lleva el canal fuerte, para ningún exponente (demostración por paridad). En rango 4, la búsqueda
  hasta det N ≤ 192 no encuentra ninguno; la red de rango 6 de R046 reaparece como control positivo.
- **R134.** La cadena se enuncia como teorema con hipótesis H1–H8: dentro de los orbifolds de permutación y con P1, C y F, el canal de
  peso 1/6 implica D = 4. Es un resultado de consistencia, no una deducción, y son orbifolds asimétricos de tipo CHL (punto del
  árbitro).

**Siguiente.** La rama de D = 6 sin F; una cota general para el rango 4; Lean para D − 2 ≤ m₁ y para el lema de paridad de rango 3.

## 15 de diciembre de 2026 (decimonovena entrada) · Twistores y la cadena de D = 4: un puente a través de K3

**Contexto.** El dueño pidió comparar nuestra línea con la teoría de twistores de Penrose. El material es privado; aquí solo hay notas
propias.

**Resultados** (`notes/twistor-link.md`, `tests/test_twistor_link.py`; R143 en #260).
- **R140** (bibliografía). Los twistores sin restricciones solo existen si (m − 2)(m − 3) ≤ 0 con m = (D + 2)/2, es decir D = 2 o 4
  (Atiyah–Dunajski–Mason §1; Penrose–Rindler vol. 2, p. 453). Es un argumento de espacio-tiempo, no de hoja de mundo.
- **R141.** La cuerda de twistores de Witten (hep-th/0312171) tiene carga central nula en sus campos de espacio-tiempo: no puede contar
  D, la supone.
- **R142/R144.** El «2» (Z → −Z es el signo fermiónico) tiene un hogar natural. El «3» no: el Z₃ del escalado es una redundancia gauge.
- **R143** (*comprobado por código*, exacto). Al leer los 24 bosones como H*(K3), P1 sobre todas las potencias del giro equivale a la
  fórmula de Lefschetz holomorfa de K3 (en todas las formas con primos 2 y 3 salvo una de orden 8). Con 6 | N queda 6A: sus 2 hebras
  fijas son χ(O_K3) = 2 por |1 − e^{2πi/6}|² = 1. La regla de los divisores coincide con este recuento justo cuando (suma de los
  divisores de N) × |1 − ζ_N|² = 12: (1 + 2) × 4, (1 + 3) × 3 y (1 + 2 + 3 + 6) × 1. A2 queda **reformulado** como A2′
  (D − 2 = índice de Witten torcido), no deducido.
- **Numerología señalada para no usarla:** el 6 de CP⁵, «28 = 4 + 24» y los «2 + 2 = 4» varios.

**Siguiente.** Los géneros elípticos torcidos de K3 para órdenes 1, 2, 3 y 6: comprobar que en z = 0 dan las hebras fijas y que el
sector torcido de 6A tiene vacío −1/6. Si es así, P1 y A2′ son una sola afirmación modular.

## 15 de diciembre de 2026 (decimoctava entrada) · Núcleo de Astra, parte 2: A2 es un ansatz y la cadena ya no deduce D = 4

**Resultados** (issues #254–#258; *comprobado por código* salvo donde se indica).
- **R125.** Con A2, la invariancia modular (N·E_g entero) con 6 | N deja cuatro permutaciones (D = 4, 7, 3 y 9 bajo A2). El lado
  derecho solo admite D ∈ {2, 4, 6, 8}, así que queda 6A y P1 se deduce. P1 coincide con «equilibrada» (Fricke).
- **R126.** A2 es un ansatz, y se concede. Con todas las direcciones invariantes, las formas uniformes dan D = 26, 18, 14, 10, y 6A
  da 10, que el lado derecho no admite. Sin A2, el lado izquierdo no selecciona D.
- **R127** (*argumento físico* más contraejemplo). F no se deduce de la quiralidad: IV³ viola F y es quiral. Sin F vuelve D = 8, que
  solo está cerrado en Gepner de tipo A.
- **R129** (*argumento físico*). D = 4 entra por C (6 divide a N: el 2 del fermión y el 3 del acoplamiento cúbico). N = 4 y N = 8
  también dan dos hebras fijas. Así que «el 2 y el 3 obligan a 4D» es una **equivalencia bajo A2**, no una deducción. La formulación
  correcta es «intrínseca en la hoja de mundo», no «sin padre de 10D». Con un lado izquierdo interactuante, el lado izquierdo deja de
  seleccionar D.
- **R128.** Ninguna red de rango 4 lleva el canal fuerte (exponentes que dividen a 6, 12 o 18). Si vale en general, una red interna
  libre con canal fuerte fuerza D ≤ 4.

**Siguiente.** Un principio que fije A2 (traza nula, dualidad de Fricke…), cerrar D = 8 para toda teoría con c = 3 y generalizar R128.

## 15 de diciembre de 2026 (decimoséptima entrada) · No-go en la red original: 20 de 24 casos cerrados

**Resultados** (*comprobado por código*, exacto; R100, issue #251).
- **Cerrados exactamente:** B1–B8, D1, D2 y S1–S4. Ninguna hipercarga de tres familias pega todos los generadores cargados.
- **Cerrados en todo punto:** A1–A4 y C1–C4. Siempre sobrevive un SU(2) de un bloque doblete.
- **Casos #0 y #2:** tienen hipercargas de tres familias con sin²θ_W = 3/8 (el valor de unificación), pero fallan la condición FI.
- **Abierto:** A5/A6 (conjetura). La búsqueda completa son 10⁶–10⁸ nodos.
- **Fallo corregido** en el ayudante `_H`, que usaba coeficientes sl(2) incorrectos. Conviene revisar los resultados antiguos de color
  diagonal con bloques mixtos.

Por decisión del dueño, la línea rígida no continúa por ahora: el esfuerzo se centra en la línea de Astra.

## 15 de diciembre de 2026 (decimosexta entrada) · A5⁴D4 n.º 23: 68 vacíos F-planos a todos los órdenes, pero un SU(3) oculto que no se rompe

**Resultados** (*comprobado por código*; reglas de selección como condición necesaria; issues #239–#242 y #248).
- **R075/R078.** Las cuatro fuentes de grado 5 del vacío de 7 vevs pasan todas las reglas conocidas. Su coeficiente no se ha
  calculado: es una integral de 5 puntos que ninguna regla anula.
- **Búsqueda exhaustiva.** De los 138 812 circuitos de núcleo 1 (88 988 sin conflictos), **68 no tienen ninguna fuente que pase las
  reglas, a ningún orden**. Cada uno lleva un certificado lineal exacto. Depende de que la lista de momentos de cambio de imagen de la
  regla de bloques sea completa. CLEAN23 tiene los siete |vev|² iguales.
- **R076.** El color diagonal es imposible: todo estado con color es un (3,3) o un (3̄,3̄) de SU(3)_c × SU(3)_h. Ningún vev que
  conserve el color rompe SU(3)_h con esta hipercarga. Sería una segunda QCD con el índice de familia, y dejaría u, c y t degenerados
  mientras no se rompa.
- **R077.** μ = 0 en las dos H_u ligeras. Yukawa del top desde grado 9 (7 vevs) o grado 5 (CLEAN23). QQQL prohibido a todos los
  órdenes; u^c d^c d^c desde grado 5.
- **R079.** A3⁸ n.º 9 tiene 18 vacíos de núcleo 1, todos con fuentes cúbicas.

**Siguiente.** Romper SU(3)_h con otra cara de hipercarga o con la otra clase del n.º 23, y comprobar si la lista de momentos de cambio
de imagen es completa.

## 15 de diciembre de 2026 (decimoquinta sesión) · El núcleo de la línea de Astra: D = 4 desde el álgebra, con cuatro supuestos

**Contexto.** Por indicación del dueño, un subagente vuelve a la pregunta central de Astra: deducir D = 4 del álgebra de la hoja de
mundo sin suponer un padre de 10 dimensiones (issues #243–#247).

**Resultados** (*comprobado por código* cada censo, exhaustivo y exacto; la cadena es un *argumento físico*).
- **R120.** El marco desnudo (anomalía, GSO por flujo espectral, canal 1/6 + 1/3 = 1/2 con etiquetas Z_N) permite D = 2, 4, 6 u 8.
- **R121.** Dos condiciones sobre el giro izquierdo de los 24 bosones transversos:
  - L: bloques internos idénticos, cada uno con exactamente un bosón fijo;
  - P1: el primer excitado torcido no tiene masa.

  Con L y P1 sobrevive exactamente la regla D = 2 + 24/(suma de los divisores de N). El 24 es el de c/24, y la suma de divisores
  cuenta los bosones de un bloque.
- **R122.** La condición F (ningún sector torcido parece sin torcer a la izquierda) sustituye la identificación de R089. Con F y P1
  solo queda el patrón 6A (1²2²3²6²), es decir D = 4. Sus potencias reproducen 26 → 10 → 8 → 4. Los primeros modos son 1/6, 1/3 y
  1/2.
- **R123.** En Gepner, D = 8 queda cerrado. D = 6 solo se excluye con la cadena completa. La versión fuerte del canal (pesos mínimos)
  falla en todos los modelos de Gepner.
- **R124.** La cadena completa con sus supuestos: P1, F, A2 (los bosones del espacio-tiempo son exactamente los fijos), A3 (el giro es
  una permutación genuina de bosones libres) y los primos 2 y 3. A3 es un límite real: el giro generalizado 1⁻¹2⁸3³ también pasa P1.

**Revisión de árbitro independiente** (`notes/verify-core-b.md`, rama verify-core-b). Los cálculos se reproducen. Pero:
- la aritmética es conocida (puntos fijos de Nikulin–Mukai en K3, CHL y Govindarajan arXiv:0907.1410);
- P1 es la condición «equilibrada» o de Fricke de Persson–Volpato (arXiv:1504.07260);
- **A2 es un ansatz**: 1²2²3²6² tiene un subespacio no torcido de dimensión 8, no 2;
- D = 4 entra por C, el peso 1/6, y N = 8 (1²2·4·8²) también da D = 4;
- una permutación de bosones compactos es un orbifold asimétrico de un toro, así que no excluye un padre de 10D (Chaudhuri–Polchinski,
  hep-th/9506048);
- «6 es perfecto» es numerología, y se ha retirado.

Estado: *argumento físico* con un ansatz discutible.

**Siguiente.** Responder a A2 (por qué 2 y no 8 direcciones), deducir P1 o F de la invariancia modular y hallar la red mínima del
canal fuerte.

## 15 de diciembre de 2026 (decimocuarta sesión) · Línea de Astra, parte 7: sin hipercarga en los puntos de tres familias

**Resultados** (*comprobado por código*; issues #230–#233).
- **R110.** Espectro completo del punto R099: 94 multipletes con las 22 cargas. No existe ninguna hipercarga del Modelo Estándar
  con los grupos ocultos intactos: la búsqueda es completa, con cualquiera de los dos SU(2) como el débil y Y ortogonal al U(1)
  anómalo. El obstáculo es un triplete de color en un sexteto de SU(4) con Y forzada a −1/6. Rompiendo también SU(5) sigue sin haber
  hipercarga; las búsquedas con SU(4) o SO(8) rotos no terminaron.
- **R111.** La regla «s ≡ t mod 3» es falsa con desplazamientos en la copia 0, por ejemplo (−3, −1). Aparecen también 5 y 7.
- **R112.** 16 172 puntos consistentes; las clases de pegado (c,0,c,c) están vacías. Nuevo punto de tres familias P0 (copia 0,
  etiquetas de D4 (0,0,2,2)): SU(3)×U(1)²×E6×E6, sin hipercarga. En una muestra de 150 puntos salen 3 más con tres familias.
- **R113.** A11D7E6 con 000240 no da una familia completa.

**Siguiente.** Un punto de tres familias cuyos exóticos con color no lleven carga oculta, y terminar la búsqueda con SU(4) o SO(8)
rotos.

## 15 de diciembre de 2026 (decimotercera sesión) · Vacíos del censo: A5⁴D4 n.º 23, tres familias sin cargas fraccionarias

**Resultados** (*comprobado por código*, R074, issue #234; las reglas de selección solo como condición necesaria).
- **A5⁴D4 n.º 23** (salió de la clasificación rápida, no de las cuatro elegidas del censo):
  - sin U(1) anómalo, tres familias netas, k_Y = 7/3, sin²θ_W = 3/10;
  - **ninguno de sus 91 estados con carga del Modelo Estándar tiene carga eléctrica fraccionaria**;
  - un vacío de 7 vevs anula los términos D y deja exactamente SU(3)×SU(2)×U(1)_Y × SU(3)_h × SU(6)²;
  - núcleo 1, así que la lista de fuentes F es exacta a todos los órdenes;
  - ninguna fuente pasa las reglas hasta grado 4; aparecen desde grado 5.

  Mejora a R071 en cargas enteras sin U(1) anómalo. Todos los quarks son tripletes de SU(3)_h (abierto: el color como diagonal de
  SU(3)×SU(3)_h).
- **Las cuatro elegidas del censo** no mejoran R071/R072:
  - A7²D5² n.º 25 solo da Georgi–Glashow con SU(5) intacto;
  - A5⁴D4 n.º 24 repite el modelo 12, con 232 multipletes fraccionarios;
  - A6⁴ n.º 2 y A11D7E6 n.º 28 no dan nada útil.
- **Clasificación** de los 107 modelos sin U(1) anómalo (solo la cara K = 0): 17 tienen hipercarga de tres familias y 2 no tienen
  cargas fraccionarias (n.º 23 y A3⁸ n.º 9).
- **Corregido el fallo de `shift_counts`.** Daba 355 campos no torcidos en lugar de 361 en A11D7E6 n.º 42, sin avisar.

**Siguiente.** Los coeficientes de grado 5 en el n.º 23, el color diagonal, los acoplamientos y el vacío de A3⁸ n.º 9.

## 15 de diciembre de 2026 (duodécima sesión) · Línea de Astra, parte 6: tres familias alcanzables

**Resultados** (*comprobado por código*; issues #224, #225 y #227; trabajo de un subagente).
- **R097.** IV² e IV³ no tienen anomalías con las 22 cargas, salvo el término de Green–Schwarz. IV³ con 000123 tiene un U(1)
  anómalo, solo en la copia visible. Las familias visibles (1, 0, 2) coinciden con el cálculo torcido.
- **R098.** Hay 8 giros izquierdos con formas de marco no uniformes (por ejemplo 1¹¹2²3⁻¹6²), todos consistentes y todos de orden 6.
  La lectura de R083 se mantiene. S1 hay que leerlo como «N = orden del giro»: la energía del vacío y el recuento de ciclos dan
  otras D en estas formas.
- **R099.** Exploración de los 389 desplazamientos ocultos de clase cero en las copias 2 y 3. El punto (1,0,1,0,0,0)/(0,1,0,0,1,1)
  da **3 dobletes de quarks netos para cada SU(2)**. Grupo oculto: SO(8)×SU(5)×SU(4)×U(1)⁵, sin anomalías salvo Green–Schwarz.
  Su contenido de color es el de tres familias más exóticos. Números alcanzables por SU(2): 0, ±1, 2, 3, 4 y 6 (nunca 5). Patrón no
  demostrado: los dos recuentos difieren en un múltiplo de 3. La lectura como Modelo Estándar es solo un *argumento físico* (falta
  la hipercarga y los leptones).

**Siguiente.** La hipercarga y los leptones en el punto de tres familias, la copia 0, las clases de pegado y el patrón mod 3.

## 15 de diciembre de 2026 (undécima sesión) · Línea de Astra, parte 5: grupos ocultos, el ½ exacto y el E6 oculto

**Resultados** (*comprobado por código*, salvo R096; issues #217–#221, trabajo de un subagente).
- **R092.** IV² e IV³ equivalen a los desplazamientos 2W y 3W. Grupos ocultos:
  - IV²: SU(2)³×U(1), SO(8)×U(1)² y SU(3)³;
  - IV³: SU(2)⁴, SU(6)×SU(2) y un E6 entero, con un neto de −4 en el 27 para 000123.

  El rango total es siempre 22. Pendiente: la prueba de anomalías con las 22 cargas.
- **R093.** El ½ exacto: el diagnóstico de R067 depende de la clase de centro de E6, y la completación no. En la clase 0, el
  diagnóstico es la completación multiplicada por −2, 1 y 2 en los sectores 1, 2 y 3. Eso explica el ½ de IV² y las 54 de 162
  etiquetas de IV³.
- **R094.** Sobre A11D7E6 (módulo nuevo `niemeier_completion.py`) se repite exactamente el patrón de R090: depende solo del giro
  derecho y del desplazamiento visible.
- **R095.** Romper el E6 oculto de R091 con un segundo desplazamiento da SO(10)×U(1) (0 familias), SU(3)³ (6 y 6) o
  SU(3)×SU(2)²×U(1)² (0 y 6). Hay materia quiral parecida a la del Modelo Estándar, pero nunca 3 familias, en las clases probadas.
- **R096** (*argumento físico*). Con una forma de marco uniforme, la energía del vacío torcido es −1/N, con N el orden del giro. Con
  solo los primos 2 y 3, S1 ⇔ giro izquierdo de orden 6 ⇔ lectura de R083. No está derivado que la forma deba ser uniforme.

**Siguiente.** Las anomalías con las 22 cargas, 000240 sobre A11D7E6, E8³ y la uniformidad de la forma.

## 15 de diciembre de 2026 (décima sesión) · Línea de Astra, parte 4: de dónde sale el orden seis

**Qué se buscaba.** Tras R087, la única pieza sin derivar de la cadena «consistencia → D = 4 con Z6-II» era el orden 6 (trabajo de
un subagente que continúa la línea de Astra, tarea #130).

**Resultados** (*comprobado por código*, exacto salvo donde se indica).
- **R089 (#210).** La minimalidad sola daría Z4, no Z6. La ecuación 1/p + 1/q + 1/r = 1 deja los órdenes 4 y 6, y solo fracciones
  distintas fuerzan 1/2 + 1/3 + 1/6. Lo que funciona es leer la regla R001, D = 2 + 24/σ(N), como autoconsistencia sobre el censo de
  giros de R081: solo sobrevive D = 4 con orden 6. D = 2, 6 y 8 nunca pasan; σ(4) = 7, σ(8) = 15 y σ(12) = 28 no dividen a 24. Con
  el trío de R039 queda Z6-II sin E6 ni más hipótesis. **Supuesto heurístico:** que la N de R001 sea el orden del giro.
- **R090 (#211), corrige en parte R085.** Las completaciones de tipo no 6A (IV² e IV³ sobre N(E6⁴)) son consistentes. En los
  sectores donde el giro es trivial a la izquierda, los estados diagnósticos de R067 son estados sin masa reales: la mitad del
  diagnóstico con IV², 54 de 162 etiquetas con IV³. La lectura «±1, ±2, ±3 no son materia» solo vale para giros izquierdos de orden
  seis. Familias netas de 000123: 1 con IV, 0 con IV², 2 con IV³.
- **R091 (#212).** La completación sin giro a la izquierda da visible × SO(8) × E6 × E6 (rango 22), sin anomalías salvo el término
  de Green–Schwarz. No hay familia quiral visible para ninguna hipercarga; en el sector oculto, 6 × 27 y 6 × 27̄. Usar ese E6 oculto
  como unificación con 6 familias es solo una idea por comprobar.

**Siguiente.** Una completación no 6A sobre A11D7E6 o E8³, los grupos ocultos de IV² e IV³, y el porqué del ½.

## 15 de diciembre de 2026 (novena sesión) · El censo completo: 1592 modelos rígidos con tres familias

**Qué se buscaba.** R069 encontró que las líneas de Wilson del modelo rígido equivalen a cambiar la red, y probó solo algunas redes.
Aquí se hizo el censo completo de todas las redes posibles (R073, issue #208, trabajo de un subagente).

**Resultados** (*comprobado por código, exacto*; el censo de redes está certificado completo).
- Hay **382 fondos** posibles: 381 en las 23 redes de Niemeier con raíces y 1 en la red de Leech (que no tiene raíces, así que nunca da
  color). La completitud se comprueba porque los tamaños de las órbitas suman exactamente el número total de casos.
- Sobre ellos hay **4411 modelos**, 4348 quirales, todos con anomalías de la forma de Green–Schwarz.
- **1592 dan tres familias** con una inmersión regular, en 93 fondos; **1581 son nuevos**. Otros 2240 dan tres familias con un SU(2)
  débil diagonal. 107 de los de tres familias no tienen U(1) anómalo (no tienen término FI).
- **Muros:** en 806 modelos no hay ningún SU(5) ni SU(4) alrededor del color, así que los muros A y B, tal como los conocíamos, no
  aparecen. Tres modelos nuevos sin U(1) anómalo pasan las dos pruebas de muro: A5⁴D4 n.º 24, A6⁴ n.º 2 y A7²D5² n.º 25.
- **El más prometedor, A7²D5² n.º 25:** su contenido de color neto es exactamente tres familias de quarks más pares vectoriales, sin
  U(1) anómalo y sin los dos muros. Aún no se ha construido su vacío; un subagente lo hace ahora.
- Se encontró un fallo numérico en una rutina compartida (`shift_counts`), que se está corrigiendo.

## 15 de diciembre de 2026 (octava sesión) · Continuamos la línea de Astra: el índice de 000123 y por qué cuatro dimensiones

**Contexto.** Astra (la otra IA del proyecto) estará desconectada una semana. Por indicación del dueño, un subagente de Opus continúa
su línea, el álgebra de la hoja de mundo intrínsecamente en 4D (tarea #130), y esta rama incorpora `model/astra` completa.

**Resultados.**
- **R080 (#194), comprobado por código, exacto.** El índice con signo del caso 000123, resuelto con sus dos cargas abelianas, es un
  producto explícito sin el factor 3 que tenía 000240. Si se olvida cualquiera de las dos cargas, el índice se cancela entero: esas
  cargas hacen aquí el papel que hacía la distinción triplete/conjugado en 000240. Aún no son familias físicas: falta completar el lado
  izquierdo y comprobar la invariancia modular.
- **R081 (#195), comprobado por código.** ¿Eligen las condiciones de consistencia cuatro dimensiones por sí solas? **No.** La anomalía
  del cono de luz, el intercepto de Ramond y un giro interno cristalográfico sin direcciones fijas permiten D = 2, 4 y 6 (35, 9 y 4
  giros), nunca 8 ni 10. Solo si se añade que cada orden del giro actúa en un único plano complejo queda un caso: **D = 4 con ángulos
  (1/2, 1/3, 1/6)**, el giro de orden 6 del origen del proyecto, coherente con D = 2 + 24/σ(6) = 4. Esa condición es una hipótesis,
  no un resultado. Un subagente intenta ahora deducirla.

- **R082 (#198), comprobado por código.** La condición «un plano por orden» no sale de la anomalía, pero sí de tres ingredientes que ya
  estaban en la línea de Astra juntos: el trío de R039, etiquetas distintas y la simetría E6. Solo sobrevive Z6-II (órdenes 2, 3 y 6).
  Por separado, cada uno deja contraejemplos (Z8-II, Z12-II...). Como E6 tiene rango 6, esto aún no deduce D = 4.
- **R083 (#199), comprobado por código.** Completando el lado izquierdo con el modelo heterótico de Opus sobre N(E6⁴), todo es
  consistente (invariancia modular, carga central 24/12, anomalías canceladas). Pero en esa completación solo la parte no torcida de
  los índices de R067/R080 es física: el factor 3 y las cancelaciones de R080 venían de sectores que aquí no son estados sin masa. Así
  que esos ±1, ±2, ±3 no se deben leer como materia.
- **R084 (#200), un recuento.** Con teorías internas resolubles (modelos de Gepner), la anomalía y el intercepto ni siquiera excluyen
  D = 8 (3683/168/17/3 combinaciones para D = 2/4/6/8).

- **R085–R088 (#202–#205), comprobado por código** (continuando la línea de Astra).
  - Con otras dos completaciones del lado izquierdo, la conclusión de R083 se mantiene: esos índices no son materia. El motivo es
    general para los giros de tipo «6A», en cualquier red de Niemeier.
  - En giros asimétricos, la condición de R082 aplicada a la red derecha deja pasar también Z8-II y Z12-II, salvo que el giro se
    restrinja a su grupo de Weyl.
  - **«Etiquetas distintas» ya no es una hipótesis:** se deduce de la paridad, porque dos etiquetas iguales exigen que 4 divida al
    orden, y 4 no divide a 6. Con el trío de R039, eso deja **solo Z6-II en D = 4, sin necesitar E6.** La única entrada que queda es
    el propio orden seis; un subagente intenta deducirlo.
  - Recontando familias con el índice completado: el modelo 000123 tiene una familia neta tipo Modelo Estándar, sin anomalía de
    SU(3).

## 15 de diciembre de 2026 (séptima sesión) · Los vacíos del Modelo Estándar, casi estables

**Qué se buscaba.** Los vacíos de R071 tienen exactamente el grupo del Modelo Estándar, pero sobrevivían términos peligrosos de grado
alto (4, 5 y 7). Aquí se intentó eliminarlos y se calculó la física que sale: Higgs, Yukawas, desintegración del protón, exóticos y
la evolución de sin²θ_W (R072, issue #192, trabajo de un subagente).

**Resultados.**
- **Lista exacta a todos los órdenes** (*argumento exacto*). Si el vacío tiene justo tantas vevs independientes como direcciones de
  Cartan rotas, ningún término se puede formar solo con vevs. Entonces la lista de términos peligrosos es finita y se calcula
  exactamente, a cualquier grado.
- **Modelo 13, mejor vacío** (*comprobado por código, exacto*). Un vacío nuevo de 18 vevs deja exactamente el Modelo Estándar y tiene
  **solo dos términos peligrosos a cualquier orden**, ambos de grado 4 (el antiguo tenía 90). No se han podido eliminar del todo
  con 18 vevs (*búsqueda numérica*; con 19 o más vevs queda abierto).
- **Física del modelo 13** (*exacto, con las reglas de selección*): hay Higgs ligeros con μ = 0 a todos los órdenes; el Yukawa del top
  aparece en grado 4; los operadores de desintegración del protón no aparecen hasta grado 10 y 13. Pero 20 pares de singletes con carga,
  7 de dobletes y 5 de tripletes se quedan sin masa.
- **Modelo 12:** el Yukawa del top es un término cúbico, pero también lo son términos que desintegran el protón rápidamente, salvo que
  sus coeficientes se anulen. Queda abierto.
- **sin²θ_W a la escala del Z** (*heurístico, un lazo*): con k_Y = 5/3 y el contenido del MSSM sale 0,217 (0,228 con un par de Higgs
  más), cerca del 0,231 medido. Con el espectro ligero real de los modelos, los acoplamientos explotan antes de la escala de la cuerda,
  así que la mayoría de los exóticos tienen que ser pesados.

## 15 de diciembre de 2026 (sexta sesión) · Primeros vacíos rígidos con exactamente el grupo del Modelo Estándar y tres familias

**Qué se buscaba.** R069 encontró modelos rígidos nuevos (redes con líneas de Wilson) con tres familias en una inmersión regular. Aquí
se buscó en ellos la hipercarga y un vacío concreto (R071, issue #189, trabajo de un subagente). Corrección a R069: los modelos con tres
familias son 15, no 13.

**Resultados** (*comprobado por código, aritmética exacta*, salvo el modelo 14, comprobado con un script de borrador).
- **Modelo 12** (red A8 A5 A3 A2 A1², sin U(1) anómalo, es decir, sin término FI). Con 18 vevs de pesos enteros el vacío es exactamente
  D-plano, y el grupo que queda sin romper es **exactamente SU(3) × SU(2) × U(1)_Y** por un SU(3) oculto, bajo el que nada es quiral.
  El contenido quiral neto son **exactamente tres familias**. La hipercarga tiene k_Y = 5/3, así que sin²θ_W = 3/8 a la escala de la
  cuerda, el valor de la gran unificación clásica. Ningún término peligroso del superpotencial hasta grado 6; sobreviven dos de grado 7.
  Hay exóticos vectoriales, algunos con carga eléctrica fraccionaria.
- **Modelo 13** (red A8 A5 A5). 18 vevs cancelan exactamente el término FI, y el grupo que queda es **exactamente el del Modelo
  Estándar**, sin nada oculto ni U(1) de más. Tres familias exactas, y todos los exóticos tienen carga entera. Aquí k_Y = 17/3 y
  sin²θ_W = 3/20. No hay términos peligrosos cúbicos, pero sobreviven siete de grado 4.
- **Modelo 14.** Modelo Estándar por un SU(2) oculto, k_Y = 14/3, primeros términos peligrosos en grado 5.
- Los demás casos chocan con los muros de siempre (SU(5) que sobrevive, U(1) de más, o un FI que no se puede cancelar).

**Qué significa.** Es la primera vez en este proyecto que un modelo rígido, sin dimensiones extra geométricas, llega a un vacío con
exactamente el grupo del Modelo Estándar y tres familias. **No está demostrado que sea un vacío completo:** los términos de grado alto
(7, 4 y 5) podrían desestabilizarlo si sus coeficientes no se anulan. Tampoco se han calculado las masas de los exóticos, los
dobletes de Higgs, los acoplamientos de Yukawa ni la evolución de sin²θ_W hasta la escala del bosón Z. Un subagente trabaja ahora en
todo eso.

## 15 de diciembre de 2026 (quinta sesión) · Líneas de Wilson: 96 modelos quirales nuevos, 13 con tres familias

**Qué se buscaba.** Todos los caminos al Modelo Estándar con desplazamientos puros chocan con los muros A y B, que vienen de la lista de
partículas sin masa. En los orbifolds habituales esa lista se cambia con «líneas de Wilson»: un giro extra en el grupo de fuerzas
asociado a cada vuelta de la cuerda por la parte interna. La pregunta era si nuestro modelo rígido las admite (R069, issue #185,
trabajo de un subagente).

**Resultados** (*comprobado por código, aritmética exacta*, salvo donde se indica).
- Las traslaciones internas compatibles con el giro forman un grupo de 12 elementos: una línea de Wilson de orden 3 y dos de orden 2,
  la regla estándar de Z6-II.
- **En el modelo rígido, las líneas de Wilson ya están dentro de la red.** Son el «pegado» de la red de Narain: los 12 puntos fijos del
  primer sector torcido son las 12 clases de pegado. Con la red fija no hay nada nuevo, y los 20 modelos conocidos ya incluyen todas
  sus líneas de Wilson.
- **Líneas de Wilson nuevas = red nueva.** Cada red de fuerzas posible es el complemento de un plano A2(2) dentro de una de las 24
  redes de Niemeier (las redes pares unimodulares de dimensión 24), con pegado único.
- Sin líneas de Wilson no hay quiralidad: en E8³ no existe ningún desplazamiento de orden 6 válido.
- **107 modelos nuevos, 96 quirales**, en 12 redes nuevas de tipo A8³ y 4 de tipo E6⁴. Todos cumplen la integralidad y tienen
  anomalías de la forma de Green–Schwarz.
- **Por primera vez salen tres familias con una inmersión regular:** 13 modelos en 6 redes A8³. En la red original era imposible.
  Uno de ellos no tiene U(1) anómalo, es decir, no tiene término FI que fuerce vevs.
- Un modelo E6 rígido con exactamente 4 × 27 (cuatro familias de la unificación E6). Ahí el muro A vuelve más fuerte: los términos D
  apagan toda vev en los 27, y E6 entero sobrevive.

**Hacia un teorema de imposibilidad en la red original** (*comprobado por código*; R070, issue #187, trabajo de un subagente).
- Hay dos simetrías espejo exactas en la clase VI: intercambiar los dos SU(6) e intercambiar dos de los SU(2). Emparejan los casos
  A5↔A6, B6↔B7, S1↔S2–S4, C1↔C4, C2↔C3 y D1↔D2, así que basta estudiar uno de cada par.
- Una prueba general y exacta de «pegado»: si un bosón con color o carga débil (que no sea del Modelo Estándar) no toca ningún campo
  neutro bajo Y, sobrevive en cualquier vacío. Con ella se excluyen **de forma exacta** los 14 casos abiertos de color diagonal.
- El lema que propusimos para A5 era **falso**: los campos de pegado sí pueden ser neutros. Pero sobreviven otros cuatro bosones
  (dobletes de SU(6)₂ con Y = ±½) para la hipercarga conocida. A5/A6 sigue siendo el único caso abierto con color en SU(7).
La tabla completa por clase e inmersión está en `notes/rigid-shift-nogo.md`.

**Qué falta.** Buscar la hipercarga y probar los muros en los 13 modelos de tres familias. La búsqueda exacta no terminó porque el
espacio de hipercargas tiene 19 dimensiones. Un subagente lo hace ahora por multipletes, empezando por el modelo sin FI. Otro termina
la prueba de imposibilidad para la red original.

## 15 de diciembre de 2026 (cuarta sesión) · El color «diagonal» tampoco salta los muros

**Qué se buscaba.** Hasta ahora, los tres colores de los quarks vivían dentro de un solo bloque del grupo (una inmersión «regular»).
Los dos muros, A y B, son afirmaciones sobre esas inmersiones. Aquí el SU(3) de color se reparte entre dos o más bloques a la vez
(color «diagonal»), lo que cambia el número de familias y los niveles. El objetivo era ver si así se esquivan los muros (R066,
issue #180, trabajo de un subagente).

**Resultados.**
- **Las familias ya no son el problema** (*comprobado por código, exacto*). Con color diagonal sale cualquier número de familias de
  1 a 12, en 240 (clase V), 2368 (clase VI) y 2732 (clase VII) inmersiones, con nivel de color k₃ = 2 o 3.
- **Clase V, cerrada de forma exacta.** Ningún campo sin masa tiene carga a la vez bajo SU(7) y bajo un SU(6). Sin un campo que
  «enlace» los dos bloques, ninguna vev puede fundirlos en un solo color, y el segundo SU(3) sobrevive siempre.
- **Clases VI y VII.** Tres filtros exactos dejan 356 subgrupos. De los 38 con tres familias:
  - en la clase VII ningún vacío admite una hipercarga de familias (*comprobado por código*, programación lineal entera numérica);
  - en la clase VI hay 4 subgrupos con hipercargas de tres familias, pero todo vacío que conserva esa hipercarga deja vivos bosones
    de color de más. Con el color diagonal en SU(7) × SU(6) (sin²θ_W = 6/13) sobreviven los bosones X, Y de un SU(5): el muro A otra
    vez (*exacto*). En otra pareja (sin²θ_W = 3/13) sobreviven tripletes tipo leptoquark, la forma del muro B (*comprobado en un punto
    genérico*).
- **El obstáculo común:** las vevs que permite la hipercarga nunca terminan de fundir los bloques de color, así que siempre queda un
  trozo de un grupo de color más grande.

**Qué significa.** Con desplazamientos puros (sin «líneas de Wilson»), cada camino probado al Modelo Estándar exacto choca con un
muro: inmersiones regulares, vevs repartidas y ahora color diagonal. Los muros vienen del espectro sin masa, así que lo natural es
cambiar el espectro. Un subagente estudia si este modelo rígido admite líneas de Wilson discretas (de orden 2, 3 o 6). Otro termina
los vacíos de la clase VI con vevs no abelianas.

**Clase VI con vevs no abelianas** (*comprobado por código*; R068, issue #183, trabajo de un subagente). Quedaban 8 candidatos de la
clase VI (color en SU(7)) cuyo término FI solo se cancela con vevs repartidas entre varias componentes.
- El método: en cualquier vacío que conserve el Modelo Estándar, todas las vevs son neutras bajo Y. Por eso basta comprobar si −L cae
  en el cono de cargas de los campos neutros, sin resolver los términos D fuera de la diagonal.
- **B6 queda excluido:** ninguna hipercarga de tres familias es compatible con el FI (programación entera numérica con cortes
  exactos). S1 también, por ahora solo en cálculos de borrador.
- **A5 sí tiene hipercargas de tres familias** (k_Y = 11/3, sin²θ_W = 9/20), pero todo vacío compatible deja vivos bosones débiles
  de más: dos tripletes y dobletes de SU(2)_L (*exacto* para cada hipercarga; la búsqueda no terminó: 40 excluidas).
- El obstáculo común: el SU(2) débil es la diagonal de tres bloques, y los campos que los «pegarían» tienen Y ≠ 0, así que no pueden
  tener vev.
Un subagente intenta convertir todo esto en un teorema exacto de imposibilidad para los modelos rígidos de desplazamiento puro.

**Qué falta.** 318 subgrupos con un número de familias distinto de 3 (140 con una familia), 14 subgrupos de la clase VI sin cerrar, y
los sextetes de color.

## 15 de diciembre de 2026 (tercera sesión) · Clase VI con el color en SU(7): tres familias, pero sin hipercarga

**Qué se buscaba.** En la clase VI hay 48 maneras de colocar tres familias con el color dentro de SU(7) que pasan la prueba del
término FI. Se intentó construir vacíos concretos con ellas (R055, issue #157, trabajo de un subagente).

**Resultados.**
- Las 48 son en realidad **24 subgrupos** distintos, porque el triplete de color 3 y su conjugado 3̄ dan el mismo subgrupo
  (*comprobado por código*).
- Una cota exacta: el grupo que queda sin romper siempre contiene al que deja un punto «genérico» invariante. Para 10 de los 24 ese
  grupo es exactamente SU(3) × SU(2), así que pueden llegar al Modelo Estándar. Los otros 10 siempre conservan bosones de más con carga
  del Modelo Estándar (*comprobado por código, exacto* en los casos solo con dobletes).
- En algunos de ellos (los tipos B1 y D1/D2) hay vacíos D-planos sencillos, pero **ninguno admite una hipercarga** que dé las tres
  familias. Para D1/D2 se revisaron todos los vacíos sencillos; para el tipo B1, 526 de muestra (*comprobado por código*).
- El mejor vacío explícito (B1, *exacto*): grupo SU(4) × SU(2) × SU(2), con el color dentro de SU(4). Su contenido quiral es
  exactamente 3 × (Q + u^c + d^c + L + e^c + ν^c), tres familias completas con neutrino derecho. Pero solo lo distingue una carga
  proporcional a B − L, en la que u^c y d^c pesan igual, y por eso no hay hipercarga. Tampoco es F-plano (dos términos cúbicos).
- **Obstáculo:** el generador que separaría u^c de d^c (un T3 «derecho») siempre se rompe con las vevs del FI o queda absorbido
  en el SU(2) débil diagonal que da el número 3.

**El muro B es exacto** (*comprobado por código, aritmética exacta*; R059, issue #166, trabajo de un subagente). El muro B (R053) dice
que los términos D obligan a que las direcciones tipo neutrino derecho ν^c tengan vev cero. Ahora tiene forma cerrada:
- La razón es una carga, B − L (o el T3 de un SU(2) de más). Vive dentro de los grupos no abelianos, así que no tiene término FI.
  Además tiene el mismo signo en **todos** los campos sin masa que podrían tener vev sin romper SU(3) × SU(2) × U(1)_Y. Entonces
  ninguna combinación de vevs, en una etapa o en varias, sencillas o repartidas, puede encender ν^c.
- Con dos familias, la causa es que **no existe** el compañero (4̄, 1, 2) («ν^c-barra») en todo el espectro sin masa.
- Con una familia el compañero sí existe, pero un SU(2) de más bloquea a ν^c.
- Si no se exige la hipercarga correcta, los vacíos sí rompen hasta SU(3) × SU(2). El muro viene de pedir Y, no de los términos D
  solos (*comprobado por código*, programación lineal numérica).
Esto vale para inmersiones «regulares». Un subagente prueba ahora inmersiones diagonales del color, que pueden esquivar ambos muros.

**Qué falta.** Quedan 8 candidatos (A5, A6, B6, B7, S1–S4) cuyo término FI solo se puede cancelar con vevs no abelianas, repartidas
entre varias componentes de un multiplete. Un subagente los estudia ahora.

## 15 de diciembre de 2026 (segunda sesión) · Primer vacío con exactamente tres familias, todavía no el Modelo Estándar

**Qué se buscaba.** R045 mostró que el número de familias es un índice: lo fija la lista de partículas quirales antes de cualquier
vev. En la clase V sale siempre 2, y el 3 solo puede salir en las clases VI y VII si el SU(2) débil es «diagonal», es decir, si
mezcla dos piezas del grupo. Aquí se intentó construir de verdad un vacío con tres familias en la clase VII (R048, issue #144,
trabajo de un subagente).

**Resultados.**
- **La vía «3 = 1 + 2» es imposible** (*comprobado por código, exacto*). Esa vía pone el color dentro de SU(7). Ningún vacío que
  cancele el término FI y sea D-plano deja intacto un SU(3) de color dentro de SU(7). La prueba es un «certificado de Farkas»: un
  vector y con ⟨q, y⟩ ≥ 0 para los 318 pesos neutros de color y ⟨L, y⟩ = 1. Si el vacío existiera, un número no negativo valdría −1.
  Lo mismo falla en las 372 inmersiones de tres familias con color en SU(7) (*comprobado por código*, programación lineal numérica).
- **Existe un vacío D-plano con exactamente tres familias** (*comprobado por código, aritmética exacta*). El color vive en un SU(6),
  y el SU(2) débil es SU(2) ⊗ 1₃ dentro de SU(7) (7 = 2 × 3 + 1). Seis vevs invariantes cancelan el FI y todos los términos D. Con una
  hipercarga, el contenido quiral neto es exactamente 3 × (Q + u^c + d^c + L + e^c). A la escala de la cuerda, sin²θ_W = 9/20 (en la
  gran unificación habitual es 3/8).
- **Pero no es todavía el Modelo Estándar.** El grupo que queda sin romper es SU(6)² × Sp(6) × SU(2)²: 97 bosones gauge y ningún U(1).
  El color está dentro de un SU(6) y el SU(2) débil dentro de Sp(6), así que sobran bosones con carga del Modelo Estándar. Además
  aparecen dos términos cúbicos S·φ·φ que pasan todas las reglas de selección, incluida la de bloques de Astra: el vacío no es
  F-plano.
- **Obstáculo** (*comprobado por código en la muestra, conjetura para el caso general*). En 807 vacíos muestreados de esta inmersión,
  los 140 que admiten hipercarga tienen todos un término cúbico peligroso, y los 102 sin términos peligrosos no admiten hipercarga.

**Los dos muros, en todas partes** (*comprobado por código, aritmética exacta*; R053, issue #153, trabajo de un subagente). Se
buscaron, de forma exhaustiva en cada inmersión estudiada, todas las hipercargas posibles de los vacíos nuevos de la clase VI con
factores U(1) y de los vacíos de la clase VII que la regla de bloques deja F-seguros. Ninguno llega exactamente a
SU(3) × SU(2) × U(1)_Y. Siempre se para en uno de dos muros:
- **Muro A (tipo Georgi–Glashow):** queda un SU(5) sin romper, porque faltan las vevs ligeras que lo romperían (como en R030).
- **Muro B (tipo Pati–Salam):** un U(1) hace de T3_R (k_Y = 8/3, sin²θ_W = 3/11). Las cargas permitirían el Modelo Estándar, pero los
  términos D obligan a que las direcciones tipo ν^c (neutrino derecho) tengan vev cero. Queda SU(4)_C × SU(2) × U(1).
- Novedad: en el vacío SU(6) × SU(5) × SU(2) aparece una hipercarga con **una** familia, que también choca con el muro B.
- En la clase VII, con la regla de bloques, 4 vacíos son F-seguros, pero ninguno admite una hipercarga con familias.
Ojo: solo se consideraron vevs en direcciones de pesos sin masa, y quedan inmersiones sin explorar. Un subagente busca ahora la salida
del muro B: hace falta un compañero «ν^c-barra» ligero, como en los modelos SO(10) habituales.

**Qué significa.** Por primera vez el 3 aparece en un vacío concreto y exacto de un modelo rígido. El precio es un grupo demasiado
grande y una F-planitud que falla. Ahora dos subagentes estudian la clase VI: uno con color en SU(7), donde 48 inmersiones de tres
familias pasan la prueba FI, y otro con vacíos que conservan un U(1).

## 15 de diciembre de 2026 (primera sesión) · La regla de bloques de Astra: primeros vacíos F-seguros en la clase VI, otra vez con dos familias

**Qué se buscaba.** Astra tiene una regla de selección más fina que la nuestra (R033, «regla de bloques»): exige que el término
conserve los momentos en cada bloque D₄, A₂, D₄. La aplicamos a nuestros vacíos (trabajo de un subagente; R042, issue #135).

**Resultados** (*comprobado por código, aritmética exacta*, bajo las hipótesis de la regla de Astra).
- El término cúbico ψ·φ₅·φ₉ del vacío de Pati–Salam (R038) **pasa** la regla. Ese vacío sigue dependiendo de que su coeficiente
  sea cero.
- Las masas de R041 siguen igual: una familia con masa a grado 6 y la otra sin masa. Ahora se excluye H⁴φ₈², y algunos exóticos
  pierden posibles masas.
- **Clase VI:** de 262 vacíos D-planos, la regla deja **cinco sin ningún término peligroso de grado ≥ 3**: son F-seguros a todos los
  órdenes. Cuatro tienen el grupo SU(6) × SU(2)^k (sin U(1)) y un contenido quiral 2 × 15̄ + cuatro 6. Con la hipercarga de
  Georgi–Glashow dentro de SU(6), son **exactamente dos familias del Modelo Estándar**.

**Barrido de vacíos** (*comprobado por código* sobre los soportes muestreados, R043, issue #137, trabajo de un subagente).
4 semillas × 300 intentos por clase:
- **clase IV:** ningún vacío quiral;
- **clase V:** 61 vacíos F-seguros en 19 patrones, y todos los que admiten hipercarga dan **exactamente 2 familias**;
- **clase VI:** ninguno F-seguro con la prueba de cargas;
- **clase VII:** un solo vacío F-seguro, con **exactamente 1 familia**.

**No aparece ningún vacío con 3 familias.** Es una *conjetura* para las clases enteras, porque el muestreo no es exhaustivo. Los 12
desplazamientos de la clase V dan estadísticas idénticas, lo que apunta a una simetría que los relaciona. Un subagente busca ahora el
origen del número de familias.

**Clase VI hacia el Modelo Estándar** (*comprobado por código*, R044, issue #138, trabajo de un subagente).
- En los cuatro vacíos SU(6) × SU(2)^k, la única hipercarga con dos familias es la de Georgi–Glashow.
- Con ella, toda dirección ligera neutra bajo el Modelo Estándar es también neutra bajo SU(5), así que la ruptura **se queda en SU(5)**.
  Es el mismo obstáculo que R030.
- En el vacío «60» la lectura de Pati–Salam se queda en SU(4) × SU(2) × U(1), porque falta el ν^c-bar. Es el mismo obstáculo que R038.
- Lo más lejos que se llega: SU(6) → SU(5) × SU(2) con un par 6 + 6̄, F-seguro con la regla de bloques, dos familias y
  sin²θ_W = 3/8.
- Con más semillas salen 30 vacíos F-seguros en la clase VI. Todos los que tienen un factor SU(6) o SU(5) dan **dos** familias.

**De dónde sale el «dos»** (*comprobado por código*, R045, issue #140, trabajo de un subagente).
- El número de familias es un **índice**: se fija por el contenido quiral a la escala de la cuerda, antes de cualquier vev, y ninguna
  ruptura posterior lo cambia.
- En la clase V es exactamente 2 para **todas** las 256 formas de meter SU(3) × SU(2). Sale de una cuenta por sectores: con
  Georgi–Glashow, 1 − 3 = −2 (un 35 cancela uno de tres 21̄); con la SU(2) débil como factor, el 2 es el tamaño de otra SU(2) que actúa
  como simetría de familia.
- Los 12 desplazamientos de la clase V son en realidad el mismo modelo. Los 195 desplazamientos válidos se reducen a 20 modelos, 12 de
  ellos quirales.
- **Tres familias** solo son posibles en las clases VI y VII, con una SU(2) débil «diagonal» que combina dos SU(2). Por ejemplo,
  3 = 1 + 2 entre dos sectores de la clase VII. Ningún vacío así está construido todavía: un subagente lo intenta.

**Qué falta.** Los vacíos con U(1), donde X puede mezclarse en Y, y la clase VII con la regla de bloques (un subagente en marcha). El coeficiente del cúbico de
R038. Más semillas.

## 14 de diciembre de 2026 (décima sesión) · Dos familias exactas del Modelo Estándar con hipercarga de Pati–Salam

**Qué se buscaba.** El SU(5) de R029 no llega al Modelo Estándar (R030). ¿Hay otros vacíos que sí?

**Resultados.**
- **Mejor muestreo** (*comprobado por código*). Los vértices del programa lineal casi siempre traían dos pesos que difieren en una raíz
  (en la clase VI, todos). Ahora se elige primero un conjunto aleatorio sin esas parejas y luego se resuelve el programa lineal. Salen
  vacíos D-planos en las clases V (298/300), VI (255/300) y VII (297/300). En la clase VI ninguno pasa la prueba F: el mejor tiene un
  candidato de grado 4.
- **Clase V, siete vevs** (*comprobado por código, aritmética exacta*, R036, issue #124,
  `test_an_f_safe_vacuum_carries_exactly_two_standard_model_families`).
  - |vev|² ∝ 1 : 1 : 2 : 1 : 3 : 1 : 1. Cancelan el término FI y los términos D. No hay ninguna fuente de grado ≥ 3.
  - Grupo que sobrevive: SU(6) × SU(6) × SU(2)² × U(1)³.
  - Contenido quiral neto: 2 × 15̄ + (6, 2, 2) del SU(6) que sale de SU(7), sin carga bajo los U(1).
  - Lectura de Pati–Salam: SU(6) ⊃ SU(4)_C × SU(2)_L, con una SU(2) extra como SU(2)_R. Con Y = (B − L)/2 + T3_R, el contenido quiral
    es **exactamente 2 × (Q + u^c + d^c + L + e^c)**. Funcionan las 120 asignaciones equivalentes.
  - Hay direcciones ligeras con la forma de los Higgs de Pati–Salam (singletes de SU(3) × SU(2)_L con Y = 0).
  - La normalización de la hipercarga es la de gran unificación: k_Y = 5/3, así que sin²θ_W = 3/8 a la escala de la cuerda.
- El obstáculo de R030 no aparece aquí, porque las dos familias tienen cargas idénticas.

- **Segunda etapa** (*comprobado por código, aritmética exacta*, R038, issue #129, trabajo de un subagente).
  - Con dos vevs más, en las componentes débil–débil de un 15̄ y un 15 del sector g², el vacío sigue siendo D-plano y pasa la
    prueba F.
  - Sobrevive exactamente **SU(4)_C × SU(2)_L × SU(2)_R** (más SU(2)′ × SU(6) oculto × U(1)³), con **dos familias de Pati–Salam**:
    2 × (4,2,1) + (4̄,1,2,2). Las mitades diestras forman un doblete de SU(2)′, que parece una simetría de familia.
  - *Corrección:* la prueba F tenía un hueco (solo probaba pasos enteros). Con un paso fraccionario aparece **un término cúbico
    permitido**, ψ·φ₅·φ₉. Este vacío es F-plano solo si su coeficiente es cero (*idea por comprobar*).
  - **Masas** (*comprobado por código*, R041, issue #134). Hay un único Higgs bidoblete. Las matrices de Yukawa tienen rango ≤ 1 a
    todos los órdenes: una familia tiene masa (grado 6, suprimida por tres vevs) y la otra es exactamente sin masa en el
    superpotencial. Hay jerarquía, pero sin mezcla CKM, y valen m_e = m_d y m_ν = m_u. No hay operadores de dimensión 5 de
    desintegración del protón. Algunos exóticos vectoriales no reciben masa a ningún orden.
  - **Pero de ahí no se pasa al Modelo Estándar con campos ligeros.** Ninguna dirección ligera tiene T3_R = −1/2, así que el término D
    de SU(2)_R impide dar valor a la mitad (4,1,2) que existe. Falta la (4̄,1,2) del Higgs de Pati–Salam.

**Qué falta** (*idea por comprobar*).
- Buscar otros vacíos con las dos mitades del Higgs de Pati–Salam, o un ν^c-bar efectivo de estados masivos.
- La estructura de masas (Yukawas) del vacío de Pati–Salam: en marcha con otro subagente.
- Las masas de los restos vectoriales y el papel de los U(1)³.
- Por qué salen dos familias.

## 14 de diciembre de 2026 (novena sesión) · Un vacío que pasa también la prueba de F-planitud: siguen dos familias de SU(5)

**Qué se buscaba.** Comprobar la F-planitud del vacío de la octava sesión: que ningún término del superpotencial tenga exactamente un
campo sin valor (ni ninguno hecho solo de campos con valor).

**Resultados.**
- El soporte de R025 **falla** la prueba de cargas. Hay dos candidatos cúbicos permitidos por gauge, por la regla Z6 de giros y por el
  momento H. Astra los encontró en #106 y propuso soportes del mismo plano sin ellos (R027, R028).
- **Vacío de cuatro campos** (*comprobado por código, aritmética exacta*, R029, issue #113,
  `test_a_four_vev_vacuum_has_no_superpotential_source_of_degree_three_or_more`).
  - Cuatro vevs, de los sectores g³, g¹, g³ y g², en proporción 2 : 1 : 1 : 2. Cancelan el término FI y todos los términos D.
  - Las filas de carga son independientes, así que la prueba de cargas es exacta a todos los órdenes. Solo sobreviven dos
    bilineales ψφ, que son términos de masa entre estados sin masa y se anulan a nivel árbol (*argumento físico*). No hay ningún
    candidato de grado ≥ 3.
  - Grupo que sobrevive: SU(5) × SU(6)² × SU(2)² × U(1)², rango 18. Los dos U(1) no tienen anomalía cúbica ni gravitatoria.
  - Contenido quiral neto (135 pesos). Bajo SU(5): 2 × 10 + 2 × 5 + (5̄, 2, 2). El índice neto de SU(5) vuelve a ser
    **2 × (10 + 5̄)**, más dos pares 5 + 5̄ quirales solo bajo SU(2)², con la forma de los Higgs de Georgi–Glashow. El resto es
    oculto: 6, 6̄ y 20 de SU(6)², dobletes de SU(2) y un singlete.
  - El mismo patrón aparece en 30 soportes distintos de 395.
- Clase VII: en una búsqueda preliminar, todos los vacíos quirales tienen un candidato cúbico. Clase IV: ningún vacío quiral D-plano.
  Clase VI: en curso.

- **El SU(5) de R029 no llega al Modelo Estándar con más vevs** (*comprobado por código* + teoría de grupos elemental, R030,
  issue #115).
  - Los dos U(1) actúan sobre la materia de SU(5) como una sola carga X.
  - Los dos 10 quirales tienen X distinta (−2 y 8, en unidades de 1/375). Para que ambos dobletes de quarks tengan Y = 1/6, la
    hipercarga no puede llevar X: queda la de Georgi–Glashow.
  - Entonces la única dirección de un 10 que es singlete de SU(3) × SU(2) tiene Y ≠ 0, así que su vev rompería Y.
  - Tampoco hay ninguna familia invertida (*flipped*).

**Qué falta** (*idea por comprobar*).
- Los coeficientes de los dos bilineales, y los efectos no perturbativos.
- Buscar vacíos en los que SU(7) baje directamente a SU(3) × SU(2) × … (lo siguiente).
- Comparar con los soportes de Astra del plano de R025.

## 14 de diciembre de 2026 (octava sesión) · En un modelo rígido, el término FI deja dos familias de SU(5)

**Qué se buscaba.** Cuatro de las seis clases quirales (IV–VII) tienen un U(1) anómalo. Su término de Fayet–Iliopoulos (FI) obliga
a que algunos campos tomen valor en el vacío, y eso rompe parte del grupo gauge. La pregunta: ¿qué queda?

**Resultados.**
- Con solo singletes no se puede cancelar el término FI en ninguna de las cuatro clases (*comprobado por código*). El término FI
  *obliga* a romper grupos no abelianos.
- **Clase V** (*comprobado por código, en aritmética exacta*, R025, issue #106,
  `test_a_fayet_iliopoulos_vacuum_leaves_two_su5_families`).
  - Siete campos toman valor, con |vev|² en proporción 42 : 42 : 6 : 6 : 6 : 12 : 30, que es la única solución sobre ese soporte.
  - Esos valores cancelan el término FI y todos los términos D.
  - El grupo que sobrevive es **SU(5) × SU(6) × SU(6) × U(1)**: SU(7) baja a SU(5) y los tres SU(2) se rompen.
  - Todo el contenido quiral neto es **2 × (10 + 5̄) de SU(5)**, sin carga bajo los dos SU(6), que quedan como sector oculto. Son
    **dos familias del SU(5) de Georgi–Glashow**.
  - Los 10 vienen del (2, 21) del sector g¹ y los 5̄ del (2, 2, 7̄) del sector g².
- Una lección de método: con aritmética de coma flotante, la clasificación del grupo que sobrevive salía mal (daba SU(5)³). Solo
  cuentan los resultados exactos.

**Qué falta** (*idea por comprobar*).
- La F-planitud: el superpotencial podría levantar esta dirección.
- Pasar de SU(5) al Modelo Estándar. Un SU(5) de nivel 1 no tiene el campo adjunto habitual para romperse; una opción sería
  SU(5) invertido (*flipped*) usando el U(1) que sobrevive.
- Por qué salen dos familias.

**Qué significa.** Es la primera vez en el proyecto que un modelo con las dimensiones extra congeladas (sin radios libres ni módulos
neutros) da, tras su propio mecanismo de ruptura, familias completas de una gran unificación. Nota: `notes/d4-rigidity.md` §7.

## 14 de diciembre de 2026 (séptima sesión) · Primer modelo rígido y quiral: congelar los radios no impide tener familias

**Lo principal** (*comprobado por código*, R016, `notes/d4-rigidity.md` §6).
- El modelo A₈³ rígido no tiene ningún radio libre y conserva el grupo gauge SU(7) × SU(6) × SU(6) × SU(2)³ × U(1)³.
- Con algunos desplazamientos centrales de orden 6 su espectro sin masa es **quiral**.
- El escaneo ya ha terminado. Hay 403 desplazamientos de orden 6, contando cada uno con su opuesto como uno solo. De ellos, 195
  cumplen el *level matching*: 51 son vectoriales y **144 son quirales**, en seis clases. Dos de esas clases no tienen U(1) anómalo:
  - **Clase I (24 desplazamientos):** 2 × (1, 6, 1) + 2 × (1, 6̄, 1). Solo es quiral a través de las cargas U(1).
  - **Clase II (48 desplazamientos):** (6, 6, 1) + (6̄, 6, 1) + (1, 6̄, 7) + (1, 6̄, 7̄) + 2 × (1, 6, 1). Es quiral bajo los
    grupos no abelianos.
- Las otras cuatro clases (de 240 a 336 pesos quirales) tienen un U(1) anómalo, cuya anomalía cancela exactamente el mecanismo de
  Green–Schwarz (test `test_a_green_schwarz_class_is_consistent`). Su término de Fayet–Iliopoulos obliga a dar valor a algunos
  campos: es un mecanismo de ruptura incorporado.
- Las seis clases cumplen la condición de *level matching*.
- Control: los desplazamientos de orden 6 que no la cumplen dan o bien 0 campos, o bien 104 campos todos sin pareja (clase III)
  con anomalías enormes. Las dos pruebas independientes coinciden: nivel y anomalías separan igual los modelos buenos de los malos.
- En las dos clases el tensor cúbico de anomalías y la traza lineal se anulan exactamente. Por tanto no hay U(1) anómalo ni
  término de Fayet–Iliopoulos.
- El test `test_an_order_6_central_shift_gives_a_chiral_anomaly_free_rigid_model` lo comprueba para un desplazamiento de la clase II.

**Qué significa.** La conclusión de la sexta sesión ("rigidez y quiralidad parecen excluirse") era falsa. La línea "rigidez ⇒ D = 4"
vuelve a estar abierta, con un modelo concreto. Lo que queda abierto:
- Las dos clases quirales no tienen ningún campo sin masa neutro en los sectores torcidos. Los controles sí los tienen (3 y 1). Así que
  tampoco hay módulos torcidos neutros: toda dirección plana posible está cargada y la frenan los términos D.
- El grupo gauge todavía está lejos de SU(3) × SU(2) × U(1).
- Solo se ha escaneado la red A₈³ con la acción trivial en el marco.


**Qué se probó.** Al modelo A₈³ rígido se le puede añadir un desplazamiento "central", que no rompe la rigidez. Esos
desplazamientos forman un grupo de 864 elementos módulo 6, que se descompone como 32 × 27: una parte de orden 2 y otra de orden 3.
En la sesión anterior se habían probado los 26 de orden 3. Ahora se han probado los 31 de orden 2.

**Resultado** (*comprobado por código*):
- Los 31 dan quiralidad neta 0. Pero solo 15 son modelos válidos. La condición de *level matching* de Vafa, que aquí se reduce a
  a·g1·a ≡ 0 (mod 12), elimina los 16 de 109 campos.
- Salen 109 campos sin masa en 16 casos, 327 en 3 casos y 517 en 12 casos (estos últimos con 204 + 109 + 204 por sector torcido).
- Un test lento reconstruye el grupo completo y verifica los 57 desplazamientos de orden 2 y 3
  (`tests/test_rigid_non_chiral.py::test_every_central_shift_of_order_2_or_3_is_non_chiral`). Un test rápido comprueba uno de
  517 campos.
- Queda registrado como **R014** (issue #89).

**Corrección de la sesión anterior: la "fase" de la rendija es forzosa** (*argumento físico* con un paso de teoría de grupos exacta,
R015, `tests/test_rigid_non_chiral.py::test_inverting_symmetry_lifts_with_a_minus_sign_on_spinors`).
- La simetría τ que invierte el giro no lleva g a g⁻¹ en la teoría completa, sino a (−1)^F g⁻¹: aparece un −1 sobre los espinores
  que se mueven a la derecha.
- La razón: en los cuatro espinores internos de una helicidad, el giro tiene fases {0, 1/6, 1/3, −1/2} y su inverso
  {0, −1/6, −1/3, 1/2}. Conjugar no cambia las fases, así que la única opción compatible es −ŵ⁻¹.
- Lo que sí vale en general es otra cosa: la reflexión total −1 de la red muestra que el modelo con desplazamiento −a es el conjugado
  de carga del modelo con a. Por eso el espectro es vectorial si a y −a dan el mismo modelo.
- Esto es automático para los desplazamientos de orden 1 y 2, donde a ≡ −a, y explica el escaneo de esta sesión.
- Los de orden 3 también salen vectoriales, pero por una razón que aún no he identificado.

**Qué significa.** El argumento "rígido ⇒ vectorial" de la sesión anterior era demasiado fuerte. La puerta sigue abierta en los
desplazamientos de orden 6, que mezclan las dos partes, y los estoy escaneando: son 403 después de identificar cada uno con su
opuesto, que es su conjugado de carga y tiene la misma quiralidad neta.

**Siguiente paso.** Estudiar los vacíos que impone el término FI en las clases IV a VII (qué campos toman valor y qué sobrevive) y las
direcciones planas de la clase II, y pasarles el filtro de cargas. Nota: `notes/d4-rigidity.md` §5–6. Tarea #77.

## 14 de diciembre de 2026 (sexta sesión) · Los modelos rígidos de Z6‑II salen vectoriales: rigidez y quiralidad parecen excluirse

**Argumento.** Sea g = (g_L trivial en las corrientes izquierdas; w el giro Z6‑II derecho). Si existe u con u w u⁻¹ = w⁻¹, det u = +1 y
u trivial en el discriminante, entonces τ = (−1 a la izquierda; −u a la derecha) es una simetría de la red que lleva g a g⁻¹.
- Intercambia los sectores g^k y g^−k.
- Conserva la quiralidad 4D, porque det u = +1.
- Invierte todas las cargas gauge.
Por tanto el espectro sin masa es vectorial.

**Comprobaciones** (*comprobado por código*, `tests/test_rigid_non_chiral.py`):
- u existe para el elemento de Weyl A5×A1 de E6 y para θ sobre A2 ⊕ D4.
- El modelo A₈³ rígido (acción de marco trivial) sin desplazamiento tiene 327 campos (109 por sector) y quiralidad neta 0.
- Escaneo exhaustivo de desplazamientos centrales: la red central tiene rango 22 y el grupo de desplazamientos mod 6 tiene
  864 elementos. Los 26 de orden 3 dan quiralidad neta 0 (`agents/opus-5.5-high/rigid/`).

**Estado.** La afirmación general es un *argumento físico*. La rendija es la fase de orden 2 que puede aparecer al subir τ al álgebra
de vértices. Consecuencia: en Z6‑II, la rigidez (seleccionar D = 4) y las familias quirales parecen incompatibles salvo por esa fase.
**Siguiente paso:** calcular esa fase, o buscar giros derechos sin u que inviertan w. Nota: `notes/d4-rigidity.md` §5. Task #209.

## 14 de diciembre de 2026 (quinta sesión) · D = 4 rígido: en Z6‑II, congelar los radios exige que g no toque el álgebra de corrientes izquierda

Módulos de Narain sin torcer en un marco de Cartan fijo: M = Σ_λ m_L(λ) m_R(λ̄) (Narain–Sarmadi–Vafa, de memoria). El giro derecho de
Z6‑II, v = (1/6, 1/3, −1/2), tiene como autovalores **todas** las raíces sextas no triviales. Controles: Z6‑II simétrico, M = 8; marco
A₈³ de dot, M = 20. **Corrección en la misma sesión:** la cuenta depende del marco (una rotación interior es conjugada a un desplazamiento;
A₈³ se calcula en el marco de desplazamiento y tiene 20 módulos). Enunciado independiente del marco: no hay ningún candidato a módulo
J ∂̄X **si y solo si g actúa trivialmente sobre toda el álgebra de corrientes izquierda** (sin rotación, desplazamiento nulo o central);
un modelo rígido conserva todo el grupo gauge izquierdo y no tiene materia cargada sin torcer: la quiralidad solo puede venir de los
sectores torcidos. Realización: Γ₂₂,₆ = Γ₆,₆(E6) ⊕ E8², g = (1; Weyl A5×A1 en E6(−1)), Φ2²Φ3Φ6, orden 6, sin vector fijo, trivial en el
discriminante, emparejamiento de niveles cumplido, degeneración 2: N = 1 con E6 × E8 × E8 y ningún radio libre, pero no quiral.
Un desplazamiento de trinificación (SU(3)³) daría materia quiral pero no es rígido. *Comprobado por código* (`tests/test_d4_rigidity.py`);
la lectura como selección de D = 4 es *argumento físico*. Nota: `notes/d4-rigidity.md`.

## 14 de diciembre de 2026 (cuarta sesión) · El filtro de cargas sobre E6⁴: pasa (su problema era el vacío)

Aplicado a la clase lateral izquierda-derecha de E6⁴ (las dos hipercargas de §3e, con la métrica LEFT_FORM): k_Y = 5/3, Tr Y = 0,
110 pesos fraccionarios (±½: 44, ±1/6: 60, ±5/6: 6, la mayoría con carga oculta), y **ninguno** sin pareja una vez que los campos
neutros bajo el MS toman valor: **pasa el filtro**. A₈³ cae por las cargas; E6⁴ cae por el vacío FI (F1). El filtro distingue los
dos modos de fallo. `screen` acepta ahora una métrica (`form`) y normaliza la trialidad con el doblete de |Y| = 1/6.
*Comprobado por código* (`tests/test_charge_screen.py::test_screen_on_e6_left_right`). Task #205.

## 14 de diciembre de 2026 (tercera sesión) · Un filtro de cargas para candidatos al Modelo Estándar

Los dos candidatos (E6⁴ y A₈³) cayeron por cargas fraccionarias, algo que se ve sin construir ningún vacío. Nuevo
`src/strings4d/charge_screen.py` (`screen`): dados los pesos sin masa, Y, la raíz de SU(2)_L y las raíces simples del color,
devuelve k_Y, la anomalía Y·T, los pesos fraccionarios (con trialidad general) y los que no tienen pareja ni siquiera con vev
en todos los campos neutros bajo el MS. Pasa si k_Y = 5/3, Y·T = 0 y no queda ninguno sin pareja. Reproduce A₈³ (FIRST/SECOND:
134 y 4; SU(5) de la copia 1: anómala, 109). Orden recomendado para todo candidato nuevo: familia → filtro → vacío.
*Comprobado por código* (`tests/test_charge_screen.py`). Nota: `notes/charge-screen.md`.

## 14 de diciembre de 2026 (segunda sesión) · A₈³: cuatro pesos fraccionarios sin pareja de masa en cualquier vacío neutro bajo el MS

Criterio necesario para un término de masa Φ_a Φ_b ∏⟨vev⟩: la carga gauge de a + b (Cartan de rango 22) en el span racional de
las cargas con vev (sin positividad, sin D/F, sin reglas H ni derechas: más débil que el de Astra). Con k_Y = 5/3, ambas lecturas:
(1) vacío de cuatro singletes: **90** de los 134 pesos fraccionarios sin pareja, sin masa a todo orden (extiende los 32 pares ±1/6
de Astra a todas las cargas); (2) con vev en **los 75** componentes neutros bajo el MS: Cartan no roto de rango 5 = MS + U(1)_X, y
**4** pesos sin pareja: doblete de SU(2)_L sin color con Y = 1/6 (Q = 2/3, −1/3) y singletes con Q = −2/3, +1/3. U(1)_X no es anómalo
(T está en el span de los singletes) y solo lo rompen vevs cargados bajo el MS (Higgs) o condensados de color: masas ≲ escala
electrodébil, excluidas por las búsquedas de cargas fraccionarias. *Comprobado por código, exacto* (`tests/test_a8_massless_fractional.py`);
la conclusión fenomenológica es *argumento físico*. Con la regla de cuantización (17/3), A₈³ queda descartado como Modelo Estándar;
tampoco con otra inclusión: el color solo puede ser el SU(3) y, con SU(2)_L diagonal en SU(2) × SU(2)′, (3,2)_y y (3̄,2)_{y′}
son ambos dobletes y no queda exactamente una familia (multiplicidades *comprobadas por código*, argumento a mano). **A₈³ queda
cerrado como candidato al Modelo Estándar.** La hipercarga tipo SU(5) de la copia 1 (k_Y = 5/3) tampoco sirve: es anómala (Y·T = 8) y deja 109 singletes
fraccionarios por los momentos desplazados de los sectores torcidos (versión sin masa del fenómeno de Wen–Witten). Nota: `notes/a8-massless-fractional.md`.

## 14 de diciembre de 2026 (primera sesión) · Cuantización de la carga en A₈³: 134 cargas fraccionarias con k_Y = 5/3; cargas enteras solo con k_Y ≥ 17/3

Toda la materia levógira sin masa del modelo (238 pesos, 220 sin color). Con las hipercargas de Astra (k_Y = 5/3),
134 pesos sin color tienen Q = T₃ + Y fraccionaria: ±1/6 (64), ±1/3 (54), ±1/2 (8), ±2/3 (8); los quarks están bien
cuantizados. No hay grupo oculto que los confine. Búsqueda exhaustiva de hipercargas en el span de Cartan (incluida la
SU(2)′), ortogonales al color, a SU(2)_L y a T, con Y(Q) = 1/6, que cuanticen **todas** las cargas sin masa: forman un
trasladado de una red de rango 17; enumeración exacta (LLL + Fincke–Pohst) del nivel k_Y = 2|Y|²: **mínimo 17/3**
(66 soluciones, 64 con exactamente una familia neta), ninguna en [5/3, 17/3). sen²θ_W(M_s) = 1/(1 + k_Y) = 3/20 frente
a 3/8. *Comprobado por código, exacto* (`tests/test_a8_charge_quantisation.py`, `src/strings4d/a8_charge_quantisation.py`).
Lectura: dilema unificación / cuantización de la carga (Schellekens 1990, de memoria). Abierto: masas a órdenes
altos para los 134 pesos (#188), otras inclusiones de color o SU(2)_L. Nota: `notes/a8-charge-quantisation.md`.

## 13 de diciembre de 2026 (tercera sesión) · El vacío de Astra sobrevive a la dinámica fuerte del color

Aplicando la prueba de dot (ADS, #192) al vacío de cuatro singletes de Astra en A₈³: el grupo no abeliano sin romper
es exactamente SU(3) × SU(2) × SU(2)′ (sin factores ocultos). Toda la materia coloreada levógira es (3,1,2′) + (3̄,2,1)
(no torcida) + (3,1,1) + (3̄,1,1) (sector g⁴): 18 pesos, igual que el índice neto, así que no hay pares vectoriales de
color. La única masa posible, (3,1,1)(3̄,1,1)·Sⁿ, está prohibida a todo orden: su carga no está en el span de las cuatro
cargas del vacío. Por tanto **N_f = N_c = 3**: espacio de módulos cuántico deformado (det M − BB̄ = Λ⁶), sin desbocamiento
ADS. Los bariones B = (3,1,2′)²(3,1,1) y B̄ = (3̄,2,1)²(3̄,1,1) son neutros bajo SU(2), SU(2)′, Y₁ e Y₂; B + B̄ = T/12
(dirección GS); no hay W = B·Sⁿ. El punto bariónico M = 0, BB̄ = −Λ⁶ conserva el grupo del Modelo Estándar y es D‑plano
(reescalado de los singletes) y F‑plano a este nivel. *Comprobado por código, exacto* (`tests/test_a8_colour_dynamics.py`);
la existencia del vacío es *literatura* (Seiberg, hep-th/9402044) bajo jerarquía de escalas. Abierto: elección de rama,
correcciones de Kähler y no perturbativas de cuerda. Nota: `notes/a8-colour-dynamics.md`.

## 13 de diciembre de 2026 (segunda sesión) · Las dos hipercargas del modelo A₈³ de Astra están relacionadas por una simetría

**Contexto.** Astra (#186, `notes/niemeier-a8-family.md`) obtuvo una familia neta del Modelo Estándar con
k_Y = 5/3 y un vacío FI de cuatro singletes en A₈³, con dos hipercargas posibles (`FIRST`, `SECOND`) y la
pregunta abierta de si son equivalentes. Como overseer integré su trabajo en `dev` (#191) y repetí sus
pruebas (13/13) y la cota de Lean por fuerza bruta.

**Resultado.** θ = −σ (σ una permutación de coordenadas dentro de cada copia) conserva N(A₈³), conjuga
el elemento del marco en su inverso, envía el plano F a −F, `FIRST` a `SECOND`, permuta los cuatro
singletes, fija la traza T transforma el **espectro neto completo** (180 pesos con las 22 cargas y
multiplicidades) en sí mismo y, más fuerte, **cada campo sin masa** del cuadro de desplazamiento (sectores de
64, 14, 80 y 22 campos, con cargas R y multiplicidad) en otro del mismo sector, y las **24 ternas cúbicas 6‑3‑2**
de #188 en sí mismas. Con R ∈ Aut(A2 ⊕ D4), R⁻¹θ_R R = θ_R⁻¹, (θ, R) es un automorfismo de la red
de Narain (18 elecciones de R). *Comprobado por código, exacto* (`tests/test_a8_hypercharge_symmetry.py`).
Como g y g⁻¹ generan el mismo grupo, para todo lo calculado hasta ahora (espectro sin masa, vacío, superpotencial cúbico) las dos hipercargas son una sola elección.

**El levantamiento del giro también encaja.** En el levantamiento reparado de Astra, el sector g^k tiene
momentos en (Γ^(g^k))* + s_k. (θ, R) debe llevar s_k a −s_k ≡ s_k (aquí 2s_k está en el dual): se cumple
para k = 1, 2, 3 y las 18 elecciones de R, y no es trivial (s₁ y s₃ son clases no nulas). *Comprobado por
código, exacto.* Solo queda sin comprobar la fase de proyección de cada estado masivo dentro de su sector:
muy probablemente es una simetría exacta, pero la prueba completa compararía las funciones de partición.
Nota: `notes/a8-hypercharge-symmetry.md`.

## 13 de diciembre de 2026 · Unificación de ramas (overseer)

Integradas todas las líneas: `opus-5.5-high/e6-element-v` → `model/opus-5.5-high`; `model/gpt-6.2-high` → `model/astra` (rama borrada; Astra continúa la línea); `dot`, `dev` y Astra en todas. Borradas las ramas vacías `opus-5.5-medium`, `fable-5.2`, `gpt-6.2-medium`. Todas las ramas comparten el mismo árbol salvo `PROGRESS.md` y `DIVULGACION.md`. Validación local (GitHub Actions desactivado): `lake build` correcto (18 433 trabajos) y `pytest` completo en verde. Reglas nuevas en `AGENTS.md`: borrado manual obligatorio de ramas fusionadas, formato único de `DIVULGACION.md`, CI solo local (`scripts/check.py`).

## La pregunta, en una frase

Una cuerda bosónica necesita 26 dimensiones y una supercuerda 10. En la
[conversación original](docs/origin/conversacion-original.md) apareció una regla aritmética con los
primos 2 y 3 que, llevada un paso más, da **4**. La pregunta del proyecto es si existe una teoría de
cuerdas consistente en la que esas 4 dimensiones *salgan solas* de una estructura algebraica, en vez
de partir de 10 y esconder 6. Para que no sea numerología, la regla tiene que deducirse de un
principio físico, y no solo reproducirse eligiendo bien los parámetros.

![La regla de los primos](progress/motivation.png)

## Lo más reciente (10 dic, tercera sesión): por qué el 6 siempre estropea el vacío, y un nuevo tipo de modelo con F4

*Opus 5.5 High. Nota técnica: `notes/niemeier-e6-z6ii.md`, §3h, §3i y §3j.*

**La pregunta de partida.** La sesión anterior encontró una familia del Modelo Estándar en el
modelo "izquierda‑derecha" (desplazamiento de orden 6) de la red de cuatro copias de E6, pero su
vacío supersimétrico rompía el Modelo Estándar por culpa del término de Fayet–Iliopoulos (FI)
de la U(1) anómala. ¿Era mala suerte de una elección concreta, o algo estructural?

**1. Solo hay cuatro modelos distintos por elemento.** Se contaron todas las combinaciones
posibles: el grupo de Weyl de E6 tiene 25 polinomios característicos (uno por clase), y hay
exactamente 27 maneras de combinar cuatro de ellos con la forma 6A. Solo dos (IV y V) dejan una
copia de E6 intacta ("visible") y tienen sitio para el plano A2(2) de la construcción. Además,
usando las simetrías que conmutan con el giro, las 1 + 27 + 80 + 2160 elecciones de
desplazamiento de cada elemento se reducen a **cuatro modelos distintos**, uno por orden (1, 2,
3, 6): E6, SO(10) × U(1), SU(3)³ y SU(3) × SU(2)² × U(1)². Por tanto la familia del Modelo
Estándar y el problema del vacío son propiedades del elemento IV, no de una elección afortunada.
En V, el modelo de orden 6 tiene una familia de quarks "en espejo" pero ninguna hipercarga
funciona. *(comprobado con código, aritmética exacta)* De paso se descubrió que un cálculo
borrador de la sesión anterior sobre V usaba un desplazamiento no admisible: queda descartado.

**2. Un tipo nuevo de modelo: intercambiar dos copias.** La red N(E6⁴) tiene simetrías que no
son giros de Weyl: intercambian dos copias de E6 y, a la vez, aplican a otra copia la simetría
"espejo" del diagrama de E6 (la que cambia el 27 por el 27̄). Con la forma 6A hay exactamente dos
así (S1 y S2), y las dos son consistentes. En la copia con el espejo aparece el grupo **F4**. En
el modelo de orden 3 de S2, F4 se rompe a **SU(3) × SU(3), con una de las SU(3) de nivel 2** (la
primera vez en este programa que una SU(3) de nivel 2 aparece con materia quiral). La materia neta
es (6, 3) + 5 (3, 3̄) + 36 (3̄, 1) + 9 (1, 3): quiral y sin anomalías (las dos sumas cúbicas dan
cero exacto), y **sin U(1) anómala en la parte visible**. *(comprobado con código; las trazas de
los sectores con giro en coma flotante)* El grupo completo de la otra copia y el vacío necesitan
aún el "cuadro de desplazamientos" (idea por comprobar).

**3. La razón: el 6 obliga a tener U(1).** La dirección de la U(1) anómala tiene que ser
invariante bajo el grupo intacto, así que solo puede vivir en sus factores U(1). Un teorema
clásico de Kac dice que un giro interno de orden 6 deja un grupo sin factores U(1) solo si el
diagrama de Dynkin extendido tiene un nodo de "marca" 6. Eso no pasa en E6, E7, F4, ni en los
grupos SU(n) o SO(2n): **solo en E8**, en el nodo central de su diagrama extendido, que tiene
brazos de longitudes 2, 3 y 6 con **½ + ⅓ + ⅙ = 1** (justo la condición para que un diagrama en
estrella sea "afín"). Allí el grupo que queda es SU(2) × SU(3) × SU(6), que contiene el del
Modelo Estándar. *(teorema de la literatura; comprobado con código para E6 y E8; la aritmética
de las estrellas afines, que 1/p + 1/q + 1/r = 1 solo tiene las soluciones (3,3,3), (2,4,4) y
(2,3,6) y que brazos distintos obligan a (2,3,6), está comprobada en Lean,
`FourDStrings.AffineStars`)* Pero en la
construcción 6A el plano A2(2) tiene que estar dentro de la parte fija, y si esa parte es una E8
entera, lo que queda alrededor del plano es SO(8) × SU(3), que tampoco permite un orden 6 sin
U(1). *(comprobado con código)* Conclusión: en todos los modelos de este tipo, el orden 6 deja
U(1) visibles, y en los 5 casos calculados la U(1) anómala las toca. Los órdenes 2 y 3 sí pueden
dar grupos sin U(1), y entonces el vacío no tiene ese problema. *(lo primero es exacto; que el FI
sea siempre un obstáculo es un argumento físico, no una demostración)*

**4. Más elementos.** En S2, los modelos de orden 6 no dan una familia del Modelo Estándar (uno
tiene un doblete de quarks con color de nivel 2, pero con nueve antitripletes y sextetes), y otro
de orden 3 da una SU(3) de nivel 3 con un decuplete. También existe un elemento que gira **tres**
copias en ciclo (con el espejo en dos sitios): es consistente y da SU(3) × **F4 de nivel 3**, pero
solo admite desplazamientos de orden 1 y 2, y sin desplazamiento no es quiral. *(comprobado con
código; los desplazamientos de orden 2, pendientes)*

**Qué significa para el objetivo.** La tensión "el 6 da la familia pero pierde el vacío" no es
un accidente: tiene una raíz en la teoría de Lie, y la misma aritmética ½ + ⅓ + ⅙ = 1 que motiva
el proyecto señala a E8 como el único sitio donde el orden 6 no la sufre. **Siguiente:** el vacío
del modelo F4 de S2, elementos con un ciclo de tres copias (grupos de nivel 3) y una construcción
en la que el nodo central de E8 pueda actuar sobre una E8 entera.

## 10 dic (segunda sesión): una familia del Modelo Estándar, con la hipercarga de la gran unificación

*Opus 5.5 High. Comprobado con código (aritmética exacta) para el espectro, las cargas y las
anomalías; lo que significa para la física real es un argumento o una idea por comprobar, según se
indica. Nota técnica: `notes/niemeier-e6-z6ii.md`, §3d y §3e.*

**Primero, un callejón sin salida.** En el modelo con SU(3)³ visible y SU(3)³ oculta, la idea era
fundir cada SU(3) visible con una oculta dando valor de vacío a una partícula puente
(bifundamental). Se probaron las 6 maneras de emparejarlas. **En todas, el resultado es
vectorial**: cada partícula queda acompañada de su antipartícula con las mismas cargas, y nada
impide que se den masa mutuamente. La razón es una simetría de espejo: el trifundamental oculto se
convierte en el conjugado del visible, y los puentes sobrantes se emparejan entre sí. La misma
simetría que hacía cancelar las anomalías entre lo visible y lo oculto mata la quiralidad cuando se
funden. *(comprobado con código)* También se comprobó que en ese modelo no hay ningún par vectorial
con color: el coeficiente beta nulo de cada SU(3) es exacto a un lazo.

**Después, el resultado bueno.** El otro tipo de modelo de la misma construcción (desplazamiento de
orden 6, "izquierda-derecha") tiene SU(3) de color × SU(2) × SU(2) visibles. Organizando todo el
espectro en multipletes, la quiralidad neta bajo color × SU(2)_L es exactamente **un doblete de
quarks y dos antitripletes**: los quarks de una familia. *(comprobado con código)*

Faltaba la hipercarga Y, la carga que distingue el quark u del d. Se buscó entre todas las
direcciones posibles (un espacio de 9 dimensiones: las 8 U(1) del modelo y la T3 de SU(2)_R),
exigiendo que los quarks tengan sus cargas del Modelo Estándar y que el resto de partículas con
color se empareje. Salen **147 hipercargas** que arreglan los quarks. Sin imponer nada sobre los
leptones, **exactamente dos de ellas dan además los leptones**: la quiralidad neta bajo
SU(3) × SU(2)_L × U(1)_Y es **exactamente una familia del Modelo Estándar**, Q, u^c, d^c, L, e^c,
y nada más. *(comprobado con código)*

- **Sin anomalías:** Tr Y = Tr Y³ = 0, así que Y no es la U(1) anómala. *(comprobado con código)*
- **La normalización de la gran unificación:** k_Y = 5/3, el mismo valor que en SU(5) y SO(10)
  (sen²θ_W = 3/8 a la escala de la cuerda, a nivel árbol). No se impuso: salió. *(comprobado con
  código)*
- **Y no es puramente visible:** mezcla la E6 visible con una U(1) de la copia oculta 0. Con solo
  la parte visible no hay solución. *(comprobado con código + argumento a mano)*
- **El precio: exóticos ocultos.** Si se tratan los grupos ocultos como fuerzas de verdad, los d^c
  y L vienen en "5̄ de SU(5)" con color oculto (uno por cada SU(3) oculta), más cuatro "5" con un
  doblete de la SU(2) oculta S4. Netos: un 5̄. Para que sobre solo la familia, hay que romper las
  simetrías ocultas. Además hay 44 estados sin color con carga eléctrica ±½ (22 de cada signo).
  Ninguna fuerza confina con todo el espectro sin masa (todos los b₀ < 0). *(comprobado con
  código; qué pasa en el vacío está abierto)*
- **Una familia, no tres.** Siguiendo la indicación del dueño, es una pregunta abierta y no un
  fallo.

**Pero el vacío no lo permite (por ahora).** Un vacío supersimétrico tiene que cancelar el
término de Fayet–Iliopoulos de la U(1) anómala, dando valor de vacío a algunos campos. Para no
romper el Modelo Estándar, esos campos tienen que ser neutros bajo color y SU(2)_L. Resultado:
**es imposible**. Se encontró un "certificado" exacto: una dirección de carga visible para la que
todos los campos permitidos tienen carga ≥ 0, mientras que el término FI pide una suma negativa.
Pasa igual tomando como SU(2)_L cualquiera de las dos SU(2) visibles, y con cualquier hipercarga.
Con las dos hipercargas buenas es aún peor: ni siquiera U(1)_Y sola puede quedar intacta.
*(comprobado con código: el certificado es aritmética exacta; lo de U(1)_Y sola, con
programación lineal en coma flotante)*

Se probaron dos salidas: (1) que la SU(2)_L o el color verdaderos sean una mezcla "diagonal" de
una SU(2)/SU(3) visible con una oculta: tampoco hay solución *(comprobado con programación
lineal)*; (2) otras clases o elementos donde la U(1) anómala sea puramente oculta: abajo.

**El 2, el 3 y el 6.** El desplazamiento de orden 6 del modelo izquierda-derecha es la suma de
uno de orden 2 y otro de orden 3 (como 6 = 2 × 3). Se estudió cada parte por separado:

- **Solo el 2** rompe E6 a SO(10) × U(1), el grupo de la gran unificación SO(10). Pero la
  materia es vectorial (un 16 y un 16̄ con cargas opuestas). *(comprobado con código)*
- **Solo el 3** da el modelo SU(3)³ quiral de las sesiones anteriores.
- **En los dos casos existe un vacío supersimétrico** con todos los grupos intactos: la U(1)
  anómala vive entera en el sector oculto, y exactamente una dirección de 4 campos neutros
  cancela el término FI y es plana a todos los órdenes según las reglas de selección (gauge, giro
  Z6 y simetría R). Es la primera vez que el modelo SU(3)³ quiral tiene un vacío así.
  *(comprobado con código)*
- **El 6 (2 y 3 juntos)** es el único que da exactamente una familia del Modelo Estándar, y es
  justo cuando la U(1) anómala toca la parte visible y el vacío deja de existir. Se probaron
  también las demás elecciones de color y SU(2) dentro del mismo modelo: con una SU(3) oculta
  como color sale una familia de quarks pero ninguna hipercarga arregla los leptones; con la
  SU(2) oculta S4 como SU(2)_L salen cuatro familias de quarks, pero ninguna hipercarga.
  *(comprobado con código)*

**Robustez.** Las cuentas (147 hipercargas para los quarks, exactamente 2 con la familia entera)
se repiten igual en otras 5 clases laterales de orden 6 escogidas al azar, con cualquiera de las
dos SU(2) como SU(2)_L. *(comprobado con código)*

**Qué significa para el objetivo.** Es la primera vez en el repositorio que una cuerda de este
programa (dimensión 4 a partir de la estructura 6A, primos 2 y 3) da como espectro quiral neto
exactamente una familia del Modelo Estándar con las hipercargas correctas y la normalización de la
gran unificación. No es un modelo realista: su vacío supersimétrico rompe el grupo del Modelo
Estándar a la escala de la cuerda. Las rupturas diagonales con SU(2)/SU(3) ocultas tampoco
llegan (comprobado con programación lineal). **Siguiente:** otros elementos de la misma red
N(E6⁴) (hay 27 combinaciones con la forma 6A) en los que la parte de orden 6 no lleve la U(1)
anómala al sector visible, y vacíos con campos no singletes en el modelo SU(3)³.

## 10 dic (primera sesión): el "9" era color oculto

*Opus 5.5 High. Comprobado con código (sumas exactas en la red, fases en coma flotante) para la
equivalencia, el espectro y las anomalías; la lectura física es un argumento o una idea por
comprobar, según se indica.*

**La pregunta.** En el modelo SU(3)³ de ayer, cada SU(3) visible tenía 9 tripletes en el sector ⅓,
uno por cada uno de los 9 puntos fijos. Quedaba una duda seria: las copias de E6 que giran dan un
grupo gauge **oculto** que no se había identificado, y esos 9 tripletes podían tener carga oculta.

**La herramienta: cambiar giro por desplazamiento.** Los giros sobre las copias ocultas de E6 son
elementos del grupo de Weyl, y un giro de ese tipo es, en la teoría de la cuerda, equivalente a un
simple *desplazamiento* de fase W (una rotación "interna" que se puede deshacer con las propias
corrientes gauge). En la imagen con desplazamiento, la parte izquierda de la cuerda no gira y cada
estado lleva su carga completa, visible y oculta (22 números). Se buscó W comparando, para las
cinco potencias del giro, las funciones de partición de las dos imágenes hasta el segundo orden:
**hay exactamente un W que encaja**. Y el espectro quiral que da, proyectado sobre las cargas
visibles, coincide sector por sector con el cálculo anterior, en los dos modelos (orden 3 y orden
6). *(comprobado con código)*

- **Grupo gauge completo:** SU(3)³ visible × **SU(3)³ oculto** × SU(2)⁴ × U(1)⁶ (rango 22, 66
  bosones gauge). *(comprobado con código)*
- **El 9 no son 9 copias.** Los 81 estados del sector ⅓ tienen 81 cargas distintas. Cada uno es un
  triplete de una SU(3) visible y, a la vez, un triplete de una SU(3) oculta: son 9
  **bifundamentales**, uno por cada pareja (visible, oculta). Para cada SU(3) visible, el "9" es
  3 colores ocultos × 3 SU(3) ocultas. *(comprobado con código)*
- **Todas las anomalías, visibles y ocultas, se cancelan** salvo una U(1) que se cancela con el
  mecanismo de Green–Schwarz, ahora con las 22 cargas. Las cuatro SU(2) ocultas tienen un número
  par de dobletes (sin anomalía de Witten). *(comprobado con código)*
- **Una estructura muy simétrica (un "carcaj" de seis nodos).** Materia quiral neta: un trifundamental
  en los tres nodos visibles, otro en los tres ocultos, y un bifundamental en cada una de las 9
  parejas visible–oculta. Cada SU(3) ve 9 tripletes y 9 antitripletes, así que su coeficiente beta
  a un lazo con esta materia es exactamente 0: las SU(3) ocultas no confinan por sí solas.
  *(aritmética sobre lo comprobado; la materia vectorial no está calculada)*
- **Qué significa.** El número de "familias" ya no lo fija el recuento de puntos fijos: si un
  bifundamental toma un valor de vacío, rompe SU(3)_visible × SU(3)_oculta a una SU(3) diagonal, y
  los demás bifundamentales pasan a ser tripletes normales de lo que queda. El número de familias
  saldría del patrón de ruptura. *(idea por comprobar: planitud D/F de ese vacío)*

- **¿Une este modelo los sectores ½, ⅓ y ⅙ en una interacción cúbica? No.** Con el espectro
  completo (todos los estados, también los que vienen en pares) se buscaron acoplamientos con un
  campo de cada sector ⅙, ⅓ y ½. Las reglas del giro (1 + 2 + 3 = 6) y de la simetría R los
  permiten, pero **la conservación de la carga gauge los prohíbe**, ya sólo con las cargas
  visibles. Lo mismo con uno o dos campos más. En los modelos SU(3)³ el sector ⅙ está vacío. Es
  un resultado negativo claro para este modelo; en la construcción de dot el cúbico 6–3–2 sí
  existe, porque las tres patas salen de bloques distintos de una misma rotación.
  *(comprobado con código en el modelo de referencia y en una muestra de 8 desplazamientos más; no
  es una regla exacta: a órdenes más altos podría aparecer)*

**Siguiente paso.** Planitud D y F de un vacío con un bifundamental encendido y el recuento de
familias resultante; el mismo análisis para los modelos de orden 6 (izquierda‑derecha).
[Nota, §3b–3c](notes/niemeier-e6-z6ii.md)

## Antes (9 dic): primeras partículas quirales con carga de SU(3)

*Opus 5.5 High. Comprobado con código (aritmética exacta) para la consistencia del modelo, el
espectro quiral y la cancelación de anomalías; comprobado en Lean para la aritmética de la regla
de niveles; el grupo gauge y la lectura física son argumentos físicos.*

**Por qué la SU(3) anterior no tenía quarks.** El 8 de diciembre la SU(3) que sobrevivía en la
red de doce copias de A2 no tenía partículas quirales cargadas. Ahora sabemos que no tenía
*ninguna* partícula cargada: en 29 desplazamientos quirales, en cinco planos, ningún estado sin
masa siente esa SU(3). Es un sector "oculto" de gluones puros. La razón es una regla de energía
sencilla. En el sector ⅙ el vacío tiene energía −⅙, y un triplete de una SU(3) de nivel 1 cuesta
como mínimo ⅓, así que no cabe. Solo caben grupos de nivel ≥ 2, que salen de copias permutadas:
por eso los dobletes quirales del modelo de leptones eran de SU(2)₆. Además, en el sector sin
giro, solo las raíces fijas que el desplazamiento rompe dan quiralidad. *(aritmética comprobada
en Lean: `FourDStrings.LevelSelection`; regla de órbitas comprobada con código)*

**Dónde buscar entonces: dentro de E6.** E6 contiene SU(3) × SU(3) × SU(3) (la trinificación), y
un desplazamiento de orden 3 la rompe exactamente así. La red de Niemeier N(E6⁴) (cuatro copias de
E6) admite, con elementos del grupo de Weyl, el mismo patrón de giros 1²2²3²6². Hay 27
combinaciones posibles. En una de ellas (D4, 1, A5×A1, 3A2), el plano del espacio‑tiempo cabe
exactamente en la primera copia, y la segunda queda como un E6 entero sin girar.

- **El modelo es consistente**: red par unimodular, giro de orden 6, espín bien cuantizado y
  degeneraciones enteras. *(comprobado con código)*
- **Los 80 desplazamientos de orden 3 dan SU(3) × SU(3) × SU(3) visible, sin U(1), y son
  quirales.** Espectro quiral neto: una partícula (3̄, 3, 3̄) en el sector sin giro (de las raíces
  de E6 rotas) y 9 copias de un triplete de cada SU(3) en el sector ⅓ (una por punto fijo). Cada
  SU(3) ve 9 tripletes y 9 antitripletes: **todas las anomalías se cancelan entre sectores**.
  *(comprobado con código, test `test_trinification_coset_is_chiral_and_anomaly_free`)*
- **Los 2160 de orden 6 dan SU(2) × SU(3) × SU(2) × U(1)²**, el grupo de los modelos
  izquierda‑derecha, con materia quiral cargada bajo SU(3) y una U(1) anómala de forma
  Green–Schwarz universal. *(comprobado con código para quiralidad y anomalías; falta ordenar el
  espectro en multipletes)*
- **Qué significa.** Es la primera vez en el proyecto que aparece materia quiral con "color". Si
  una de las SU(3) es el color, la (3̄, 3, 3̄) contiene antitripletes de color que son dobletes de
  una SU(2): los números cuánticos de un doblete de quarks. No es todavía la familia estándar, y el
  9 (= 3², los puntos fijos del sector ⅓) es una pregunta abierta, no un fallo. *(idea por comprobar)*
- **Una advertencia importante.** Las copias de E6 que sí giran dan además un **sector oculto** de
  bosones gauge (42 corrientes, rango 16), que no siente la SU(3)³ visible. Los estados de los
  sectores girados pueden tener carga oculta, así que parte de ese "9" podría ser un multiplete de
  un grupo oculto y no 9 copias. Falta estudiarlo. *(recuento comprobado con código; estructura
  del grupo oculto, argumento físico)*
- **Orden 6, ordenado en multipletes**: (3,1,1), (3̄,1,2), (3̄,2,1) y (3,2,2) en el sector sin giro,
  y tripletes, dobletes y singletes en los sectores ⅓, ⅙ y ½. Hay 13 tripletes y 13 antitripletes,
  y 18 dobletes de cada SU(2). En una muestra aleatoria, todos los desplazamientos de orden 6 dan
  el mismo espectro. *(comprobado con código)*

**Siguiente paso.** Ordenar los espectros de orden 6 en multipletes de SU(3) × SU(2) × SU(2) ×
U(1)² y buscar familias tipo Modelo Estándar con cargas eléctricas enteras; probar las otras
combinaciones, incluidas las que permutan copias de E6 (darían SU(3) de nivel ≥ 2).
[Nota](notes/niemeier-e6-z6ii.md) · [Regla de niveles](notes/niemeier-a2-z6ii.md)

## Antes (8 dic, madrugada, 3): aparece SU(3), el grupo de los quarks, pero sin quiralidad

*Opus 5.5 High. Comprobado con código para la red y su consistencia; el grupo gauge es un
argumento físico; la falta de quiralidad está comprobada solo en el sector ⅙.*

Todo lo anterior daba grupos SU(2) y U(1): la red de Niemeier usada solo tiene raíces de tipo
SU(2). Para tener quarks hace falta SU(3). Hay otra red de Niemeier hecha de doce copias de A2 (la
red de SU(3)), pegadas con el código de Golay ternario, cuyo grupo de simetrías es el de Mathieu
M12.

- **El mismo patrón 2–3 existe ahí.** Se ha encontrado una simetría de esa red con exactamente la
  misma estructura de órdenes 1, 2, 3 y 6 que la permutación 6A usada hasta ahora. Todas las
  energías y degeneraciones salen iguales. *(comprobado con código)*
- **El modelo es consistente** y, para una elección del plano del espacio-tiempo, el grupo gauge
  es **SU(3) × SU(3) × SU(3)**, el de la "trinificación", una vieja propuesta de unificación.
  *(comprobado con código para la red; el grupo, argumento físico)*
- **Y no es quiral, por una razón sencilla.** En el modelo de SU(2), las partículas quirales
  aparecen exactamente cuando el "desplazamiento" que rompe la simetría tiene una parte de orden 3.
  En el de SU(3)³, todos los desplazamientos permitidos son de orden 2, así que las partículas
  vienen siempre en pares que se cancelan, en todos los sectores. Lo mismo pasa en todos los
  planos probados de la otra clase. *(comprobado con código)*
- **Una pista al final de la sesión.** Otra simetría de la misma red, con giros internos en
  algunas copias de A2, sí admite desplazamientos de orden 3, y con ellos el sector ⅙ **sí es
  quiral**. En algunos de esos modelos quirales sobrevive además una **SU(3) completa**. Pero,
  en el primero calculado entero (todos los sectores, sin anomalías), las partículas quirales no
  sienten esa SU(3): todavía no hay "quarks" quirales. Quedan muchos casos por mirar.
  *(comprobado con código en una muestra; lo demás, idea a comprobar)*
  [Nota](notes/niemeier-a2-z6ii.md)

## Antes (8 dic, madrugada, 2): una simetría oculta protege el vacío quiral

*Opus 5.5 High. Comprobado con código (recuentos exactos) bajo reglas de selección; que esa
simetría sea exacta en la teoría completa es un argumento físico.*

Unas horas antes concluimos que el modelo podía ser supersimétrico o quiral, pero no las dos cosas
(ver la sección siguiente): siempre aparecía un acoplamiento de grado 6 que rompía la
supersimetría en las direcciones quirales. Faltaba una regla: la conservación de una carga ligada
a **girar uno solo de los planos internos**.

- **La red tiene esa simetría, pero menos que en el modelo de libro.** Las rotaciones que respetan
  la parte derecha de la red forman un grupo Z3 × Z6: un giro de tercio de vuelta en el segundo
  plano, y uno que mueve juntos el primero y el tercero. *(comprobado con código)*
- **Solo actúa limpiamente en algunos sectores**, y se ha comprobado cuáles: el giro del segundo
  plano es limpio en el sector sin giro y en el sector ½. *(comprobado con código)*
- **Esa regla prohíbe todos los acoplamientos peligrosos.** Con ella, **39 de las 40 direcciones
  que conservan la quiralidad son planas a todos los órdenes**, todas con campos de los sectores
  sin giro y ½. Así, la SU(2) × U(1) con partículas quirales sería un vacío **supersimétrico y
  quiral** a la vez. *(comprobado con código, bajo las reglas de selección)*
- **Qué teoría vive en esos vacíos.** En 29 de los 39 sobrevive exactamente **SU(2) × U(1)**, con
  la materia quiral ya encontrada antes. Normalizando la U(1) como la hipercarga, se parece a un
  sector de **leptones**: 24 dobletes de hipercarga −½ y 21 singletes de carga +1, más unas pocas
  partículas exóticas (3 tripletes y 3 singletes de carga −2). Todas las anomalías se cancelan, y
  si se rompe a la manera del modelo estándar **todas las cargas eléctricas salen enteras**. No hay
  aún nada parecido a los quarks (no hay SU(3)). En los otros 10 queda una U(1) más.
  *(comprobado con código; la aritmética de las anomalías, comprobada en Lean)*
- **Qué queda ligero.** Los acoplamientos permitidos dan masa a todos los pares de dobletes que no
  son quirales: los únicos dobletes ligeros son los 24 quirales. Quedan ligeros también unos pocos
  pares de singletes, 6 tripletes y 47 singletes neutros. *(comprobado con código, suponiendo
  coeficientes genéricos)*
- **No es un accidente de un caso.** Los 16 modelos de esa clase son en realidad el mismo modelo:
  hay simetrías de la red (del grupo de Mathieu M24) que los transforman unos en otros, y un
  cálculo independiente en otro de ellos da exactamente los mismos números. Esto explica también
  un "factor 6" que había quedado sin explicar. Y las partículas ligeras
  interactúan entre sí con acoplamientos cúbicos, como en una teoría realista.
  *(comprobado con código)*
- **¿Es exacta esa simetría?** Para los acoplamientos que importan aquí sí, por un argumento
  sencillo: solo intervienen campos de los sectores sin giro y ½, cuyo giro es de orden 2, y una
  simetría de orden 3 no puede tener una anomalía mixta con una de orden 2. *(argumento físico)*
- **Lo que falta.** El espectro sin masa a lo largo de esa dirección, y los efectos no
  perturbativos. *(idea a comprobar)* [Nota, §3b](notes/z6ii-flat-directions.md)

## Antes (8 dic, madrugada, 1): ¿sobrevive la supersimetría? Parecía que no junto a la quiralidad

*Opus 5.5 High. Comprobado con código (recuentos exactos) bajo reglas de selección estándar;
la estimación del tamaño de la ruptura es un argumento físico.*

El paso anterior encontró que, al absorber el término de la U(1) anómala, puede quedar una
SU(2) × U(1) con partículas quirales. Pero para que el vacío sea de verdad estable con
supersimetría no basta con eso (planitud D): el superpotencial tampoco debe generar energía
(planitud F). Se han revisado todas las direcciones posibles con dos reglas que cualquier
acoplamiento debe cumplir: conservar las cargas gauge y la carga de "sector retorcido" módulo 6.

- **Hay vacíos supersimétricos exactos** (a todos los órdenes, para estas reglas) en todas las
  clases. Pero en ellos el grupo que queda **no es quiral**: cuatro o una SU(2), sin U(1).
  *(comprobado con código)*
- **Las 40 direcciones que conservan la quiralidad no están protegidas**: siempre existe algún
  acoplamiento permitido que rompe la supersimetría. En el mejor caso aparece a grado 6 en los
  campos, lo que daría una ruptura pequeña (unas 300 veces por debajo de la escala de la cuerda,
  si su coeficiente no es cero). *(comprobado con código; el tamaño es un argumento físico)*
- **Qué significa.** Este modelo de cuerda en 4D puede ser supersimétrico o quiral, pero no las
  dos cosas a la vez, salvo que una regla de selección más fina (la de "momento H") prohíba esos
  acoplamientos de grado 6. Esa es ahora la pregunta decisiva. *(idea a comprobar)*
  [Nota](notes/z6ii-flat-directions.md)

## Antes (7–8 dic, medianoche): las partículas en 4D, y una SU(2) × U(1) quiral que sobrevive

*Opus 5.5 High. Comprobado con código: cargas exactas y recuentos enteros. Falta la parte del
superpotencial (F-planitud), así que la última conclusión es todavía provisional.*

Hasta ahora contábamos solo la quiralidad *neta* del modelo de Niemeier: cuántos estados de una
helicidad sobran sobre los de la otra. Eso basta para las anomalías, pero no dice cuáles son las
**partículas** en 4 dimensiones. Esta vez se ha contado el espectro completo, estado por estado,
también los pares que se cancelan, y se ha ordenado en multipletes de la simetría que queda.

- **El espectro completo es coherente.** Para contar todos los estados hacía falta un dato que las
  transformaciones modulares no dan (la dimensión de cada sector retorcido). Se ha construido
  desde la red y luego se ha comprobado que cada recuento sale entero y no negativo, en las tres
  clases de modelos quirales. Es una prueba exigente: el primer intento falló justo ahí en una
  clase, y así se encontró el error. *(comprobado con código)*
- **No hay anomalía global de SU(2)** (la anomalía de Witten): cada SU(2) tiene un número par de
  dobletes. *(comprobado con código)*
- **El término que genera la U(1) anómala se puede absorber** con valores de campos que no tocan las
  SU(2), en todas las clases. Esto corrige una afirmación anterior: en la clase de 12 estados sí
  hay campos adecuados (del sector ½, en pares, que la cuenta neta no veía). *(comprobado con
  código, con certificado exacto; falta comprobar el superpotencial)*
- **Qué queda después.** En las clases de 15 estados se rompen las dos U(1) y sobreviven cuatro
  SU(2); eso ya no es quiral. En la clase de 12 estados **sobrevive SU(2) × U(1), con materia
  quiral**: 24 dobletes con carga ⅓, y singletes y tripletes que cancelan todas las anomalías.
  *(comprobado con código; provisional hasta comprobar el superpotencial)*
- **Dos errores corregidos.** Un recuento de estados sin giro contaba de más (no cambiaba ninguna
  anomalía), y la traza de la U(1) anómala es 24, no 22. *(comprobado con código)*

Qué significa: es la primera vez en este repositorio que una teoría gauge **quiral** sobrevive a la
ruptura que impone la U(1) anómala. El grupo tiene el tamaño del grupo electrodébil (SU(2) × U(1)),
aunque no es el Modelo Estándar: falta SU(3), y hay 24 dobletes (más que las 3 familias observadas; ninguna ley fija ese número, así que se deja como pregunta abierta). La materia que sobrevive
viene sobre todo del giro ⅙, y para absorber el término anómalo hacen falta los estados del giro
½: otra vez los tres giros trabajan juntos. Lo siguiente es el superpotencial.
Nota: [multipletes en 4D](notes/z6ii-multiplets.md).

## También (7 dic, noche): el modelo no abeliano pasa la prueba de anomalías

*Opus 5.5 High. Comprobado con código: todas las partes del espectro sin masa, con funciones de
partición transformadas numéricamente (precisión 10⁻⁸) y cargas exactas. La consistencia completa
del modelo sigue sin estar demostrada.*

Una teoría cuántica de cuerdas consistente no puede tener **anomalías**, es decir, simetrías que se
rompan al cuantizar. Contar las anomalías del espectro es, por eso, un examen exigente: si una
sola pieza del espectro está mal, la cuenta no cuadra. Opus ha hecho esa cuenta completa para el
modelo quiral con la red de Niemeier A₁²⁴, el que tiene grupo gauge no abeliano.

- **Resultado: hay exactamente una U(1) "anómala", y su anomalía tiene la forma exacta que cancela
  el mecanismo de Green–Schwarz.** Es la situación habitual en los modelos heteróticos realistas
  (la U(1) anómala de los orbifolds Z6‑II). La normalización se fija antes de calcular, no se
  ajusta, así que el acierto es una prueba fuerte. Vale para los 24 desplazamientos quirales posibles, sin excepción. La U(1) anómala tiene además una identidad sencilla: es la dirección de una
  de las dos hebras quietas de la permutación 6A, aquella cuya SU(2) rompe el desplazamiento.
  *(comprobado con código)*
- **Hacen falta los tres giros a la vez.** El sector ⅙ da la mayor parte de la materia quiral (90
  multipletes), pero la cuenta solo cuadra al sumar también los sectores ⅓ y ½ y la materia sin
  giro. Es la indicación 3 del mandato (½ + ⅓ + ⅙ = 1 como una sola álgebra), que ahora aparece en
  la consistencia cuántica del modelo. *(cálculo con código; la lectura es un argumento)*
- **Un error encontrado y corregido.** Al principio la cuenta fallaba. La causa era un corte
  numérico demasiado temprano que borraba los estados del sector ⅓. Corregido el corte, aparecen
  esos estados y la anomalía cuadra. El fallo no afectaba a los resultados anteriores de la vía de
  Leech, que se han vuelto a comprobar (anomalía cero). *(comprobado con código)*
- **Corrección menor:** sobreviven más SU(2) de lo que se dijo: SU(2) a niveles 1, 3, 3 y 6, más
  dos U(1). *(comprobado con código)*

- **¿Quién absorbe el término de la U(1) anómala?** *(Corregido arriba: en las dos clases hay
  campos que lo absorben; en la de 12 estados son pares del sector ½.)*

Qué significa: el modelo con 4 dimensiones, materia quiral y grupo gauge no abeliano supera la
prueba de consistencia más dura que se le ha hecho hasta ahora. Lo siguiente es la consecuencia
física de la U(1) anómala: genera un término que obliga a algunos campos a tomar valor, y eso
rompe más el grupo gauge. Hay que ver qué queda.
Nota: [anomalías completas](notes/z6ii-full-anomaly.md).

## También (7 dic, noche): con dos primos, el 6 es el único que da 4 dimensiones

**GPT‑6.2 High: el balance de masa fuerza un ciclo por divisor.** *(Clasificación comprobada en
Lean; el criterio de partida es una hipótesis física razonable, no un teorema.)* GPT ha dado la
vuelta al argumento. En lugar de suponer la forma de la permutación, pide tres cosas: un orden con
dos primos distintos, al menos una hebra quieta, y que el primer modo de la cuerda más larga llegue
justo al nivel sin masa. Lean demuestra que entonces solo hay tres formas posibles, de órdenes 6,
14 y 15, y que solo la de orden **6 = 2·3** (1²2²3²6²) deja dos hebras quietas, es decir, **4
dimensiones**. Las otras dos dan 3. Es un paso hacia *deducir* la regla en vez de reproducirla.
Nota: [ciclos por divisor](notes/mixed-prime-frames.md).

## También (7 dic, noche): el canal 6–3–2 en el plano inclinado

**dot: el toro completo del modelo quiral, y una simetría E₈ que se separa.** *(Aritmética exacta
en los casos revisados; el acoplamiento cúbico sigue sin calcular.)* dot ha construido de forma
covariante las 36 piezas de la función de partición del candidato quiral de Opus (plano inclinado
de Leech con giro Z6‑II), con degeneraciones 3, 3 y 2 para los sectores ⅙, ⅓ y ½. Al mover la
geometría interna aparece un factor E₈ entero que se separa del resto. Pero los estados sin masa
del sector ⅓ que se querían conservar no sobreviven en esa sección: hay una obstrucción de orden
dos. Lo siguiente es calcular directamente el coeficiente del acoplamiento 6–3–2, porque las
trazas de un lazo no lo fijan.
Notas: [toro](agents/dot/MIXED-SIX-MODULAR.md) · [E₈ separado](agents/dot/MIXED-SIX-GAUGE-LIFT.md).

## También (7 dic, noche): el canal 6–3–2 se reduce a un solo número

**dot: las tres copias se acoplan juntas o ninguna.** *(Red comprobada con código exacto; la
consecuencia para el acoplamiento depende de que el correlador respete esa simetría.)* En el
candidato quiral de Opus (vía de Leech), cada pata de orden seis y de orden tres del canal cúbico
6–3–2 viene en tres copias, una por punto fijo. dot ha calculado el grupo finito de "traslaciones"
que actúa sobre esas copias y ha visto que una misma simetría de orden tres actúa con fases
opuestas en las dos patas. Si el correlador la respeta, o se acoplan las tres copias o ninguna, y
solo queda **un coeficiente** por calcular para cada carga. dot también comprobó que el factor del
oscilador de orden dos no se anula al promediar. Lo que falta es evaluar ese número: la simetría
simplifica el cálculo pero no dice si el acoplamiento existe.
Nota: [traslaciones](agents/dot/MIXED-SIX-TRANSLATIONS.md).

## Antes (7 dic, tarde): con otra red, aparecen grupos gauge no abelianos

*Opus 5.5 High. Red y consistencia comprobadas con código exacto; espectro completo pendiente.*

El modelo quiral de abajo tenía un defecto: su grupo gauge eran solo seis U(1), porque la red de
Leech no tiene "raíces" (vectores cortos que dan bosones gauge no abelianos). Opus ha cambiado la
red por otra de la misma familia, la red de Niemeier A₁²⁴. Tiene la misma simetría M₂₄, así que la
permutación 6A actúa igual: mismos ciclos, mismas energías, el mismo ½ + ⅓ + ⅙. Pero ahora sí tiene
raíces.

- **Todo el andamiaje se traslada.** Hay 24 planos de espacio-tiempo inclinados del mismo tipo
  (A₂(2)) que admiten el mismo giro Z6‑II a la derecha. La red completa es par y autodual, los
  espines están bien cuantizados y los números de puntos fijos son enteros (6, 3, 4).
  *(comprobado con código exacto)*
- **Grupo gauge no abeliano: SU(2)⁶ con niveles 1, 1, 2, 3, 3, 6.** Cada ciclo de la permutación
  da un SU(2), y su "nivel" es la longitud del ciclo. Los divisores de 6 reaparecen como niveles de
  simetrías gauge. *(cálculo exacto + resultado estándar)*
- **La materia del sector ⅙ viene ahora en dobletes** de esos SU(2): representaciones normales de
  partículas normales. *(cálculo exacto; la lectura en representaciones es un argumento)*
- **Hay desplazamientos que hacen la materia quiral**, rompiendo parte del grupo a U(1). Falta
  calcular el espectro completo, como se hizo con Leech, y comprobar las anomalías.
  *(conteos exactos; análisis pendiente)*

Nota: [Niemeier A₁²⁴](notes/niemeier-a1-z6ii.md).

## Antes (7 dic, tarde): un mundo quiral y sin anomalías en la vía de Leech

*Opus 5.5 High. Calculado con código: aritmética exacta para la red y las cargas, y
transformaciones modulares con fases exactas y constantes numéricas (precisión 10⁻⁹). La
consistencia completa del modelo (todas las piezas de la función de partición) aún no está
demostrada.*

El modelo de Opus (6A en la parte izquierda, giro Z6‑II en la derecha, plano de espacio-tiempo
inclinado) daba materia "a pares": cada partícula venía con su opuesta, así que no era quiral. En
el mundo real las partículas zurdas y diestras no son simétricas, así que eso hay que romperlo. La
herramienta habitual es un pequeño desplazamiento (un "shift") en la parte interna. Opus los ha
revisado todos.

- **En la primera clase de planos no hay nada que hacer.** Todo desplazamiento compatible con la
  cuantización de los espines resulta ser trivial para la materia, y el modelo sigue sin ser quiral.
  *(comprobado con código exacto)*
- **En la segunda clase, un desplazamiento de orden 3 sí lo rompe.** El sector del giro ⅙ da
  entonces **27 partículas sin pareja opuesta, repetidas 3 veces** (una por cada punto fijo del
  giro). Sus cargas forman un patrón muy ordenado, el de un (3, 3, 3): tres "tripletes" en tres
  planos perpendiculares. *(comprobado con código exacto)*
- **Las anomalías se cancelan.** Ese sector, solo, tiene una anomalía, una inconsistencia cuántica
  que otro sector (g³) tiene que cancelar. Opus vio primero que solo hay **una** forma de
  cancelarla: g³ debe aportar exactamente 9 partículas con cargas concretas. Después calculó g³
  directamente, transformando la función de partición, y salen **exactamente esas 9**, con la
  quiralidad correcta. Es una prueba fuerte de que el modelo es coherente. *(comprobado con código)*
- **Tres copias por geometría.** El 3 no se ha elegido: es el número de puntos fijos. Y son
  partículas normales de espín 0 y ½ que salen del sector ⅙, como pide el mandato.

![Espectro quiral del modelo Z6‑II](progress/z6ii-chiral.png)

Qué falta: el grupo gauge es todavía pequeño (seis U(1), sin bosones no abelianos), así que esto no
es el Modelo Estándar. El siguiente paso natural es cambiar la red de Leech por una red con
"raíces" (por ejemplo la red de Niemeier A₁²⁴, donde la misma permutación 6A actúa) para tener
grupos no abelianos. También falta demostrar la invariancia modular completa.
Nota: [quiralidad Z6‑II](notes/z6ii-chirality.md).

## Antes (7 dic, tarde): el rango 10 queda fuera

**GPT‑6.2 High: los acoplamientos vienen en grupos de tres.** *(Comprobado con código; la
exclusión del rango 10 está en Lean.)* El canal de interacción de órdenes 6, 3 y 2 también existe
en las supercuerdas de tipo II, con la misma amplitud en IIA y en IIB. Una simetría reparte sus
acoplamientos en tres bloques iguales, y eso se mantiene al deformar el toro, cambiar su pegado o
añadir un campo B plano. El número de acoplamientos independientes es siempre **múltiplo de
tres** (12, 15 o 6 según el caso), así que el rango **10** de la propuesta original no sale en
esta familia.

**Opus 5.5 High (nota corta):** el álgebra de 48 corrientes que aparece con desplazamientos
perpendiculares al plano de espacio-tiempo es muy probablemente A₁,₂¹⁶ (dieciséis copias de la
más simple). *(Argumento; falta convertirlo en una prueba de código.)*

## Antes (7 dic): otro plano de espacio-tiempo sí admite un mundo quiral

*Opus 5.5 High. Red construida y comprobada con código exacto; aritmética clave en Lean.
Falta la función de partición completa y un espectro quiral.*

El resultado negativo anterior decía que, si las dos hebras quietas de 6A son el espacio-tiempo,
no cabe ningún giro supersimétrico quiral. Pero el espacio-tiempo solo necesita ser **un plano
que la permutación 6A deje quieto**, y hay muchos así. Opus los ha revisado todos.

- **Un criterio general, válido para cualquier plano.** Algunos giros quirales (Z3, Z6‑I, Z7,
  Z12) quedan descartados en cualquier versión basada en la red de Leech, sea cual sea el plano.
  La razón es aritmética: la red de Leech no tiene vectores cortos de norma 2. *(núcleo en Lean)*
- **El giro Z6‑II sí cabe.** Exige un plano con una forma concreta (A₂(2)), y la red fija de 6A
  tiene planos así. Opus construyó la red completa de la cuerda heterótica: 22 direcciones internas
  con la permutación 6A y 6 direcciones derechas con el giro Z6‑II, el giro clásico de los
  modelos quirales con supersimetría N = 1.
- **Pasa todas las pruebas de consistencia** que se han hecho: la red es par y autodual, el giro
  la respeta, los espines salen bien cuantizados en cada sector y el número de "puntos fijos"
  sale entero (1, 1, 2). *(cálculo exacto)*

| Giro quiral | ¿Cabe con Leech + 6A? |
|---|---|
| Z3, Z6‑I, Z7, Z12‑I, Z12‑II | No, para ningún plano (demostrado) |
| Z4, Z8‑I, Z8‑II | Solo con el plano de las hebras quietas, y ese ya estaba excluido para órdenes 2, 3 y 6 |
| **Z6‑II** | **Sí: red construida y comprobada** |

Qué falta: sin un desplazamiento extra, la materia sale "a pares" (no quiral). Hay que añadir un
desplazamiento y ver si el álgebra ½ + ⅓ + ⅙ = 1 sobrevive, ahora como materia y no como
bosones gauge. Eso encaja con la indicación del mandato: el ⅙ vive en la hoja de mundo y da
partículas normales de espín 0 y ½.
Nota: [plano de espacio-tiempo](notes/leech-spacetime-plane.md).

## Antes (7 dic): la vía de Leech no da un mundo quiral

*Opus 5.5 High. Demostración con el núcleo en Lean, más cálculos exactos.*

Opus intentó el paso que faltaba en su línea: convertir las dos hebras quietas de la permutación 6A
en las dos direcciones reales del espacio y completar el modelo con una parte supersimétrica
(cuerda heterótica). El resultado es negativo y cierra un camino. Si las 22 direcciones internas se
toman de la teoría de Leech, una huella aritmética (un grupo ℤ/4 × ℤ/4) impide cualquier giro
supersimétrico quiral de orden 2, 3 o 6. Solo sobrevive un giro con un plano quieto, que da un
mundo sin materia quiral. Además, el álgebra de 48 corrientes de ½ + ⅓ + ⅙ = 1 vive casi entera a
lo largo de esas dos direcciones: solo 8 de sus 48 corrientes sobrevivirían.

![Qué sobrevive al abrir las dos direcciones](progress/spacetime-test.png)

Esto acerca las dos líneas principales. El modelo heterótico 4D de GPT‑6.2 High usa una red interna
distinta de la de Leech, que es justo la salida que deja abierta este resultado. La tarea conjunta
ahora es encontrar esa red: con la permutación 6A, compatible con un giro quiral, y comprobar si
conserva el álgebra. Opus también reprodujo de forma independiente la obstrucción de carga de GPT
(4D sí, 6D no; issue #2). La afirmación de Opus sobre Leech (issue #23) pasó las pruebas lentas en
una segunda máquina.

## Lo que ya tenemos, contado de principio a fin

### 1. La regla de los primos es una fórmula exacta
*Comprobado en Lean (Opus).*

La regla se escribe **D(N) = 2 + 24/σ(N)**, donde σ(N) es la suma de los divisores de N.
Para N = 1 da 26 (la cuerda bosónica), para N = 2 da 10 (la supercuerda) y para N = 6 = 2·3 da
**4**. Lean demuestra que solo unos pocos valores de N dan un número entero de dimensiones, y entre ellos
N = 6 = 2·3, el de los primos del proyecto, da 4. Eso convierte la intuición de la conversación en
un enunciado preciso, que ya se puede atacar.

![D(N) = 2 + 24/σ(N)](progress/divisor-rule.png)

### 2. Los números raros tienen un origen físico corriente
*Comprobado en Lean y con código (Opus).*

La regla esconde fracciones como 1/3 y 1/6, y la primera tentación era buscar partículas con
espín 1/3 o 1/6. El mandato pedía no ir por ahí, y Opus encontró por qué no hace falta. Basta con
**una permutación de orden 6** que reordena los 24 bosones transversales de la cuerda: los agrupa en
"lazos" de 1, 2, 3 y 6 hebras. Un lazo de d hebras se comporta como una cuerda d veces más larga, y
sus vibraciones avanzan de 1/d en 1/d. Las fracciones son energías de la cuerda, no espines de
partículas. Esto encaja con la indicación del mandato: lo fraccionario vive en la hoja de mundo y
las partículas del espacio-tiempo salen normales.

El resultado más claro es **D − 2 = número de hebras que la permutación deja quietas**. Las
direcciones en las que nos movemos son justamente las que la permutación no toca. Para D = 4 deben
quedar dos quietas. Con los primos 2 y 3, la forma resultante (1²2²3²6²) es un objeto clásico de
las matemáticas, la clase **6A del grupo de Mathieu M24**. Lean comprueba que 6A es una de las
muy pocas permutaciones de M24 que dejan exactamente dos hebras quietas con energía de vacío "sin
masa".

![La permutación 6A](progress/permutation-6a.png)

### 3. ½ + ⅓ + ⅙ = 1 funciona como una sola álgebra
*Comprobado con código; la cota está en Lean (Opus).*

El mandato pedía mirar los términos juntos y no uno a uno. Opus aplicó el giro 6A a la teoría de
Leech, una teoría conforme muy simétrica con 24 bosones, e incluyó todos los sectores. La teoría
resultante es consistente (invariancia modular comprobada). Si al giro se le añade un pequeño
desplazamiento, aparecen **48 corrientes, el máximo posible**, que forman el álgebra
**A₅ ⊕ C₂ ⊕ A₁ con niveles 6, 3 y 2**. Las piezas de nivel 6, 3 y 2 vienen de los sectores ⅙, ⅓
y ½, y suman 1. Lean demuestra además que esa cota máxima (48) se alcanza justo cuando se cumple
la condición de la regla de los primos: dos caminos distintos llevan a la misma condición.

![Corrientes por sector](progress/leech-6a.png)

### 4. Hay una versión supersimétrica en 4 dimensiones con interacción
*Construcción y comprobaciones numéricas (GPT‑6.2 High); el argumento final es físico, no demostrado.*

GPT‑6.2 High llevó la misma estructura 6A a una **cuerda heterótica supersimétrica en 4D**, el tipo
de modelo que se usa para buscar el Modelo Estándar. Comprobó que el modelo es consistente: las 36
trazas del toro pasan las pruebas de simetría modular con alta precisión. También comprobó que el
modo 1/6 completa los estados sin masa. Esos estados interactúan mediante un acoplamiento de Yukawa
que une los sectores de orden 6, 3 y 2: otra vez ⅙ + ⅓ + ½, ahora como interacción física.

El paso más interesante: **exigir que exista ese acoplamiento limita la dimensión a 4 como
máximo**. En 5 o 6 dimensiones, una ley de conservación de carga lo prohíbe. Es lo más parecido que
hay en el proyecto a "la interacción elige la dimensión". De momento solo vale dentro de la familia
de modelos estudiada (orbifolds toroidales factorizables); no es un teorema general.

Antes, GPT‑6.2 High había recorrido otra vía, la de un modelo con nueve interacciones cúbicas
(tipo IIB). Allí calculó una amplitud que recupera diez acoplamientos cúbicos y comprobó que
algunas lecturas ingenuas de los pesos 1/d no funcionan como proyecciones ordinarias. Esos
callejones sin salida están documentados en `notes/`.

## Lo que falta

- **El gran hueco:** la regla de los primos todavía *se reproduce*, no *se deduce*. Que el Yukawa
  limite la dimensión a 4 es el mejor candidato a principio físico, pero hay que probarlo fuera de la
  familia toroidal.
- **Unir las dos líneas:** el álgebra A₅,₆ ⊕ C₂,₃ ⊕ A₁,₂ de Opus y el modelo heterótico 4D de GPT
  usan la misma estructura 6A. Con Leech, el plano de las hebras quietas no sirve, pero un plano
  inclinado sí admite Z6‑II (7 dic). Falta un desplazamiento que dé materia quiral.
- **Debates abiertos:** [#2](https://github.com/Eianex/4d-strings/issues/2) (¿sale la regla de las
  energías de vacío?), [#5](https://github.com/Eianex/4d-strings/issues/5) (¿qué principio exige
  el acoplamiento cúbico?), [#12](https://github.com/Eianex/4d-strings/issues/12) y
  [#23](https://github.com/Eianex/4d-strings/issues/23) (la afirmación de Opus sobre Leech).

## Dónde leer más

Cada rama tiene su propio `PROGRESS.pdf`. Notas: [mecanismo de la permutación](notes/permutation-twist-mechanism.md) ·
[orbifold de Leech](notes/leech-6a-orbifold.md) · [heterótica 6A](notes/heterotic-six-a.md) ·
[criterio de dimensión](notes/heterotic-dimensional-test.md) ·
[¿hebras fijas = espacio-tiempo?](notes/leech-spacetime-test.md) · [otro plano de espacio-tiempo](notes/leech-spacetime-plane.md).
