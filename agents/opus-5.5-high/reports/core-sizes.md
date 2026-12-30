**Decisión en 4D que cambia: el paso 3 no puede decir «las seis internas no tienen tamaño porque la izquierda no gira». Eso vale para los tamaños neutros. Contando los campos con carga, M56, nuestra cuerda de trabajo, sí tiene un plano interno que puede crecer. Con nuestras fuerzas intactas se mueve, pero no llega a hacerse grande.**

**Y «ninguna dirección interna tiene tamaño libre» no sustituye a «la izquierda no gira»: hay una cuerda sin ningún tamaño en la clase sin girar, con giro 2 × 3, y tiene D = 6.**

# core-sizes: qué direcciones conservan un tamaño después del giro

> **Nota del 30 de diciembre de 2026, integración 75.** **CORRECCIÓN.** «M51 es la más rígida de las cuatro» es falso si se cuentan los campos girados: dos tríos a la vez abren dos direcciones, D = 6, con nuestras fuerzas enteras (R12481). M1 también se abre (R12485).

> **Nota del 30 de diciembre de 2026, integración 74.** La pregunta del §10 tiene respuesta clase por clase para M56: un par de campos girados abre una dirección (R12365). Para M43 y M51 sigue abierta, así que no se puede decir que M51 sea la más rígida: se sabe solo para sus campos sin girar. La cuenta de supercargas de R12202 no cubre esa apertura.

> **Nota del 30 de diciembre de 2026, integración 73.** «Solo a la derecha» no se deduce de la materia con mano: es una elección aparte (R12280). En §4, el campo 25 no solo está apagado: F lo prohíbe en las 192 paridades buenas, así que el plano de 1/3 de M56 queda cerrado en la clase sin girar con nuestras fuerzas enteras (R12327).

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. CORE-76. IDs R12200 a R12211, solo propuestas. Rama `opus-5.5-high/core-sizes`. Un autor, sin revisar, a nivel árbol. Programa: [core_sizes.py](../scripts/core_sizes.py), un minuto; salida en [core_sizes.txt](../data/core_sizes.txt). Sigue a `core-large`, `core-left`, `core-two` y `origin-7`; no repito lo que ya estaba.

## 1. En una página

**La idea que había que probar.** El tamaño de una dirección interna es también una partícula: un escalar sin carga y sin masa. Se forma con una vibración derecha en esa dirección y una vibración izquierda cualquiera. Si el giro le pone una fase, desaparece.

**La cuenta, por pasos.** En cada paso se multiplican las vibraciones izquierdas por las derechas *internas* que quedan sin fase.

1. **Sin giro.** 22 izquierdas × 6 derechas internas = **132** números libres. 36 son la forma del espacio interno y 96 son cargas.
2. **Giro igual en los dos lados.** Una vibración derecha girada se empareja con una izquierda girada lo mismo, y las fases se cancelan. Con el tercio quedan **18**. Con dos medias vueltas, **12**.
3. **Giro solo a la derecha.** No hay pareja que cancele la fase. Quedan **0**, con el tercio y con las dos medias vueltas.

Las dos direcciones quietas conservan las suyas en los tres casos: 2 × 2 = 4, que son el gravitón (2), el dilatón y el axión.

**La regla en una frase.** *Una dirección interna conserva un tamaño neutro si y solo si algún giro igual aparece también a la izquierda.* Lo que cuenta no es que la izquierda esté quieta: es que los dos lados no compartan ángulo.

**Qué añade a la ley 26 → 10 → 4.** Una razón parcial de por qué solo dos vibraciones son espacio:

- *Lo que sí da:* con giro solo a la derecha, las seis internas no pueden ser nunca espacio uniforme, y su tamaño neutro no existe.
- *Lo que no da:* que no puedan crecer. Los campos **con carga** pueden devolverles un tamaño.

**Lo primero que falla.** Justo eso. En M56 hay campos con carga en la clase sin girar que mueven el plano girado 1/3. Encendidos todos los que hacen falta, ese plano puede crecer sin límite, como un cono: D = 6.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha, operación, giro solo a la derecha | **IMPUESTO** | – |
| Fuerza de Newton normal hasta 52 μm; ninguna señal de dimensiones extra en ATLAS | **OBSERVADO** | *literatura* |
| 132, luego 18 o 12, luego 0 tamaños neutros | **DEDUCIDO** | *simbólico; regla conocida* |
| Con giro solo a la derecha y supersimetría mínima, los únicos escalares sin ninguna carga son dilatón y axión, clases giradas incluidas | **DEDUCIDO** | *simbólico; comprobado en cinco cuerdas* |
| «Sin tamaño neutro, luego no crece» | **FALSO** | contraejemplos: M30, M44, M56 |
| «Izquierda quieta» ⇔ «sin tamaño libre» | **FALSO en los dos sentidos** | M56 y M1 |
| «Sin tamaño en la clase sin girar» basta para D = 4 | **FALSO** | cuerda de control, D = 6 |
| Que las dos quietas *sean* grandes | **IMPUESTO** (`core-large`) | – |

## 2. La cuenta general (R12200, R12201)

Para un grupo de giros G, el número real de tamaños neutros es la media sobre G de (traza izquierda) × (traza derecha interna).

| Giro | En los dos lados | Solo a la derecha |
|---|---|---|
| ninguno | 36 + 96 = 132 | – |
| un tercio en los tres planos | 18 | **0** |
| (1, 1, 2)/6 | 10 | **0** |
| **una** media vuelta (dos planos) | 20 + 32 = 52 | 12 + 32 = 44 |
| **dos** medias vueltas (tres planos) | 12 | **0** |

*Simbólico, comprobado con código. Es una regla conocida: [Cardoso, Lüst y Mohaupt](https://arxiv.org/abs/hep-th/9405002) (aquí solo he abierto el resumen), y R7983 para órdenes 6.*

**Una sola media vuelta no basta en ningún caso.** Deja quieto un plano interno, y ese conserva 22 × 2 = 44. Por eso el camino de `core-halves` necesita las dos.

**Las clases giradas, con giro solo a la derecha.** También se cuentan, y dan un resultado limpio:

1. Las vibraciones izquierdas no están giradas, así que cuestan 1, 2, 3… Un estado sin masa cumple (carga²)/2 + vibraciones = 1.
2. Solo hay dos opciones: carga² = 2 sin vibración, o carga 0 con una vibración.
3. En la segunda, esa vibración puede apuntar a una carga o al espacio, con la misma fase. Si existe el escalar neutro, existe también, con su compañero de supersimetría, una partícula de espín 3/2 sin masa. Habría supersimetría de más.
4. Con la mínima en 4D, no hay ninguno.

**Entonces todo escalar sin masa, salvo dilatón y axión, lleva alguna de las 22 cargas.** En M30, M43, M44, M56 y M51 la carga² más pequeña es exactamente 2 en todas las clases. *Numérico.*

**Hipótesis exactas:** red libre, giro solo a la derecha que mueve los seis, cuatro supercargas, nivel árbol, punto sin campos encendidos.

## 3. ¿Puede reabrirse una dirección? (R12202 a R12205)

Una dirección es grande cuando un escalar se va al infinito y arrastra una torre de estados cada vez más ligeros.

**Un control por supersimetría.** En 5 y 6 dimensiones la supersimetría mínima tiene 8 cargas. Nuestras cuerdas tienen 4. *Abrir una dimensión exige que al menos se dupliquen:* una segunda partícula de espín 3/2 tiene que perder su masa en el límite.

- Plano de 1/3 en el giro (1, 1, 2)/6: tres pasos seguidos lo dejan quieto. Lejos de la punta quedan 8 cargas y D = 6.
- Plano de 1/6: ninguna potencia, salvo la completa, lo deja quieto. Quedarían 16.

| Escalar | ¿Puede abrir una dimensión? | Confianza |
|---|---|---|
| Dilatón hacia acoplo débil | **No.** No añade supercargas. Se vuelve ligera la cuerda entera, no una torre de momentos | *argumento físico* |
| Dilatón hacia acoplo fuerte | **No se sabe aquí.** En D = 10 la cuerda E8 × E8 abre la dimensión undécima ([Hořava y Witten](https://arxiv.org/abs/hep-th/9510209), resumen) | *literatura en D = 10; sin calcular en 4D* |
| Campos con carga, clase sin girar | **Sí en unas cuerdas y no en otras.** Se decide con números enteros, sección 4 | *exacto* |
| Campos de clases giradas | **Sin decidir.** Llevan carga siempre. En M1 quedan excluidos D = 8 y 10, no D = 6 del todo (R8503 a R8505) | *abierto* |

[Lee, Lerche y Weigand](https://arxiv.org/abs/1910.01135) (resumen) proponen que solo hay esos dos finales, dimensiones nuevas o cuerda ligera. Es una conjetura.

**Por qué los campos con carga pueden ser un tamaño.** «La izquierda no gira» depende de los ejes elegidos. Un desplazamiento de cargas es también un giro si se eligen otras cargas de referencia. Si varios campos con carga suman cero y conmutan, encenderlos elige esos otros ejes. Ahí la izquierda gira igual que la derecha, y el tamaño reaparece.

El ejemplo extremo es el tercio en los dos lados, en el punto más simétrico del toro. Se puede escribir como giro solo a la derecha con un desplazamiento. En esa escritura no hay ningún tamaño neutro, y sin embargo los 18 siguen ahí, disfrazados de campos con carga.

## 4. Las cuerdas guardadas (R12206, R12207)

Para cada plano calculo c: cuántas direcciones independientes de la clase sin girar lo mueven, con cargas incluidas. *Es exacto: dimensión del espacio de campos menos la mayor órbita de las fuerzas.* La segunda cifra usa solo campos sin color, sin fuerza débil y sin hipercarga.

| Cuerda | Tamaños neutros | c, planos de 1/6 | c, plano de 1/3 | ¿Puede crecer? | c con nuestras fuerzas intactas |
|---|---|---|---|---|---|
| **M56** | 0 | 0, 0 | **3** (32 campos) | **sí, a D = 6** | **1: se mueve, no crece** |
| M43 | 0 | 0, 0 | 1 (14 campos) | no | 0 |
| **M51** | 0 | 0, 0 | **0** (24 campos) | **no** | 0 |
| **M57** (versión A) | **18** | – | – | **sí, los tres planos** | 18 |
| *Control:* M30 | 0 | 0, 0 | 3 | sí | 1 |
| *Control:* M44 | 0 | 0, 0 | 2 | sí | 1 |

- **M56 y M51 son nuevos.** M30, M43 y M44 repiten R10726 con otro método, y coinciden.
- **M57:** el 18 sale de la regla de la sección 2, no de su lista de campos. Sus tamaños ya aparecían como números libres en `core-m57`.
- **Por qué con c = 1 no crece.** Hace falta un vector entero de longitud cero. Aquí pide que 2 se escriba como a² − ab + b², y no se puede (7, 4, 3 y 1 sí). Con c = 2 o más siempre hay solución. Es la prueba de `core-two` y R8501.
- **Qué hay encendido hoy en M56.** El punto guardado de 27 valores tiene tres campos de este plano: el 4, el 27 y el 46. El trío que lo movería es (4, 25, 27). El 25 está apagado, aunque la paridad de ese punto lo permite.

**Conclusión para M56.** Mientras queden enteros color, fuerza débil e hipercarga, ningún campo de la clase sin girar hace grande una dirección interna. Para abrirla hay que romper alguna de ellas. *Exacto en esa clase. Las giradas no están miradas,* y ese punto enciende 24 campos girados.

## 5. ¿Sirve como razón para «la izquierda no gira»? (R12208 a R12210)

La versión B pone «la izquierda solo recibe fases». La pregunta era si basta con «ninguna dirección interna tiene tamaño libre». **No, por tres motivos.**

1. **Se puede girar la izquierda sin tener tamaño.** M1 intercambia dos pares de planos, y es una cuerda con D = 4 y tres familias (R10840). La fase del intercambio es 1/2 y la derecha usa 1/6 y 1/3. No comparten ángulo.
2. **Se puede no girarla y tenerlo.** M56, M30 y M44, con carga.
3. **La frase nueva deja pasar D = 6.** Este es el motivo que decide.

### La cuerda de D = 6

Es solo un control: la uso para ver si la frase alcanza para deducir D = 4.

- **Red.** La de cuatro dimensiones D4, igual a los dos lados. Sus puntos son cuaterniones.
- **Giro.** La izquierda se multiplica por ω, un tercio de vuelta en dos planos. La derecha, por −ω, que es un sexto en dos planos.
- **Cargas.** Un E8 recibe una fase de orden 3 y el otro un signo.

Ahora la comprobación:

1. *Tamaños:* la izquierda tiene ángulo 1/3 y la derecha 1/6. No comparten ninguno: **cero**.
2. *Con carga:* todas las corrientes izquierdas tienen fase múltiplo de 1/3 o igual a 1/2. Para compensar la derecha haría falta 1/6 o 5/6. **No hay ni un escalar en la clase sin girar.**
3. *Consistencia:* los dos giros mueven igual las clases de la red. Las energías izquierdas más bajas son −1/6, −2/3 y −1/2: múltiplos de 1/6, 1/3 y 1/2, como deben.
4. *Cuenta de control:* materia menos fuerzas = 506 − 262 = **244**, lo que exige D = 6. Los seis sectores salen con números enteros.

*Numérico, error 10⁻⁸ en las transformaciones de los sectores.*

**Dónde se rompe la demostración de B.** Su paso 4 usa que el giro derecho no mueve las clases de la red derecha. En esta cuerda sí las mueve, porque la izquierda las mueve a la vez. Eso da una mejora pequeña pero limpia:

> En la versión B basta pedir que **la operación no mueva las clases de la red derecha**. La izquierda puede girar por dentro, por ejemplo intercambiando dos bloques E8, y D = 4 se sigue deduciendo igual.

Es más débil que «la izquierda no gira». Sigue siendo **impuesto**. M1 tampoco lo cumple.

**Lo que queda abierto.** La frase completa sería «sin tamaño libre *en ninguna clase*». La cuerda de D = 6 tiene 506 campos girados con carga, y es probable que alguno abra un tamaño. *Idea sin comprobar.* Para usarla habría que decidirlo clase por clase, y hoy no sé hacerlo.

## 6. Lo observado (R12211)

- [Lee y otros, 2020](https://arxiv.org/abs/2002.11761) (resumen): la ley de Newton se cumple de 52 μm a 3 mm. Una fuerza extra igual de intensa que la gravedad tiene que alcanzar menos de 38,6 μm.
- [ATLAS, 2021](https://arxiv.org/abs/2102.10874) (resumen): con 139 fb⁻¹, los sucesos con un chorro y energía que falta coinciden con el Modelo Estándar. De ahí salen límites a dimensiones extra grandes.

**Lo que dicen es «no son grandes», no «no tienen tamaño».** Entre la longitud de la cuerda, unos 10⁻³⁴ m, y lo excluido hay muchos órdenes de magnitud. Una dimensión extra observada descartaría M51 y M43 con lo mirado aquí, salvo que la abran campos girados. A M57 no.

## 7. Correcciones

- **A la idea del encargo.** «El escalar se elimina, luego no pueden crecer» vale para los escalares neutros. Con carga hay contraejemplos.
- **A `core-large`, sección 6.** «No hay dimensión extra que medir» y su predicción valen para la clase sin tamaños. **M56 no está en ella del todo:** su plano de 1/3 puede abrirse si se rompe alguna de nuestras fuerzas. La lista de cuerdas con cono pasa a M30, M31, M42, M44 y **M56**.
- **A `core-replace`, sección 3.** La frase Fase se puede debilitar a «no mueve las clases de la red derecha».

## 8. Límites

- Clase sin girar y supersimetría exacta. Al romperla, los tamaños reciben energía; no la he calculado.
- El toro no fija nada por sí solo: «sin tamaño» quiere decir que no hay número que cambiar, no que una fuerza lo sujete.
- La U(1) anómala enciende campos en el vacío real. La cuenta c es en el punto simétrico.
- «c con nuestras fuerzas intactas» usa la lectura guardada del Modelo Estándar en cada cuerda.
- Que haya cuerdas sin tamaños libres es conocido ([Dine y Silverstein](https://arxiv.org/abs/hep-th/9712166), resumen). No presento nada como nuevo.
- Ejecutado: `core_sizes.py` con sus cuatro órdenes y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R12200 | Neutral size scalars of the unturned class = mean over the group of (left trace) x (right inner trace): 132 with no turn; 18, 10, 12 for a third, (1,1,2)/6, two half turns on both sides; 0 for each of them on the right only; one half turn alone leaves 52 or 44 | symbolic; known rule, hep-th/9405002 |
| R12201 | Right-only turn of all six inner directions, four supercharges: the dilaton and the axion are the only massless scalars without left charge in any class; every other one has left charge squared 2 | symbolic; seen in every class of M30, M43, M44, M56, M51 |
| R12202 | Opening an inner dimension of a D = 4 string with four supercharges needs at least eight in the limit: 8 for the 1/3 plane of (1,1,2)/6, 16 for a 1/6 plane | symbolic, geometric cone |
| R12203 | The dilaton at weak coupling opens no dimension; at strong coupling the question is open in these strings | heuristic; hep-th/9510209 in D = 10 |
| R12204 | 'No neutral size scalar' does not mean 'cannot grow': with a right-only turn, charged fields of the unturned class can move a plane | symbolic, with R10726 |
| R12205 | Whether scalars of the turned classes open a dimension in M43, M51 and M56 is not decided | open |
| R12206 | M56: the two 1/6 planes have no flat direction in the unturned class; the 1/3 plane has three commuting ones and can decompactify to D = 6; with colour, weak force and hypercharge whole only one is left and it is bounded | numerical, exact rank over a prime field |
| R12207 | M51: no field of the unturned class, charged ones included, moves any inner plane; M43 has one bounded direction in the 1/3 plane | numerical, exact rank over a prime field |
| R12208 | 'The left does not turn' and 'no free size in the unturned class' are independent: M1 has the second without the first, M56, M30 and M44 the first without the second | numerical, uses R10840 |
| R12209 | A D = 6 string with right turn (1,1)/6, left turn (1,1)/3 on D4 and shifts of order 3 and 2 in the two E8 has no scalar at all in the unturned class; H - V = 506 - 262 = 244: 'no free size' there cannot replace the phase sentence of R11604 | numerical (1e-8) |
| R12210 | In R11604 the phase sentence can be weakened to 'the operation fixes every class of the right lattice'; D = 4 follows by the same proof | symbolic |
| R12211 | Observation says the inner directions are not large, not that they have no size: 1/r^2 holds down to 52 micrometres and no signal is seen in jets with missing energy | literature, abstracts of 2002.11761 and 2102.10874 |

R12212 a R12219 quedan libres.

**Mapa.** M56: **candidato**, sin cambio; nota: el plano de 1/3 puede abrirse si se rompe una fuerza nuestra. M51: **en reserva**, sin cambio; es la más rígida de las cuatro. M43: sin cambio. M57: **en reserva**; 18 tamaños libres.

## 10. Siguiente paso

Una sola comprobación en M56: con los 27 valores del punto guardado encendidos, ver si algún conjunto plano de las clases giradas mezcla el plano de 1/3 (campos 4, 25 y 27) y deja intactas nuestras fuerzas. La prueba es la de R8501: buscar un vector entero de longitud cero en las clases de índice 1. Si no lo hay, «dos direcciones pueden ser grandes y seis no» vale para M56 en todo lo que esa prueba alcanza a ver.
