**Decisión en 4D que cambia: «color y fuerza débil separados, luego D = 4» no es una deducción de la ley. Solo vale sin líneas de Wilson. El tercer paso debe apoyarse en otro hecho observado: a igual mano, la materia tiene cargas distintas que la antimateria.**

**La sospecha del encargo es falsa.** Contando las líneas no reaparecen el 2 y el 3. Hay cuerdas de D = 6 con las dos fuerzas enteras usando solo el 3, y otra usando solo el 2.

> **Nota del 30 de diciembre de 2026, integración 68.** El tercer paso, 4 = 2 + (8 − 6), se mantiene con menos frases impuestas: «una operación», «una supercarga de cada clase» y «lo quieto es espacio» sobran si el hecho observado se dice en su forma fuerte, quark izquierdo frente a *antiquark izquierdo* (R11820 y R11821).

# core-lineas: ¿sobrevive la deducción a las líneas de Wilson?

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R11780 a R11791, solo propuestas. Rama `opus-5.5-high/core-lineas`. Un autor, sin revisar, a nivel árbol. Programa: [core_lineas.py](../scripts/core_lineas.py), unos dos minutos; salida en [core_lineas.txt](../data/core_lineas.txt).

## 1. En una página

**La palabra nueva.** Una *línea de Wilson* es una fase que gana una partícula cargada al dar la vuelta a una dirección cerrada. No gira nada. Pero una partícula de fuerza que gana fase deja de tener masa cero, y esa fuerza se rompe. Es un segundo cuchillo, aparte de la operación.

**La pregunta.** Sin líneas, `core-quark` encontró que con órdenes 2, 3 y 4 nunca quedan enteros a la vez el color SU(3) y la débil SU(2). Como D = 6 solo admite esos órdenes, D = 6 caía. ¿Y con dos cuchillos?

**La respuesta, por pasos, en la cuerda de D = 6 que ya teníamos (R11080).** La he reescrito como E8 × E8 sobre cuatro direcciones cerradas:

1. Se parte de un E8.
2. **Dos líneas de orden 3** lo dejan en SU(6) × SU(3).
3. **La operación, también de orden 3,** corta esa SU(6) en 3 + 2 + 1. Quedan enteros el color y la débil.
4. El doblete de quarks es un trozo de esa misma SU(6).

Todo es de orden 3. Líneas y operación juntas forman un grupo de 3 × 3 × 3 = 27 elementos. **No hay ninguno de orden par.** Y D = 6.

**Hay más de una:**

| Cuerda de D = 6 | Líneas | Grupo total | Materia − fuerzas |
|---|---|---|---|
| sin líneas | 0 | orden 2, 3 o 4 | *nunca deja las dos fuerzas* |
| nueva | **1, de orden 3** | 3 × 3 = 9 | 320 − 76 = **244** |
| R11080, con el toro de cualquier tamaño | **2, de orden 3** | 27 | 278 − 34 = **244** |
| nueva | **4, de orden 2** | 2 × 2 × 2 × 2 × 2 = 32 | 288 − 44 = **244** |

La gravedad en seis dimensiones pide que la resta sea 244. No lo he usado para construirlas: es un control. *Calculado por código.*

**¿Qué quita entonces D = 6?** Algo que sí se observa, y vale con líneas o sin ellas:

- En D = 4 y D = 8, la antipartícula tiene la **otra** mano.
- En D = 6 y D = 10, la antipartícula tiene la **misma** mano.

Por tanto, en D = 6 y en D = 10 la lista de cargas de una mano contiene siempre la opuesta. En nuestro mundo no: hay quarks de mano izquierda con carga débil, y ningún antiquark de mano izquierda con ella. **D = 6 y D = 10 quedan fuera.** *Deducido, ya estaba en R10729.*

**La ley, en tres pasos:**

        D = 26 = 2 + 24              solo bosones
        D = 10 = 2 + 8               hay electrones: supercuerda en un lado
        D = 4  = 2 + (8 − 6)         materia distinta de antimateria: giran los tres planos internos

En el tercer paso una operación que conserva la supersimetría puede girar 0, 2 o 3 planos, de dos direcciones cada uno. Quedan 8 − 0 = 8, 8 − 4 = 4 u 8 − 6 = 2. Es decir, D = 10, 6 o 4. Solo el último deja distinguir materia de antimateria.

**Lo primero que falla.** Esta cadena da D = 4 pero no el 2 × 3. Y el hecho que usa se ha medido en un mundo de cuatro dimensiones: encaja con D = 4, no explica por qué vivimos ahí.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Sin líneas, los órdenes 2, 3 y 4 no dejan las dos fuerzas enteras | DEDUCIDO | *comprobado por segunda vía, lista completa* |
| Con líneas, sí las dejan, en D = 6 | DEDUCIDO | *tres cuerdas explícitas* |
| Líneas y operación juntas contienen el 2 y el 3 | – | **falso** |
| Que no haya líneas | IMPUESTO, y sin apoyo observado | – |
| Materia distinta de antimateria a igual mano | OBSERVADO | – |
| Con eso, D = 4 para cualquier red y cualesquiera líneas | DEDUCIDO, con supercuerda, una operación y una carga de cada clase | *simbólico* |

## 2. La comprobación sin líneas, por segunda vía

`core-quark` usó el dibujo de nueve puntos de E8. Aquí he probado las operaciones una a una, sin dibujo.

| | Elementos probados | Dejan SU(3) entera | Dejan SU(2) entera | Las dos |
|---|---|---|---|---|
| E8, orden 2 | 256, todos | 0 | 120 | **0** |
| E8, orden 3 | 6561, todos | 2240 | 0 | **0** |
| E8, orden 4 | 65 536, todos | 0 | 30 600 | **0** |

Las filas incluyen los elementos de orden menor.

**A mano, con el dibujo.** Los pesos son 1, 2, 3, 4, 5, 6, 4′, 2′ y 3′. Se escriben todas las maneras de sumar el orden:

1. **Orden 2:** 2 → E7 × SU(2); 2′ → SO(16). Con 1 + 1 no se corta nada nuevo.
2. **Orden 3:** 3 → E6 × **SU(3)**; 3′ → SU(9); 1 + 2 → E7; 1 + 2′ → SO(14).
3. **Orden 4:** 4 → SU(4) × SO(10); 4′ → SU(8) × **SU(2)**; 1 + 3 → E6 × **SU(2)**; 1 + 3′ → SU(8); 2 + 2′ → SO(12) × **SU(2)**; 1 + 1 + 2 → E7; 1 + 1 + 2′ → SO(14).

**Repartidas entre los dos E8.** Uno tendría que dar el color, y eso pide orden 3. El otro tendría que dar la débil, y eso pide orden 2 o 4. Con una sola operación de orden 2, 3 o 4 no se puede.

**SO(32),** con 16 fases:

- Orden 2: grupos de fases 0 y 1/2, o todas a 1/4. No hay SU(3).
- Orden 3: hay SU(3) con 3 + 13 y SU(2) con 2 + 14. Las dos juntas no: 2 + 3 no suma 16.
- Orden 4: tres fases iguales a 1/4 dan suma impar, prohibida. Con octavos quedan 3 + 13, sin SU(2).

Con el SU(3) puesto por el toro, SO(32) con orden 3 deja una SU(2), pero los niveles fallan. La condición es x² + 2k múltiplo de 6, con x = 3V y k el número de planos cuya parte izquierda también recibe fase. Los casos con SU(2) tienen x² = 2, 8, 14 o 32, todos con resto 2. Piden k = 2, y entonces los dos SU(3) del toro se rompen. *A mano.*

**R11760, R11761 y R11762 siguen en pie con su hipótesis.**

## 3. La cuerda R11080, escrita con líneas

### Cómo se hace

1. **La operación tiene orden 3 exacto** sobre toda la red.
2. En el tercer bloque de fuerzas, una SU(6), pone las fases 1/3, 0, −1/3, dos veces cada una. Eso es lo mismo que **girar un tercio de vuelta dos triángulos**. Son los dos planos del toro vistos desde la izquierda.
3. Ahora la izquierda y la derecha giran igual: es una operación geométrica sobre un toro de cuatro dimensiones.
4. Lo que ese giro no toca a la izquierda es una red de 16 direcciones. La llamo I. Su determinante es 81 = 3 × 3 × 3 × 3.
5. **Cada línea de orden 3 multiplica ese determinante por 9.** Sin líneas valdría 1, y con una, 9. Aquí vale 81: **dos líneas.**

I cabe en E8 × E8 y también en la red de SO(32). La misma cuerda admite los dos padres. Con cualquiera de ellos el grupo tiene 27 elementos, de orden 1 o 3.

**El color, la débil y la hipercarga caben enteros en I.** Por eso siguen ahí cuando el toro cambia de tamaño.

### Qué deja cada pieza en el primer E8

| Pieza | Deja |
|---|---|
| La operación sola | SO(14) |
| La primera línea sola | E7 |
| La segunda línea sola | SO(14) |
| Las dos líneas | SU(6) × SU(3) |
| **Las tres** | **SU(3) × SU(2)** × SU(2) × U(1)⁴ |

Ninguna de las tres deja por sí sola el color ni la débil.

### Un control

En el punto especial la cuenta era 288 − 44. Con el toro libre es 278 − 34. Baja 10 en los dos lados. El bloque que ahora es el toro tenía 11 fuerzas, SU(2)³ × U(1)², y conserva 1: justo 10 menos.

### Por qué no puede aparecer un 2

Vale para **toda** cuerda sobre cuatro direcciones cerradas giradas un tercio de vuelta por igual a los dos lados:

1. Un tercio de vuelta hecho tres veces suma cero: e + ge + g²e = 0.
2. La línea sobre e es la misma que sobre ge. Luego tres veces la línea no hace nada: **orden 3**.
3. En cada plano hay una línea independiente. **Como mucho, dos.**

El mismo argumento con media vuelta da líneas de orden 2, cuatro como mucho.

*Si las líneas se definen con un giro solo a la derecha, su orden depende de cómo se escriba la cuerda. Por eso uso la forma geométrica, donde I y su determinante quedan fijados.*

## 4. Cuántas líneas hacen falta

**Con orden 3.** He probado todas las parejas de elementos de orden 3 en un E8, salvo equivalencia: 26 240.

- Color y débil enteros en el **mismo** E8: nunca con dos elementos. Con tres, sí. Es decir, operación y **dos líneas**: la cuerda R11080 usa el mínimo.
- En **distinto** E8: basta **una línea**. El ejemplo deja SU(6) × SU(3) en uno y SU(5) × SU(2) × SU(2) en el otro.

**Con orden 2.** Aquí hay una prueba corta:

1. Entre E8 y su doble hay 256 clases, que forman un espacio de 8 dimensiones sobre los números 0 y 1. Las raíces son las clases «impares».
2. Cada elemento de orden 2 quita una dimensión.
3. Una SU(3) es entera solo si todo lo que queda, perpendicular a ella, es impar. Eso ocupa como mucho 2 dimensiones.
4. Luego de 8 dimensiones pueden quedar 2, 3 o 4. Hacen falta 6, 5 o 4 elementos:

| Elementos de orden 2 | Fuerzas que quedan en ese E8 |
|---|---|
| 4 | SU(3) × SU(3) |
| **5** | **SU(3) × SU(2)** |
| 6 | SU(3) |

**Cinco elementos son la operación y cuatro líneas, justo las que caben en un toro de cuatro dimensiones.** La cuerda existe: SU(3) × SU(2) × SU(5) × U(1)⁹, con dos campos de doblete de quarks. En ella no hay ningún 3 en las operaciones.

**La parte de la sospecha que sí es cierta.** Partiendo de E8 × E8, el grupo total tiene al menos 5 elementos: los cíclicos de orden 2, 3 y 4 fallan y el 2 × 2 también, porque el color solo ya pide cuatro elementos de orden 2. En los ejemplos son 9, 27 y 32. **Pero ese número no fija ni la dimensión ni los primos.**

## 5. ¿Se puede salvar prohibiendo las líneas?

No veo cómo sin ponerlo a mano.

1. **Ningún dato lo pide.** Sin líneas es un punto especial de un espacio continuo.
2. **Con el toro, la elección de padre deja de tener sentido.** Las cuerdas E8 × E8 y SO(32) son la misma en D < 10 cuando hay líneas; aquí se ve en I, que cabe en las dos. *Resultado conocido.*
3. **Nuestras propias cuerdas quedan fuera.** M30, M43 y M54 salen de otras redes, que equivalen a tener líneas.

## 6. Las dos cadenas

| | (a) Dos fuerzas separadas | (b) Materia distinta de antimateria |
|---|---|---|
| Hecho observado | el color y la débil son distintos | a igual mano, el quark y el antiquark tienen distinta carga débil |
| Impuesto en común | supercuerda a la derecha; una operación; una carga de cada clase; lo quieto es espacio | lo mismo |
| Impuesto además | la izquierda solo recibe fases; E8 × E8 o SO(32); **sin líneas**; fuerzas enteras y a nivel 1 | **nada** |
| Qué deja | D = 4, orden 6, 7, 8 o 12 | D = 4, orden 3 o más |
| ¿Con cualquier red y con líneas? | **no**: tres contraejemplos | **sí** |
| ¿Cubre M20, M30, M43 y M54? | no | sí |

**(b) basta, y es más simple.** Usa cuatro hipótesis menos y cubre más cuerdas. No necesita (a).

Sobre D = 8: girar un solo plano no conserva la carga, así que las frases comunes ya lo quitan. Sin supersimetría hace falta otra vía (R8220), con más hipótesis.

### ¿Es (b) circular?

**En la lógica, no.** «Mano» tiene sentido en toda dimensión par. La frase «la lista de cargas de una mano no es igual a su opuesta» se puede preguntar en D = 4, 6, 8 y 10. En ningún sitio se supone D = 4.

**En la práctica, a medias.** La mano se mide comparando el giro de una partícula con su movimiento, en experimentos hechos en cuatro dimensiones. Si solo quisiéramos saber cuántas dimensiones grandes hay, bastaría mirar alrededor.

**Lo que sí aporta** es un vínculo entre dos hechos que parecían ajenos: *que la materia no sea el espejo de la antimateria* y *que el espacio tenga tres dimensiones*. Con las frases comunes, el primero obliga al segundo.

**(a) tiene el mismo problema.** El color y la débil también se midieron en cuatro dimensiones.

**Un segundo hecho contra D = 6** (R11085): con supersimetría a la derecha, allí el Higgs no puede dar masa a un quark uniendo sus dos manos. Es independiente de las líneas, pero necesita supersimetría. Lo dejo como apoyo.

## 7. La mejor forma de la ley

Tres pasos, con el hecho observado que usa cada uno:

1. **Una cuerda.** Sus vibraciones transversales son 24. 24 + 2 = **26**. *Hecho: ninguno; es el punto de partida.*
2. **Hay electrones.** Un lado lleva compañeros de espín y tiene 8. 8 + 2 = **10**. *Hecho: existe el espín 1/2.*
3. **La materia no es el espejo de la antimateria.** Tienen que girar los tres planos internos. 8 − 6 = 2, y 2 + 2 = **4**. *Hecho: la fuerza débil distingue el quark del antiquark a igual mano.*

**Dónde entran los primos.** El 2 distingue bosón de fermión: es un signo. Un signo es su propio inverso y no puede distinguir partícula de antipartícula. **El 3 es el primero que puede** (R11161). Si se pide además la operación más corta, sale un tercio de vuelta en los tres planos. Entonces cada dirección quieta va con 3 giradas y 8 ÷ (1 + 3) = 2. *«La más corta» es impuesto: el orden 4 también sirve.*

**Qué queda de (a).** Es una regla sobre cómo llegar a nuestras fuerzas desde D = 10 con un solo cuchillo: el orden más corto es 2 × 3. Sirve para buscar cuerdas. No explica D = 4.

## 8. Impuesto, observado, deducido

| Paso | Impuesto | Observado | Deducido | Contraejemplo si se quita algo |
|---|---|---|---|---|
| 26 | cuerda de solo bosones | – | 24 + 2 | – |
| 10 | el espín viene de compañeros en un lado | electrones | 8 + 2 | – |
| 4, por (b) | una operación; una carga de cada clase; lo quieto es espacio | materia distinta de antimateria | **8 − 6 + 2 = 4** | sin el hecho: las tres cuerdas de D = 6 |
| 4, por (a) | lo mismo, más «sin líneas» y el resto | dos fuerzas | D = 4 | **con una línea de orden 3: D = 6** |
| El 3 | la operación más corta | – | un tercio de vuelta en tres planos | orden 4 |
| El 2 × 3 en la operación | sin líneas, sin U(1) nueva | – | múltiplo de 6 | con líneas: solo 3, o solo 2 |

## 9. Correcciones y límites

- **A `core-quark`:** su primera línea dice que D = 4 «sale sin poner ningún primo». Debe añadir «y sin líneas de Wilson». La hipótesis ya estaba escrita; ahora se sabe que es imprescindible aun partiendo de E8 × E8.
- **Al encargo:** la frase «con líneas el orden total vuelve a ser múltiplo de 2 y 3» es falsa.
- Las cuerdas de D = 6 son controles, no candidatas. No doy hipercarga para las dos nuevas.
- El paso de «giro solo a la derecha» a «giro a los dos lados» usa que las fases (1/3, 0, −1/3) y la permutación de tres son el mismo elemento de SU(3), salvo un cambio de base. Que el pegado con el toro exista lo tomo de la teoría de redes. El control es la cuenta 288 − 44 frente a 278 − 34.
- No he construido cuerdas de orden 4 con líneas.
- En las cuerdas con una línea he guardado un representante por tipo. Es una búsqueda de ejemplos, no una lista completa.
- R10729, R11161, R11604, R8220 y R11085 se citan; no los he rehecho.
- Que E8 × E8 y SO(32) coincidan con líneas es conocido. No he abierto una referencia ahora. No presento nada como nuevo.
- Ejecutado: `core_lineas.py` entero, con los dos controles estándar (626 − 382 y 628 − 384), y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 10. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11780 | Second route without Kac labels: none of the 256, 6561, 65536 classes of E8/nE8 for n = 2, 3, 4, nor any list of 16 phases for Spin(32)/Z2, leaves both SU(3) and SU(2) whole | symbolic, complete lists |
| R11781 | The D = 6 string R11080 is E8 x E8 (or Spin(32)/Z2) on T^4/Z3 with two Wilson lines of order 3; operation and lines generate (Z3)^3, 27 elements, none of even order | numerical, exact lattices; the gluing with the torus from lattice theory |
| R11782 | With the torus of any size that string keeps colour, weak force, hypercharge and an unturned quark doublet: H - V = 278 - 34 = 244, anomaly factorised | numerical |
| R11783 | On T^4/Z3 the lines have order 3 and at most two are independent; the left lattice fixed by the turn has determinant 9 to the number of lines | symbolic, by hand |
| R11784 | One line of order 3 is enough in D = 6 with colour in one E8 and weak force in the other: H - V = 320 - 76 = 244 | numerical |
| R11785 | Two elements of order 3 never leave SU(3) and SU(2) both whole in the same E8; three can | symbolic, all 26240 pairs up to conjugation; example R11781 |
| R11786 | Elements of order 2 in one E8 leave a whole SU(3) only if 4, 5 or 6 are independent: SU(3) x SU(3), SU(3) x SU(2), SU(3) | symbolic, by hand and complete list |
| R11787 | E8 x E8 on T^4/Z2 with four lines of order 2 leaves SU(3) x SU(2) whole in one E8 with quark doublet fields: H - V = 288 - 44 = 244; no prime 3 in the operations | numerical |
| R11788 | R11762 needs 'no Wilson lines' even with E8 x E8 as parent: separate colour and weak force do not give D = 4, and lines plus operation need not contain both primes | numerical, by R11781, R11784 and R11787 |
| R11789 | Starting from E8 x E8, operation and lines together have at least five elements if both forces are whole; this fixes neither D nor the primes | symbolic |
| R11790 | Matter different from antimatter at equal handedness, with superstring, one operation and one supercharge of each kind, gives D = 4 for any left lattice and any lines; it needs fewer hypotheses than R11762 and covers M20, M30, M43, M54 | symbolic, from R10729 |
| R11791 | Verdict, best form of the law: 24 + 2 (string), 8 + 2 (electrons), 8 - 6 + 2 (matter is not the mirror of antimatter); the 3 needs 'the shortest operation', which is imposed | verdict |

R11792 a R11799 quedan libres.

**Mapa.** Vía «dos fuerzas separadas, luego D = 4»: **apartada** como ley; queda como regla de búsqueda sin líneas. Las tres cuerdas de D = 6: **apartadas**, controles.

**Siguiente paso.** El tercer paso tiene un hecho observado; falta un motivo para el 3 que no sea «lo más corto». Pregunta concreta, dentro de D = 4: comparar el orden 3 con el 4 en una sola propiedad que dependa del giro y no de las líneas. La candidata es el número neto de copias por clase de puntos fijos. Con (1, 1, 1)/3 es múltiplo de 3 mientras ninguna línea separe los puntos. Hay que ver qué da (1, 1, 2)/4 en las mismas condiciones, y si las tres familias observadas distinguen los dos casos sin elegir las líneas a mano.

## Nota al integrar (30 de diciembre, integración 67)

- Repetido entero: misma salida. La prueba rehace desde los vectores guardados las fuerzas (34, 76 y 44) y el número de elementos (27, 9 y 32); la materia no se rehace.
- La vía (b) es la forma recomendada de la ley (R11791).
