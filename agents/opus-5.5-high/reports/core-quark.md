**Decisión en 4D que cambia: los quarks no obligan a poner «dos primos». Pero hay una frase mejor para el tercer paso. Si la operación actúa sobre una de las dos supercuerdas heteróticas de D = 10 y deja el color y la fuerza débil como fuerzas enteras y separadas, D = 4 sale sin poner ningún primo.**

*Corrección del 30-12-2026, integración 67 (`core-lineas`, R11788):* «D = 4 sale sin poner ningún primo» solo es cierto **sin líneas de Wilson**.

**No es una ley general.** Vale partiendo de E8 × E8 o de SO(32) sin líneas de Wilson. M20, M30, M43 y M54 parten de otras redes.

# core-quark: ¿pide el quark los dos primos?

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R11760 a R11771, solo propuestas. Rama `opus-5.5-high/core-quark`. Un autor, sin revisar, a nivel árbol. Programa: [core_quark.py](../scripts/core_quark.py), doce segundos; salida en [core_quark.txt](../data/core_quark.txt).

## 1. En una página

**La pregunta.** El color tiene tres cargas y la fuerza débil dos. El doblete de quarks Q siente las dos. ¿Obliga eso a que la operación contenga el 3 y el 2?

**Las palabras.** El *orden* es cuántas veces hay que repetir la operación para volver al principio. *Fuerza entera* quiere decir que lo que queda es justo SU(3) o SU(2), y no un trozo de una fuerza mayor que otra cosa tenga que romper después.

**Los pasos dentro de E8 × E8**, las fuerzas de una supercuerda de D = 10. Subo el orden de uno en uno y miro qué queda entero.

1. **Orden 2.** Aparece la fuerza débil: E8 → E7 × SU(2). El color no puede aparecer.
2. **Orden 3.** Aparece el color: E8 → E6 × SU(3). La débil no puede aparecer.
3. **Orden 4.** Otra vez solo la débil. Es el 2 repetido.
4. **Orden 5.** Las cargas lo permitirían. El giro del otro lado no existe.
5. **Orden 6 = 2 × 3.** **Primera vez que aparecen las dos.** En un mismo E8: SU(6) × SU(3) × SU(2).

La consecuencia está en el otro lado de la cuerda. Con D = 6 solo caben giros de orden 2, 3 y 4 (`core-replace`). **Son justo los tres órdenes que no dan las dos fuerzas.** Luego D = 6 cae. Con D = 10 no hay giro y no se separa nada. **Queda D = 4.** *Demostrado a mano y comprobado con la lista completa de elementos.*

**¿Y el 2 × 3?** No sale solo. Los órdenes 7, 8 y 12 también dejan las dos fuerzas, con D = 4. Lo que distingue al 6:

- es el más corto;
- es el único de los tres primeros (6, 7 y 8) que puede hacerlo **sin crear cargas nuevas tipo electricidad**. El 7 y el 8 crean siempre al menos una en el mismo bloque.

**La frase para el propietario.** *Tener el color y la fuerza débil separados obliga a cuatro dimensiones si se parte de E8 × E8 o SO(32) con una sola operación; el 2 × 3 es la forma más corta y la que no añade cargas, pero no la única.*

**Lo primero que falla.** Partir de esas dos cuerdas. Con otra red de partida, una operación de orden 3 separa el color y la débil y cabe en D = 6 (`core-anyleft`, la red de M20).

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha; una operación; carga; fase; lo quieto es espacio | IMPUESTO | las frases de B |
| La red de partida es E8 × E8 o SO(32), con el toro sin tocar y sin líneas | **IMPUESTO**; son las supercuerdas heteróticas de D = 10 | – |
| La operación deja SU(3) y SU(2) enteros, a nivel 1 | **IMPUESTO**, inspirado en lo observado | – |
| Hay color y fuerza débil, y son distintas | OBSERVADO | – |
| El orden es 6, 7, 8 o 12, y D = 4 | **DEDUCIDO** | *simbólico, lista completa* |
| Si además no hay cargas U(1) nuevas en los bloques del color y la débil: 6 o 12, primos 2 y 3 | DEDUCIDO | *simbólico* |
| Que no las haya | IMPUESTO; el mundo tiene una, la hipercarga | – |

## 2. La demostración, a mano

**Regla para leer E8.** Las operaciones de orden N que solo ponen fases se leen en un dibujo de nueve puntos con pesos:

        1 – 2 – 3 – 4 – 5 – 6 – 4 – 2
                            |
                            3

Se borran puntos. Los pesos borrados, cada uno repetido las veces que se quiera, suman N. Lo que queda unido son las fuerzas. Cada punto borrado después del primero añade una U(1).

1. **Color entero** es un trozo de dos puntos. El más barato se aísla borrando el 3 de la cadena: quedan «1 – 2» y E6. Cuesta 3. Para llegar a 4 habría que borrar además un 1, y ese 1 es parte del color. Los demás trozos de dos cuestan al menos 5. **El 2 y el 4 no dan color.**
2. **Débil entera** es un punto solo. Aislar el 1 cuesta 2. Aislar el 2 de la punta derecha cuesta 4. Aislar el primer 2 cuesta 1 + 3 = 4. Los demás cuestan 6 o más. Con 2 + 1 = 3 se borra el propio punto. **El 3 no da la débil.**
3. Los dos bloques E8 llevan la misma operación. Con orden 2 o 4 ninguno da color. Con orden 3 ninguno da la débil. **Repartirlas entre los dos bloques tampoco sirve.**
4. **SO(32).** La operación son 16 fases. Un grupo de n fases iguales da SU(n). Dos fases en 0 o en 1/2 dan SU(2) × SU(2).
   - Orden 4 con fases en cuartos: tres iguales a 1/4 suman 3 cuartos y el resto suma medios. La suma no cierra. Con fases en octavos solo hay dos grupos, 3 + 13, y falta la débil.
   - Orden 3: color y débil juntos piden 3 + 13 o 2 + 14. No caben.
   - Orden 2: no hay color.
5. **El toro.** Sin tocar, puede dar un SU(3) con orden 3, porque la red derecha es A2 + A2. Faltaría la débil: en E8 × E8 no existe. En SO(32) existe, pero sus niveles de energía no casan. Con orden 4 la red es D4 y no da ninguna de las dos. Con orden 2 puede dar un SU(2), y falta el color.
6. **A la derecha.** Órdenes que caben con una carga de cada clase: D = 6 con 2, 3 y 4; D = 4 con 3, 4, 6, 7, 8 y 12 (R11604, R11605). Con el orden 6 en D = 6 falta la red. **D = 6 y los pasos 3 a 5 se excluyen.** ∎

**Lo que cuenta la lista,** con los niveles de los dos lados ajustados:

| Orden | Elementos de E8 × E8 | Dejan color y débil | Con niveles | De ellos, sin U(1) nueva en sus bloques |
|---|---|---|---|---|
| 2, 3, 4 | 5, 14, 49 | **0** | 0 | 0 |
| 5 | 119 | 8 | 0 | 0 |
| **6** | 358 | 51 | 7 | **2** |
| 7 | 779 | 162 | 21 | 0 |
| 8 | 1961 | 336 | 35 | 0 |
| 12 | 36 158 | 9777 | 702 | 1 |

En los tres casos de la última columna, el bloque de nuestras fuerzas es SU(6) × SU(3) × SU(2). Es el elemento exp(2πiY). Con esto ya no hace falta ponerlo a mano: lo pide «las dos fuerzas y ninguna U(1) nueva en sus bloques».

**Comparado con lo anterior.** `core-three` ponía exp(2πiY) en los dos E8 y una lista de anomalías. Aquí basta con las dos fuerzas enteras. **No se usa ningún dato sobre materia ni sobre antimateria.** Ese otro dato quita D = 6 por su cuenta y con cualquier red (`core-anyleft`). Sigue siendo la vía más general.

## 3. ¿Y el quark? La forma más fuerte que es cierta

### La escalera del tamaño de la fuerza madre

Supongamos que Q es un trozo roto de una fuerza mayor. Entonces el color y la débil salen de la **misma** fuerza. ¿Cuál es el menor orden que los deja enteros?

| Fuerza madre | SU(5) | SO(10) | E6 | E7 | E8 |
|---|---|---|---|---|---|
| Rango | 4 | 5 | 6 | 7 | 8 |
| **Menor orden** | **2** | **3** | **4** | **5** | **6** |

La regla es *rango menos dos*. Cada paso pide un orden más. El 6 sale al llegar a E8, la última fuerza de la serie. *Simbólico, lista completa; no tengo una razón corta para la regla.*

**Aquí muere «el quark pide 2 × 3».** SU(5) ya da un Q con orden 2. SO(10) lo da con orden 3.

### Cuándo sí es verdad

**Teorema.** *Si la operación crea el color y la débil a partir de fuerzas mayores, y en esos bloques no nace ninguna carga U(1), su orden es múltiplo de 6.* Vale para cualquier red de partida.

1. Sin U(1) se borra un solo punto, y el orden en ese bloque es su peso.
2. Los pesos que dejan un SU(3) entero son 3 y 6. Los que dejan un SU(2) entero son 2, 4 y 6.
3. El color aporta un 3 y la débil un 2. Juntos, un múltiplo de 6.

**El motivo de fondo en E8.** El número de clases de carga de lo que queda es el cuadrado del orden. SU(3) tiene tres clases y SU(2) tiene dos. Luego el 3 y el 2 dividen al orden. Si Q vive en ese bloque, su fase tiene orden múltiplo de 6: solo tras seis repeticiones desaparecen a la vez su color y su carga débil. Es el 1/6 = 1/2 − 1/3 de la hipercarga.

**Y cuando falta un primo, lo paga una carga U(1).** Es la lectura del contraejemplo de orden 4. El 3 del color no desaparece: pasa de la operación a la unidad de una carga abeliana.

**Por qué no basta.** En la naturaleza hay una carga así, la hipercarga. Para cumplir el teorema tiene que nacer dentro de la SU(6), que alguien debe romper después. No es un hecho medido.

### El 2 y el 3 que sí están siempre

Todo estado sin color observado tiene carga entera. Eso equivale a decir que girar con la hipercarga una unidad entera es lo mismo que girar con el centro del color y el de la débil. Es una relación de orden 6. Vale en cualquier cuerda con cargas enteras, **también en la de orden 4**. *Los dos primos están en las cargas. No tienen por qué estar en la operación.*

## 4. El orden de la izquierda y el de la derecha

1. Sea N el orden de las fases y M el del giro derecho. Repetida M veces, la operación solo actúa a la izquierda.
2. Si esa repetición hace algo, cambia la red de partida. Entonces no era la red de partida. Luego **N divide a M**.
3. Los primos de la izquierda pasan a la derecha. Al revés, no: M puede tener de más.
4. Los niveles piden M × V² par, con V el vector de fases. De los 358 elementos de orden 6 lo cumplen 56; de los de orden 3, 4 de 14.

El ajuste es por **divisibilidad, no por igualdad**. Con N = 6 el giro puede tener orden 6 o 12.

## 5. Las cuerdas que tenemos

Miro qué deja cada parte de la operación por separado.

| Cuerda | Bloque del color y la débil | Solo la parte de orden 3 | Solo la de orden 2 | Las dos | U(1) en total |
|---|---|---|---|---|---|
| **M30** | un mismo E6 | SU(3)³ | SO(10) | SU(3) × SU(2)² | 8 |
| **M43**, color | SO(8) | SU(4) | SU(4) | SU(3) | 9 |
| **M43**, débil | otro SO(8) | SU(3) | SU(4) | SU(2) | |
| **M54** | un mismo E6 | SU(5) × SU(2) | SU(6) × SU(2) | SU(3) × SU(2) | 12 |
| M51, solo g | E8, dos veces | E6 × SU(3) | E7 × SU(2) | SU(6) × SU(3) × SU(2) | 0 |

- **En M30, M43 y M54 hacen falta los dos primos** para acabar con las dos fuerzas enteras. Con uno solo quedan dentro de otras mayores. Es un hecho de esas cuerdas. No una obligación: con E6 bastaría el orden 4.
- **M43** es la más clara: color y débil salen de bloques distintos.
- M51 lleva además un elemento h y sus fuerzas a nivel 2. La fila es solo de g. El teorema de la sección 2 no la cubre.
- M20 lo hace con orden 3. Parte de bloques SU(6), donde el 3 basta: SU(6) → SU(3) × SU(2) × U(1)².

**Los rivales, partiendo de E8 × E8,** con color y débil en el mismo E8:

| | **6** | 7 | 8 | 12 |
|---|---|---|---|---|
| Elementos con niveles | 4 | 15 | 24 | 420 |
| U(1) en el bloque de las fuerzas | **0** | 1 | 1 | 0 a 3 |
| U(1) en total, mínimo | **0** | 2 | 2 | 1 |
| Cargas sueltas con k_Y = 5/3 | sextos | séptimos | cuartos u octavos | desde mitades |
| ¿Cargas enteras con k_Y = 17/3? | 3 de 4 | todos | todos | 408 de 420 |

- **Lo que pierde el orden 4** (la cuerda de `core-four`): ningún E7 deja color y débil a la vez con orden 4, porque pide 5. Por eso los toma de bloques distintos. Sus tres Q nacen del sector girado, no de una fuerza rota. Paga con cuatro U(1) y k_Y = 17/3.
- **Lo que no gana el 2 × 3.** En hipercarga empata: 17/3 con cargas enteras en todos. En cargas sueltas el 8 y el 12 pueden ser mejores.
- **Regla de las cargas sueltas.** Con k_Y = 5/3 y todo en una misma fuerza madre, la fracción de carga es la fase que la operación pone al bosón que une color y débil. Si esa fase es 1/n, hay cargas en 1/n en los sectores girados.

*No he construido las cuerdas de orden 7, 8 y 12. La tabla dice qué fuerzas y cargas permitirían.*

## 6. Impuesto, observado, deducido

| Paso | Impuesto | Observado | Deducido | Contraejemplo |
|---|---|---|---|---|
| 26 y 10 | bosones solos; supercuerda en un lado | electrones | 24 + 2, 8 + 2 | – |
| 10 → 4 | las frases de B; E8 × E8 o SO(32) sin líneas; las dos fuerzas enteras | color y débil, separadas | **orden 6, 7, 8 o 12; D = 4** | otra red: D = 6 con orden 3 (R11080) |
| Los primos 2 y 3 | ninguna U(1) nueva en sus bloques | – | orden múltiplo de 6 | con U(1): 7 y 8; M20, 3; `core-four`, 4 |
| «Q pide el 2 y el 3» | – | Q siente las dos | **falso tal cual** | SU(5) con orden 2 |

**Qué aporta a la ley.** La versión B ponía «dos primos distintos». Puede ponerse en su lugar: *la operación actúa sobre la supercuerda de D = 10 y separa nuestras dos fuerzas.* El tercer paso queda atado al segundo, con un motivo observable. A cambio cubre menos cuerdas.

## 7. Correcciones y límites

- **Matiz a `core-anyleft`:** «las fuerzas solas no dan D = 4» sigue siendo cierto para una red cualquiera. Con E8 × E8 o SO(32) y las frases de B, sí lo dan.
- **Matiz a la idea del encargo:** el dato que trabaja son las dos fuerzas. El quark solo no añade nada a la deducción.
- «Entera» es una condición fuerte. Si un campo rompe después una fuerza mayor, falla: con orden 2 quedan E7 × SU(2), y el color puede salir luego de la E7.
- Solo nivel 1. Una fuerza que sea la parte común de dos copias, como en M51 o M55, queda fuera.
- E8 × E8 sin líneas de Wilson es un punto especial. Con líneas se llega a las demás redes. No conozco una razón para que la naturaleza esté ahí.
- La lista de giros derechos y la exclusión de la red de D = 6 con orden 6 se citan de `core-replace` y `core-steps`.
- Los niveles se comprueban en el primer sector. La exclusión de los órdenes 2, 3 y 4 en E8 × E8 no los usa. En SO(32) solo hacen falta para el caso con el SU(3) del toro.
- No doy el número neto de Q de ningún caso. Una fase distinta de su inversa permite que sea distinto de cero, no lo garantiza.
- La escalera del rango y la lectura de fuerzas por puntos borrados son teoría de grupos conocida. No presento nada como nuevo ni he buscado antecedentes.
- Ejecutado: `core_quark.py` entero y `ruff` sobre ese archivo. Ni pytest ni Lean. Ninguna lista nueva de cuerdas.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11760 | In E8 x E8 no phase operation of order 2, 3 or 4 leaves both an SU(3) and an SU(2) as whole simple factors: orders 2 and 4 never leave SU(3), order 3 never leaves SU(2) | symbolic, by hand; complete list |
| R11761 | The same holds for Spin(32)/Z2 at orders 2, 3 and 4 | symbolic, by hand; complete list |
| R11762 | Version B on a ten-dimensional heterotic superstring (E8 x E8 or Spin(32)/Z2, torus untouched, no Wilson lines) with colour and weak force left whole at level 1 has right order 6, 7, 8 or 12 and D = 4; no prime is put in | symbolic, from R11760, R11761, R11604 and R11605 |
| R11763 | If the operation creates SU(3) and SU(2) from larger simple groups with no new U(1) in those blocks, its order is a multiple of six, for any starting lattice | symbolic, complete list of marks |
| R11764 | On E8 x E8 with levels right, no new U(1) in those blocks selects two elements at order 6, none at 7 and 8, one at 12; the block of our forces is always exp(2 pi i Y) | symbolic, complete list |
| R11765 | The smallest order that leaves SU(3) and SU(2) whole inside SU(5), SO(10), E6, E7, E8 is 2, 3, 4, 5, 6: rank minus two | symbolic, complete list |
| R11766 | The claim 'a quark doublet needs both primes in the operation' is false: SU(5) gives it at order 2; whole charges only imply a relation of order six between hypercharge and the two centres, present in the order-four string too | symbolic |
| R11767 | In version B the order of the left phases divides the order of the right turn, so the left primes pass to the right; levels ask that M V^2 be even | symbolic |
| R11768 | In M30, M43 and M54 neither the order-2 part nor the order-3 part alone leaves both forces whole | numerical, exact lattices |
| R11769 | With k_Y = 5/3 inside one parent force, loose charges come in units of the phase given to the boson that joins colour and weak force; from one E8: sixths at order 6, sevenths at 7, quarters or eighths at 8, down to halves at 12 | symbolic; complete list |
| R11770 | An E7 needs order five to leave both forces whole, so the order-four string of core-four takes them from different blocks and its quark doublets come from the turned sector | symbolic; the sector read from core-four |
| R11771 | Verdict: the two observed forces, not the quark, can replace 'two different primes' in version B, at the price of fixing the ten-dimensional parent; 2 x 3 is then the shortest case, not the only one | verdict |

R11772 a R11779 quedan libres.

**Mapa.** Ningún modelo cambia de estado.

**Siguiente paso.** Una sola pregunta: ¿qué hace una línea de Wilson a este resultado? Tomar E8 × E8 en D = 6 con orden 3 y una línea del mismo orden, a mano con el dibujo de nueve puntos, y ver si es la línea la que trae el segundo primo o si basta el 3. Si toda línea que separa las dos fuerzas en D = 6 tiene orden par, los dos primos volverían a salir de las fuerzas. La cuerda de M20 en D = 6 (R11080) es el caso de prueba: hay que escribirla desde E8 × E8 y leer el orden de su línea.

## Nota al integrar (30 de diciembre, integración 67)

- Repetido entero: misma salida.
- **CORRECCIÓN (`core-lineas`, R11788).** La primera línea de este informe necesita «y sin líneas de Wilson». Con líneas hay cuerdas de D = 6 con las dos fuerzas enteras. El resultado queda como regla de búsqueda, no como ley.
