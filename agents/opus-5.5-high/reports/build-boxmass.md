# build-boxmass: masas en las cuerdas donde las familias son los planos

**Qué se construye.** El patrón de masas completo de las 75 cuerdas de una sola operación: qué producto da cada masa, con cuántos campos neutros, y qué simetría ata a las familias.
**Qué cambia.** Bottom y tau no salen con un solo campo y: salen los dos con la *misma pareja* de campos del cajón 4, a un bucle. Top y charm quedan iguales por una simetría exacta. La cuerda 12 deja de ser la mejor: su d con masa no es ligero.
**Qué es nuevo y qué es comprobación.** Nuevo: la simetría de 72 giros que ata las familias, la pareja común de bottom y tau y su cruce de planos. Comprobación: los contenidos, los dos gemelos y la falta de fuerzas 6.1 de la cuerda 12.

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. Un autor, sin lector. La parte A se subió antes de mirar ninguna cuerda; dos de sus frases han fallado y están corregidas en la parte B.

## Para el propietario, por pasos

**Paso 1. Dónde vive cada partícula.** La operación tiene orden seis, así que la cuerda se cierra de seis maneras: los cajones 0 a 5. Los quarks Q y u y el electrón e están en el cajón 0, uno por cada plano interno. El quark d y el doblete L están en el cajón 4. Una masa es un producto de campos, y solo existe si los cajones suman 0 o un múltiplo de 6.

**Paso 2. Los quarks de arriba.** Q, u y el Higgs están en el cajón 0, y 0 + 0 + 0 = 0. La masa sale sin ayuda. Pero el producto pide un campo de cada plano. El Higgs ocupa el plano 3, y quedan dos posibilidades: Q del plano 1 con u del 2, y Q del 2 con u del 1. Resultado: dos quarks pesados *iguales* y uno sin masa.

**Paso 3. Por qué son iguales.** La operación gira los planos 1 y 2 el mismo ángulo. Hay 72 giros internos que no la alteran, y mezclan esos dos planos como las dos caras de un mismo objeto. Es lo que pasa con el espín arriba y el espín abajo de un electrón: sin un campo magnético, tienen la misma energía. Aquí top y charm pesan lo mismo mientras no haya un campo encendido que señale una dirección entre los planos 1 y 2. Y ese campo solo los separa en una parte |x|², donde x es su tamaño. Con x = 0.3 la diferencia es del orden del 10 %. En la naturaleza el charm pesa unas 300 veces menos.

**Paso 4. Los quarks de abajo.** Ahora hace falta d, del cajón 4. Con el Higgs conjugado suman 0 + 4 + 0 = 4. Faltan 2 para llegar a 6, o 8 para llegar a 12. Un campo del cajón 2 bastaría para los cajones, pero las cargas no cuadran en ninguna de las 75 cuerdas. Sí cuadran con *dos* campos del cajón 4: 4 + 4 + 4 = 12. La masa es entonces y·y', multiplicada por un bucle, 0.0023 por el número de estados que circulan.

**Paso 5. Bottom y tau.** La cuenta es idéntica para e y L. En las 75 cuerdas, cada pareja de campos que da masa a un quark de abajo da masa también a un leptón. Bottom y tau se encienden a la vez, sin elegirlo. Concuerda con que pesen casi lo mismo: 0.0143 y 0.0236 del top a la escala de la cuerda.

**Paso 6. ¿Pueden estar encendidos esos campos?** Sí a primer orden: en los 16 contenidos hay un conjunto grande de neutros que no gasta energía y deja solo nuestras fuerzas y el candado. Falta que el sistema *quiera* ir ahí. En 11 cuerdas hay direcciones con la pareja encendida, energía que baja un poco y sin que se rompa la electricidad por el choque con los campos impares. El margen es menor que el error de nuestra regla, así que no está decidido.

**La frase.** Una sola operación predice top = charm, un tercer quark de arriba mucho más ligero, y bottom y tau juntos. Lo primero contradice los datos. Hace falta una segunda operación, o girar los planos 1 y 2 de manera distinta.

## B. Lo calculado

Programa `scripts/build_boxmass.py`, salida `data/build_boxmass.txt`. Las 75 cuerdas tienen 16 contenidos; se ha calculado una de cada uno.

### B1. La simetría de las familias

Los giros del lado derecho que respetan su red E6 y conmutan con la operación son **72** = 3 × 24 [`numerical`, `turns`]. Los planos 1 y 2 forman un doblete irreducible. También lo es con solo los 8 giros que dejan quieto el plano 3 y conservan el producto de los tres: son los del cuaternión. Actúan solo sobre el lado derecho y conmutan con la operación, así que son simetría de todos los bucles [`heuristic`: argumento, no demostración].

Los tres lugares fijos del cajón 4 se parten en 2 + 1. Se ve en las cuerdas: los estados del cajón 4 salen una o dos veces, nunca tres. En las 75, las familias netas son, contando solo el cajón 4, d: un doblete y dos sueltos; L: dos dobletes y uno suelto. El exceso se descuenta con un anti-d del plano 3 y un doblete de anti-L de los planos 1 y 2, en el cajón 0.

### B2. Tabla de masas, igual en las 75 cuerdas

Aquí x es el tamaño de un neutro del cajón 0, y el de uno del cajón 4, y n el número de estados del bucle. Es el orden más bajo que dejan cargas, cajones y paridad de los dobletes; los coeficientes no están calculados [`numerical` para las cargas, `heuristic` para el tamaño].

| Masa | Producto | Tamaño |
|---|---|---|
| top y charm | Q1 u2 H, Q2 u1 H | 1, iguales; separación relativa x² |
| tercer quark de arriba | Q3 u3 H: las cargas cierran, los giros no | al menos x³ o y³ |
| mezcla del tercero con los gemelos | Q3 u12 H N N N | y³ |
| quarks de abajo, a nivel árbol | Q d H_d N N N, con H_d del cajón 4 | x² y, por la parte de H_d que lleve el Higgs ligero |
| quarks de abajo, a un bucle | Q d H* N N | 0.0023 n y² |
| leptones cargados | como los quarks de abajo, producto a producto | los mismos |

- Cuerdas con el patrón (0; y; y) de la idea de partida: **ninguna de 75**. Con el patrón corregido, el mismo para quarks y leptones: **las 75**. Lo fuerza la operación, no es una coincidencia que medir contra el azar.
- No hay H_d en el cajón 0 en ninguna.
- Para b/t = 0.0143 a un bucle hace falta n y² = 6.2. Con n = 200 sería y = 0.18. Es un número elegido, no una predicción.
- Las parejas que ayudan de verdad necesitan que el d del producto sea ligero. Lo es en **47 cuerdas** (contenidos 11, 13, 26, 27, 75, 95, 96, 131). En las otras 28, entre ellas la **cuerda 12**, el único d del bucle se casa a primer orden con un anti-d y se va.

### B3. El cruce de planos

La pareja que da masa a un quark de los planos 1 y 2 da masa al leptón del plano 3, y al revés [`numerical`, 16 contenidos]. El d de una carga suelta va con un L de carga doble, y al revés. De ahí tres casos, por contracción de dobletes [`heuristic`]:

1. d suelto, Q de los gemelos: un quark con masa, en el plano del top, y un leptón. Es el caso bueno: una sola pareja da un bottom y un tau.
2. d doble, Q de los gemelos: dos quarks de abajo iguales. Strange = bottom: malo.
3. Q del plano 3: el bottom acompaña al quark de arriba ligero, no al top: malo.

La jerarquía entre strange y bottom no la da la operación: depende de qué parejas estén encendidas.

### B4. El charm

En las 75 cuerdas no hay ninguna pareja extra de Q ni de u. El charm no puede cambiar de lugar como el d. Solo bajaría con x del orden de 1 y una cancelación elegida. Queda la segunda operación, o un giro con tres planos distintos, como (1,7,4)/12 de build-threeplanes.

### B5. Neutrinos

L H N tiene el mismo problema de cajones que el bottom, y espero el mismo tamaño [`conjecture`, solo a mano]. Con esa suposición, M_N = (0.0056 × 174 GeV)² / 0.05 eV = 2·10¹⁰ GeV.

### B6. ¿Se encienden los campos?

- D = F = 0 con productos de tres: en los 16 contenidos hay un conjunto con la pareja del bottom, que deja las 8 raíces nuestras y ningún U(1) de más [`numerical`, `vacua`]. F está mirado solo a primer orden.
- Masas por la regla de signos, en unidades de g² M²: tabla por contenido. "Bueno" es el caso 1 de B3 con d ligero. El número es la media de masa² más baja encontrada, con la pareja encendida y sin que caiga ningún escalar impar.

| Contenidos | Cuerdas | Caso bueno, mejor media | Higgs del top | Impares con masa² negativa propia | Fuerzas: falta |
|---|---|---|---|---|---|
| 11, 13, 75, 131 | 11 | -0.0011 a -0.0018 | -0.042 | 4, eléctricos | 2.9 |
| 26, 95 | 18 | +0.0054 | +0.025 | 0 | 0.0 |
| 27, 96 | 18 | +0.0043, +0.0049 | +0.025 | 4, eléctricos | 0.0 |
| 12, 109, 112 | 12 | no hay: el d se casa | -0.025 | 0 | 6.1 |
| 33, 52, 68, 125, 126 | 16 | no hay: el d se casa | -0.042 | 12, eléctricos | 2.9 |

- Sin la condición de no caída, *todos* los escalares impares "eléctricos con candado" tienen alguna dirección neutra que los hace caer, en los contenidos mirados. Romperían la electricidad. Hay que pedir la dirección, no suponerla.
- La media -0.0018 es menor que el error de la regla, del orden de 0.01. No decide el signo.
- En esas direcciones hay unos 37 campos encendidos, también 5 o 6 parejas más: no se ha visto un vacío con solo la pareja buena.

### B7. Fuerzas

A la cuerda 12 la arreglaría una pareja extra de Q: la falta baja de 6.1 a 1.9. En el contenido 11 bajaría de 2.9 a 0.0. Ninguna de las 75 la tiene. Las 36 de los contenidos 26, 27, 95 y 96 cierran ya con 0.0, a cambio de dejar ligeras parejas de carga fraccionaria atadas al candado (1/α = 22.8).

## Qué falló de la parte A

- **A2 y A5:** el producto de un bucle con *un* solo campo del cajón 2 no cierra por cargas en ninguna cuerda. Cierra con dos del cajón 4, y entonces llega también a los planos 1 y 2. La frase "solo Q3" era falsa.
- **A1:** pedí tres planos distintos a los tres U. Basta la paridad del número total de dobletes, porque los del cajón 4 también cuentan. Tras ese cambio la cuerda 12 pasa de cero productos a uno.
- Aguantaron: no hay campos izquierdos en el cajón 2, los 72 giros, el reparto 2 + 1 y el mínimo x² y a nivel árbol.

## Límites

- Órdenes por cargas y paridad, sin coeficientes. Algún producto puede anularse por una regla que no he usado.
- Una cuerda por contenido para B6 (dos para el 13). Las búsquedas se cortan a 150 pasos: las medias son cotas superiores.
- La regla de signos es un bucle aproximado. No hay ningún vacío afirmado.
- Nada dice por qué el Higgs del top es ligero.

## Títulos propuestos para el registro

- R18548 [`numerical`]: en las 75 cuerdas de una operación, 72 giros del lado derecho conmutan con ella y los planos 1 y 2 son un doblete irreducible.
- R18549 [`heuristic`]: top y charm son iguales a todo orden mientras ningún doblete esté encendido; después se separan en x² relativo.
- R18550 [`numerical`]: en las 75, las masas de d y de e cierran por cargas a los mismos órdenes: x² y a nivel árbol, y² a un bucle; nunca con un solo y.
- R18551 [`numerical`]: la misma pareja del cajón 4 da un quark de abajo y un leptón, en grupos de planos opuestos.
- R18552 [`numerical`]: el d de ese producto puede ser ligero en 47 de 75, y no en la cuerda 12.
- R18553 [`numerical`, regla aproximada]: con la pareja buena encendida y sin caídas impares, la media de masa² queda entre -0.002 y +0.005.

## Siguiente paso exacto

Repetir `orders` y la cuenta de giros en las cuerdas del giro (1,7,4)/12 de build-threeplanes, donde los tres planos son distintos. Decide si el charm queda libre de caer y si bottom y tau siguen compartiendo pareja.

---

## A. By hand, written before looking at any string

Fields. The even boxes of the turn h (planes 1/6, 1/6, 2/6) are the string of h² (three equal turns of 1/3, superpartners), of which h³ keeps either the boson or the fermion. In that parent there are only two kinds of left-handed field: **U** (box 0, a three-vector in the planes: fermion (1/2, -1/2, -1/2) and its turns, scalar (1, 0, 0)) and **T** (box 4, fermion (-1/6)³, scalar (1/3)³). Box 2 holds no left-handed field of its own: its scalars are the conjugates of those of box 4. So "one neutral of box 2" is conj(N_T), the other hand.

**A1. Tree level [heuristic].** Products at tree level are holomorphic, and two counts close: number of T = 0 mod 3 (boxes), number of U = 0 mod 3 (turn of the right side alone). Q, u, e are U; d, L are T.
- Q u H_u with H_u a U: three U, closes at first order.
- Q d H_d cannot be first order, and **one** neutral of box 2 does not close it. Least: H_d a U: Q H_d N_U · d N_T N_T, size x y²; H_d a T: Q N_U N_U · d H_d N_T, size x² y.
- e L H_d: word by word the same. So the operation ties bottom and tau to the same order, but that order is x y² or x² y, not y.

**A2. One loop [heuristic].** Without superpartners in the odd boxes, products of both hands appear with 0.0023 times the states. Q d conj(H_u) conj(N_T) closes: U: 1 - 1, T: 1 - 1. This is the box sum of the brief, with a loop in front: 0.0023 n y. But U is a three-vector, and a U and a conj(U) alone close only in the **same plane**: H_u is in plane 3, so only Q3 gets it, and likewise e3.

**A3. Family symmetry [symbolic once checked].** Turning the right side alone by any turn that respects its lattice E6 and commutes with h is a symmetry to all orders of the loop expansion. I expect 72 of them: 3 (the turn h² itself) times the 24 of the smallest complex reflection group of two planes, which contains the eight of the quaternions. Planes 1 and 2 are one **doublet that cannot be split**; plane 3 is alone. The three fixed places of box 4 must part into 2 + 1.
- Q_a u_b H_3 (a, b = 1, 2): only the antisymmetric product: top = charm **exactly** while no doublet is on. With a neutral doublet N of planes 1, 2 on, the two differ by a relative |x|², never by a power.
- Q3 u3 H_3 does not transform as a product must: it needs at least N_a N'_b antisymmetric and a third U: x³ at tree level.

**A4. Twins.** Q1 and Q2 have the same charges and are one doublet. An extra pair of Q or u takes weight from one of them only if the pair's coupling contains a neutral doublet that is on, and only if such pairs exist. Without Q or u pairs the charm cannot fall: a second operation is the way.

**A5. Mixing.** At tree level with H_d in plane 3: Q_a N_b antisymmetric: one of the twins gets the bottom: good. At one loop: Q3, the family **without** up mass at first order: the bottom is then partner of the up quark. The two routes ask for opposite things; the data (V_tb = 1) need x y² > 0.0023 n y.

**A6. Light Higgs.** Where D = F = 0, H_u and conj(H_d) do not mix at tree level. So x y² is further multiplied by the amount of H_d in the light Higgs, made by the loop.

**A7. Neutrinos.** L is T, H_u is U: L H_u nu N...: x y² with nu a U, x² y with nu a T; the same order as the bottom. With 0.0143 × 0.39 = 0.0056 and m = 0.05 eV: M_N = (0.0056 × 174 GeV)² / 0.05 eV = 2·10¹⁰ GeV.

**What would prove this wrong:** a left-handed field in box 2; fewer or more than 72 turns; states of box 4 that do not come as 2 + 1; a product Q d H_d closed by charges with fewer than three T or three U; Q1 or Q2 in the loop product with conj(H_u).
