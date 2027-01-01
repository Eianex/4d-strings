# build-nextlattice: qué red izquierda, y por qué

- **Construido.** La misma operación de orden doce en una red izquierda nueva, D10 × E7 × A5. Sus 11 207 cuerdas limpias con un bloque E7 que se sabe romper. Doce espectros llegan a tres familias con salida y candado; cuatro pasan además las dos últimas condiciones.
- **Qué cambia.** El criterio para elegir la *hipercarga*, más que el bloque. Las lecturas buenas la llevan partida: B − L en el bloque del color y una «T₃ derecha» en otro bloque.
- **Nuevo y comprobación.** Nuevo: por qué un fermión ligero tiene un gemelo escalar de masa² negativa, y cómo se evita. Comprobación: la red, sus clases y las anomalías de SU(n).

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18775 a R18784, solo propuestas. Un autor, sin lector. Programa `scripts/build_nextlattice.py`, salidas `data/build_nextlattice.txt`. La sección A, al final, es la que se subió antes de contar.

## La página

**1. De dónde se parte.** La cuerda tiene una mitad derecha, que fija el espacio y el espín, y una mitad izquierda, que fija las fuerzas. La derecha no se toca: giro (1, 7, 4)/12 y una vuelta entera más. La izquierda es una red de 22 dimensiones, y hay 31 posibles. Se habían contado dos.

**2. Qué faltaba.** A menudo el color y la fuerza débil aparecen dentro de una fuerza mayor, como SU(6). Hay que encender escalares que la rompan, y sus cargas deben compensarse. Por eso hacen falta escalares de *las dos manos*. En el bloque E6, una SU(6) solo los recibe de una mano en el cajón sin girar. En E7 hay sitio para las dos.

**3. La red elegida.** D10 × E7 × A5. E7 para las familias y D10 como sector oculto.

**4. Lo que sale.** De 11 207 cuerdas sin taquión ni gravitino, 963 tienen tres familias netas de color y débil en E7. Son 176 espectros distintos. Con hipercarga de tres familias quedan 52, con salida 22, y con candado 12.

**5. El problema de los gemelos.** Cada fermión ligero suele tener un escalar con las mismas cargas ocultas. Ningún campo neutro los distingue, así que no se le puede subir la masa por separado. En esta red los gemelos traen varias masas² negativas. Eso rompería el color o la electricidad.

**6. De dónde vienen, a mano.** Entre un fermión y un escalar del mismo cajón, la mitad derecha cambia en (½, ½, ½). El giro le da una fase

    (1 + 7 + 4)/24 = 1/2

La mitad izquierda tiene que poner otra media vuelta. La pone un portador de fuerza: el X, de color, débil y carga 5/6, que en la gran unificación convierte quarks en leptones. Por eso el gemelo de un Q no es otro Q. Es un u o un e. Y el de un d es un L.

**7. La salida.** *Si X no está en la red, no hay gemelos.* Se consigue cuando la hipercarga va partida en dos bloques:

    Y = (B − L)/2 + T₃ derecha
    k_Y = 2/3 + 1 = 5/3

La primera parte está en E7, con el color. La segunda está en D10 o en A5. El valor 5/3 es el mismo de la gran unificación, pero sin su portador X entre las raíces. La T₃ es la mitad de una raíz: hay una SU(2) derecha, que el desplazamiento apaga.

**8. Qué significa.** La fuerza débil izquierda y la derecha salen de bloques distintos. Con eso cuatro espectros pasan todas las condiciones escritas de antemano.

**9. Qué no está resuelto.** ¿Se encienden primero los campos neutros? En el mejor de los cuatro hay un *empate*: un grupo neutro baja lo mismo que otros con color o carga débil. En los otros tres, los neutros quedan detrás. La regla de conteo no puede decidir un empate; la masa exacta puede. *No hay un vacío.*

## B. La cuenta

### B1. En orden `numerical`

| paso | quedan |
|---|---:|
| desplazamientos de E7 sueltos o con salida, hasta simetría | 127 |
| clase y nivel | 73 831 066 |
| sin taquión en los cajones 1, 5, 7, 11 | 72 777 |
| sin taquión ni gravitino, todos los cajones: **limpias** | **11 207** |
| con neto tres en E7 | 963 |
| espectros distintos de esas 963 | 176 |
| con hipercarga de tres familias (k_Y ≤ 5/3) | 52 |
| con salida neutra para ella | 22 |
| con candado | **12** |
| sin gemelo de masa² negativa | 5 |
| con top y bottom en la misma Q | **4** |

Cortes de los dos últimos pasos: hay un taquión en 54 485 de las 72 777, y gravitino en 7 085.

### B2. Los doce `numerical`

Masas² de la regla de conteo, en sus unidades. «Primero» es el valor del grupo que se enciende antes; «neutro», el mejor grupo neutro para color, débil e Y. «Gemelos» da cuántos son negativos sin la traza. La última columna cuenta las Q que tienen a la vez producto de top y de bottom a primer orden.

| cuerda | grupo | candado | Y | primero | neutro | gemelos | Q con top y bottom |
|---|---|---|---|---:|---:|---:|---:|
| **24440** | A2² D4² | SO(8)² | partida, D10 | −0,0124 | −0,0103 | ninguno | 1 |
| **18191** | A2² D4² | SO(8)² | partida, D10 | −0,0124 | −0,0103 | ninguno | 1 |
| **26368** | A1 A2² D4² | SO(8)² | partida, D10 | −0,0169 | −0,0169 | ninguno | 1 |
| **18036** | A1³ A2 D3² | SU(4) SU(2)² | partida, A5 | −0,0182 | −0,0065 | ninguno | 5 |
| 17751 | A1⁵ A4 D6 | SU(2)⁴ | partida, A5 | −0,0341 | −0,0312 | ninguno | 0, sin top |
| 17822 | A1⁴ A2 D3 D4 | SU(4) | en E7 | −0,0169 | −0,0169 | 13 de 34 | 0 |
| 17840 | A1² A2 D3² | SU(4)² | en E7 | −0,0189 | −0,0169 | 19 de 30 | 1 |
| 24399 | A1 A2 D3 D4 | SU(4) | en E7 | −0,0208 | −0,0146 | 21 de 35 | 1 |
| 24392 | A1 A2³ D3 D4 | SO(8) SU(4) | en E7 | −0,0229 | −0,0197 | 11 de 32 | 1 |
| 18048 | A1³ A2 D3 D4 | SU(4) | en E7 | −0,0186 | −0,0155 | 22 de 32 | 1 |
| 24401 | A1⁴ A2 D3 D4 | SU(4) | en E7 | −0,0204 | −0,0169 | 9 de 32 | 0 |
| 172 | A1³ A2² D3² | SU(4)² | en E7 | −0,0169 | −0,0169 | 14 de 34 | 0, sin top |

- 24440, 18191 y 26368 admiten también lecturas con Y entera en E7. Las de 24440 y 18191 traen gemelos, y ninguna de las tres cuerdas tiene top con ellas. *Es la misma cuerda con otra hipercarga.*
- En la 172 el primer grupo es solo neutro (dos campos). Pero no tiene top a primer orden.
- En la 17751 hay campos de los cajones impares con masa² negativa, −0,0563. En las otras once son positivos.

### B3. La regla del portador X `symbolic` la ida, `numerical` la correspondencia

- **A mano.** Gemelo y fermión están en el mismo cajón y tienen la misma parte oculta. Su diferencia izquierda es entonces un vector de nuestras cuatro direcciones. Para pasar de Q a u o e, o de d a L, es X = (3, 2) con carga 5/6.
- Su norma es 2/3 + 1/2 + (25/36)/(k_Y/2). Con k_Y = 5/3 vale 2, la de una raíz.
- La fase derecha cambia en 1/2. Por tanto X ha de tener fase 1/2. Si X no está en la red, no hay gemelo de esta clase.
- **Comprobado.** Las 22 lecturas de las 12 cuerdas. En las 11 donde X es raíz, su fase es 6/12 y hay gemelos en 26 a 30 fermiones. En las 11 donde no lo es, no hay ninguno. *Sin excepción.*
- Nueve de esas once llevan Y partida. Las otras dos son de la 26368: Y está entera en E7, pero X no es raíz. Ninguna de las dos tiene top.
- **Lo que no dice.** La regla quita el gemelo que nadie puede separar. No dice que los demás escalares con color tengan masa² positiva.
- No he buscado modos pesados con las cargas de X en los cajones girados. Así que no afirmo nada sobre la vida del protón.

### B4. Las mejores `numerical`

**Primera, 26368.**

- **Grupo.** SU(3) × SU(3) × SU(2) × SO(8) × SO(8) × U(1)⁹. Color en una SU(3) y débil dentro de la otra.
- **Familias.** Q 7 − 4, u 4 − 1, d 10 − 7, L 7 − 4, e 4 − 1. Tres netas de cada una, y parejas.
- **Productos a primer orden.** Top 9, bottom 6, tau 3. Uno de top y uno de bottom son del cajón 0 entero.
- **Escalares de cajones impares.** El menor, +0,0369.
- **Suma de cargas de todos los fermiones.** Cero para las nueve U(1). Es la única de las doce.
- **Primer grupo.** Siete campos en −0,016887. Hay un grupo de seis campos, todos neutros, en el *mismo* valor hasta diez cifras.
- **De dónde viene el empate.** Los dos grupos mezclan solo dos masas², −0,0253 y −0,0042, con pesos 0,6 y 0,4. No son solo los mismos campos girados: hay multipletes distintos en cada uno. La masa exacta puede separarlos.
- **Oculta.** SO(8)², que siente toda carga fraccionaria.

**Segunda, 24440.** SU(3)² × SO(8)² × U(1)¹⁰.

- Q 6 − 3, u 5 − 2, d 9 − 6, L 8 − 5, e 5 − 2. Top 9, bottom 6, tau 5.
- El menor escalar de cajón impar está en +0,0524, el más alto de las doce.
- Primer grupo: 13 campos en −0,0124, de ellos 6 neutros, 4 con electricidad y 3 con color. El mejor grupo neutro está en −0,0103, un 17 % menos.
- La 18191 tiene el mismo grupo y los mismos números. No he comprobado si es la misma física.

La **18036** tiene color y débil ya sueltas, y cinco Q con top y bottom. Pero sus campos neutros quedan lejos: −0,0065 frente a −0,0182.

### B5. Las condiciones escritas en A7

| | resultado |
|---|---|
| 1 a 5 | se cumplen en 12 espectros |
| 6, gemelos | 5 de 12. Se cumple *porque no hay gemelos*, no porque sean positivos |
| 7, top con bottom | 4 de esos 5 |
| apuesta «habrá cuerdas que pasen la 4» | acertada: 22 |
| apuesta «la 6 es la que más cortará» | **fallada**: corta más la hipercarga, de 176 a 52 |

La regla de las dos manos del apartado A2 abrió la puerta de E7, pero no es lo que distingue a las cuatro mejores. Tres rompen SU(3) a SU(2), y la otra no tiene nada que romper. *Ninguna usa el caso SU(6) que motivó la elección.*

### B6. Correcciones

- **A3.** Decía «para toda SU(6) y SU(8)». Hay dos excepciones, las dos en la cuerda 96 de la red E8² E6.
- **A4.** El bloque D7, acabado después: 6798 desplazamientos, 4809 con color y débil, 1220 ya sueltas, ninguna con salida. Igual que D6. El bloque E8 no se acabó.
- Mi primera búsqueda de productos no daba ningún top. Usaba una componente equivocada del antitriplete. Está corregido, y el programa comprueba ahora las dos componentes.

### B7. Controles `numerical`

- Capas, clases y normas de la red, correctas.
- Anomalías cúbicas de las SU(n), cero en 187 cuerdas limpias (4e−12).
- Suma de cajones de todos los productos, múltiplo de 12.

## C. Límites

- El E7 se exige suelto o con salida en el cajón 0. Las cuerdas que necesitan un cajón girado no están contadas.
- Y solo dentro de las U(1), con k_Y ≤ 5/3. Una Y con parte en una SU(2) oculta viva no se ha mirado.
- Seis espectros siguen cortados por el reloj, con 20 segundos cada búsqueda. Pueden esconder alguno más.
- He leído los espectros con neto tres en E7. Las otras 10 244 cuerdas no se han leído.
- Una cuerda por espectro. Dos con el mismo espectro pueden diferir en los productos.
- Masas de la regla de conteo, no exactas. Productos por carga, cajón y vector derecho; no por punto fijo ni por tamaño.
- No he barajado masas ni cargas al azar. No digo que tener cuatro sea raro o frecuente.
- Son elecciones: la operación, la red, V y qué U(1) es Y.

## D. Propuestas de registro

- R18775 `symbolic`: In box 0 the order-three part of the left shift fixes the hand of a scalar; both hands of a 15 of SU(6) need an E7 or E8 block whose companion SU(3) is opened in three phases.
- R18776 `numerical`: Of all order-twelve shifts of one block, D6 and D7 have no box-0 way out to SU(3) x SU(2); E6 has 33 and E7 has 183.
- R18777 `numerical`: The order-twelve operation (1,7,4)/12 on the left lattice D10 x E7 x A5, with the E7 block alone or with a way out, has 11207 strings without tachyon or gravitino, 963 with three net families in E7, in 176 spectra.
- R18778 `numerical`: Twelve of these spectra have a three-family hypercharge with k_Y = 5/3, a neutral way out and a hidden force on every fractional charge (six searches not closed).
- R18779 `symbolic`: The right-moving step between a fermion and a scalar of one box has phase 1/2 under (1,7,4)/12, so a scalar twin of a light fermion needs a left vector of phase 1/2, the carrier (3,2) of charge 5/6.
- R18780 `numerical`: In the 22 readings of the twelve spectra, twins exist exactly in the 11 where that carrier is a root, always with phase 6/12.
- R18781 `numerical`: The hypercharges that give no twins and a first-order top are split as 2/3 in the block of colour and 1 in another block, where the second part is half a root.
- R18782 `numerical`: Four spectra pass all seven conditions written beforehand; in one of them a neutral group of fields ties with the first group by the counting rule, in the other three it comes later.

R18783 y R18784 quedan libres.

## E. Siguiente paso exacto

1. **Masa exacta en el origen de la cuerda 26368**, para los 7 campos del primer grupo y los 6 del grupo neutro. Decide el empate. Es la misma integral que ya se usó con las cuerdas 8, 5 y 6.
2. Si el grupo neutro queda primero: encenderlo con cargas compensadas y ver qué queda de SU(3) × SU(3). Si no, lo mismo con la 24440.
3. **Buscar Y partida en las listas que ya existen** (E8² E6 y E6⁴). Es una cuenta barata: dos tercios en el bloque del color y una unidad en otro. Dice si los gemelos desaparecen también allí.

---


## A. A mano, antes de contar cuerdas en la red elegida

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18775 a R18784, solo propuestas. *Esta sección se sube antes de contar.* Los números de A4 son de un bloque suelto, sin cuerda.

### A1. Las redes posibles `literature` la lista de 24; `symbolic` los cortes

La red izquierda tiene 22 dimensiones y encaja con la E6 de la derecha. Sale de quitar una SU(3) a una de las redes autoduales pares de 24. Quitar una SU(3) a cada bloque deja:

| bloque | queda |
|---|---|
| E8 | E6 |
| E7 | A5 |
| E6 | A2 + A2 |
| Dₙ | Dₙ₋₃ + U(1) |
| Aₙ | Aₙ₋₃ + U(1) |

| red de 24 | redes de 22 |
|---|---|
| E8³ | **E8² E6** (contada en build-threeplanes) |
| E6⁴ | **E6³ A2²** (contada en build-freeweak) |
| D16 E8 | D16 E6; D13 U E8 |
| D10 E7² | **D10 E7 A5**; D7 U E7² |
| A17 E7 | A17 A5; A14 U E7 |
| A11 D7 E6 | A11 D7 A2²; A11 D4 U E6; A8 U D7 E6 |
| A15 D9 | A15 D6 U; A12 U D9 |
| D24; D12²; D8³; D6⁴; D4⁶ | D21 U; D9 U D12; D5 U D8²; A3 U D6³; U² D4⁵ |
| A9² D6; A7² D5²; A5⁴ D4 | dos cada una, todas con U(1) |
| A24; A12²; A8³; A6⁴; A4⁶; A3⁸ | Aₙ₋₃ U y el resto |
| A2¹² | A2¹¹ |
| A1²⁴ y la de Leech | no tienen SU(3) |

Son 31. Siete no llevan U(1) suelta: E8² E6, E6³ A2², D16 E6, D10 E7 A5, A17 A5, A11 D7 A2², A2¹¹.

### A2. Las dos manos: qué las decide `symbolic`

En el cajón 0 los estados son raíces del bloque. Una raíz con fase x/12 (x = 12 r·V) da escalares así:

- x = 1, 4, 7: escalar de una mano;
- x = 11, 8, 5: su conjugado, o sea la otra mano;
- x = 0, 3, 6, 9: ninguno.

Solo cuenta x módulo 3: **la parte de orden tres decide la mano.** Un campo R viene con las dos manos en el cajón 0 cuando unas copias de R tienen x ≡ 1 y otras x ≡ 2.

Para eso tiene que haber *copias*: R repetida en un multiplete de otra fuerza que V rompe.

**El caso de SU(6).** El quince es una raíz solo si el bloque contiene SU(6) × SU(3), donde aparece (15, 3̄) + conjugado.

- E6 = SU(6) × SU(2): sus raíces son (35, 1), (1, 3), (20, 2). *Ningún quince.* En un bloque E6 los quinces solo llegan de los cajones girados. Es el caso de la cuerda 8.
- E7 contiene SU(6) × SU(3), con (15, 3̄) + (15-barra, 3). *Tres copias.*
- E8 contiene SU(6) × SU(3) × SU(2), igual.

Las tres fases suman cero, porque 15 · 15 · 15 es neutro. Para tener las dos manos, una es 1 módulo 3, otra 2 módulo 3 y la tercera 0 módulo 3, pero no 0. Quedan seis casos:

    (11, 4, 9)  (11, 7, 6)  (5, 1, 6)  (5, 4, 3)  (8, 1, 3)  (8, 7, 9)

**La regla: la parte de orden tres de V tiene que abrir en tres fases distintas la SU(3) compañera.** La compañera existe en E7 y E8; en E6 no cabe.

### A3. Cuántas hacen falta `numerical` la igualdad, `symbolic` lo demás

En las listas guardadas, para toda SU(6) y SU(8) con familias netas, los escalares llevan el *mismo número neto* que los fermiones, en valor absoluto. Con tres familias, los escalares traen tres de una mano sin compensar. La red no puede evitarlo. Lo que hace falta es *una pareja más*: cuatro quinces y un quince-barra.

### A4. La regla, comprobada bloque a bloque `numerical`

Todos los desplazamientos de orden doce de un bloque. ¿Se puede pasar de la fuerza grande a SU(3) × SU(2) solo con escalares del cajón 0, neutros para color y débil y con suma de cargas cero?

| bloque | desplazamientos | con color y débil dentro | ya sueltas | con salida | sin salida |
|---|---:|---:|---:|---:|---:|
| E6 | 1791 | 859 | 318 | 33 | 508 |
| D6 | 3906 | 1643 | 800 | **0** | 843 |
| E7 | 1019 | 881 | 68 | **183** | 630 |

- En E6, las 33 son SU(5) o SU(4) × SU(2). *Ninguna SU(6).* Corrige la primera versión de la regla: E6 no está excluido, solo su SU(6).
- En E7 hay 14 con SU(6), y 30 con SU(5).
- En D6, ninguna: las raíces solo dan vectores, y falta el diez con compañera.

### A5. El candado y el espejo `heuristic`

- **Candado.** Conviene otro bloque grande que no toque a las familias. D10 deja hasta una SO(20).
- **Espejo** (build-noswap). Color y débil son imagen uno del otro si hay un elemento que los cambia. Dentro de un bloque E7 con la SU(3) compañera abierta no hay simetría evidente que lo haga. No lo he probado en general.

### A6. La elección

Redes no contadas con un bloque E7 o E8 entero: D13 U E8, D7 U E7², D10 E7 A5, A14 U E7. **Elijo D10 × E7 × A5**, por tres razones escritas antes de contar:

1. tiene E7, el bloque más pequeño con quince de las dos manos;
2. es la única de las cuatro sin U(1) suelta en la red, o sea sin una carga de más que haya que romper;
3. D10 es un sector oculto fuerte.

*La regla no señala una sola: deja cuatro. Las razones 2 y 3 son de conveniencia.*

**Pegamento.** Clases (D10; E7; A5): (0; 0; 2k), (s; 1; 2k), (c; 0; 3 + 2k), (v; 1; 3 + 2k), con k = 0, 1, 2 la clase de la E6 derecha.

### A7. Condiciones de paso, en orden

1. En el bloque E7, color y débil sueltas o con salida en el cajón 0 (A4).
2. Clase y nivel. Sin taquión. Sin gravitino.
3. Neto tres en (3, 2) y seis en 3-barra para color y débil de ese bloque, y una hipercarga con tres familias.
4. Salida con *todos* los escalares, neutra para esa hipercarga, con suma de cargas cero.
5. Candado: toda carga fraccionaria siente una fuerza oculta que la salida no rompe.
6. Gemelos de los fermiones ligeros, positivos sin la traza.
7. Top y bottom en la misma Q.

**Apuesta.** Habrá cuerdas que pasen la 4. La 6 es la que más cortará.
