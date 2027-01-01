# build-nextlattice: qué red izquierda, y por qué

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
