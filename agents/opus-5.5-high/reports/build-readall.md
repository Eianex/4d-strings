# build-readall: elegir la cuerda por lo que ella misma deja

- **Qué se ha construido:** la lectura de las 9 402 cuerdas limpias en *cualquier* bloque, no solo en el que habíamos fijado, y una cuerda nueva que sale de ahí, **N81**.
- **Qué cambia:** las ocho de antes están cerradas; *N81 pasa a ser la cuerda que mirar*. Y los bloques grandes, SU(5), SU(6) y SO(10), se descartan en esta lista antes de calcular ninguna masa.
- **Nuevo:** en todos los bloques grandes con tres familias, los escalares que podrían romperlos vienen de una sola mano; y N81. **Comprobación:** el programa reencuentra las ocho cuerdas de build-freeweak y la SU(6) de N8.

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18742 a R18749 y R18760 a R18764, solo propuestas. Un autor, sin lector. La sección A se subió antes de contar (139a6ed0) y no se ha tocado; lo que falló de ella está en F.

## Para el propietario, por pasos

**Paso 1. La pregunta.** Teníamos 9 402 cuerdas sanas y nos quedamos con 80, porque daban tres familias en el sitio que *nosotros* habíamos elegido. ¿Y si las tres familias están en otro sitio?

**Paso 2. Cuántas son de verdad.** Muchas se repiten con otro nombre. Distintas hay 1 050.

**Paso 3. Un embudo.**

| se pide, una cosa tras otra | quedan |
|---|---:|
| espectros distintos | 1 050 |
| tres dobletes de quarks netos en algún sitio | 323 |
| que el color y la débil puedan quedar sueltos | 261 |
| carga eléctrica con tres familias exactas | al menos 95 |
| que esa salida no rompa la carga ni el candado | **al menos 51** |

De las 51, ocho son las de siempre y 43 son nuevas.

**Paso 4. Por qué caen las fuerzas grandes.** Una SU(5), una SU(6) o una SO(10) con tres familias es muy bonita. Pero hay que partirla, y para eso hacen falta dos campos que empujen en sentidos contrarios. He mirado los 56 bloques de esta lista. *En los 56 los campos que empujan van todos hacia el mismo lado.* No es mala suerte: la misma asimetría que da tres familias, y no tres más tres opuestas, deja a esos campos sin pareja.

**Paso 5. Quién cae primero.** En 7 de las 51 cae primero algo neutro. Al azar pasaría casi lo mismo. Así que eso no distingue nada.

**Paso 6. Dos pruebas más.** Que ningún escalar con color o carga quede negativo sin remedio, y que los de los cajones impares tampoco. De las 7 queda **una: N81**.

**Paso 7. Cómo es N81.**

- Deja *solo* color, fuerza débil y carga, más fuerzas ocultas.
- Tres familias. Sobran una pareja Q, una u, once d, ocho L y nueve e.
- Hay cargas de un tercio sin color, pero todas sienten una SU(6) oculta que las encierra.
- Con las masas exactas de sus 624 escalares, el primer grupo es neutro: tres campos, −0,0269. No toca nuestras fuerzas, ni la SU(6) oculta, ni los cajones impares.
- El mejor grupo con algo nuestro está en −0,0264. *La ventaja es pequeña,* 0,0005, y no cambia al usar otra malla.

**Paso 8. Su problema.** La carga pesa distinto en N81: a la escala de la cuerda, sen² del ángulo débil vale 1/4, no 3/8. Con las partículas que tiene, las tres fuerzas no se juntan. Fallan por 3 unidades en 1/α, y solo se acercan si las fuerzas se hacen muy intensas.

**Paso 9. Qué decisión permite tomar.** N81 es la primera de esta red cuyo primer grupo es neutro con todas las masas exactas. Vale la pena seguir su caída. Pero si al encender esos tres campos las fuerzas siguen sin juntarse, queda como modelo de vacío, no de nuestro universo.

## A. A mano, antes de contar

**A1. Por qué se puede leer en el origen.** Un campo encendido solo da masa a parejas que juntas son neutras bajo lo que queda. El contenido neto de un bloque que no se rompe es el mismo antes y después. Lo mismo vale para el SU(3) × SU(2) × Y del final si todos los campos encendidos son neutros para él. `symbolic` (build-readafter, A2)

**A2. Qué tiene que cumplir un campo encendido.** Sean a, b las raíces del color, c la de la débil. Su carga p cumple p·a = p·b = p·c = 0 y p·Y = 0. Y las cargas encendidas se compensan: suma de |φ|² p = 0.

**A3. Qué rompe.** Quedan las raíces r con r·p = 0 para todo p encendido. Cada p independiente quita uno al rango. Un bloque tiene salida si existen esos p y lo que queda es justo SU(3) × SU(2).

**A4. La tabla.** Nivel uno: no hay adjuntas, solo representaciones pequeñas. «Neutras» son las componentes sin color ni débil. `symbolic`

| bloque | escalares posibles | componentes neutras | qué hace falta encender | ¿salida? |
|---|---|---|---|---|
| SU(3) × SU(2) | | | nada | **ya está** |
| SU(4) × SU(2) | 4 | el cuarto índice | 4 y su conjugado | **sí** |
| SU(4) × SU(2) × SU(2) | (4,1,2); o (4,1,1) y (1,1,2) | una o dos | (4,1,2) y su conjugado | **sí**, con Y dentro |
| SU(5), Y dentro | 5, 10 | ninguna con Y = 0 | | **no** |
| SU(5) volteada | 10 | la (45) | 10 y 10-barra, con Y en parte fuera | **sí** |
| SU(5), solo 5 | 5 | ninguna | | **no** |
| SU(6) | 6, 15, 20 | 6: índice 6; 15: la (45); 20: la (123) y la (456) | dos direcciones distintas | **sí**, ver A5 |
| SU(6), solo seises | 6 | una | deja SU(5) | **no** |
| SO(10) | 10, 16 | 10: ninguna; 16: dos, ν y e | 16 con ν encendido deja SU(5); con los dos, SU(3) × SU(2) | **sí**, solo con dos dieciséis de carga Y exterior distinta |
| SU(3)³ | (1,3,3̄) | tres | dos de ellas | **sí** |
| E6 | 27 | tres | dos de ellas | **sí** |

**A5. SU(6) se equilibra sola.** Las tres componentes neutras, (45) del 15, (6) del 6 y (123) del 20, suman cero:

    (e4 + e5) + e6 + (e1 + e2 + e3) = 0

Un 15, un 6 y un 20 encendidos por igual dejan SU(3) × SU(2) sin necesitar conjugados. Es un producto 15 · 6 · 20 permitido por SU(6): si existe a primer orden en la cuerda, sube la energía.

**A6. Dónde vive Y.** El rango lo dice. SU(5) volteada, SU(6) y SO(10) se quedan sin sitio para Y dentro: necesitan una carga de fuera, sea U(1) o T₃ de otra SU(2). Todo bloque simple con salida es *volteado*. Solo SU(4) × SU(2) × SU(2), SU(3)³ y E6 llevan Y dentro.

**A7. El límite de la lista.** Las 9 402 no son todas las cuerdas limpias de la red. Se construyeron con *un bloque E6 que deja exactamente SU(3) × SU(2)*: 36 de sus desplazamientos. El filtro antiguo está también ahí. Leer las 9 402 quita la condición «tres familias en ese bloque», no la otra.

**A8. Condiciones de paso**, en orden:

1. Tres familias netas exactas para algún SU(3) × SU(2) × Y, en cualquier bloque o pareja, con k_Y ≤ 5.
2. Salida: escalares neutros para ese SU(3) × SU(2) × Y, con suma de cargas cero, que dejan SU(3) y SU(2) sueltas.
3. Toda carga fraccionaria siente una fuerza oculta que la salida no rompe.
4. El primer grupo, con la regla, es neutro para ese SU(3) × SU(2) × Y.
5. Gemelos escalares de los fermiones ligeros: masa² positiva sin la traza.
6. Top con bottom en la misma Q.

Después de la 4, comparar con las masas repartidas al azar entre los mismos campos.

**A9. Predicción, `heuristic`.** La mayoría de las lecturas nuevas serán SU(6) o SU(5) volteadas, y pocas tendrán los 10 o 15 con conjugado. Espero menos de 20 espectros nuevos con las tres primeras, y que la condición 4 no distinga del azar. La 5 es la que más cortará.

**Controles que pueden tumbar el programa.** Tiene que encontrar la lectura conocida en las 8 cuerdas de build-freeweak, y la SU(6) de N8, N5 y N6.

## B. El recuento `numerical`

`clean`: 98 186 supervivientes; 65 528 con taquión, 23 256 con gravitino, **9 402 limpias**, como en build-freeweak. Espectros sin nombres de bloques: 1 869; al identificar t con t⁷, **1 050**. Dos cuerdas con el mismo espectro se cuentan como una; no está probado que lo sean.

Sitios con tres (3,2) netos, por espectros:

| sitio | con neto tres | con salida |
|---|---:|---:|
| SU(3) × SU(2) | 248 | 248 |
| SU(4) × SU(2) | 61 | 10 |
| SU(3) × SU(3) | 7 | 5 |
| SU(5) | 16 | **0** |
| SU(5) × SU(2) | 4 | 4 |
| SU(6) | 18 | **0** |
| SU(6) × SU(2) | 16 | 3 |
| SO(10) | 10 | **0** |

«Salida»: escalares ordinarios neutros para ese SU(3) × SU(2), leídos de la lista, con suma de cargas cero, que dejan las dos fuerzas sueltas. Es la condición de las dos manos de build-sixsplit, y se pone antes que las masas.

**La carga.** Búsqueda por ramas de todas las Y con k_Y ≤ 3. Y puede llevar parte dentro del mismo bloque y, en 246 espectros, T₃ de una SU(2) oculta. *Se cortó por tiempo en 150 espectros:* los 95 y los 51 son cotas de abajo. En los 51 hay 64 lecturas.

| k_Y | 5/3 | 2 | 7/3 | 8/3 | 3 |
|---|---:|---:|---:|---:|---:|
| espectros, contando los sitios | 14 | 4 | 3 | 25 | 8 |

**Candado.** Toda carga fraccionaria siente una fuerza oculta que la salida respeta. No se ha comprobado que los confinados tengan siempre carga entera.

**Un aviso útil para build_readafter.py.** Mi primera versión perdía la carga conocida en las ocho cuerdas. La causa: guardaba los pesos redondeados a cinco cifras y luego sumaba más de veinte productos. Con los valores exactos y el redondeo solo para comparar, las encuentra todas. *No he mirado si es el mismo fallo allí.*

## C. Los rompedores tienen una sola mano

**C1. El dato.** `numerical`, todos los bloques enteros SU(5), SU(6) y SO(10) con neto tres. (fermiones, escalares) de una mano y de la otra:

| bloque | cuántos | campo que lo rompe | una mano | la otra |
|---|---:|---|---|---|
| SO(10) | 10 | 16 | (3, 3) | **(0, 0)** |
| SU(5) | 16 | 10 | (5 o 6, 0 o 1) | (2 o 3, **0**) |
| SU(6) | 30 | 15 | (1 a 6, 0 a 3) | (0 o 1, **0**) |

Ninguna excepción. En SO(10) el reparto es 3 + 3 = 6.

**C2. Por qué.** `heuristic` La cuerda madre, t², tiene supercompañeras. Cada multiplete suyo da, en los cajones pares, fermión o escalar según el signo que le ponga t. Si la madre tiene un campo de una sola mano seis veces, t reparte los seis: tres fermiones son las familias y tres escalares quedan *con la misma mano*. Para tener las dos manos hace falta que la madre traiga parejas de más.

**C3. Los impares.** En tres sitios SU(5) y en 12 de los 19 SU(6) × SU(2) cerrados, los escalares de los cajones impares sí permitirían la salida. Su potencial no es el de D y aquí no se han usado. *Es la puerta que queda abierta.*

## D. Las condiciones que siguen

**D1. El primer grupo,** con la regla de orden doce y programa entero cerrado: neutro en 9 de 64 lecturas, 7 espectros. Con las masas repartidas al azar entre los multipletes, tres veces cada una: 22 de 192. Un 14 % contra un 11 %: *sin preferencia*. `numerical`, con la regla.

**D2. Los gemelos, en general.** Cuando k_Y no es 5/3, los fermiones ligeros no tienen el gemelo de build-vac24: no hay una SU(5) que los una. Lo que queda es más simple. *Un escalar cargado sin otro de cargas contrarias no puede recibir masa de ningún producto.* `symbolic`, con D = F = 0. Su signo es del lazo. Cuento esos escalares y su masa² sin la traza: fuerzas + productos + impares.

**D3. De las 9 lecturas con el neutro delante:**

| condición | pasan |
|---|---:|
| ningún escalar impar nuestro negativo | 1 |
| y los cargados sin pareja, por encima de −4 unidades (el error de la regla) | **1: N81** |

De las otras 55 lecturas, 6 pasan esas dos condiciones con holgura y 9 dentro del error, pero cae primero algo nuestro. Casi todas tienen k_Y = 3 y candado SU(6).

**D4. La regla de familias cruzadas** no se ha aplicado: está escrita para la SU(5) de k_Y = 5/3.

## E. N81

Etiquetas (327, 48, 496, 32, 43). Fuerzas ocultas: SU(6), SU(3), SU(2) y varias U(1). Y no tiene parte en ninguna fuerza no abeliana.

**E1. Productos de primer orden** `numerical`: dos Q · u · H_u y dos Q · d · H_d, cada pareja en la misma Q (cajón 8). Para leptones, ninguno. Las otras dos Q nacen en el cajón 0. Así que top y bottom pueden ir juntos, pero de entrada hay *dos* quarks pesados, no uno.

**E2. Masas exactas** de los 624 escalares, un lazo, origen, con la malla por defecto de build_exact24.py y otra de 12 × 12 con corte 2,0 para los campos que deciden; columna «pole» 3 como mucho. `numerical`

| grupo de carga total cero | primera malla | segunda |
|---|---:|---:|
| tres neutros (161, 166 y 170, cajón 4) | **−0,0269** | **−0,0287** |
| el mejor con un quinto de peso en campos nuestros | −0,0264 | −0,0283 |

- El programa entero cierra: valor y cota iguales. La segunda malla solo recalcula estos dos grupos.
- La diferencia, 0,0005, queda *por debajo del listón de 0,002* de build-exact24. Según ese listón, sin decidir. A favor: el grupo rival es neutro en sus cuatro quintas partes, y el campo suelto más bajo también es neutro (−0,0527 contra −0,0365 del primer doblete débil).
- Con la regla ganaba otro grupo neutro, con un rival con color a 0,0017. Con masas exactas esos dos empatan (−0,0164). La regla acertó en el tipo, no en el grupo.

**E3. Lo que deja** `numerical`: las cinco fuerzas no abelianas enteras, dos U(1) menos. Las 114 cargas fraccionarias siguen bajo la SU(6). Los impares no notan el grupo (pendiente cero). Los nuestros empiezan en +0,0084; hay neutros impares en −0,015, que caerían después.

**E4. Lo que falta.**

- *Escalares nuestros negativos en el origen:* con color, −0,029; eléctricos, −0,032; débiles, −0,037. Si el reajuste de las U(1) los levanta es el cálculo de build-vac34, sin hacer aquí.
- *Las fuerzas.* k_Y = 3 y sen² = 1/4. Un lazo, con todas las parejas libres por encima de 1 TeV: desacuerdo mínimo ± 3,0 en 1/α, con 1/α = 5,6. No se juntan.

## F. Qué se cumplió de A

| de A | resultado |
|---|---|
| A4, bloques grandes solo volteados y con las dos manos | se cumple; ninguno de la lista las tiene |
| A9, «SU(6) o SU(5) volteadas serán la mayoría» | **falla**: casi todas son SU(3) × SU(2) ya sueltas |
| A9, «menos de 20 espectros nuevos» | **falla**: al menos 43 |
| A9, «la condición 4 no distingue del azar» | acierto |
| A9, «la 5 es la que más cortará» | a medias: cortan más los impares |
| A8, k_Y ≤ 5 | reducido a k_Y ≤ 3 por tiempo |

## G. Límites

- La lista de 9 402 exige que un bloque E6 deje justo SU(3) × SU(2). *No son todas las cuerdas limpias de la red.*
- Búsqueda de Y cortada en 150 espectros y limitada a k_Y ≤ 3. Con T₃ de una SU(2) oculta, solo mirada en 246.
- N81 no se eligió por diseño: es una entre 51.
- Solo escalares ordinarios como rompedores.
- En E8 × E8 × E6 no hay un número comparable: las 115 se contaron después de pedir el sitio y las tres familias. No se ha lanzado nada allí.
- De las 32 frases, N81 rompe la de sen² = 3/8 a la escala de la cuerda.

## H. Títulos propuestos para el registro

- **R18742** `numerical`: las 9 402 cuerdas limpias dan 1 050 espectros distintos; 323 tienen un SU(3) × SU(2) con tres (3,2) netos.
- **R18743** `numerical`: en esa lista, ningún bloque entero SU(5), SU(6) o SO(10) con neto tres tiene escalares ordinarios 10, 15 o 16 de las dos manos.
- **R18744** `heuristic`: si la madre tiene seis campos de una mano, tres familias implican tres escalares de la misma mano.
- **R18745** `numerical`: al menos 51 espectros tienen tres familias exactas con k_Y ≤ 3, salida y candado; 43 no estaban en build-freeweak.
- **R18746** `numerical`: por la regla, el primer grupo es neutro en 9 de 64 lecturas; al azar, en 22 de 192.
- **R18747** `symbolic`: un escalar cargado sin otro de cargas contrarias no recibe masa de ningún producto con D = F = 0.
- **R18748** `numerical`: en N81, con las 624 masas exactas, el primer grupo son tres neutros, −0,0269 contra −0,0264; deja enteras nuestras fuerzas y el candado.
- **R18749** `numerical`: N81 tiene k_Y = 3 y sus fuerzas no se cruzan a un lazo, ± 3,0 en 1/α.

R18760 a R18764 quedan libres.

**Líneas para el mapa:** N81, *candidata*: primer grupo neutro con masas exactas; fuerzas sin juntar. Bloques SU(5), SU(6) y SO(10) de la red nueva, *cerrados* con escalares ordinarios.

## I. Paso siguiente

En N81, `reach` y `well` de build_vac34.py con los tres neutros encendidos: ¿suben por encima de cero el escalar con color (−0,029) y el eléctrico (−0,032)? Si no suben, N81 se cierra como N34. Son minutos, porque las 624 masas ya están.

Programas: `scripts/build_readall.py`, `build_readall_hands.py`, `build_readall_lock.py`. Salidas: `data/build_readall.txt`.
