# build-m72vac: un solo tamaño x para lo que pesa y lo que queda ligero

**Qué se ha construido:** una cuenta barata que dice, antes de buscar un vacío, si un solo tamaño x puede servir a toda la materia de una cuerda; y el programa de vacío con signos para la mejor cuerda guardada.
**Qué cambia:** ninguna cuerda guardada de las listas miradas merece hoy la próxima búsqueda de vacío. La próxima se elige por dos rasgos: tres familias protegidas por una regla propia y muy pocas cargas sueltas (unas siete parejas, no 45).
**Qué es nuevo y qué es comprobación:** nuevo, una cuerda cuyas propias reglas mantienen ligeras justo las parejas que las fuerzas piden ligeras. Comprobación: M72 falla por la causa que ya halló build-m72, vista por otro camino.

IDs R18041 a R18049 y R18090 a R18099. Nada de esto prueba 26 → 10 → 4: se parte ya de cuerdas con cuatro dimensiones.

## 1. La idea, por pasos

**Paso 1. Todo cuelga de un número.** En estas cuerdas hay campos neutros que toman un valor en el vacío. Llamo x a ese valor, medido en la escala de la cuerda, M = 5 · 10¹⁷ GeV. Una pareja de partículas gana masa al chocar con esos campos. Si basta un campo, pesa M · x. Si hacen falta dos, M · x². Si hacen falta tres, M · x³, y así.

**Paso 2. Hay dos peticiones opuestas.** Las tres fuerzas deben valer lo mismo en la escala de la cuerda. Para eso, las partículas con carga eléctrica suelta (sin color ni fuerza débil) deben pesar mucho, y algunas con color o fuerza débil deben quedar ligeras. Un x grande hace pesado lo primero. Un x pequeño deja ligero lo segundo. *M72 muere ahí:* pide 0,5 para una cosa y 0,013 para la otra.

**Paso 3. La salida es una prohibición.** Si una ley de conservación prohíbe la masa de ciertas parejas, quedan ligeras para cualquier x. Entonces x puede ser cómodo para el resto.

**Paso 4. Una cuerda guardada hace justo eso.** Al encender sus campos neutros quedan intactas tres leyes de conservación de más, parecidas a la carga eléctrica. Las familias sienten dos. Con esas dos cargas, la materia ligera se ordena en **tres copias completas de la familia de 27 partículas del grupo E6**, el grupo que hace de abuelo del Modelo Estándar en muchas teorías. Las mismas leyes prohíben la masa de tres parejas de tripletes y tres de Higgs. Nadie lo impuso: sale de los números de la cuerda.

**Paso 5. Aun así falla, y se sabe por qué.** Quedan 45 parejas de carga suelta (39 de carga eléctrica 1/3 y 6 de carga 2/3). Empujan la fuerza de la hipercarga y las tres fuerzas no se juntan. El fallo es de 4 unidades de 1/α, y de 2,4 en el mejor caso; el margen era 0,5.

**Paso 6. Qué le falta.** Repetí la cuenta borrando a mano esas 45 parejas y dejando el resto igual. *El fallo baja a 0,19 con x = 0,03.* Con la mitad, y a un campo cada una, sale 1,15. Así que el esqueleto de tres familias protegidas es bueno, y lo que sobra es la carga suelta. Ese es el rasgo que hay que pedir a la próxima cuerda.

## 2. Márgenes, escritos y subidos antes de contar

**Qué se construye:** la elección de una cuerda en la que un solo tamaño x sirva a la vez para lo que debe pesar y para lo que debe quedar ligero. **Qué cambia:** qué cuerda recibe la próxima búsqueda de vacío.

Una masa hecha con n campos vale M · xⁿ, con M = 5 · 10¹⁷ GeV. Cada campo cuesta ln(1/x) en la escala.

- **(a) Lo que debe pesar:** parejas sin color ni fuerza débil, con carga eléctrica (1/2, 1, u otra). Solo suben la hipercarga, así que estorban. A cada una le doy su menor número de campos, con todos los neutros que permite D = 0 encendidos. *Es el caso más favorable.*
- **(b) Lo que conviene ligero:** parejas con color o con fuerza débil. Su masa queda libre entre m y la que da su menor número de campos.
- **(c) Pasa** si existe un x con fallo de las tres fuerzas menor de 0,5 y si lo ligero no tiene que esperar a más de seis campos. Para bajar de M a 10¹⁰ GeV, unos 17 en logaritmo, seis campos piden x de 0,06 o menos.
- **Muere** si el fallo es mayor de 0,5 para todo x de 0,06 o menos.
- **Entre medias** (pasa solo con x mayor): se dice el x y los campos de espera; no se busca vacío.

*Cuenta a mano.* N parejas de carga 1/2 que esperan n campos empujan 1/α de la hipercarga, dividida por k_Y, en N · n · ln(1/x) ÷ (4π k_Y). Con x = 0,06 y k_Y = 13/6 eso es 0,10 · N · n. **Con margen de 0,5 y sin nada que compense, caben unas cinco parejas con un campo.** Lo compensa lo ligero con color y fuerza débil, que sube las otras dos. Espero que caiga toda cuerda con más de unas 15.

Límites puestos ya: solo cuerdas guardadas; ν = 1 por campo; un lazo; sin umbrales. (29,90,254,0,445) es de build-lepton y no entra.

## 3. La cuenta sobre las cuerdas guardadas

Estado: *numerical* (código), con una fórmula de fuerzas a un lazo y un freno *heuristic*. Fallo = la mayor diferencia de las tres fuerzas, en unidades de 1/α. "Con espera" quiere decir que ninguna pareja ligera necesita más de seis campos. Aquí lo ligero tiene masa libre, que es el caso favorable.

| Cuerda | cargas sueltas | fallo con x = 0,06 | con x = 0,3 | mejor con espera | sale |
|---|---|---|---|---|---|
| M72 | 43 de carga 1/2 | 5,7 | 2,5 | 5,4 | no |
| M71 y su gemela | 24 de carga 1/2 y 2 de carga 1 | 3,2 | 0,0 | 2,1 | no |
| fuerza pura, k_Y 3 (31,0,197,101,6) | 38 de 1/2 y 3 de 1 | 9,0 | 5,5 | 7,7 | no |
| fuerza pura (29,37,238,0,874) | 59 de 1/3, 4 de 2/3, 2 de 1 | 5,5 | 1,8 | 5,0 | no |
| fuerza pura (29,90,111,6,433) | 29 de 1/2 | 5,0 | 2,9 | 5,0 | no |
| fuerza pura (39,39,358,6,668) | 59 de 1/2 y 4 de 1 | 4,0 | 0,0 | 2,7 | no |
| cuatro contenidos SO(8) de build-nine31 | muchas nunca pesan, por cargas | – | – | 2,4 o más | no |
| **(69,31,24,2,3)** de build-nine31, SU(5) oculto | 39 de carga 1/3 y 6 de 2/3 | **0,0** | 0,0 | **0,0** | pasa solo aquí |
| M73 | – | – | – | – | dos tops iguales: solo se anota |

- Las de fuerza pura con k_Y entre 3,2 y 3,7 fallan por 9 a 19 con x = 0,06.
- En (18,0,26,15,104,3) con k_Y 2,11, D = 0 no deja encender ningún campo: fuera.
- (29,90,254,0,445) está en una de las listas y la máquina la contó también: 3,8 con x = 0,06, 1,3 con 0,3 y 3,6 con espera. Es de build-lepton; paso el dato y no sigo.
- **M71:** sin espera pasa desde x = 0,3, pero entonces lo ligero tendría que esperar a más de seis campos.
- *Mi cuenta a mano era mala para k_Y = 5/3.* Ahí caben hasta 43 parejas si lo demás se pone donde se quiera. Con k_Y = 13/6 caben unas 20 con x = 0,06.

## 4. La cuerda con tres familias protegidas

Lugar (69,31,24,2,3) de la madre (13,26,31), y siete lugares equivalentes. Estado: *symbolic* en las cargas, *numerical* en los rangos.

1. Tres Q, tres u y tres e, sin copias de más. Un solo top a primer orden: el doblete 17 con dos u y un Higgs para cada una.
2. D = 0 admite 49 de los 57 campos neutros encendidos. Rompen once direcciones y dejan **tres U(1) enteras**, sin anomalía (traza 0).
3. Cargas bajo esas tres, por familia:

| Partículas (tres de cada) | cargas |
|---|---|
| Q, u, e | (−0,250, −0,090, 0,251) |
| primer juego de d y L | (0,074, −0,405, −0,338) |
| segundo juego de d y L | (0,176, 0,495, 0,087) |
| tripletes D y Higgs de arriba | (0,500, 0,180, −0,501) |
| neutros | (−0,675, −0,675, 0,414) y (−0,574, 0,224, 0,839) |

   Las tres primeras filas suman cero, y la cuarta es menos dos veces la primera. Es la tabla del 27 de E6. Uno de los dos juegos de d y L son los quarks y leptones; el otro, los compañeros de los tripletes D y los Higgs de abajo. *Cuál es cuál no lo fijan estas cargas.* Las tres columnas dependen solo de dos cargas independientes; la tercera U(1) la sienten 210 campos sueltos u ocultos.
4. Quedan prohibidas a todo orden, mientras esas U(1) sigan enteras, las masas de **tres parejas de tripletes y tres de Higgs**. Una de las tres es el Higgs ligero.
5. La fuerza oculta es SU(5) con cinco parejas 5 + 5̄, y todas ganan masa (con 1, 1, 3, 4 y 4 campos).

**Cuenta estricta**, sin nada libre: cada pareja con su menor número de campos y las prohibidas a la escala de los supercompañeros. Fallo de 4,5 con x = 0,03, 4,0 con 0,1 y 3,8 con 0,2. *No pasa para ningún x.* El 0,0 de la tabla pedía masas que la cuerda no da: siete parejas con color y sin hipercarga y ocho dobletes débiles pesan ya con uno o dos campos.

## 5. El programa con signos

W exacta hasta cuatro campos: 142 productos. Diez rotaciones ocultas la dejan igual en 276 productos, con cambio 0,0. El programa enciende el mayor número de campos con D = 0, pide masa a las 45 parejas sueltas y prohíbe los conjuntos en que F = 0 obliga a un cero. Son condiciones necesarias, no un vacío resuelto.

| Qué se pide | resultado | fallo |
|---|---|---|
| nada más | 49 campos, sin choque de signos | 3,8 a 4,5 |
| lo coloreado espera a dos campos | 45 campos, sin choque tras 12 reglas | 3,8 a 4,3 |
| lo débil espera a dos campos | **imposible por los signos**; por cargas sí hay, con 45 | 3,5 a 4,9 por cargas |
| lo coloreado y lo débil esperan, con las 45 sueltas en cuatro campos | imposible por cargas | – |
| lo mismo, con dos sueltas esperando a cinco campos | 39 campos, sin choque tras 16 reglas | 2,9 |
| lo mismo, sin mirar signos | 43 campos, con dos choques | **2,4** |
| esperar aún más | 29 o 30 campos, dos U(1) más enteras | 3,6 a 6 |

**Los signos no matan esta cuerda; la matan las fuerzas.** El mejor conjunto que respeta los signos falla por 2,9.

**El bottom.** El doblete del top se une a un d y a un Higgs de abajo con un solo valor (Higgs 279, 280, 286 o 287). Los otros dos dobletes también, con uno. *Hay empate:* ninguna regla pone el bottom junto al top. En el conjunto de 39 campos es peor: el doblete del top pide tres valores y los otros dos, uno. Cargas solo.

**Qué la haría pasar** (*numerical*, borrando materia a mano; no es una cuerda):

| Cambio, con todo encendido | mejor fallo |
|---|---|
| ninguno | 3,8 |
| una pareja de Higgs más protegida | 4,6 |
| una pareja de tripletes menos | 4,2 |
| las 45 sueltas, todas con un campo | 2,5 |
| la mitad de sueltas, con un campo | 1,15 |
| **ninguna suelta** | **0,19 con x = 0,03; 0,30 con 0,05** |

Yo esperaba que bastase otra pareja de Higgs protegida. *Era falso.* Interpolando, el margen de 0,5 deja unas siete parejas sueltas de un campo. Con x = 0,03 la escala de los supercompañeros sale cerca de 10⁷ GeV en esa cuenta.

## 6. M72: hasta dónde llegó

M72 está aparcada por las fuerzas (build-m72). No busco ya su vacío. Queda esto:

1. **W exacta hasta cuatro campos neutros** (*numerical*, con la regla de build-rule6 y las integrales cerradas de cuatro campos): 507 productos. Dos comprobaciones: el número no depende del orden de los campos, y las ocho rotaciones ocultas que mueven campos neutros dejan W igual, en 886 productos.
2. **Corrección a build-m1p76.** Allí propuse como Higgs de abajo el 76, el 28 o el 29. *No sirven con una paridad de orden dos:* en las ocho paridades exactas esos tres son leptones. Solo miré cargas, sin paridad.
3. **Con la paridad de más campos** (84 neutros) hay otra salida. Con el Higgs de abajo 124, 125, 128 o 129 y el quark d 12, el doblete del top se une con un valor y el tercer doblete con dos. *El bottom iría con el top.* Por cargas; F = 0 no resuelto.
4. **El precio de un solo tamaño x** (*numerical*, un lazo): con los tripletes esperando a cuatro campos y las parejas de carga 1/2 a uno, las fuerzas fallan por 5,7 o más para x entre 0,003 y 0,03. Es la misma causa que halló build-m72, por otro camino.
5. **¿Una U(1) que proteja los siete tripletes y deje pesar las 43 parejas de carga 1/2 y la u?** Búsqueda completa empezada; el reloj acabó antes. *Sin decidir.*

## 7. Límites

- *Añadido tras build-count74:* el contador del giro (1,1,2)/6 no usa la regla del momento derecho. Algunos números de campos pueden ser mayores que los escritos, y con ellos los fallos.
- Un valor igual para todos los campos, coeficiente 1 en cada masa, un lazo, sin umbrales. El freno es una estimación con un factor de 1/5 a 5.
- El x no se eligió ni se dedujo. En estas cuerdas D = 0 tiene fuente y lo fija; a ojo daría 0,1 o 0,2 (*heuristic*), peor que 0,03.
- Los signos se miran hasta cuatro campos.
- **El protón está abierto y es un peligro claro.** Los tripletes D quedan ligeros. Estas U(1) permiten Q Q D y u e D, porque (−0,250) + (−0,250) + 0,500 = 0, y lo mismo en las otras dos cargas. *La regla que protege su masa no protege al protón.* Hace falta otra. No he mirado si la cuerda da además esos términos.
- Las dos U(1) de las familias tienen que romperse cerca de la escala de los supercompañeros para dar masa a esas parejas. No está construido.
- Solo entran las cuerdas de build-pure8, build-pure53 y build-nine31, y M71. "Ninguna pasa" no dice nada de otras.
- Los siete pares con color y sin hipercarga llevarían carga eléctrica fraccionaria en estados sin color.

## 8. Títulos propuestos para el registro

- **R18041** (*numerical*) Con k_Y 13/6 y x = 0,06, un solo tamaño admite unas 20 parejas de carga 1/2 de un campo; con k_Y 5/3, 43. Condicionado a masas libres de lo ligero.
- **R18042** (*numerical*) Ninguna cuerda de fuerza pura y un top de build-pure8 y build-pure53, ni M71, pasa la cuenta de un solo tamaño con espera de seis campos.
- **R18043** (*symbolic*) El lugar (69,31,24,2,3) conserva tres U(1) con 49 campos encendidos, y su materia visible sin las sueltas son tres 27 completos de E6 bajo dos de ellas.
- **R18044** (*symbolic*) Esas U(1) prohíben a todo orden la masa de tres parejas de tripletes y tres de Higgs.
- **R18045** (*numerical*) La cuenta estricta de ese lugar falla por 3,8 o más con todo encendido, y por 2,4 o más en los conjuntos probados.
- **R18046** (*numerical*) Su W exacta hasta cuatro campos tiene 142 productos y pasa diez rotaciones ocultas.
- **R18047** (*numerical*) Los signos permiten masa a las 45 parejas sueltas con 49 campos, y prohíben que lo débil espere a dos campos.
- **R18048** (*numerical*) Sin las cargas sueltas la misma cuenta falla solo por 0,19 con x = 0,03.
- **R18049** (*numerical*) M72: W exacta de 507 productos; corrección: los Higgs de abajo 76, 28 y 29 son leptones en sus ocho paridades exactas de orden dos.
- R18090 a R18099: libres.

## 9. Archivos y siguiente paso

Código: `scripts/build_onesize.py`, `scripts/build_signs.py`, `scripts/build_threes.py`, `scripts/build_m72vac.py`. Salidas: `data/build_onesize.txt`, `data/build_signs.txt`, `data/build_m72vac.txt`.

**Siguiente paso exacto.** En las listas ya guardadas, contar dos números por lugar: cuántas familias quedan protegidas por U(1) enteras con D = 0, y cuántas parejas sueltas hay. Seguir solo con las que den tres y siete o menos. Si no hay ninguna, pedir a mano una línea o un giro cuyo sector no lleve cargas sueltas. No he hecho ninguna de las dos cosas.
