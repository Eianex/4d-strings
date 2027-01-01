1. **Qué se ha construido.** El enlace entre los neutros que caen primero y nuestros Higgs, en las 203 cuerdas distintas del fichero. Y las masas exactas completas de dos cuerdas nuevas, **la 35** y la 74.
2. **Qué cambia.** La 35 es la primera que encuentro en que, con color y Higgs negativos en el origen, *todo lo que falla se reduce a una sola suma de tres masas²*, −0,033. Ningún reajuste de cargas la cambia, y un producto con neutros la compensa a una caída de 0,26 a 0,30. En ella solo hay una pareja de Higgs negativa. Las 8 de la red nueva quedan cerradas para esta vía, se reajuste lo que se reajuste.
3. **Nuevo:** la suma que no cambia, las tablas exactas de la 35 y la 74, y que en la 35 los neutros pueden romper SU(4) hasta el color. **Comprobación:** la parte A se subió antes de contar; masas repartidas al azar; dos mallas. **Sin lograr:** un punto en reposo.

# build-higgslift: ¿puede la caída pesar los Higgs que sobran?

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18707 a R18709 y R18725 a R18734, solo propuestas. Un autor, sin lector. Datos: `data/build_higgslift.txt`. Código: `scripts/build_higgslift.py` y `scripts/higgslift35/`. *La sección A se subió antes de contar y no se ha tocado.*

## Para el propietario, por pasos

**Paso 1. El problema.** En nuestras cuerdas, varios Higgs empiezan con masa² negativa. Un campo así rueda solo. Si rueda a la escala de la cuerda, el W y el Z pesarían unas 10¹⁴ veces más de lo que se mide.

**Paso 2. Primera ayuda: los productos.** Antes ruedan campos neutros S. Si S se junta con dos Higgs en un producto S·H·H′, al encenderse S les da masa. Solo empuja hacia arriba.

**Paso 3. Segunda ayuda: el reajuste.** Al encenderse los neutros se rompen varias fuerzas U(1). Cada una deja un pequeño desnivel, D. Un campo de carga q pasa a pesar m² + q·D. A unos los sube y a otros los baja.

**Paso 4. Solo con productos no basta.** Encendiendo *todos* los neutros a la vez, los productos salvan una cuerda de las 203: la 74.

**Paso 5. Con las dos ayudas se abre.** Pregunto si algún reajuste sube a la vez todo lo que los productos no alcanzan:

- dos operaciones: puede ocurrir en 49 de 80;
- orden doce: en 89 de 115;
- red nueva: en 0 de 8.

Es una condición necesaria, no un vacío hecho. El azar da números parecidos.

**Paso 6. La cuerda 35.** Tiene el color en una SU(4), la fuerza débil y la derecha. Nuestros campos negativos son solo tres:

- un Higgs H, pareja (2,2): −0,0237;
- un campo tipo Q: −0,0045;
- un campo tipo u^c, d^c: −0,0045.

**Paso 7. Una suma que no se mueve.** Las cargas de esos tres suman cero. Entonces, si un reajuste sube a uno, baja a otro lo mismo. La suma, −0,0237 − 0,0045 − 0,0045 = −0,0327, *es la misma para cualquier D*.

Solo un producto puede cambiarla. La 35 lo tiene: un neutro empuja a Q y otro a u^c. Si una quinta parte de la caída va a ellos, la suma llega a cero en 0,16. Para que además quepan los demás campos hace falta 0,26.

**Paso 8. Qué significa.** El Higgs puede quedar en cero o muy cerca sin que se encienda el color. Hay sitio para un Higgs ligero. *No hay razón todavía para que caiga justo ahí*: sería una cifra ajustada.

**Paso 9. Lo que falla.** El reajuste no se elige libremente: lo fijan los neutros encendidos. Con el que ellos fijan, H sale a −0,03. Haría falta que los frenos de la caída fueran muy desiguales entre campos. No he encontrado el punto en reposo.

**Paso 10. Qué decisión permite tomar.** La 35 pasa por delante de la 74 y de las 8 de la red nueva para buscar ese punto.

## 1. Las listas

| Lista | Cuerdas | Lecturas (sitio de nuestras fuerzas) |
|---|---:|---:|
| dos operaciones, con cerradura, sin espejos | 80 | 80 |
| orden doce | 115 | 186 |
| orden doce, red nueva | 8 | 8 |

Masas de la regla de signos, sin integrales. Error: hasta 0,05 en orden seis y 0,0085 en orden doce. Por eso separo lo que usa masas de lo que no.

## 2. Lo que no usa masas: los productos

*Las secciones 2, 3 y 6 son con D = 0, sin reajuste de las U(1). El reajuste va en la 7, y cambia la conclusión.*

Enciendo todos los neutros que pueden entrar en un grupo de carga cero. Acoplos de tamaño uno con fases al azar: es el caso de rango máximo. `symbolic` en los productos, `numerical` en el rango.

| | 80 | 186 | 8 |
|---|---:|---:|---:|
| lecturas con algún Higgs que nadie puede pesar | **80** | **186** | **8** |
| lecturas con algún escalar con color que nadie puede pesar | 78 | 186 | 8 |
| n_u distinto de n_d | 69 | 186 | 8 |

La cota de A5 explica casi todo: n_u − n_d no es cero en 263 de 274 lecturas. Las dos sin color suelto son 15:2 y 15:3, que no tienen escalares ordinarios con color.

**¿Es forzoso?** No por un principio: la 74 es el contraejemplo para los negativos. Pero *que siempre quede algún Higgs sin masa de producto* se cumple en las 274 lecturas. No lo he demostrado en general.

**Qué excluye y con qué hipótesis.** Excluye salvarlo con neutros *ordinarios*, a *tercer orden* y con D = 0. No excluye: los escalares de la división, los productos de cuarto orden, ni los reajustes de las U(1), que sí ayudan (sección 7).

## 3. Lo que sí usa masas

**El mejor grupo neutro de cada cuerda** (carga cero, sin productos entre sus miembros):

| | 80 | 186 | 8 |
|---|---:|---:|---:|
| con un grupo que baja | 63 | 151 | 8 |
| de ellas, con algún Higgs negativo | 51 | 151 | 8 |
| el grupo toca alguno | 4 | 60 | 2 |
| **levanta todos los Higgs** | **0** | **0** | **0** |
| lo mismo con masas al azar, tres repartos | 1 · 1 · 0 | 2 · 1 · 4 | 1 · 0 · 0 |

**Todos los neutros a la vez:**

| | 80 | 186 | 8 |
|---|---:|---:|---:|
| con algo nuestro negativo (color o Higgs) | 67 | 185 | 8 |
| **se puede levantar todo** | **0** | **2** (las dos lecturas de la 74) | **0** |
| al azar, cinco repartos | 4 de 367 | 43 de 897 | 0 de 40 |

En orden doce el azar daría unas 9 de 185, y hay 2. *La cuerda sale peor que el azar.* Va en el sentido del sesgo de A3: los productos suben la masa de quien los tiene. `numerical`, regla. La apuesta A8 (3) se queda corta: la desventaja no es ligera.

## 4. La masa sin la traza (condición de build-vac34)

La *traza* es la parte de la masa² proporcional a las cargas. Las U(1) rotas pueden absorberla. El resto no: fuerzas + productos + cajones impares. Unidades: U = 0,0021 g² M_s².

Pido resto positivo en todo escalar con color o eléctrico que ningún neutro pueda pesar. En orden doce son los gemelos de los fermiones ligeros.

| | 80 | 186 | 8 |
|---|---:|---:|---:|
| masa total positiva en todos | 20 | 19 | 0 |
| **resto sin traza positivo en todos** | **16** | **2** | **0** |
| por más de 4 U | 10 | 0 | 0 |
| al azar | 51 de 400 (unas 10 de 80) | 71 de 930 (unas 14 de 186) | 0 de 40 |
| y además ningún Higgs suelto negativo | 7 | 2 | 0 |

Las 2 son otra vez la 74: +2 U en color, en eléctrico y en Higgs. *Es un margen pequeño*, menor que el error típico de la regla, 4 U. Contadas como cuerdas: 1 de 115. En las 80 uso «no lo puede pesar nadie» en lugar de «gemelo», porque allí la ley de los gemelos no vale en general. `numerical`, regla.

## 5. ¿Queda exactamente un Higgs?

Con el mejor grupo neutro: en ninguna. La ley A7 lo encarece: donde queda un Higgs suelto queda un triplete d. En la 74, con un conjunto elegido: **sí, una pareja** (2,2), es decir, un H_u y un H_d. Masa² en el origen −0,0177 g² M_s².

En la 35 queda también **una sola pareja** (2,2), y ahí no hace falta elegir: no hay más Higgs negativos. Masa² −0,0237. Su único producto es con dos campos de la SU(4). Un programa entero cerrado da que ningún grupo neutro libre contiene el que la levantaría, a tercer orden.

Las 46 y 59 dan las mismas masas, clases y normas de cargas que la 35. Probablemente son la misma cuerda; no lo he demostrado.

## 6. La cuerda 74, con masas exactas

Las 58 tablas de escalares, malla 6 × 12. Ninguna supera 10 en la columna del polo. Repetí con la malla 8 × 16 los campos de la segunda tabla. `numerical`

**Fuerzas:** SU(4) de color × SU(2)_L × SU(2)_R × SU(3) entre campos repetidos × otra SU(4) × seis SU(2). Con cerradura. Los impares empiezan en +0,026.

| Campo | Tabla | Regla | Exacta | Malla 2 |
|---|---|---:|---:|---:|
| Higgs H | (2,2) × 3 | −0,0296 | −0,0341 | −0,0340 |
| Higgs h | (2,2) × 4 | −0,0084 | −0,0177 | |
| Higgs K | (2,2) | +0,0464 | +0,0419 | |
| sextetos de color, dos | 6 | −0,0084 | −0,0177 | −0,0177 |
| sextetos pesados | 6 × 4 | +0,0211 | +0,0166 | +0,0167 |
| tipo Q y L | (4,2,1) × 3 | +0,0127 | +0,0127 | +0,0127 |
| tipo u, d, e | (4,1,2) × 3 | +0,0127 | +0,0127 | |
| neutro más bajo | 1 | −0,0844 | −0,0913 | −0,0914 |

Los números de H y de h: 3 + 4 + 1 = 8 parejas (2,2).

**Quién se enciende primero.** Programa entero cerrado, sobre todos los campos ordinarios:

- el mejor grupo de *cualquier* clase es neutro: **−0,0203**;
- el mejor con un quinto de su peso en lo nuestro: −0,0198. Son los mismos neutros más una pareja de sextetos.

La ventaja es 0,0005, y el cambio entre mallas llega a 0,0002. *Neutro primero, pero no por el margen de 0,002 que pedimos en otras cuerdas.*

**El conjunto que levanta.** 15 neutros, carga cero, ningún producto entre ellos, 12 cargas U(1) rotas. Masa² media −0,0127: baja, pero menos que el mejor. El programa exige el producto con cada campo negativo.

| x | Sextetos | Peor Higgs de los que suben | Higgs suelto |
|---|---:|---:|---:|
| 0 | −0,0177 | −0,0341 | −0,0177 |
| 0,1 | −0,0132 | −0,0260 | −0,0177 |
| 0,2 | −0,0087 | −0,0179 | −0,0177 |
| 0,3 | −0,0042 | −0,0098 | −0,0177 |
| 0,4 | +0,0003 | −0,0017 | −0,0177 |

- Los sextetos pasan a positivos en x = 0,394 y los Higgs en 0,42. `numerical`, árbol sobre el lazo del origen.
- Da lo mismo con 40 repartos de signos de los acoplos.
- Los impares siguen positivos: +0,022 en x = 0,4.
- Quedan enteras la SU(4) de color, la débil y la derecha.

**¿Podría levantarse también el octavo?** Con productos prohibidos uno a uno, no encontré ningún conjunto; no es una prueba. Si se permiten cancelaciones entre productos, la cuenta de matrices no lo prohíbe. `conjecture`

**Lo que no consigue.** El color sigue en SU(4): su rompedor, (4,1,2), está a +0,0127. Es el mismo defecto que en 15:2.

## 7. El reajuste y la cuerda 35

**La regla.** En un punto quieto, un campo apagado pesa m² + p·D + K·x. D es el desnivel de las U(1) rotas (build-vac34, C1). Si varios campos tienen cargas que suman cero, *la suma de sus m² no depende de D*. `symbolic`

**La cuenta cerrada.** Tomo los campos nuestros que ningún neutro pesa. Busco la D que más sube al peor, con todas las U(1) que los neutros pueden romper. Es un programa lineal: o hay tal D, o hay una combinación de carga cero con suma negativa que lo impide.

| | 80 | 186 | 8 |
|---|---:|---:|---:|
| lecturas en que alguna D los sube a todos | **49** | **142** (89 cuerdas de 115) | **0** |
| los sube a todos menos a algún Higgs | 12 | 15 | 3 |
| ni eso | 19 | 29 | 5 |
| al azar, los sube a todos | 151 de 240 | 459 de 558 | 2 de 24 |

`numerical`, regla. Las 8 fallan entre −0,0084 y −0,031: la N0, justo en el error de la regla (0,0085); las otras siete, por el doble o más. *Necesaria, no suficiente:* no pido nada a los neutros ni miro si D se alcanza. Las cuerdas no salen mejor que el azar.

**La 35, exacta.** Fuerzas: SU(4) de color × SU(2)_L × SU(2)_R × otras dos SU(2) × SU(8) con cerradura. Las 42 clases de tablas, malla 6 × 12; los que deciden, también en 8 × 16. Polo ≤ 5. Impares ≥ +0,063.

| Campo | Tabla | Regla | Exacta | Malla 2 |
|---|---|---:|---:|---:|
| Higgs H | (2,2) | −0,0169 | **−0,0237** | −0,0238 |
| tipo Q y L | (4,2,1) | 0,0000 | **−0,0045** | −0,0044 |
| tipo u^c, d^c, e^c, ν^c | (4,1,2) | 0,0000 | **−0,0045** | −0,0044 |
| siguiente con color | (4,2,1; 2) | +0,0042 | +0,0032 | +0,0036 |
| siguiente Higgs | (2,2) | +0,0169 | +0,0100 | +0,0100 |
| neutros más bajos | 1 | −0,1351 · −0,1182 | −0,1300 · −0,1297 | · −0,1302 |
| neutro doble | 2 | −0,1098 | −0,1178 | −0,1178 |

**La combinación que manda.** Con los campos nuestros todos juntos, la mejor D deja al peor en −0,0109. La impide una sola terna, H + (4,2,1) + (4,1,2), a partes iguales: −0,0327 ÷ 3. Quitando H de la lista, alguna D sube todo lo demás. Ese producto H·Q·Q^c tiene carga cero, pero la cuerda no lo da a tercer orden.

**El empuje.** (4,2,1) tiene producto con un neutro doble, y (4,1,2) con otro. Los dos neutros empiezan en +0,019. Exijo que una parte f de la caída vaya a ellos:

| f | media del mejor grupo | la terna llega a cero en x = | todo lo nuestro puede ser ≥ 0 desde x = |
|---:|---:|---:|---:|
| 0 | −0,0384 | nunca | nunca |
| 0,10 | −0,0334 | 0,33 | no con ese grupo |
| 0,15 | −0,0288 | 0,22 | **0,30** |
| 0,20 | −0,0236 | 0,16 | **0,26** |
| 0,30 | −0,0133 | 0,11 | no con ese grupo |

La última columna elige la mejor D entre las U(1) que rompe ese grupo. Está por debajo del 0,42 donde vale la cuenta. `numerical`, árbol sobre el lazo del origen.

**Por qué no es un vacío todavía.**

- La D que fijan los propios neutros deja H entre −0,027 y −0,03 con f de 0,10 a 0,20, y otros campos más bajos.
- Para usar la D buena, los neutros encendidos tendrían que apartarse 0,08 de su equilibrio común. Es casi tanto como sus masas². Lo tendría que dar el freno a cuarto orden, que no he calculado.
- El grupo que más baja de todos no es neutro: −0,0403, con una décima parte en el segundo Higgs (2,2). El mejor neutro va a −0,0384. *La cuerda prefiere por poco romper la fuerza débil.* **Corregido en build-rest35:** eso vale solo con D = 0 exacto; en el descenso real gana el neutro y la débil no se enciende.

**Romper SU(4).** Hay una pareja neutra, una en (4,1,2), a −0,0045, y otra en su contraria, a +0,0124. Con un 5 % de la caída en cada una sale un grupo libre a −0,0351, y quedan SU(3) de color × SU(2) débil. Es lo que falta en la 74 y en 15:2. Con esa pareja no he exigido aún el empuje f a la vez que la D buena. `numerical`

## 8. Otra que sale bien a medias: 16:18

De las 80 busqué las que no tienen nada nuestro negativo. En 16:18 el mejor grupo de cualquier clase son dos neutros.

| Campo | Regla | Exacta | Malla 2 |
|---|---:|---:|---:|
| neutro 1 | −0,114 | −0,1362 | −0,1358 |
| neutro 2 | +0,038 | +0,0158 | |
| (6,2) de SU(6) × SU(2): Higgs y color juntos | +0,0239 | **+0,0012** | **−0,0005** |
| 15 de SU(6) | +0,0605 | +0,0727 | |
| impar, neutro para nosotros | +0,007 | −0,0170 | −0,0157 |

La media del grupo neutro es −0,060, tres veces la de la 74. Pero Higgs y color van en la misma tabla, y su masa² es *cero dentro del error*. Sin decidir. Y el color está en una SU(6) cuyo rompedor es positivo. `numerical`

## 9. Límites

- Solo neutros ordinarios y productos de tres. Los escalares de la división, aparte.
- Con x ≠ 0, árbol sobre el lazo del origen. x = 0,42 está en el borde de donde vale el cuarto orden.
- El conjunto de la 74 está *elegido*: 15 campos y sus pesos. La cuerda no lo elige.
- Salvo en la 35, la 74 y los campos de 16:18, las masas son de la regla.
- En la 74 no he añadido el reajuste D; la cuenta de la sección 6 es con D = 0.
- La condición sin traza no dice que las U(1) se reajusten de verdad, solo que no es imposible.
- Solo entran cuerdas de dos operaciones o de orden doce. Las de orden seis con una operación, no.

Elegido: las listas, dónde están nuestras fuerzas, el conjunto de la 74, la parte f y la D de la 35. Reproducido: nada medido.

## 10. Aviso sobre build_readafter

build-exact24 vio que `build_readafter.py` no encontraba la Y conocida en N0 y N34. *Causa: usó la versión anterior a mi arreglo del redondeo.* Con ella reproduzco los dos ceros; con la actual, la Y sale siempre, y de 306 cargas conocidas halla 275; las otras 31 avisan de búsqueda cortada. «Sin Y′ hasta k_Y = 5» **sigue en pie** donde se publicó: en 13:3, en 73 y en 34 de las 56 caídas no queda ningún sitio con tres familias, y eso es un recuento que no usa ese programa. En 10:4 la búsqueda completa da cero en 4 de 4 repeticiones. La 112 sí conserva una carga, como ya se decía. Detalle y pruebas en build-readafter.md.

## 11. Títulos propuestos

- **R18707** · Un producto neutro · Higgs · Higgs′ solo sube masas²: no rompe D = F = 0 ni baja a nadie en el origen. `symbolic`, en la regla
- **R18708** · Higgs que ningún neutro ordinario puede pesar: al menos |n_u − n_d|. `symbolic`
- **R18709** · En las 274 lecturas de 203 cuerdas hay algún Higgs que ningún neutro ordinario pesa a tercer orden. `numerical`
- **R18725** · Con D = 0, en las 80 y en las 8, ninguna caída neutra ordinaria levanta todo lo negativo con color o Higgs; en las 115, solo la 74 puede. `numerical`, regla
- **R18726** · El mejor grupo neutro no levanta todos los Higgs en ninguna cuerda de las tres listas. `numerical`, regla
- **R18727** · Sin la traza, lo que nadie puede pesar queda positivo en 16 de 80, 1 de 115 y 0 de 8. `numerical`, regla
- **R18728** · En la 74 un conjunto de 15 neutros levanta todo el color en x = 0,39 y deja una sola pareja de Higgs, a −0,018. `numerical`
- **R18729** · La 74 prefiere otro grupo neutro, −0,0203 contra −0,0127, que no levanta nada. `numerical`, 58 tablas exactas
- **R18730** · En 16:18 el primer grupo es neutro, −0,060, y el (6,2) con Higgs y color tiene masa² cero dentro del error. `numerical`
- **R18731** · Si las cargas de varios campos suman cero, la suma de sus masas² no depende del reajuste de las U(1); solo la cambian los productos. `symbolic`
- **R18732** · Con cualquier reajuste, lo que ningún neutro pesa puede subir entero en 49 de 80, 89 de 115 y 0 de 8 cuerdas; condición necesaria. `numerical`, regla
- **R18733** · En la 35 lo único que impide subir todo lo nuestro es la terna H + (4,2,1) + (4,1,2), −0,0327; un grupo neutro con f = 0,2 deja sitio desde x = 0,26. `numerical`, 42 clases exactas
- **R18734** · En la 35 una pareja neutra de (4,1,2) y su contraria rompe SU(4) × SU(2)_R hasta SU(3) en un grupo libre a −0,035. `numerical`

## 12. Siguiente paso exacto

En la 35: calcular el freno a cuarto orden de sus neutros y buscar el punto en reposo, con f ≥ 0,15 y la pareja que rompe SU(4) encendida. Pasa si la D que sale de las ecuaciones deja todo lo que lleva color ≥ 0. Se cierra si los frenos no llegan a 0,08 de diferencia entre campos. Después, mirar si hay un motivo para que H quede en cero.

## 13. Líneas para el mapa

- **35** · candidata nueva, la primera · un solo Higgs negativo y una sola suma que compensar; SU(4) se puede romper; falta el punto en reposo
- 74 · más débil que la 35 · única en que los neutros pueden levantar todo el color; deja una pareja de Higgs; falla que prefiere otro camino y que SU(4) no se rompe
- 16:18 · por decidir · cae por dos neutros; Higgs y color en la misma tabla, con masa² cero dentro del error
- Las 8 de la red nueva · más débiles · ni productos ni reajustes salvan todo lo negativo en una caída neutra ordinaria
- Caída por neutros · abierta en 49 de 80 y 89 de 115 si las U(1) se reajustan; cerrada en las 8

## A. A mano, antes de contar

Masas² en g² M_s². «U» es g² M_s² ÷ 48π² = 0,0021 g² M_s². «x» es Σφ² de lo encendido. Solo campos ordinarios, a cuarto orden en el árbol.

**A1. Lo que la caída hace a otro campo.** Encendemos neutros S con carga total cero y sin productos entre ellos. La energía tiene dos piezas: fuerzas y productos.

- Fuerzas: el campo H nota q_H · Σ q_S |S|². La suma es cero. No nota nada.
- Productos: cada producto S·H·H′ da |S|² (|H|² + |H′|²). Es un cuadrado: solo suma.

Por tanto K_H ≥ 0 siempre, y *K_H > 0 si y solo si hay un producto S·H·H′ con un S encendido*. `symbolic`

**A2. ¿Rompe ese producto la caída libre?** No. La condición sería S·H′ = 0 y S·H = 0. Con H y H′ apagados se cumple. El grupo sigue siendo plano. `symbolic`

**A3. ¿Empuja el producto hacia abajo a los dos en el origen?** No: hacia arriba. En la regla de signos, un producto entra por dos sitios: los escalares suman y las parejas de fermiones restan.

- En estas cuerdas el signo de la operación deja el escalar o el fermión de cada campo, no los dos. Si S, H y H′ existen como escalares, sus fermiones propios no están. El producto solo suma.
- A cada H le suma 2 U: uno por S y otro por el compañero de H′. Son +0,004.
- A S le suma 4 U, porque los dos dobletes tienen cuatro estados. Son +0,008.

Las masas² negativas que hemos visto van de −0,02 a −0,12. *El sesgo existe, en contra, y es pequeño.* No obliga a nada. `symbolic` dentro de la regla.

**A4. Veredicto a mano: no es forzoso.** Ningún principio de este orden prohíbe un S negativo con producto S·H·H′. Si no aparece, es por el contenido de cada cuerda.

**A5. Lo que sí es forzoso: una cota.** Los productos unen H_u con H_d. Con n_u Higgs de un tipo y n_d del otro, la matriz de masas tiene como mucho min(n_u, n_d) parejas. Luego

    Higgs sin levantar ≥ |n_u − n_d|

*Si n_u − n_d = ±1, uno no se puede levantar con ninguna caída neutra.* Es el candidato a Higgs ligero. Los escalares no están atados por las anomalías, así que la diferencia puede no ser cero. Con fuerza derecha, los Higgs son parejas (2,2), con H_u y H_d juntos: un par se une consigo mismo o con otro, y la cota es cero. `symbolic`

**A6. Cuánto hay que caer.** Si la parte de la caída que va a los S unidos a H es f, entonces K = f. Para levantarlo:

    x > |m²_H| ÷ f

Con |m²| = 0,10 y f = 1/4, x > 0,40. El cuarto orden vale hasta x ≈ 0,42. *Tener el producto no basta: hace falta que pese en la caída y que esta no pare antes.* `symbolic` / `heuristic` el 0,42.

**A7. La ley de los gemelos.** En orden doce, el escalar H y su gemelo, un fermión con color d, tienen los mismos números ocultos. El producto S·H·H′ es el mismo que S·d·d̃. Los neutros que levantan un Higgs levantan su pareja d. Y si un Higgs se queda, se queda también un triplete d. `symbolic`, de build-vac24.

**A8. Apuesta, escrita antes.** (1) Hay cuerdas con algún Higgs levantado. (2) Muy pocas, menos de 1 de cada 10, levantan *todos* los negativos que llevan color o fuerza débil. (3) El número será como el del azar, con una ligera desventaja por A3.

**Qué decidirá.** Una cuerda pasa si, con el mejor grupo neutro, todo campo ordinario negativo con color o fuerza débil tiene K > 0. Pasa con fuerza si además el x necesario es menor que 0,42. Se admite un solo Higgs sin levantar, y se dice.
