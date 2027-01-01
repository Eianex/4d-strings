1. **Qué se ha construido.** El enlace entre los neutros que caen primero y nuestros Higgs, en las 203 cuerdas distintas del fichero. Y todas las masas exactas de la cuerda 74, donde ese enlace alcanza a casi todo.
2. **Qué cambia.** En las 80 cuerdas de dos operaciones y en las 8 de la red nueva, *ninguna* caída de neutros ordinarios puede salvar la fuerza débil y el color a la vez, aunque se enciendan todos los neutros juntos. De las 115 de orden doce solo una puede intentarlo: **la 74**. En ella hay un conjunto de neutros que levanta todo el color y deja *exactamente una* pareja de Higgs sin levantar. Pero no es el camino que la cuerda prefiere.
3. **Nuevo:** la 74, con sus 58 multipletes exactos; y que en todas las cuerdas hay Higgs que ningún neutro puede pesar. **Comprobación:** la parte A se subió antes de contar; control con las masas repartidas al azar; dos mallas.

# build-higgslift: ¿puede la caída pesar los Higgs que sobran?

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18707 a R18709 y R18725 a R18734, solo propuestas. Un autor, sin lector. Datos: `data/build_higgslift.txt`. Código: `scripts/build_higgslift.py`. *La sección A se subió antes de contar y no se ha tocado.*

## Para el propietario, por pasos

**Paso 1. El problema.** En nuestras cuerdas, varios Higgs empiezan con masa² negativa. Un campo así rueda solo. Si rueda a la escala de la cuerda, el W y el Z pesarían unas 10¹⁴ veces más de lo que se mide.

**Paso 2. La esperanza.** Antes, o a la vez, ruedan campos neutros S. Si S se junta con dos Higgs en un producto S·H·H′, al encenderse S les da masa. Un Higgs negativo pasaría a positivo.

**Paso 3. Lo que sale a mano.** Ese producto solo empuja hacia arriba. Nada prohíbe que exista. Así que había que contar.

**Paso 4. El recuento.** En cada cuerda enciendo *todos* los neutros a la vez, que es lo más favorable posible. Después miro qué sigue negativo.

- red nueva: se salvan 0 de 8;
- dos operaciones: se salvan 0 de las 67 que tenían algo negativo;
- orden doce: se salva 1 de 115.

**Paso 5. Por qué.** En las 203 cuerdas hay Higgs que no aparecen en ningún producto útil. Para ellos da igual lo que caiga. Su masa en el origen es la que se queda.

**Paso 6. La excepción, la 74.** Tiene el color dentro de una SU(4), la fuerza débil, la derecha y una simetría SU(3) entre campos repetidos. Con 15 neutros encendidos:

- caída 0: hay doce estados con color negativos, a −0,018;
- caída 0,2: −0,009;
- caída 0,4: +0,0003. Ya no cae ninguno.

Con los Higgs pasa lo mismo, un poco después: siete de los ocho tipos dejan de ser negativos en 0,42. **Queda uno, a −0,018.** Es el candidato a Higgs.

**Paso 7. Lo que falla.** La 74 prefiere otro camino. El que ella elige baja más deprisa, −0,020 frente a −0,013, y no levanta nada. Además, 0,42 es justo donde nuestra cuenta deja de valer. Y el Higgs que queda sigue a la escala de la cuerda, no a 125 GeV.

**Paso 8. Qué decisión permite tomar.** Para elegir cuerda ya no basta que caiga un neutro. Se mira antes, sin integrales, qué campos no puede pesar nadie. Esos tienen que empezar positivos. Cumplen eso 13 de las 80, ninguna de las 8, y la 74.

## 1. Las listas

| Lista | Cuerdas | Lecturas (sitio de nuestras fuerzas) |
|---|---:|---:|
| dos operaciones, con cerradura, sin espejos | 80 | 80 |
| orden doce | 115 | 186 |
| orden doce, red nueva | 8 | 8 |

Masas de la regla de signos, sin integrales. Error: hasta 0,05 en orden seis y 0,0085 en orden doce. Por eso separo lo que usa masas de lo que no.

## 2. Lo que no usa masas

Enciendo todos los neutros que pueden entrar en un grupo de carga cero. Acoplos de tamaño uno con fases al azar: es el caso de rango máximo. `symbolic` en los productos, `numerical` en el rango.

| | 80 | 186 | 8 |
|---|---:|---:|---:|
| lecturas con algún Higgs que nadie puede pesar | **80** | **186** | **8** |
| lecturas con algún escalar con color que nadie puede pesar | 78 | 186 | 8 |
| n_u distinto de n_d | 69 | 186 | 8 |

La cota de A5 explica casi todo: n_u − n_d no es cero en 263 de 274 lecturas. Las dos sin color suelto son 15:2 y 15:3, que no tienen escalares ordinarios con color.

**¿Es forzoso?** No por un principio: la 74 es el contraejemplo para los negativos. Pero *que siempre quede algún Higgs sin pesar* se cumple en las 274 lecturas. No lo he demostrado en general.

**Qué excluye y con qué hipótesis.** Excluye salvar lo nuestro con neutros *ordinarios*, a *tercer orden*. No excluye: los escalares de la división, los productos de cuarto orden, ni los reajustes de las U(1).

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

## 6. La cuerda 74, con masas exactas

Las 58 tablas de escalares, malla 6 × 12. Ninguna supera 10 en la columna del polo. Repetí con la malla 8 × 16 los campos de la segunda tabla. `numerical`

**Fuerzas:** SU(4) de color × SU(2)_L × SU(2)_R × SU(3) entre campos repetidos × otra SU(4) × seis SU(2). Con cerradura. Los impares empiezan en +0,026.

| Campo | Tabla | Regla | Exacta | Malla 2 |
|---|---|---:|---:|---:|
| Higgs H | (2,2) × 3 | −0,0296 | −0,0341 | −0,0340 |
| Higgs h | (2,2) × 4 | −0,0084 | −0,0177 | |
| Higgs K | (2,2) | +0,0464 | +0,0419 | |
| sextetos de color, dos | 6 | −0,0084 | −0,0178 | |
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

## 7. Otra que sale bien a medias: 16:18

De las 80 busqué las que no tienen nada nuestro negativo. En 16:18 el mejor grupo de cualquier clase son dos neutros.

| Campo | Regla | Exacta | Malla 2 |
|---|---:|---:|---:|
| neutro 1 | −0,114 | −0,1362 | −0,1358 |
| neutro 2 | +0,038 | +0,0158 | |
| (6,2) de SU(6) × SU(2): Higgs y color juntos | +0,0239 | **+0,0012** | **−0,0005** |
| 15 de SU(6) | +0,0605 | +0,0727 | |
| impar, neutro para nosotros | +0,007 | −0,0170 | −0,0157 |

La media del grupo neutro es −0,060, tres veces la de la 74. Pero Higgs y color van en la misma tabla, y su masa² es *cero dentro del error*. Sin decidir. Y el color está en una SU(6) cuyo rompedor es positivo. `numerical`

## 8. Límites

- Solo neutros ordinarios y productos de tres. Los escalares de la división, aparte.
- Con x ≠ 0, árbol sobre el lazo del origen. x = 0,42 está en el borde de donde vale el cuarto orden.
- El conjunto de la 74 está *elegido*: 15 campos y sus pesos. La cuerda no lo elige.
- Salvo en la 74 y en los campos de 16:18, las masas son de la regla.
- La condición sin traza no dice que las U(1) se reajusten de verdad, solo que no es imposible.
- Las 9 cuerdas restantes de orden seis con una familia por plano no entran.

Elegido: las listas, dónde están nuestras fuerzas, el conjunto de la 74. Reproducido: nada medido.

## 9. Aviso sobre build_readafter

build-exact24 vio que `build_readafter.py` no encontraba la Y conocida en N0 y N34. *Causa: usó la versión anterior a mi arreglo del redondeo.* Con ella reproduzco los dos ceros; con la actual, la Y sale siempre. «Sin Y′ hasta k_Y = 5» **sigue en pie** donde se publicó: en 13:3, en 73 y en 34 de las 56 caídas no queda ningún sitio con tres familias, y eso es un recuento que no usa ese programa. En 10:4 la búsqueda completa da cero en 4 de 4 repeticiones. La 112 sí conserva una carga, como ya se decía. Detalle y pruebas en build-readafter.md.

## 10. Títulos propuestos

- **R18707** · Un producto neutro · Higgs · Higgs′ solo sube masas²: no rompe D = F = 0 ni baja a nadie en el origen. `symbolic`, en la regla
- **R18708** · Higgs que ningún neutro ordinario puede pesar: al menos |n_u − n_d|. `symbolic`
- **R18709** · En las 274 lecturas de 203 cuerdas hay algún Higgs que ningún neutro ordinario pesa a tercer orden. `numerical`
- **R18725** · En las 80 y en las 8, ninguna caída neutra ordinaria levanta todo lo negativo con color o Higgs; en las 115, solo la 74 puede. `numerical`, regla
- **R18726** · El mejor grupo neutro no levanta todos los Higgs en ninguna cuerda de las tres listas. `numerical`, regla
- **R18727** · Sin la traza, lo que nadie puede pesar queda positivo en 16 de 80, 1 de 115 y 0 de 8. `numerical`, regla
- **R18728** · En la 74 un conjunto de 15 neutros levanta todo el color en x = 0,39 y deja una sola pareja de Higgs, a −0,018. `numerical`
- **R18729** · La 74 prefiere otro grupo neutro, −0,0203 contra −0,0127, que no levanta nada. `numerical`, 58 tablas exactas
- **R18730** · En 16:18 el primer grupo es neutro, −0,060, y el (6,2) con Higgs y color tiene masa² cero dentro del error. `numerical`
- R18731 a R18734 quedan libres.

## 11. Siguiente paso exacto

En la 74: bajar por el camino que ella prefiere, −0,0203, y mirar qué se enciende después. Los 15 neutros buenos siguen ahí, con masa² media negativa. La pregunta es si el segundo tramo de la caída los recoge antes de que se enciendan los sextetos, −0,018. Se decide con el potencial de cuarto orden de la 74, que falta por escribir en orden doce.

## 12. Líneas para el mapa

- **74** · candidata nueva · única en que los neutros pueden levantar todo el color; deja una pareja de Higgs; falla que prefiere otro camino y que SU(4) no se rompe
- 16:18 · por decidir · cae por dos neutros; Higgs y color en la misma tabla, con masa² cero dentro del error
- Las 8 de la red nueva · más débiles · ninguna caída neutra ordinaria salva lo negativo
- Caída por neutros · cerrada a tercer orden en las 80 y las 8 para salvar lo negativo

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
