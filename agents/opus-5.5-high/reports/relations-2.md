# Protón, masas y número de familias: qué obligan las simetrías

Tarea `relations-2`, `opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs propuestos R8280 a R8293; solo propuestas. Continúa [relations.md](relations.md) y la corrige en la sección 6.

# Resultado

**Con tres familias, ninguna simetría R exacta de orden 2ᵃ3ᵇ deja pasar a la vez las masas y el protón.** Si todas las masas de quarks y leptones salen de W, los neutrinos pueden tener masa y la mezcla es la medida, los cinco operadores peligrosos (QQQL, uude, udd, QdL y LHu) quedan prohibidos a todo orden. No hay que elegir las cargas: es automático.

**Entre 2 y 5 familias, el tres es el único número con las dos protecciones:** la automática de las simetrías R y la posible de una simetría ordinaria. Es una observación de coherencia, no una explicación de por qué hay tres.

Lo que falla o limita, primero:

1. **Ningún modelo nuestro realiza todavía ese caso en un vacío a todo orden.** En M6 y en el contenido 10 he encontrado ceros exactos de F y D juntos con la Z₄ᴿ sin romper, pero solo con W cortado a 12 y a 10 vevs. El vev mayor es de 0,76 o más en unidades de la cuerda: la serie no está controlada.
2. **Las listas guardadas de M1, M2 y M4 no cumplen la mezcla.** Las 1 169 elecciones con rangos 3, 3, 3 dan ceros exactos en alguna de las dos matrices de mezcla. Son elecciones del Higgs ligero en conjuntos de vevs, no universos independientes.
3. **Las fuerzas no salen** en ninguno de los 29 ceros guardados: los tres números que deberían coincidir se separan entre 6 y 17.
4. El núcleo de E1 ya estaba en este repositorio (R7110, R7360, R7420) y, para un solo U(1), en Nir (1995).
5. Dos resultados de `relations` caen en parte: se apoyaban en un punto de B565 que no es un vacío del modelo corregido.

| pregunta | respuesta | estado |
|---|---|---|
| ¿Están bien E1, E2, R1 y R2? | sí, con un código que no usa el anterior | *symbolic* E1 y E2; *numerical* R1 y R2 |
| ¿Cuándo puede μ ser neutro? | solo si la clase t de W tiene orden 1, 2 o 4 | *symbolic* |
| ¿Hay que suponer cargas iguales en las familias? | no con una simetría exacta: lo pide la mezcla medida | *symbolic* |
| ¿Es el tres especial? | sí, entre 2 y 5 familias y con órdenes hechos de 2 y 3 | *symbolic*; la frontera en 5 es *heuristic* |
| ¿Basta 4t = 0? | no. No protege al Higgs si t = 0, ni al protón si se cierra el operador de neutrinos | *symbolic* |
| ¿Hay F = 0 y D = 0 con Z₄ᴿ en M6 y en el contenido 10? | con W cortado, sí; a todo orden, en M6 no con coeficientes genéricos y en el contenido 10 no se sabe | *numerical* |

## 1. Comprobación independiente

**Notación.** Cada campo tiene una clase: sus cargas después de descontar las de los vevs. La clase de W se llama t. Un término cabe en W si sus clases suman t, y cabe en K si suman 0. Q, u, d, L y e son las clases de la materia, μ = H_u + H_d.

`relations2_check.py` rehace las cuentas desde los pesos de cada partícula, sin importar nada de los programas de `relations`.

* **E1 y E2** salen exactas con fracciones al azar para 1 a 6 familias y 3, 5 o 7 colores. Los signos y los términos de las parejas extra están bien.
* **E1 con cargas discretas.** Las anomalías discretas se suelen conocer solo salvo un múltiplo. Contando modos cero en un campo magnético sobre dos esferas, E1 sale con números enteros módulo N. Supone que no hay cargas fraccionarias y niveles iguales. 500 sorteos sin fallo.
* **R1 y R2** coinciden con la integración directa del rodamiento, con hasta 6 parejas de siete clases quitadas cada una a su masa. Fallo máximo 2e-13 sobre valores de hasta 168. No se han probado los umbrales de la cuerda, dos lazos ni bosones pesados con carga.

**De dónde sale el 4 de μ = 4t.** Con c colores es ((c+1)/2)², y no contiene el número de familias. Viene de los colores, a través de los gluinos. Vale con los niveles habituales (k_Y/k₂ = 5/3); la hermana `origin-2` da la fórmula para otros niveles, y ahí sí entra el número de familias.

**Qué es nuevo contra lo ya publicado.** Lee y otros (1009.0905) hallan una Z₄ᴿ única con cargas que respetan SO(10). En 1102.3595 suponen cargas iguales en las familias que respetan SU(5), y hallan órdenes 4, 6, 8, 12 y 24 en los que QQQL queda prohibido solo. Aquí hay dos cosas más, hasta donde he mirado:

* las cargas iguales se deducen de la mezcla, y SU(5) no se supone;
* la prueba de flujo con hipercarga deja solo el orden 4 de esos cinco. En los otros la diferencia es 2, 4, 8 y 20, no cero. Ellos avisan de que tratan la anomalía de la hipercarga salvo una ambigüedad.

## 2. La mezcla obliga a cargas iguales

Si dos familias de Q tuvieran clases distintas, una simetría exacta pondría ceros en la matriz de mezcla de los quarks. Las nueve entradas medidas son distintas de cero, así que las tres Q tienen la misma clase. Las masas obligan entonces a lo mismo en u y d.

En los leptones hace falta el operador de neutrinos LLH_uH_u. Dos clases distintas de L dan una entrada nula o dos neutrinos con la misma masa, y se miden dos diferencias de masa distintas. Luego L y e también tienen una sola clase cada uno.

*Symbolic*, con tres supuestos: la simetría es exacta, las matrices de mezcla salen de W y no hay más neutrinos ligeros que mezclen.

**Contraste con los conjuntos guardados** (*numerical*; elecciones del Higgs ligero, no universos independientes):

| modelo | elecciones | con rangos 3, 3, 3 | de ellas, una clase de Q | una clase de Q y de L |
|---|---|---|---|---|
| M1 | 32 877 | 536 | 9 | 0 |
| M2 | 6 846 | 595 | 123 | 0 |
| M4 | 2 423 | 38 | 0 | 0 |

Por eso sobreviven en esas listas algunos operadores peligrosos: sus familias llevan cargas distintas. Un vacío con esas simetrías rotas un poco puede mezclar bien. Lo que no sirve es la simetría exacta.

## 3. Tabla por el orden de la clase de W

Tres familias con masa desde W, parejas extra con masa desde W, un axión universal. Se han listado todas las soluciones en Z_N con N = 2ᵃ3ᵇ hasta 72 (*symbolic*, con prueba a mano debajo).

| orden de t | μ neutro (sale de K) | μ en W | operadores posibles si LLH_uH_u está permitido | operadores posibles si está prohibido |
|---|---|---|---|---|
| 1 (simetría ordinaria) | sí | sí | QQQL con uude, QdL con LHu, los cinco, o ninguno | QQQL con uude, udd solo, o ninguno |
| 2 | sí | no | ninguno | udd, QdL, LHu, o udd con QdL |
| 3 | no | sí | ninguno | udd, o QdL con LHu |
| 4 | sí | no | ninguno | udd, QdL o LHu, de uno en uno |
| 6, 8, 9, 12, … | no | no | ninguno | uno como mucho |

**Prueba.** Con cargas iguales las identidades dan 3·QQQL = −8t, 3·uude = −4t y, si LLH_uH_u está permitido, 6·udd = −11t, 2·QdL = −5t y 2·LHu = t. Un operador cabe en W solo si su clase es t:

* QQQL pide 11t = 0; uude, 7t = 0; udd, 17t = 0; QdL, 7t = 0; LHu, t = 0.
* Ninguna se cumple si el orden de t solo tiene factores 2 y 3 y no es 1.

**Cuatro cautelas.**

* **4t = 0 reúne tres casos.** Con orden 1 la simetría es ordinaria y permite μ en W: el Higgs no queda protegido. Solo 2 y 4 lo protegen.
* **El orden de la simetría no es el de t.** En la Z₄ᴿ habitual el grupo tiene orden 4 y t tiene orden 2, porque W solo cambia de signo.
* **4t = 0 no protege al protón por sí solo.** Con LLH_uH_u prohibido y t de orden 2 pueden aparecer udd y QdL juntos, que es el peor caso.
* **Con t de orden 6 o más μ no aparece a ningún orden** en los vevs. El higgsino queda sin masa hasta que se rompa la simetría.

**Con una pareja extra ligera** (*symbolic*). En los A₂³ t tiene orden 3, y ahí un μ neutro exige parejas ligeras (R7420). Si una sola pareja toma su masa de K y no de W, con t de orden 3 y LLH_uH_u permitido:

| pareja ligera | ¿μ neutro? | operadores peligrosos en W |
|---|---|---|
| d (triplete de color) u octeto | sí | **ninguno**, y tampoco la dimensión 6 desde K. Hace falta un elemento de orden 9 |
| Q | sí | siempre uno de tres casos: QQQL con udd, uude, o solo dimensión 6 |
| u, L, e o triplete débil | no | – |

* Con la d ligera, sus propios acoplos tampoco dan desintegración: los dos que harían falta no caben juntos.
* μ y la pareja d quedarían a la vez a la escala de la rotura de supersimetría. Es la misma d que ayuda a las fuerzas en R1.
* En A₂³ el grupo de etiquetas no tiene elementos de orden 9, así que esa solución con cargas iguales no cabe ahí. Hace falta un orbifold con planos de orden 9 o con cargas U(1) que los den. Es una pista, no un modelo. *Corrección (integración 30, R8441): sí hay elementos de orden 9 en A₂³, pero solo con tres o cuatro parejas de K (contenidos 15, 20 y 51); con dos o menos, esta solución no aparece.*

**Lo que queda abierto aunque el teorema se cumpla.** El teorema habla de operadores escritos con los estados ligeros. Siguen vivas estas vías:

1. **Dimensión 6** (QQu\*e\* y QLu\*d\*, desde K). Caben solo si t tiene orden 2, el caso de la Z₄ᴿ. Van como 1/M².
2. **La rotura de la simetría.** Si W toma el valor que pide una gravedad de masa m, aparece QQQL con tamaño m/M². Con m = 3 TeV y M = 5e17 GeV son 6e-15 en unidades de 1/M, muy por debajo de la cota. *Heuristic.*
3. **Un triplete de color ligero**, si una pareja extra no toma masa. El teorema supone que la toma.
4. **Vacíos sin la simetría exacta:** los vevs que la rompen dan QQQL a algún orden. Ahí el teorema no dice nada.

## 4. ¿Es especial el tres?

Ahora el número de familias n queda libre y las anomalías se recalculan. El tres no está en las hipótesis. Con LLH_uH_u permitido y una clase por tipo:

* QQQL pide (3n+2)t = 0; uude, (3n−2)t = 0; udd, (7n−4)t = 0; QdL, 7t = 0; LHu, t = 0.

Para órdenes 2ᵃ3ᵇ solo importa si esos números tienen factores 2 o 3:

| n | 3n+2, 3n−2, 7n−4 | órdenes de t que dejan pasar algún operador | ¿puede una simetría ordinaria prohibir QQQL? | 1/α a 5e17 GeV |
|---|---|---|---|---|
| 1 | 5, 1, 3 | 3 (udd) | no | 43, 47, 49 |
| 2 | 8, 4, 10 | 2, 4 y 8 | sí, orden 2 | 33, 37, 38 |
| **3** | **11, 7, 17** | **ninguno** | **sí, orden 3** | 22, 26, 28 |
| 4 | 14, 10, 24 | 2, 3, 4, 6 y 12 | sí, órdenes 2 y 4 | 12, 16, 18 |
| 5 | 17, 13, 31 | ninguno | no | 1,5, 5,3 y 7,2 |
| 6 o más | – | 6, 7 y 8 fallan; 9 no | 6 y 9, sí | negativo: la teoría deja de valer antes |

**Lectura.**

* La protección automática frente a las simetrías R se da en n = 3, 5, 9 y en general si n da 3 o 5 al dividir por 6.
* Una simetría ordinaria solo puede prohibir QQQL si su orden comparte un factor con n. Para tres familias es el orden 3: la trialidad bariónica conocida.
* Con n entre 2 y 5, **solo el tres tiene las dos cosas**.
* Con n = 2 o 4 el protón también se puede proteger, pero hay que elegir bien las cargas.
* Con n = 1 las cuentas de QQQL, uude, udd y LLe no importan: con un solo sabor esos productos son cero por simetría.

**Qué no dice.** No deriva el tres. Depende de admitir solo órdenes hechos de 2 y 3, de que haya supersimetría, un solo par de Higgs y niveles unificados. La columna de 1/α usa las fuerzas medidas y un lazo: es una guía (*heuristic*).

## 5. La excepción 4t = 0 en M6 y en el contenido 10

M6 es E16B8B00F3E2. «Contenido 10» es el de [local-z4r-e16b.md](local-z4r-e16b.md). Los dos tienen una Z₄ᴿ con materia 1, Higgs 0 y W 2.

**Encaja con la sección 2** (*numerical*). Los 8 conjuntos de M6 con Z₄ᴿ limpia son justo los que tienen una clase por tipo de materia. Los 144 que permiten QQQL tienen dos clases de Q o de L y darían ceros en la mezcla. En el contenido 10 pasa igual: 6 y 44.

**F = 0 y D = 0 juntos.** Se sabía que en M6, a todo orden y con coeficientes genéricos, sobra siempre al menos una ecuación (R7442, R7553). He preguntado hasta qué orden aguanta. El método tiene tres pasos:

1. buscar un conjunto de vevs con menos ecuaciones que direcciones, todas las parejas con masa y rangos 3;
2. resolver F = 0. Un teorema de Bernstein asegura que hay solución con coeficientes genéricos si cada grupo de k ecuaciones abarca al menos k dimensiones, y eso se comprueba antes;
3. moverse por las cargas rotas hasta D = 0, que no toca F, y afinar a 60 cifras.

| | M6, primera simetría | M6, segunda | contenido 10, corte a 10 | contenido 10, corte a 8 |
|---|---|---|---|---|
| W cortado a | 12 vevs | 12 vevs | 10 vevs | 8 vevs |
| vevs, ecuaciones F, ecuaciones D | 25, 13, 11 | 16, 4, 11 | 26, 14, 11 | 31, 19, 11 |
| sorteos con cero exacto | 4 de 4 | 3 de 3 | 4 de 4 | 3 de 3 |
| V | < 1e-106 | < 1e-102 | < 1e-105 | < 1e-116 |
| vev mayor, el mejor hallado | **0,76** | 1,01 | 1,06 | 0,90 |
| lo mínimo que permite D = 0 sola | 0,29 | 0,30 | 0,16 | 0,23 |
| primera ecuación fuera del corte | grado 14 | grado 13 | grado 11 | grado 9 |
| mayor F despreciada, en el mejor punto | 2e-6 | 1e-2 | 4e-3 | 1e-2 |

* Los coeficientes de grado 3 y 4 de M6 son los exactos. Los demás se sortean, y en el contenido 10 se sortean todos.
* Todos los ceros son transversales: las ecuaciones son independientes en el punto.
* D = 0 incluye las raíces ocultas. En M6 su fase impar las anula y en el contenido 10 no hay grupo oculto no abeliano.

**Por qué no cuentan como vacíos.** Las ecuaciones que nacen por encima del corte son 9 en el conjunto de 25 vevs de M6. Con ellas hay 22 ecuaciones para 14 direcciones, y la cuenta ya no cierra. Además, con vevs cercanos a 1 los grados altos no se hacen pequeños. No he probado que no haya puntos con vevs menores: la búsqueda se queda en mínimos locales.

**Qué darían esos puntos.**

* **Protón:** con la Z₄ᴿ exacta, QQQL, uude, udd, QdL y LHu son cero. Queda la dimensión 6.
* **Higgs:** μ no sale de W. Sale de K, del tamaño de la rotura de supersimetría.
* **Parejas extra:** todas tienen masa, pero algunas muy baja. En el punto de vev 0,76, la L más ligera está hacia 4e2 GeV y la d más ligera hacia 1e5 GeV. En los demás de M6 van de menos de 1 GeV a 1e11 GeV.
* **Yukawas:** en ese punto las raíces son 2, 1 y 3e-7 (up); 1, 1 y 8e-6 (down); 2, 0,09 y 0,01 (leptones). La jerarquía no es la medida.
* **Fuerzas** (un lazo, supercompañeros a 3 TeV, sin umbrales de la cuerda, *heuristic*): en el punto de 0,76 salen 1/α = 4, 16 y 20 a 5e17 GeV, que deberían coincidir. Sin las parejas extra serían 22, 26 y 28. En todos los puntos las parejas separan más las fuerzas. El menor desacuerdo es 6.

**Elegido contra reproducido.** Elegidos: el modelo, la simetría, el conjunto de vevs, el orden del corte y los coeficientes sorteados. Reproducido: ningún número medido. Explicado: la ausencia de los cinco operadores del protón y de μ en W.

**Búsqueda a todo orden en el contenido 10** (*numerical*, sin cerrar). Un recorrido de 30 minutos contando términos hasta 99 vevs da ocho conjuntos de 23 a 26 vevs que pasan la cuenta de ecuaciones. **No sirven:**

* Las cargas dejan en principio masas para todas las parejas, pero no hay ningún término real para las seis parejas e ni para los dos tripletes débiles hasta 3 000 vevs. Son partículas con carga y sin masa.
* A la matriz down le falta un rango hasta 99 vevs.

La pregunta con masas de tamaño razonable sigue abierta: el árbol paró al hallar esos ocho y no ha recorrido el resto.

**Regla de los grupos ocultos.** Estos programas no usan `RULE_I`. Usan una regla propia para componentes neutras de tripletes. He revisado los 1 512 monomios de M6 bajo sus cuatro raíces ocultas: ninguno está prohibido y ninguno contiene dos componentes de un mismo multiplete. En ese caso la regla exacta y la usada dan lo mismo. En el contenido 10 no hay nada que comprobar.

## 6. Corrección de R8240 a R8252

El punto de B565 (clase 23) usado para J1 y J2 se calculó con el atajo `RULE_I=shortcut`. Astra ha mostrado (R2398) que con la regla exacta W gana 74 monomios hasta grado 8, dos de ellos en las ecuaciones de los campos 66 y 67. V pasa de 2e-32 a 1e-10. **Ni el punto ni los 298 pasos son vacíos del modelo corregido.**

He vuelto a correr el punto de M1 (551D40AD725A, R7326) con las dos reglas. Hasta el grado usado, W tiene los mismos 807 términos y las 30 tiradas dan los mismos números. El atajo no lo toca. Pero R7610 ya avisó de otra cosa: es un cero de una W con **todos** los coeficientes sorteados, incluidos los de grado 3 y 4 que hoy se conocen.

| ID | ¿se apoya en el punto o en el atajo? | qué hacer |
|---|---|---|
| R8240 | no | se mantiene, comprobado aquí con otro código. Es menos nuevo de lo dicho: el núcleo está en R7110, R7360 y R7420 |
| R8241 | no, solo etiquetas | se mantiene |
| R8242 | no, solo etiquetas | se mantiene. Son elecciones del Higgs, no universos |
| R8243 | no | se mantiene |
| R8244 | no | se mantiene, con el matiz de que 4t = 0 incluye t = 0, que no protege μ. Núcleo ya en R7360 y R7361 |
| R8245 | no | es R7420 con otra notación: **no registrar aparte** |
| R8246 | no | se mantiene, y la sección 3 lo refuerza cuando la mezcla es la medida |
| R8247 | no | se mantiene |
| R8248 | la fórmula, no; sus valores, sí | la fórmula se mantiene y ha pasado la comprobación. Sin valores de J1 y J2 |
| R8249 | no usa ningún modelo | se mantiene |
| R8250 | **sí, entero** | **retirar.** La neutralidad de J1 y J2 bajo cargas es algebraica y sigue en R8248. El recorrido de ln J1 de 52 a 181 no va por vacíos |
| R8251 | **B565, sí; M1, no** | **retirar la mitad de B565** (−13,3). La de M1 (+2,1) queda como ejemplo con coeficientes todos sorteados, no como dato del modelo |
| R8252 | no, solo etiquetas | se mantiene como cuenta. Tener direcciones neutras no prueba que J1 y J2 se muevan entre vacíos |

En `relations.md` deben leerse como retirados: la frase del resultado sobre ln J1 de 52 a 181, los puntos «Neutralidad» y «Movimiento» de la sección 5 y la fila de B565 de la tabla de fuerzas. El rango de J1 y J2 en vacíos correctos lo lleva Astra (R2398 y R2399).

## 7. Límites

* El teorema de la sección 3 pide simetría exacta, masas y mezclas desde W y un axión universal. Sin LLH_uH_u solo vale la última columna.
* Con parejas extra ligeras solo he mirado t de orden 3 y una sola pareja.
* Los coeficientes de grado 5 o más son sorteos. Un cero inesperado de la cuerda cambiaría la cuenta en los dos sentidos.
* Las masas y Yukawas de los puntos usan solo el monomio más bajo de cada entrada. Con vevs cercanos a 1 eso da el orden de magnitud, no más.
* «A todo orden no hay solución» en M6 vale para coeficientes genéricos. Las fuerzas no incluyen umbrales de la cuerda.
* Un solo autor. La comprobación de la sección 1 es otro código, no otra persona.

## 8. Siguiente paso exacto

1. **Buscar t de orden 2 o 4 con una clase por tipo de materia y F = 0 a todo orden** en otros contenidos. El filtro es barato: una sola clase de Q y de L, 4t = 0, LLH_uH_u permitido. Después, la cuenta de ecuaciones. De los 26 contenidos mirados con esta simetría solo M6 y el contenido 10 pasan el primer filtro.
2. En M6, calcular si los primeros coeficientes de grado 14 (campo 41) y 16 (campos 25 y 218) son cero. Si no lo son, el conjunto de 25 vevs queda descartado.
3. En el contenido 10, repetir el árbol a todo orden pidiendo un término real de menos de 20 vevs en cada masa. Así se evitan los ocho conjuntos falsos.
4. Buscar entre los contenidos guardados de Z₃×Z₆ y Z₂×Z₆-II un carácter con t de orden 3, un elemento de orden 9 y una sola pareja d ligera: es el otro caso protegido de la sección 3.

## Títulos propuestos para el registro

* **R8280** (*symbolic*): E1 and E2 hold for any number of families and colours; the 4 in mu = 4t is ((colours + 1)/2)^2 at k_Y/k_2 = 5/3 and does not depend on the number of families
* **R8281** (*numerical*): R1 and R2 agree with a direct integration with up to six heavy pairs of seven kinds, to 2e-13; string thresholds and two loops not included
* **R8282** (*symbolic*): E1 holds modulo N by whole-number flux; of the orders 4, 6, 8, 12, 24 of arXiv:1102.3595 only 4 passes with hypercharge, for integral charges and equal levels
* **R8283** (*symbolic*): An exact symmetry with measured quark and lepton mixing and LLHuHu in W has one class for each of Q, u, d, L, e
* **R8284** (*symbolic*): With three families massive from W, universal classes, LLHuHu allowed and t of order 2^a 3^b above 1, QQQL, uude, udd, QdL and LHu are forbidden at every order
* **R8285** (*symbolic*): mu is neutral only for t of order 1, 2 or 4 and allowed in W only for order 1 or 3; without LLHuHu, order 2 allows udd and QdL together
* **R8286** (*symbolic*): For n families the automatic protection at orders 2^a 3^b holds for n = 3 or 5 mod 6; among 2 to 5 only three can also forbid QQQL by an ordinary symmetry
* **R8287** (*numerical*): None of the 1169 full-rank light-Higgs choices in the vev-set lists of M1, M2 and M4 has one class of Q and one of L; not independent universes
* **R8288** (*numerical*): In E16B8B00F3E2 and content 10 the clean Z4^R sets (8 and 6) are exactly those with one class per kind of matter
* **R8289** (*numerical*): E16B8B00F3E2 has transverse zeros of F and D with exact Z4^R, all pairs massive and ranks 3 when W is cut at 12 vevs; least largest vev found 0.76; nine further F equations start at degree 14 and above
* **R8290** (*numerical*): Content 10 has such zeros with W cut at 8 and at 10 vevs, all coefficients drawn; least largest vev found 0.90 and 1.06
* **R8291** (*heuristic*): At the 29 stored points of R8289 and R8290 the one-loop forces miss by 6 to 17 in 1/alpha at 5e17 GeV

* **R8292** (*symbolic*): With t of order 3, universal classes, LLHuHu allowed and one light d pair (or one octet) massive from K, mu is neutral and QQQL, uude, udd, QdL, LHu, dimension 6 from K and triplet exchange are all forbidden; an element of order 9 is needed

* **R8293** (*numerical*): Content 10: eight vev sets pass the count of F equations with terms to 99 vevs, but the e pairs and the weak triplets have no mass term up to 3000 vevs; the search with bounded mass orders is open

R8294 a R8299 quedan libres.

## Archivos

* [relations2_test.py](../scripts/relations2_test.py): la prueba dirigida; usa solo archivos del repositorio y pasa.
* [relations2_check.py](../scripts/relations2_check.py), [relations2_table.py](../scripts/relations2_table.py), [relations2_families.py](../scripts/relations2_families.py), [relations2_mixing.py](../scripts/relations2_mixing.py): secciones 1 a 4.
* [relations2_z4r.py](../scripts/relations2_z4r.py), [relations2_m6.py](../scripts/relations2_m6.py), [relations2_forces.py](../scripts/relations2_forces.py), [relations2_face.py](../scripts/relations2_face.py): sección 5.
* Datos: `data/relations2_*.json`. Los puntos están en [relations2_z4r_points.json](../data/relations2_z4r_points.json).

Referencias abiertas: Lee y otros, 1009.0905 y 1102.3595; Nir, hep-ph/9504312.
