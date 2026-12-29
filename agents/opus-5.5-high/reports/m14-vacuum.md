**Decisión de la construcción en 4D que cambia: M14 deja de ser la cuerda de trabajo para buscar un vacío y pasa a reserva. Tampoco vuelve M1. Las dos chocan con una misma regla, y conviene aplicarla a la siguiente cuerda antes de resolver nada.**

# M14: el protón se puede proteger del todo, pero entonces faltan masas

> **Nota (integración 52, 29 de diciembre de 2026).** Registrado como R10120 a R10129. **Corregido (R10223, [light-masses.md](light-masses.md)):** «basta que esa pareja L pese más de unos 10¹² GeV» vale solo para QQQL. Al romperse la supersimetría vuelve también udd, y el intercambio de un escalar d es más peligroso. Recontado desde los datos: 489 caracteres, ninguno con (3, 3, 3). En el conjunto de 22 vevs la matriz de leptones está completa solo mientras dos parejas L siguen ligeras.

Tarea `m14-vacuum`, `opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs propuestos R10120 a R10129 (R10130 a R10139 libres). Sin PR. Un autor, sin revisar.

M14 = 40658D881442, M1 = 551D40AD725A, M2 = 0D0A9B9832EE. «Vev» = campo neutro encendido. «Clase 61» y «clase 69» = las dos simetrías R de orden 3 que señaló R8261. «Pareja extra» = pareja de más, fuera de las tres familias; M14 tiene 14 (3 Q, 6 d, 3 L, 2 e). «Masa de W» = masa que sale del superpotencial, grande. «Masa de K» = la que solo aparece al romper la supersimetría, del tamaño m_S de las supercompañeras.

| Impuesto | Deducido | Contraejemplo |
|---|---|---|
| M14, supersimetría N = 1 en D = 4, clase 61 o 69, todos los campos permitidos encendidos | D = 0 posible, ningún U(1) de más y todas las parejas con masa permitida en W | No hace falta: es una existencia |
| Lo mismo, y que W dé masa a todas las parejas que puede | Las matrices de masa quedan con rango (up, down, leptones) = (3, 3, 1) en la 61 y (2, 2, 1) en la 69 | Un carácter con (3, 3, 3): ninguno entre 489 de siete cuerdas |
| Clase 61, F y D bajo control hasta grado 8, vevs de 0,35 como mucho, familias completas con 7 vevs como mucho | No caben a la vez las tres familias y masas de W para las parejas Q y d | Un conjunto que lo cumpla: el programa entero dice que no hay, con cada uno de los dos H_u que tienen top cúbico |

## Resultado

1. **Paso 1: las dos clases pasan la prueba literal.** No queda ningún U(1) y todas las parejas pueden pesar. *(numerical)*
2. **Pero ese mismo éxito las estropea.** Si W da masa a todas las parejas, en la clase 61 el electrón y el muon se quedan sin masa de W a todo orden. En la 69 fallan además un quark up y uno down, y vuelve el protón. *(symbolic, por clases)*
3. **La 61 tiene una virtud real.** Con todas las parejas pesadas, udd, uude y QQQL están prohibidos a todo orden entre los quarks y leptones ligeros. El protón queda protegido mientras la simetría R sea exacta. *(symbolic)*
4. **Paso 2: no encuentro vacío en la 61, y sé qué lo impide.** Pedir masa para las tres parejas Q con 7 vevs o menos ya choca con F = 0 en grado 4. Si se aceptan masas de hasta 14 vevs, todas las parejas caben con F controlada hasta grado 6. Al pedir también las tres familias y grado 8, deja de haber solución. *(numerical)*
5. **Neutrinos (prueba pedida por el coordinador): fallan.** Los conjuntos de 21 y 26 vevs y las clases 61 y 69 solo dan masa a un neutrino. La mezcla de quarks, en cambio, sí está permitida en todos. *(symbolic)*
6. **Paso 3: ni M14 ni M1.** Un protón protegido solo a medias tampoco salva a M14, y M1 cae por `m1-joint`.

## 1. Lo que permiten las clases 61 y 69

Con todos los campos de la clase encendidos (techo, no vacío):

| | clase 61 | clase 69 |
|---|---:|---:|
| campos encendidos | 46 | 44 |
| U(1) de más; generadores ocultos sin romper | 0; 0 | 0; 0 |
| campos que D = 0 permite mantener encendidos | todos | todos |
| parejas que no pesan a ningún orden | ninguna, salvo el par de Higgs | ninguna, salvo el par de Higgs |
| ecuaciones F frente a direcciones con D = 0 | 40 (3 dependientes) y 32 | 37 (2) y 28 |
| rangos (up, down, leptones) por clases | **(3, 3, 1)** | **(2, 2, 1)** |
| neutrinos ligeros con masa en W | 1 | 1 |
| quarks Q ligeros en la misma clase | los tres | dos |
| udd · QdL entre estados ligeros | udd prohibido | **los dos permitidos** |

Cada orden mínimo sale de un programa entero, y su solución pasa después por la regla completa (momento izquierdo y derecho, imágenes del intercambio).

**La 69 queda apartada.** Pierde un quark up y uno down y no protege el protón.

## 2. Corrección a la lectura de R8261

R8261 decía que las clases 61 y 69 «permiten matrices completas». Es cierto, pero solo con ciertos repartos. En ellos algunas parejas pesan por K **aunque la clase les permita pesar por W**. Ese reparto se elegía a mano. Para que ocurra, sus términos de W tienen que faltar.

Con todos los campos encendidos no faltan: las parejas L que habría que dejar ligeras en la 61 reciben masa con 1 a 5 vevs.

Además, esos repartos tienen su propio coste:

| reparto de R8261 | neutrinos con masa | protón | fallo de fuerzas, m_S = 3 TeV | con m_S = 10¹¹ GeV |
|---|---:|---|---:|---:|
| 61, dos L por K | **1** | solo QQQL | 2,4 a 4,3 | 0,3 a 3,6 |
| 61, una L y una e por K | 3 | QQQL, uude y QdL | 1,4 a 5,3 | 0,7 a 4,4 |
| 69, con 2Q 2d 1e 2L por K | 1 | QQQL, uude y udd | 16 | 0 a 0,9 |
| 69, con 2Q 2d 3L por K | 2 | QQQL, uude y udd | 21 | 0,3 a 1,7 |

El margen va de permitir parejas a 10⁻⁴ de la escala de cuerdas a exigir 10⁻². Se tolera 0,5. En la 69 hay además otras dos variantes, con cinco d por K, que no pasé por las fuerzas.

## 3. La regla que hay detrás

R8260 ya la contenía: si W tiene clase de orden 3 y μ viene de K, el número de parejas que pesan por K cumple

    1 + n_L + n_e − n_Q − n_d = múltiplo de 3.

Con todas las parejas en W los n valen cero, queda 1 y no es múltiplo de 3. Entonces **alguna matriz de masa tiene determinante cero a todo orden**.

* *Comprobación:* 489 caracteres de siete cuerdas A2³, elegidos ya en `controlled-sets` con μ en K. Ninguno da (3, 3, 3). La mejor suma de los cuatro rangos es 10; hacen falta 11.
* *Qué escapa:* una simetría de orden distinto de 3, un Higgs ligero protegido de otra forma, o parejas a la escala m_S.
* *M2:* su conjunto de 32 vevs no conserva simetría R, así que esta regla no lo toca. Tampoco lo salva: sus problemas eran otros.

**Una salida que sí merece recordarse** *(heuristic en tamaños; rangos comprobados con matrices al azar)*. Al romper la supersimetría, las parejas extra se mezclan un poco con las familias. Las masas que faltaban aparecen entonces con tamaño

    acoplo del leptón con el Higgs  ≈  (acoplo original, de orden 1) × m_S / masa de una pareja L.

En la clase 61 los dos leptones sin masa son justo los más ligeros. Con m_S = 10¹¹ GeV harían falta dos parejas L de unos 10¹⁴ GeV (muon) y unos 10¹⁶ GeV (electrón). El operador QQQL aparece con la misma mezcla y m_S se cancela en la estimación del protón: basta que esa pareja L pese más de unos 10¹² GeV. **No es una predicción:** no hay vacío donde aplicarla. Tampoco está calculado lo que hace con el protón la ruptura de la simetría R.

## 4. La búsqueda de F = 0 en la clase 61

Un programa entero elige los campos. Exige D = 0 en las direcciones que conmutan, vevs de 0,35 como mucho y que ninguna ecuación F empiece con un solo término. También pide más campos que ecuaciones.

**Qué estorba.** Añadiendo condiciones una a una:

| se pide masa de W (hasta 7 vevs) para | F controlada hasta | ¿hay conjunto? |
|---|---|---|
| todas las Q, d y e | sin F | sí |
| todas las Q, d y e | grado 3 | sí |
| las tres Q | grado 4 | **no** |
| las tres Q | grado 5, con vevs hasta 1 | **no** |
| las seis d | grado 5 | sí |
| las seis d | grado 8 | **no** |

**Qué se consigue.**

| conjunto (clase 61) | parejas con masa hasta 7 vevs | familias | F = D = 0 | qué falla |
|---|---:|---|---|---|
| 25 vevs | 11 de 14 | incompletas | V < 10⁻¹²¹ hasta grado 9 | la tercera Q sale a 0,5–5 GeV en tres puntos, y dos d necesitan 13 vevs o más |
| 24 vevs, masas largas permitidas | las 14 | no pedidas | grado 6, sin resolver el punto | control insuficiente |
| 22 vevs, H_u = 68.1 | 7 de 14 | **las tres matrices completas**, con 7 vevs como mucho | V < 10⁻¹³⁸ hasta grado 8 | una Q y una d sin masa de W hasta 30 vevs, y la clase les prohíbe la de K; solo un neutrino |
| tres familias y las Q y d hasta 14 vevs | – | completas | grado 8 | **no hay conjunto** |

La última fila se repitió para los dos H_u con top cúbico (68.1 y 24.1). Quitando la condición sobre Q tampoco hay solución con ninguno de los dos. Quitando la condición sobre d, solo lo miré con 68.1: tampoco.

El conjunto de 25 vevs deja en grado 10 una F que no puede cancelar. Equivale a m_S ≈ 1,6·10¹¹ a 1,7·10¹² GeV, y las fuerzas fallan por 0,73 a 0,99 tras un ajuste corto. Una Q de pocos GeV está excluida por los aceleradores.

## 5. ¿Basta un protón protegido a medias?

El producto de los dos acoplos peligrosos tiene que ser menor que 8·10⁻³³ · m_S² (m_S en GeV). La masa del Higgs no deja subir m_S de unos 5·10¹¹ GeV.

| | producto que da la cuerda | m_S que haría falta | qué pasa ahí |
|---|---|---|---|
| **M14, 21 vevs** | 0,005 a 0,03, sin ningún vev | 10¹⁵ GeV | fuera del Higgs. Con m_S = 5·10¹¹ sobran entre 6 y 7 órdenes; harían falta unos 12 vevs de 0,2 |
| **M14, 26 vevs** | 3·10⁻²⁰ a 8·10⁻²⁰ | 3·10⁶ GeV | el protón pasa. Pero su F sobrante pide m_S ≈ 4·10¹⁰: ahí las fuerzas fallan por 3,7 a 3,9 en tres ajustes, y rangos (2, 2, 3) con un neutrino |
| **M14, clase 61** | cero mientras la simetría R sea exacta | – | no hay conjunto con la materia |
| **M1** (de `m1-joint`) | operadores de dimensión 5 | 4·10⁹ a 10¹¹ GeV | fuerzas y protón fallan juntos por 2,6 como mínimo; dos neutrinos sin masa; sin mezcla de quarks |

**Veredicto.** M14 es mejor laboratorio que M1: permite mezcla de quarks y tiene una clase con número bariónico exacto. Ninguna de las dos merece ahora otra búsqueda de vacío. Las paso a **reserva**.

## 6. Prueba de clases pedida: mezcla y neutrinos

| conjunto de M14 | rangos (u, d, e) | neutrinos con masa | N sin pareja | clases de los tres Q |
|---|---|---:|---:|---:|
| 21 vevs | (2, 2, 3) | 1 | 0 | 2 |
| 26 vevs | (2, 2, 3) | 1 | 0 | 2 |
| clase 61, y los cuatro conjuntos probados | (3, 3, 1) | 1 | 0 | 1 |
| clase 69 | (2, 2, 1) | 1 | 0 | 2 |

Prueba 1 (dos Q en la misma clase): pasan todos. Prueba 2: **no pasa ninguno**. Los rangos son por clases y con toda pareja que W pueda dar; son un máximo.

## 7. Elegido, reproducido y reservado

| | |
|---|---|
| **Elegido** | cuerda, clase R, campos encendidos, direcciones planas (16 reales en el conjunto de 25 vevs), m_S y coeficientes sorteados |
| **Reproducido a la vez** | nada medido |
| **Reservado** | masas de familias, mezclas y neutrinos: fallan antes por clases, así que no se han usado |

## Límites

* «No hay conjunto» lo dice un programa entero en coma flotante, sin certificado racional. Vale para vevs de 0,35 como mucho y los órdenes indicados.
* Pedir más campos que ecuaciones es una regla de conteo, no un teorema. Con H_u = 24.1 intervienen además cortes numéricos (grupos de ecuaciones sin cero pequeño).
* Supuse que el Higgs ligero es 68.1 o 24.1. No miré mezclas de varios H, ni 72.1, que no tiene top cúbico.
* No cierro M14: hay más caracteres y otros órdenes de simetría. No hace falta para decidir.
* Coeficientes sorteados desde grado 3; fuerzas a un lazo y sin umbrales de cuerda; ruptura de supersimetría sin calcular.
* El producto del protón es una estimación de órdenes con sabores genéricos.

## Títulos propuestos para el registro

* **R10120** *(numerical)* In M14 (40658D881442) the R classes 61 and 69 of R8261, with every allowed neutral field on, leave no extra U(1), solve D = 0 on the Cartan torus and allow a W mass for every extra pair. *R8261.*
* **R10121** *(symbolic)* When W gives mass to every pair it can, class 61 has ranks (3, 3, 1) for up, down and leptons and class 69 has (2, 2, 1); the full matrices of R8261 need pairs kept out of W by hand. *R8261, R8260.*
* **R10122** *(symbolic)* None of 489 order-3 R characters of seven A2^3 strings, all with mu from K, has three full Yukawa matrices when every extra pair weighs through W, as the count of R8260 requires. *R8260.*
* **R10123** *(symbolic)* In class 61 of M14 with every extra pair in W, udd, uude and QQQL are absent at every order between light states; Q d L stays allowed. *R8261.*
* **R10124** *(symbolic)* The 21- and 26-vev sets of M14 and its classes 61 and 69 allow quark mixing but only one seesaw neutrino mass. *R8191, R8261.*
* **R10125** *(numerical)* In class 61 no set of vevs gives the three Q pairs masses of up to seven vevs once every F equation to degree 4 needs two first terms. *R10120.*
* **R10126** *(numerical)* In class 61, with H_u = 68.1 or 24.1 and vevs up to 0.35, no set has full family matrices to seven vevs, Q and d pairs to fourteen vevs and F controlled to degree 8. *R10120.*
* **R10127** *(numerical)* Class 61 has a 22-vev set with the three family matrices full to seven vevs and F = D = 0 to degree 8 (V < 1e-138), and a 25-vev set with eleven of fourteen pairs and V < 1e-121 to degree 9; both leave coloured pairs without a usable mass. *R10120.*
* **R10128** *(heuristic)* The rank lost by the count of R8260 comes back at relative size m_S over the mass of the extra pair, through its mixing with the families by K. *R10122.*
* **R10129** *(numerical)* The 26-vev set of M14 passes the dimension 4 proton estimate at m_S = 4e10 GeV, the scale of its leftover F, but its forces miss by 3.7 to 3.9 after three bounded descents. *R8263.*

**Nota sugerida para R8261:** «permiten matrices completas» vale solo si parejas que W podría hacer pesadas se quedan fuera de W (R10121).

## Siguiente paso exacto

Antes de abrir otro vacío, pasar a cada cuerda candidata tres pruebas de segundos, por este orden:

1. la cuenta de R8260 con el orden real de su simetría R. Si es 3, μ viene de K y todas las parejas pesan por W, parar;
2. rangos (3, 3, 3) y al menos dos neutrinos (`m14_vacuum_neutrinos.py`);
3. la tercera pareja Q con F hasta grado 4 (`m14_vacuum_control.py`).

La primera candidata natural es una cuerda cuyo Higgs quede ligero por una simetría de orden distinto de 3.

## Reproducir

Desde `scripts/`, con `PYTHONPATH=../../../src:.` y los ficheros de etiquetas y clases de `controlled-sets`: `m14_vacuum_orders.py`, `m14_vacuum_search.py`, `m14_vacuum_control.py`, `m14_vacuum_neutrinos.py` (usa `m1_joint_classes.py` de la rama `m1-joint`), `m14_vacuum_mixing.py` y `m14_vacuum_forces.py`. Los puntos salen de `controlled_sets_zero.py` y `controlled_sets_tune.py`. Datos en `data/m14_vacuum_*.json`.
