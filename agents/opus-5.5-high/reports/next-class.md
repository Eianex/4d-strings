# Qué clase viene después de S5c: el giro Z6-I con dos bloques E₆ intercambiados

> **Corrección del 24 de diciembre de 2026.** La sección 4.1 y la condición 4 valen para un grupo de giros con **un solo generador**. Con dos, la adjunta puede desaparecer: hace falta que todos los elementos que intercambian giren ese plano 180° y que ninguno de los que no intercambian lo mueva (R6420 a R6423, [`local-adjoint-theorem.md`](local-adjoint-theorem.md)). Z6-II con un segundo generador no queda descartado.

Tarea `next-class`, opus-5.5-high (Opus 5.6), 23 de diciembre de 2026. Es un balance de R6000 a R6163 para diseñar el siguiente modelo.

«Vev» es el valor de un campo en el vacío. «Orden n» es un acoplo con n vevs. «Par» es una pareja de partículas de más que podría pesar sola. «Nivel» es el número k con el que entra cada fuerza en 1/α_a = k_a/α; el color y la débil de todos nuestros candidatos tienen nivel 2. m_S es la masa común de las superpartículas. θ es el giro de orden 6.

## 1. Resultado

**Recomiendo cambiar el giro de la derecha: de Z6-II, (1/6, 1/3, 1/2), a Z6-I, (1/6, 1/6, −1/3), y conservar el intercambio de dos bloques E₆.** Todavía no tengo un modelo de esa clase con tres familias.

1. **Los octetes son inevitables en la clase actual y dejan de serlo con Z6-I.** Con el intercambio y un giro de 180° a la derecha, cada fuerza de nivel 2 lleva una adjunta sin masa. De los giros de orden 6, solo Z6-I no la fuerza. *Symbolic en el sector sin torcer.*
2. **Z6-I tampoco tiene módulos del toro.** No queda un área que ajustar, que fue lo que estropeó la prueba del charm. *Symbolic; comprobado en los 21 modelos en los que lo conté.*
3. **Se conserva lo bueno:** 5/3, niveles (2, 2, 10/3) y cargas eléctricas normales a toda masa. *Numerical: hay modelos consistentes así.*
4. **Lo que falta es el número de familias.** En 31 modelos salen entre 0 y 13 Q netos, a menudo con sextetes de color. Ninguno da tres familias exactas. No es una clasificación.
5. **El nivel 2 no explica los demás problemas.** Ni los pares sobrantes ni el desajuste de las fuerzas vienen de él. Los modelos de nivel 1 también tienen pares, y además cargas fraccionarias.
6. **Color a nivel 1 con débil a nivel 2 no sirve.** Es incompatible con 5/3 y cargas normales a la vez, y los acoplos medidos se cruzarían a 10⁵ GeV.

## 2. Los candidatos frente a las pruebas

Sí = pasa; no = falla; ? = no calculado. «Extras» son copias de más, contadas como pares.

| | órbita 0 y S | órbita 5 | S5 / S5b / **S5c** | 610 | 2532 | E | P / P2 / P3 |
|---|---|---|---|---|---|---|---|
| supersimetría | sí | sí | sí | no | no | no | no, con borde supersimétrico |
| tres familias netas | sí | sí | sí | sí | sí | sí | sí |
| k_Y/k_2 = 5/3 y cargas normales a toda masa | sí | sí | sí | sí | sí | sí | sí |
| extras en un punto general | 81 + 59 en los sectores torcidos | muchos (420 fermiones) | dᶜ 7 / 8 / 7, L 7 / 8 / 7; S5: Q, uᶜ, eᶜ 1; S5c: (3,2) 1 | dᶜ 14, L 20, Q, uᶜ, eᶜ 2, (3,2) 1 | dᶜ 3, L 5, eᶜ 2, Q, uᶜ 1 | ? | P: dᶜ 4, L 4, eᶜ 2 |
| octetes y tripletes sin masa | 2 y 2 | sí | 1, 1 / 1, 1 / **2, 2** | 1 y 1 (fermiones) | un triplete y un sextete de color, cargados | ? | no en P |
| estable a nivel árbol | sí | sí | sí, en vevs elegidos | silla en el punto racional; región buena aparte | **no** (cuártico) | **no** (cúbico) | sí en el valle, con masas a un lazo |
| estable a un lazo | no toca | no toca | no toca | **no**, sillas | **no** | **no** | **no**, escalares del interior |
| solo el Modelo Estándar | **no**, queda U(1)′ | sí, hasta orden 6 | **sí** | sí, sin comprobar el movimiento | B − L sobra | ? | P con lectura 331; P2 **no** |
| primer Yukawa del top | 2 vevs | 5 vevs si F = 0 | 4 / 5 / **2** | 0 en el punto racional, no en la región | ? | ? | 1 |
| rangos de Yukawa | up o leptones, no los dos | tardíos | S5c: 2–3 up, 2–3 down (hasta orden 16) | up ≤ 2 | 3 permitidos con vevs | ? | 3, 3, 3 permitidos |
| todos los pares pesados | no | 7 de grado | S5c: **sí hasta orden 16, no a todos** | permitidos | choca con el protón | ? | permitidos |
| protón | con simetría R, sin leptones | R imposible | paridad de materia; QQQL queda | sin protección | no protegido con esas masas | ? | solo sin masas |
| tres fuerzas en M_s | α₁ falla en 11 unidades | ? | **no**: 1/α₁ falla en 2,2–2,9 con m_S = m₃/₂ | ? | ? | ? | ? |
| toro fijado | no | no | no | no | no | sí, pero silla | en el valle, a m₃/₂ fija |
| dilatón fijado | no | no | no | no | no | no | no |

Las órbitas 2, 3, 4 y 6 no entran en la tabla: con niveles (2, 2) y 5/3 tienen siempre alguna carga eléctrica fraccionaria (R6064).

Fuentes: R6000–R6022, R6040, R6050–R6062, R6063–R6067, R6074, R6077–R6079, R6086, R6090–R6102, R6104–R6120, R6126–R6163, y los informes `s5c-decision`, `model-s5`, `yukawa-610`, `model-p` y `models-p2-p3`. `s5c-decision` está leído en su rama y aún no tiene número de registro.

## 3. Qué falla por el modelo y qué falla por la clase

| fallo | ¿de quién es? | por qué |
|---|---|---|
| octetes y tripletes sin masa | **de la clase** | sección 4.1, demostrado |
| su masa natural es la del gravitino | **de la clase** | son módulos del toro: potencial cero hasta romper la supersimetría (R6069, R6128) |
| 16 módulos del toro, y con ellos áreas que se ajustan a mano | **de la clase** | θ vale −1 en dos direcciones derechas y en ocho izquierdas |
| muchos pares D–dᶜ y H_u–L | de todos los modelos vistos, **no demostrado** | cada modelo tiene de 4 a 20. No he encontrado una razón que obligue; la literatura de nivel 1 también los tiene |
| el top llega tarde | casi de la clase | con un giro Z6-II, uᶜ solo puede salir quiral de θ² o θ⁴, que tienen un plano fijo. Solo P y el 610 racional bajan de dos vevs |
| masa para todos los pares y W = 0 a la vez | del vacío | en S5c es imposible a todos los órdenes y posible hasta orden 16 |
| 1/α₁ en M_s | no viene del nivel | sección 4.2 |
| sillas sin supersimetría | de cada subclase | tres causas distintas: cúbicos con módulos (610, E), cuárticos (2532), empujón distinto en cada borde (P, P2, P3) |
| dilatón | de todos | ningún potencial a un lazo ni un solo condensado lo sujeta |
| cargas eléctricas normales | **virtud de la clase** | a nivel 1 con 5/3 es imposible sin SU(5) entero: sección 5, condición 1 |

## 4. ¿Es el nivel 2 el problema?

### 4.1 Los octetes: sí, pero solo con ciertos giros

Al intercambiar dos bloques iguales, cada generador de fuerza J sale dos veces: J¹ y J².

* La suma J¹ + J² no cambia y da la fuerza de nivel 2.
* La diferencia J¹ − J² cambia de signo. Es otra copia de la adjunta, con masa cero en el lado izquierdo.
* Esa diferencia sobrevive si el lado derecho aporta otro signo −1, es decir, **si θ gira un plano en 180°**.

En Z6-II, (1/6, 1/3, 1/2), el tercer plano gira 180°. **Siempre queda una adjunta por cada factor de nivel 2.** En Z6-I, (1/6, 1/6, −1/3), ninguno. *Symbolic para el sector sin torcer. En los sectores torcidos puede haber otras y hay que mirarlo.*

La primera mitad se sabe desde hace treinta años: Aldazabal, Font, Ibáñez y Uranga ([hep-th/9410206](https://arxiv.org/abs/hep-th/9410206)) construyen así teorías unificadas de nivel 2 y observan que el campo que rompe la simetría se comporta como un módulo.

Con dos factores 2 y 3 en el orden del giro:

| giro con N = 1 | ¿orden par? | ¿gira 180°? | ¿nivel 2 sin adjunta forzada? |
|---|---|---|---|
| Z3 | no | no | no hay intercambio |
| Z4, Z8-II, **Z6-II**, Z12-II | sí | sí | no |
| **Z6-I**, Z8-I, Z12-I | sí | no | **sí** |

**Con orden 6 solo queda Z6-I.** A nivel 3, con tres bloques en ciclo, el mismo argumento prohíbe los giros de 120°. Con orden múltiplo de 3 solo queda Z12-II.

### 4.2 Las fuerzas: el nivel no las empeora

Con niveles iguales, k se cancela en los cocientes. Nivel 1 y nivel 2 piden lo mismo. A un lazo, con el Modelo Estándar por debajo de m_S y el supersimétrico por encima, en M_s falta esto:

| m_S (GeV) | 1/α₃ − 1/α₂ | 1/α₁ − 1/α₂ |
|---:|---:|---:|
| 10³ | +1,7 | −3,3 |
| 10⁵ | +1,5 | −4,4 |
| 10⁹ | +1,2 | −6,8 |

Lo tienen que tapar las partículas de más. La cuenta es una suma de logaritmos, ln(M_s/m):

| m_S (GeV) | con octetes y tripletes | con pares Q y dᶜ |
|---:|---|---|
| 10³ | 10,4 y 10,3: **un octete y un triplete a 1,2·10¹³ GeV** | 10,3 y 20,9: **un Q y dos dᶜ, los tres a unos 10¹³ GeV** |
| 10⁹ | 16,8 y 21,3: dos y dos, a 7·10¹³ y 7·10¹² GeV | 19,1 y 26,7: dos Q y tres dᶜ, a unos 2–4·10¹³ GeV |

* **Las adjuntas ayudan a las fuerzas si pesan unos 10¹³ GeV.** Lo propusieron Bachas, Fabre y Yanagida ([hep-th/9510094](https://arxiv.org/abs/hep-th/9510094)). Nuestro problema es que su masa natural es m₃/₂, y m₃/₂ también manda en m_S.
* **Sin adjuntas hay otra salida:** pares Q y dᶜ sin su compañero L. Pesan por vevs, así que su masa puede separarse de m_S. *Un lazo, sin umbrales de la cuerda: numerical la cuenta, heuristic la lectura.*
* **Los niveles distintos no valen.** Con color a nivel 1 y débil a nivel 2, los acoplos medidos solo se cruzan a 10⁵ GeV. Al revés no se cruzan nunca.

### 4.3 Qué hacen los modelos de nivel 1

He leído [hep-ph/0511035](https://arxiv.org/abs/hep-ph/0511035) (Buchmüller y otros), [hep-th/0611095](https://arxiv.org/abs/hep-th/0611095) y [0708.2691](https://arxiv.org/abs/0708.2691) (Lebedev y otros) y [1009.0905](https://arxiv.org/abs/1009.0905) (Lee y otros).

| paso | modelos |
|---|---:|
| Z6-II con dos líneas de Wilson, cuatro desplazamientos | 32 180 |
| tres familias, Higgs y sobrantes por parejas | 223 |
| las parejas pesan en direcciones D = 0 (dos de los desplazamientos) | 190 |
| y además el top es cúbico | 87 |
| paridad R exacta, con todas las parejas pesadas | 15 |

* **Familias por geometría.** Dos familias son 16 completos de SO(10) en dos puntos fijos equivalentes. La tercera sale del interior. Tres puntos equivalentes fallan: siempre aparecen exóticos quirales.
* **El top es cúbico.** En el ejemplo de 0511035, Q y uᶜ de la tercera familia viven en el interior y su Yukawa es un acoplo gauge.
* **También tienen pares.** El ejemplo de 0611095 tiene 4 pares dᶜ, 5 de dobletes y además 4 + 4 tripletes de carga 1/6 y 20 + 20 singletes de carga 1/2.
* **Los pagan con cargas fraccionarias.** Es inevitable a nivel 1 con 5/3 (condición 1 de la sección 5). Todos esos estados tienen que pesar.
* **No escapan del todo a la tensión de las simetrías R.** Dan masa a los pares con vevs hasta orden 6 u 8. En 0708.2691 dicen que F = 0 no se ha comprobado en todos. En el vacío con simetría R de orden 4 de 1009.0905, las matrices de down y de leptones se quedan en **rango 2**, por un Z₂ que no pueden romper. Es lo mismo que nos pasa en V12.

**En resumen:** los pares no son culpa del nivel 2. Sí lo son los octetes, y solo por elegir Z6-II. Lo que el nivel 1 tiene y nosotros no es el top cúbico.

## 5. Condiciones para el próximo modelo

| | condición | justificación | estado |
|---|---|---|---|
| 1 | con 5/3: (k₃ + 2k₂)/3 entero y mayor que 1 | cargas normales a toda masa con 5/3 piden un vector F de la red con F²/2 = k₃/3 + k₂/4 + k_Y/4. Si vale 1, F es la raíz de un bosón X y queda SU(5) entero. **(1,1) falla por eso; (1,2) y (2,1), porque no es entero** | symbolic; a nivel 1, R2061 |
| 1b | los bloques que se intercambian no pueden ser redes unimodulares sueltas (por ejemplo, dos E₈) | con ellos 5/3 deja SU(5) entero a cualquier nivel; E₆⁴ lo evita por el pegamento entre bloques | R2143, numerical |
| 2 | k₃ = k₂ | acoplos medidos, sección 4.2 | numerical, un lazo |
| 3 | por 1 y 2, niveles (2, 2, 10/3) o (3, 3, 5) | | symbolic |
| 4 | con nivel 2, θ sin giros de 180°; con nivel 3, sin giros de 120° | sección 4.1. Se puede renunciar si algo da a las adjuntas unos 10¹³ GeV sin fijar m_S | symbolic; la salida, heuristic |
| 5 | tres familias, e Y sin anomalía: Q = L en número neto | si Y se mezcla con el U(1) anómalo, el fotón pesa | symbolic |
| 6 | ningún módulo del toro sin fijar, o una razón que lo fije | en S5c el área fue un número ajustado, y el acierto del charm no era señal (R6163) | heuristic |
| 7 | top con cero o un vev | con dos vevs hizo falta un toro grande y el desarrollo falló: parámetro 1,3–2 (R6162) | heuristic |
| 8 | paridad de materia que deje pares a los mesones ocultos | si no, el condensado la rompe (R6159) | symbolic en S5c |
| 9 | todos los pares pesados con W = F = 0 hasta un orden que haga pequeño a W | `s5c-decision`: exacto es imposible en S5c, orden 16 basta | symbolic en S5c |
| 10 | pares Q y dᶜ que sumen los logaritmos de 4.2 | | numerical, un lazo |
| 11 | fuerza oculta que dé m₃/₂ de acuerdo con m_S | en S5c da 10¹⁵–10¹⁷ GeV y hacen falta 10¹⁰ | heuristic |
| 12 | si no hay supersimetría: sin cúbicos con módulos, sin cuárticos negativos y sin campos del interior ligeros | las tres causas de la sección 3 | la primera y la segunda, symbolic y numerical; la tercera, heuristic |

### Filtros, del más barato al más caro

| | filtro | coste por modelo |
|---|---|---|
| 1 | niveles y tipo de giro: condiciones 1 a 4 | nada: se decide en papel |
| 2 | existe F con F² = 4, F·h entero, F en la red | milisegundos |
| 3 | grupo de gauge del sector sin torcer: color, débil suelta y F en la posición buena | segundos |
| 4 | tres familias, Y sin anomalía, adjuntas torcidas, (3,2) y sextetes exóticos | 30–90 s |
| 5 | grupo oculto y su contenido; Tr q | gratis después del 4 |
| 6 | top con cero o un vev por reglas de selección | minutos |
| 7 | paridad de materia, D = 0 y pares pesados, con programas enteros | minutos u horas |
| 8 | **fuerzas a uno y dos lazos con el contenido ligero de ese vacío** | minutos |
| 9 | W y F a todos los órdenes | horas |
| 10 | amplitudes de cuerda | días |

**La lección de S5c está en el orden.** Calculamos amplitudes (10) y ajustamos fuerzas (8) sobre V, que no era un vacío. El 7 y el 9 van antes que el 10, y el 8 siempre con el contenido del vacío.

## 6. Prueba de viabilidad: Z6-I con dos bloques E₆ intercambiados

**Construcción.** Es la red N(E₆⁴) de siempre, con el mismo intercambio a la izquierda. Cambia la clase de Weyl de la derecha: tres ciclos A₂, dos de ellos con −1, en vez de A₅ × A₁. El plano del espacio-tiempo puede salir del bloque fijo (caso A) o del bloque reflejado (caso B). El resto es un desplazamiento h = m/6 con 3h² entero.

**El mismo desplazamiento con los dos giros** (caso A, grupo con cuatro SU(3) de nivel 2):

| | Z6-II | Z6-I |
|---|---:|---:|
| fermiones de Weyl | 346 | 346 |
| supersimetrías | 1 | 1 |
| adjuntas sin torcer en cada SU(3) de nivel 2 | 1 | 0 |
| adjuntas en los sectores torcidos | 0 | 0 |

**La muestra de Z6-I:**

| | modelos | qué sale |
|---|---:|---|
| débil dentro de SU(3) | 17 (10 en A, 7 en B) | una supersimetría, sin anomalías no abelianas, sin adjuntas, 5/3 y cargas normales. Q netos en A: 6, 8, 9 o 10, siempre con sextetes. En B: de 0 a 13 |
| con otro desplazamiento de orden 2, que corta SU(3) débil a SU(2) | 14 (12 en A, 2 en B) | consistentes, salvo los desplazamientos que no ajustan niveles, ya descartados; cero módulos del toro y siempre un U(1) anómalo. Dos tienen adjuntas en θ³ |

* **El más cercano:** SU(2)₂ × SU(3)₂² × SU(4)₁, con 326 fermiones y sin exóticos netos. Neto: 7 Q, 5 uᶜ, 9 dᶜ, 3 L y 9 eᶜ. **No vale:** Q ≠ L, así que esa Y se mezcla con el U(1) anómalo.
* **En el caso B** hay modelos sin sextetes. Uno tiene, neto, 3 L y 1 uᶜ, y con la quiralidad contraria 3 dᶜ, 3 eᶜ y 1 Q. No son familias.
* **Un aviso del repositorio.** En Z6-I no se puede contar «una familia por punto fijo, tres puntos» (R1764). Las tres familias tendrían que salir de una suma entre sectores, como ya pasa en nuestros modelos Z6-II.
* **Una ventaja del mismo origen.** En Z6-I los sectores θ y θ² tienen solo puntos fijos aislados. Q puede salir de θ y uᶜ de θ², los dos quirales sin ayuda, y θ·θ²·θ³ permite un Yukawa cúbico (R2184). *Es una posibilidad por reglas de selección; no la he comprobado en un modelo.*

Estado de toda la sección: *numerical*, con el motor modular exacto. No la he comprobado con un segundo método.

Código: [e6_next_class.py](../scripts/e6_next_class.py) y [e6_next_class_forces.py](../scripts/e6_next_class_forces.py). Datos: [e6_next_class.json](../data/e6_next_class.json).

## 7. Clases propuestas

| | clase | a favor | en contra | primer cálculo |
|---|---|---|---|---|
| **1** | Z6-I con E₆ ↔ E₆ y un desplazamiento extra de orden 2 | sin adjuntas forzadas ni módulos del toro; 5/3 y cargas normales; orden 6; motor listo | no hay aún tres familias; los U(1) sobrantes y el dilatón siguen ahí | clasificar los desplazamientos módulo el grupo de Weyl y pasar los filtros 2 a 4 |
| **2** | la misma red con Z12-I, (1/12, 1/3, −5/12) | tampoco fuerza adjuntas; 12 = 2²·3; más sectores donde repartir familias | sale de la preferencia por el orden 6; no he comprobado que exista | ajuste de niveles y consistencia con el elemento de Coxeter de E₆ a la derecha |
| **3** | Frente B: elementos izquierdos de forma 6A que incluyen el intercambio, con Z6-I | une la forma 6A de moonshine con el nivel 2. El censo de R1442 no permitía permutar bloques | nada garantiza F ni las tres familias | añadir permutaciones al censo con `front_b39.six_a_elements` y buscar F con F² = 4 y D₁ = 3 |

La clase 1 va primero porque es la única cuya viabilidad está calculada. Las tres trabajan en la red de cargas y no piden una variedad compacta: encajan en el Frente A (#605). La 3 es del Frente B (#606).

**Si la clase 1 no da tres familias en la clasificación completa,** se cierra y se pasa a la 3. No conviene relajar 5/3 ni las cargas normales.

## 8. Límites

* La prueba de Z6-I es una muestra pequeña con semillas fijas. No dice que haya tres familias ni que no las haya.
* El argumento de la adjunta cubre el sector sin torcer. En θ³ aparecen adjuntas en algunos modelos.
* Quitar los módulos del toro **no fija el dilatón** ni los campos de los sectores torcidos.
* Sin octetes ni tripletes, las fuerzas necesitan pares Q y dᶜ a unos 10¹³ GeV. Nadie los ha buscado aún en Z6-I.
* Las fuerzas están a un lazo, con una sola m_S y sin umbrales de la cuerda.
* Los «?» de la tabla son cálculos que no existen. No son fallos.
* De la literatura solo cito lo que he abierto. De hep-th/9510094 he leído solo el resumen.

## 9. Títulos para el registro

Propuestas, en inglés:

1. *(symbolic)* Level-2 gauge factors from exchanged blocks: an untwisted chiral adjoint is forced if and only if the right twist has the eigenvalue −1. Among the N = 1 twists of order 6 this happens for Z6-II and not for Z6-I.
2. *(symbolic)* With k_Y/k_2 = 5/3 and standard charges at every mass level, (k_3 + 2 k_2)/3 is an integer, and the value 1 leaves SU(5) unbroken. So (k_3, k_2) = (1,1), (1,2) and (2,1) are excluded with the exact Standard Model group.
3. *(numerical)* N(E6^4) with two exchanged blocks and right twist Z6-I: consistent N = 1 models with SU(3) × SU(2) at level 2, F² = 4, k_Y/k_2 = 5/3 and no torus modulus. A sample, without three net families.
4. *(numerical)* One-loop matter needed for the measured couplings at the heterotic scale with equal levels: one octet and one triplet, or one Q and two d^c pairs, near 1e13 GeV for superpartners at 1 TeV.

## 10. Siguiente paso

Clasificar los desplazamientos de la clase 1:

1. Órbitas de h y del desplazamiento de orden 2 bajo el grupo que conserva la red y el giro. Así no se repite el mismo modelo: en la muestra directa, 17 desplazamientos dieron 13 espectros.
2. Filtro de grupo y de F en el sector sin torcer, en segundos.
3. Espectro completo solo de lo que pase: tres familias y Q = L neto.

**Regla de parada:** si ninguna órbita da tres familias con Y sin anomalía, la clase se cierra con un resultado negativo y se pasa a la 3. Si alguna lo da, siguen los filtros 5 a 8 en ese orden, y ninguna amplitud antes del 9.
