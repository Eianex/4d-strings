**Decisión en 4D que cambia: la lectura no sobrevive como ley. «Hipercarga 5/3» y «tres = 6 ÷ 2» no entran en el tercer paso: el patrón de M56 no aparece en ninguna de las 70 cuerdas con un solo quark up pesado. Sí queda un filtro nuevo para elegir cuerda: en M56 una simetría iguala strange con muon y bottom con tau. En las 70, entre ellas M59 y M58, esa simetría no existe.**

> **Nota del 30 de diciembre de 2026, integración 71.** En el mapa M56 es **candidata**, no viva: no tiene un vacío resuelto. La lectura «cargas y familias de las dos partes» queda descartada como ley.

# core-fourth: ¿salen las cargas y las familias de las dos partes de la operación?

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. CORE-71. IDs R12100 a R12114, solo propuestas. Rama `opus-5.5-high/core-fourth`. Un autor, sin revisar, a nivel árbol. Programa: [core_fourth.py](../scripts/core_fourth.py). Salidas: [core_fourth.txt](../data/core_fourth.txt) y [core_fourth.json](../data/core_fourth.json).

## 1. En una página

**De dónde venimos.** La operación de nuestras cuerdas, g, junta dos partes. La de orden 3, g², gira los tres planos internos un tercio de vuelta. La de orden 2, g³, da media vuelta a dos de ellos. En M56, g² sola deja un mundo con seis familias en el que el leptón es un cuarto color. Allí k_Y = 1 + 2/3 = 5/3. Al añadir g³ quedan tres familias, y quark y leptón se separan. La pregunta era si eso es la ley o es M56.

**La cuenta de familias, por pasos.** Llamo «número neto» a partículas de una mano menos sus espejos.

1. **g³ sola no da familias netas.** Deja un plano quieto, y con un plano quieto cada partícula tiene su espejo. Aporta 0.
2. **Al añadir g³ se cuenta la mitad de lo que había.** Queda N(g²) ÷ 2.
3. **Aparecen además cadenas cerradas por la operación entera.** Suman o restan una cantidad D.

        N(g) = N(g²) ÷ 2 + D

    La regla es exacta. En M56, 6 ÷ 2 + 0 = 3. **Nada obliga a D = 0.** En otras cuerdas sale 3 ÷ 2 + 3/2 = 3, o 9 ÷ 2 − 3/2 = 3.

**¿Cuándo es seis?** Cuando una fuerza de g², rota por g³, une dos clases de partícula, por ejemplo quark y leptón. De un trío, g³ guarda dos copias de una clase y una de la otra: 2 + 1. Hacen falta dos tríos para tener tres de cada una. Dos tríos son seis.

**El recuento.** De las 473 cuerdas guardadas con tres familias y k_Y = 5/3:

| Qué une a quarks y leptones en g² sola | Cuerdas | Con un solo up pesado |
|---|---|---|
| SU(5) | 227 | **0** |
| el cuarto color, como en M56 | 20 | **0** |
| SU(5) invertido: une Q con d, y L con u | 23 | 8 |
| nada de eso | 213 | 62 |

*Contado por código. Diez cuerdas tienen dos lecturas de la hipercarga y salen en dos filas: por eso la suma es 483.*

- En la mitad de las 473 el 5/3 sí tiene una causa común. **Pero es SU(5), no el patrón de M56.**
- **Con SU(5) y sin parejas extra de u no puede haber un solo up pesado.** Salen dos iguales, charm igual a top, o ninguno. Está demostrado a mano en §4.
- En las 70 cuerdas con un solo up pesado la hipercarga nunca vive entera en las fuerzas de g². La comparte con fuerzas U(1) sueltas.

**Lo que sirve para nuestro mundo.** Una fuerza de g² que une quark y leptón iguala sus masas en la escala de la cuerda. Lo medido pide muon / strange cerca de 4,3. M56 la tiene. Las 70 no.

**Lo primero que falla** en la lectura propuesta: M58. Pasa de 3 a 3, no de 6 a 3, y solo un 4 % de su hipercarga está en las fuerzas de g².

| Enunciado | Tipo | Contraejemplo o límite |
|---|---|---|
| Una operación, giro (1, 1, 2)/6 solo a la derecha, supersimetría | IMPUESTO | – |
| Tres familias; un up mucho más pesado; muon / strange ≈ 4,3 en la escala alta | OBSERVADO | el 4,3 supone el modelo supersimétrico mínimo |
| N(g) = N(g²) ÷ 2 + D, y g³ sola aporta cero | **DEDUCIDO** | ninguno en 4005 lecturas |
| N(g²) es múltiplo de 3 | **DEDUCIDO** | vale en la red E6, la única que admite este giro |
| N(g²) puede ser impar | **DEDUCIDO** | 131 lecturas con 3 o 9 |
| «Tres = 6 ÷ 2 siempre» | **FALSO** | M58: 3 → 3; M30: 12 → 3 |
| SU(4) × SU(2) × SU(2) con Y dentro da 5/3 | **DEDUCIDO** | – |
| «k_Y = 5/3 pide ese patrón» | **FALSO** | 453 de 473 cuerdas |
| SU(5) en g², sin parejas extra de u, excluye un solo up pesado | **DEDUCIDO** a primer orden | con cuatro parejas extra de u sí hay uno: §4 |

## 2. La regla de las familias, a mano (R12100 a R12103)

**De dónde sale.** El número neto se calcula con 6 × 6 = 36 piezas. Cada pieza lleva dos etiquetas: en qué clase está la cuerda y qué potencia de g se le aplica. Las agrupo por el orden de lo que generan:

| Orden | Piezas | Qué aportan |
|---|---|---|
| 1 | 1 | 0: sin giro no hay una mano preferida |
| 2 | 3 | **0**: g³ deja un plano quieto |
| 3 | 8 | las de la cuerda de g², que divide entre 3 |
| 6 | 24 | lo nuevo |

Al dividir entre 6 en vez de entre 3, las ocho de orden 3 dan N(g²) ÷ 2. Las 24 de orden 6 dan D.

**Por qué el orden 2 da cero.** La mano de los tres planos se mide con el producto de 2 sen(π × ángulo). Para g³ los ángulos son 1/2, 1/2 y 1, y sen(π) = 0. Para g² el producto mide 3√3; para g, √3.

**La misma regla, contando copias.** Con g² todo viene en tríos. Sea a el número neto de tríos de los que g guarda dos copias, b el de los que guarda una, y T lo que nace en las clases de g, g³ y g⁵:

        N(g²) = 3 (a + b)          N(g) = 2a + b + T

1. a = 1, b = 1, T = 0: de **6** a 3. Es M56.
2. a = 1, b = 0, T = 1: de **3** a 3. Es M58.
3. a = 0, b = 3, T = 0: de **9** a 3.
4. a = 0, b = 0, T = 3: de **0** a 3.

Así que N(g²) puede ser impar. Lo que no puede es dejar de ser múltiplo de 3.

**Cuándo sale seis sin elegirlo.** Sea r una fuerza de g² que g³ rompe. Entonces g³ le cambia el signo. Si r lleva la clase A a la clase B, el trío que guarda dos copias de A guarda una de B, y al revés:

        N_A = 2a + b,   N_B = a + 2b,   N_A + N_B = N(g²)

Con tres familias de cada una, 3 + 3 = **6**. Supone que las dos clases viven solo en esos tríos y que no nace ninguna en g ni en g³. Se cumple en las 251 lecturas con SU(5) o cuarto color y k_Y = 5/3.

**Lo que esto dice del número tres.** Nada. El tres se puso al buscar. La regla traduce «tres» en «seis»; no lo explica.

## 3. ¿De dónde puede venir 5/3? (R12104, R12105)

Escribo k_Y = 2Y², con Y como vector. Si Y vive dentro de un grupo, su longitud la fijan las cargas de las fuerzas de ese grupo. Todo a nivel uno.

| Grupo que contiene a Y | Cuenta | k_Y |
|---|---|---|
| SU(4) × SU(2) × SU(2) | 2/3 del cuarto color + 1 de la fuerza que une u y d | **5/3** |
| SU(5) | 2 × (5/6)² ÷ (5/6) | **5/3** |
| SU(3) × SU(3) × SU(3) | 1/3 + 4/3 | **5/3** |
| SU(5) invertido y una U(1) | 1/15 + la parte de la U(1) | libre; 5/3 si la U(1) pone 8/5 |
| Y repartida con fuerzas U(1) u ocultas | lo que salga | libre |

**El recíproco es falso.** Hay al menos tres grupos distintos que lo dan, y además se puede llegar sin ninguno. En el sentido contrario tampoco es automático: si g² tiene SU(5) pero Y lleva algo de más en otra fuerza, k_Y > 5/3. En el control pasa en 45 de 81 cuerdas.

SU(3)³ con Y dentro no aparece en ninguna de las 473.

## 4. Por qué SU(5) no deja un solo up pesado (R12106)

*A mano. Hipótesis: hay exactamente dos tríos con Q y u, ninguna pareja extra de u nacida en g o g³, y masas a primer orden.*

1. Con SU(5), Q, u y e son trozos de una misma pieza. Llamo A y B a los dos tríos.
2. De A quedan **dos** Q y **un** u. De B, un Q y dos u.
3. La masa up une dos piezas iguales y el Higgs. Cambiar una por otra no hace nada: es simétrica.
4. Los tres puntos, o los tres planos, se unen con el determinante: cambiar dos lugares cambia el signo (R11947).
5. Luego un trío no puede unirse consigo mismo. Solo queda A con B: los dos Q de A con los dos u de B, y el Q de B con el u de A.
6. El determinante pide uno suelto y dos en pareja (R11947). «Un Q, un u» son dos sueltos: da cero. «Dos Q, dos u» pide un Higgs suelto y da **dos masas iguales**.

Quedan (m, m, 0) o nada. Es el mismo fallo que tenía el 3 solo. **Las cuentas lo confirman:** miré 1075 lecturas con SU(5), 236 guardadas y 839 del control. Hay dos masas o ninguna en todas menos una.

**La excepción enseña el límite.** Es N(A7² D5²), etiqueta (92, 39, 72, 342), con k_Y = 14/3. Tiene **tres** tríos, no dos: nueve Q pasan a tres, las tres sueltas. Entonces «Q suelto de A con dos u de B» sí deja una sola masa. El precio son cuatro parejas extra de u. Ninguna de las 473 está en ese caso.

Con el cuarto color la prueba no vale: Q y u están en piezas distintas. Por eso M56 puede tener un solo up pesado. Con SU(5) invertido el argumento pasa a los down, y los up quedan libres.

## 5. El recuento y su control (R12107 a R12110)

**Las 473 con k_Y = 5/3.** Son 508 lecturas de su hipercarga.

| N(g²) para Q | Las 473, lecturas | Las 70, lecturas | Las 15 con fracciones encerradas, cuerdas |
|---|---|---|---|
| 0 | 5 | 0 | 0 |
| 3 | 115 | 20 | 4 |
| 6 | **372** | **51** | 7 |
| 9 | 16 | 10 | 4 |

De las 70, solo 16 lecturas de 81 tienen seis de Q, de u y de e a la vez.

**El control.** He rehecho cuatro listas sin pedir k_Y = 5/3: las cuerdas de un escalón con tres familias, k_Y ≤ 6 y la hipercarga sin direcciones libres. Son 1784. De cada una tomo la lectura con menor k_Y.

| | Control: 1784 cuerdas | Las 473 |
|---|---|---|
| N(g²) = 6 | 1297, un 73 % | 73 % de las lecturas |
| SU(5) en g² | 81, un 5 % | **48 %** |
| Cuarto color | 187, un 10 % | 4 % |
| Un solo up pesado | 454, un 25 % | 15 % |

**Lectura del control:**

1. **El seis es lo normal, con cualquier hipercarga.** El porcentaje es el mismo. No es una marca de 5/3 ni de nuestro mundo.
2. **SU(5) y 5/3 sí van juntos.** Con SU(5), 36 de 81 cuerdas llegan a 5/3. Sin él, 59 de 1703, un 3 %. Es por construcción: con SU(5) el valor más bajo posible es justo ése.
3. **El cuarto color no trae 5/3.** Ninguna de las 187 lo tiene. En casi todas falta la otra mitad, la fuerza que une u con d, o Y lleva algo de más.
4. **El cuarto color ni ayuda ni estorba al up solo.** Lo tienen 37 de 187 cuerdas, un 20 %, frente a 399 de 1458 sin ningún patrón, un 27 %. Cambia mucho de una red a otra.

Las 70 tienen k_Y = 5/3 **sin** ninguna causa común a la vista. Se eligieron por ese número.

**El patrón completo de M56** está en 20 cuerdas de las 473, todas sobre la misma red, N(A9² D6). Ninguna tiene masa up a primer orden.

**Las cuerdas con nombre:**

| Cuerda | k_Y | N(g²): Q, u, d, L, e | Parte de Y dentro de las fuerzas de g² | Quark y leptón unidos |
|---|---|---|---|---|
| **M56** | 5/3 | 6, 6, 6, 6, 6 | **todo** | **sí, cuarto color** |
| M38 | 5/3 | 6, 6, 6, 6, 6 | **todo** | **sí, cuarto color** |
| M59 | 5/3 | 6, 3, 3, 6, 3 | 60 % | no |
| M58 | 5/3 | 3, 6, 6, 3, 6 | 4 % | no |
| Hija 110 de M43 | 5/3 | 6, 3, 3, 6, 3 | 62 % | no |
| M43 | 5/3 | 3, 0, 0, 3, 0 | 30 % | no |
| M33 | 5/3 | 6, 6, 6, 6, 6 | 10 % | no |
| M36 | 5/3 | 3, 6, 12, −3, 6 | 30 % | no |
| M37 | 5/3 | 6, 9, 9, 6, 9 | 20 % | no |
| M44 | 5/3 | 6, 9, 3, 12, 9 | 0 | no |
| M46 y M47 | 3/2 | 3, 3, 3, 6, 6 | 0 | no |
| M30 | 3 | 12 de cada | 11 % | no |
| M54 | 7/3 | 6, 9, 3, 12, 3 | 40 % | no |

**M56 y M38 son la excepción, no la regla.** M33 tiene también seis de cada, y su hipercarga no está dentro: las dos cosas son independientes.

## 6. Consecuencias sin elegir vacío (R12111 a R12113)

**La herencia.** Un acoplo entre partículas de las clases sin girar, g² y g⁴ es el mismo que en la cuerda de g² sola. Allí la fuerza que une quark y leptón no está rota. Así que el acoplo respeta esa simetría **exactamente**, a nivel árbol. Si los valores encendidos no sienten esa fuerza, la igualdad pasa a las masas.

**En M56 salen tres relaciones:**

1. **strange = muon y bottom = tau** en los acoplos. Es lo que encontró `core-ratio56`. La razón queda más corta: g² no distingue quark de leptón. Lo medido pide muon / strange ≈ 4,3.
2. **El acoplo del top es igual al de un neutrino con el mismo Higgs.** El top es Q₂₇₀ u₁₄₀ H₁₈₃. Su imagen es L₂₇₇ N₁₃₅ H₁₈₃, y está en la lista. Como los neutrinos pesan tan poco, N₁₃₅ tiene que ser muy pesado. *La igualdad es exacta; lo segundo es un argumento físico.*
3. **El término del top no trae uno del bottom.** Su imagen bajo la fuerza que une u con d sería «Q suelto, d suelto, Higgs suelto», y eso da cero. En M56 no hay ningún down a primer orden. Es una razón de estructura para que el bottom pese menos que el top.

**El filtro.** Que strange y muon *puedan* salir distintos sin ayuda pide que g² no tenga una fuerza rota que los una. Es una comprobación de segundos.

| | ¿Obliga la simetría a strange = muon? |
|---|---|
| M56, M38 | **sí**, salvo valores que sientan el cuarto color |
| las 247 cuerdas con SU(5) o cuarto color | sí |
| **las 70 con un solo up pesado, con M59 y M58** | **no, ninguna** |
| las 8 de ellas con SU(5) invertido | no; allí se igualan up y neutrino |
| hija 110, M43, M33, M36, M37, M44, M46, M47, M30, M54 | no |

**Qué no dice el filtro.** Que en esas cuerdas salga 4,3. Solo dice que ninguna simetría lo impide. Los coeficientes pueden coincidir por otra razón, y no los he calculado.

## 7. La ley en tres pasos

Con esta lectura, **no sobrevive**. Lo que se puede escribir hoy:

1. **26.** 24 vibraciones y el espacio-tiempo.
2. **10.** Un signo de orden 2 separa bosón de fermión.
3. **4.** Un tercio de vuelta en los tres planos separa materia de antimateria: 8 − 6 = 2.

Y después, como elección de modelo, un segundo 2. Su efecto exacto sobre las familias es «la mitad, más una corrección que depende de la cuerda». **No es 6 ÷ 2 por ley.** Las cargas no salen de las dos partes: k_Y = 5/3 tiene varios orígenes.

**Lo que sí añade:** el segundo 2 no crea materia de una sola mano por sí mismo. La mano viene del 3.

| Paso | Impuesto | Observado | Deducido | Contraejemplo |
|---|---|---|---|---|
| 1 | cuerda bosónica | – | D = 26 | – |
| 2 | supercuerda a la derecha | electrones | D = 10 | – |
| 3 | supersimetría, D par | materia distinta de antimateria a igual mano | D = 4 | – |
| el segundo 2 | orden 6, giro (1, 1, 2)/6 | un up mucho más pesado | N = N(g²) ÷ 2 + D; el 2 solo no da mano | a «D = 0»: M58 |
| cargas | tres familias, k_Y ≤ 5/3 al buscar | k_Y cerca de 5/3 | SU(5), cuarto color y SU(3)³ dan 5/3 | a «5/3 pide el cuarto color»: 453 de 473 |

## 8. Correcciones

- **A `core-second2`, §11:** proponía ver si el patrón de M56 era general y si daba «una causa común» al 5/3. No es general. La mitad tiene otra causa, SU(5), y esa mitad no sirve para el top.
- **A `core-two-one`, paso 4:** «3 + 3 = 6 pasa a 2 + 1 = 3» es un caso. También hay 3 → 3, 9 → 3 y 0 → 3. Aquel informe ya contaba esas cuerdas, sin decirlo así.
- **A la guía, parte 75:** «g³ deja tres de seis» es cierto en M56 y no una propiedad de la operación.
- «Esto no es nuevo»: los patrones SU(4) × SU(2) × SU(2) y SU(5) son conocidos. No he abierto literatura y no digo que nada de aquí sea nuevo.

## 9. Límites

- Un solo desplazamiento, giro (1, 1, 2)/6. M56 es además un caso con tres escalones bajo cero; las 473 tienen uno.
- El control cubre cuatro sitios: N(D8³), N(E6⁴), N(A11 D7 E6) menos un A2 de E6 y N(A7² D5²) menos un A2 de A7. De ahí salen 24 de las 81 lecturas con un solo up pesado, más 2. **Faltan las otras redes.** N(A7² D5²) menos un A2 de D5 no cupo en la memoria permitida. Hay 56 búsquedas de hipercarga cortadas, 18 en N(E6⁴) y 38 en N(A7² D5²).
- En el control la hipercarga es la de menor k_Y de cada cuerda; en N(A7² D5²) solo miré esa.
- Las listas no son una muestra al azar. Los porcentajes comparan listas; no son probabilidades.
- «Unir quark y leptón» se mira con una sola raíz de la red izquierda. Una simetría más larga, hecha de varias, no está excluida.
- La demostración de §4 vale a primer orden y sin copias de Q o u en otras clases.
- El número neto de L incluye los dobletes de Higgs.
- Para rehacer las listas del control: `core_direct.py list` y `core_direct.cpp` como en `core-direct` para un escalón, `core_direct.py reduce NOMBRE CARPETA .one`, y `sixth_lattices_scan.cpp` con tope 6, `free` y todas las posiciones del color. Unos 25 minutos la más larga.
- Ejecutado: `core_fourth.py` con `hand`, `scan`, `named`, `twins`, `lists`, `control` y `tally`; las anomalías de g² sola, en cada cuerda; `ruff` sobre ese archivo. Ni pytest ni Lean.

## 10. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R12100 | Right-only turn (1,1,2)/6: net number N(g) = N(g^2)/2 + D, D from the 24 pairs of order six; the pairs of order two give zero because g^3 leaves a plane unturned | symbolic; exact in 4005 readings |
| R12101 | Same rule in copies: N(g^2) = 3 (a + b), N(g) = 2 a + b + T | symbolic; exact in 4005 readings |
| R12102 | N(g^2) is a multiple of three and may be odd: three families come from 0, 3, 6 or 9 | symbolic and numerical |
| R12103 | A force of g^2 broken by g^3 that takes one kind of particle into another gives N_A + N_B = N(g^2), so three and three come from six | symbolic, both kinds only in the classes 1, g^2, g^4 |
| R12104 | Hypercharge inside SU(4) x SU(2) x SU(2), SU(5) or SU(3)^3 at level one gives k_Y = 5/3 | symbolic, known |
| R12105 | The converse fails: of 473 stored strings with k_Y = 5/3, 227 have SU(5) in g^2, 20 the fourth colour with Y inside, and 226 have Y only partly inside the simple factors | numerical, exact charges |
| R12106 | SU(5) in g^2 with two triples and no extra u pairs gives two equal first-order up masses or none, never one; with three triples one is possible (N(A7^2 D5^2), four extra u pairs) | symbolic; 1075 readings, one exception with three triples |
| R12107 | In none of the 70 strings with one heavy up does g^2 have a force that takes Q, d to L, e, and in none is Y wholly inside the simple factors of g^2 | numerical, complete stored list |
| R12108 | Net Q of g^2 in the 508 readings: 0, 3, 6, 9 in 5, 115, 372, 16; among the 81 readings with one heavy up 0, 20, 51, 10 | numerical |
| R12109 | Control without asking k_Y = 5/3: 1784 three-family strings on four lattices, six in 1297; k_Y = 5/3 in 36 of 81 with SU(5) and in 59 of 1703 without | numerical |
| R12110 | Named strings: only M56 and M38 have Y wholly in SU(4) x SU(2) with six families in g^2; M58 goes from three to three | numerical |
| R12111 | Couplings among the classes 1, g^2, g^4 inherit the forces of g^2: in M56 strange = muon and bottom = tau unless a value feels the fourth colour | symbolic; agrees with R12060 |
| R12112 | In M56 the top term Q270 u140 H183 has the image L277 N135 H183 with the same coefficient, and no image with a down quark | symbolic and numerical |
| R12113 | Filter: a broken root of phase 1/2 with the charges of SU(5) or of the fourth colour forces equal quark and lepton couplings; absent in the 70, M59 and M58 among them, and in daughter 110 of M43 | numerical, necessary condition only |
| R12114 | Charges and families as consequences of the two parts of the operation: not a law, a property of M56 and M38 | verdict |

R12115 a R12119 quedan libres.

**Mapa.** M56: **viva**, cuerda de trabajo, con una desventaja de estructura escrita: strange = muon si ningún valor siente el cuarto color. M59: **candidata**, gana un punto: no tiene esa igualdad. Hija 110 de M43: **en reserva**, gana el mismo punto. M58: en reserva, sin cambio. M38: en reserva, misma desventaja que M56. Lectura «cargas y familias de las dos partes»: **descartada** como ley.

## 11. Siguiente paso

En este orden, y se para en el primer fallo:

1. En M59, cuando `core-charm59` tenga un punto con masa para el charm, calcular en ese mismo punto el primer coeficiente no nulo de strange y de muon. Es la prueba de si la ventaja de estructura se convierte en un cociente lejos de 1.
2. En M56, el punto que busca `core-point56` necesita un valor que sienta el cuarto color, por ejemplo 267 · 295 · 308.
3. Pasar el filtro de R12113 a toda cuerda nueva antes de mirar sus masas.
