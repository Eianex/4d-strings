# Masas, protón y fuerzas: ¿hay una desigualdad que los ate?

> **Corrección (integración 31, 27 de diciembre de 2026).** El punto 5 del resultado y la última parte de la sección 4 suponen que en M15 los acoplos de las d pesadas son del tamaño de las masas de los quarks. [d-couplings.md](d-couplings.md) los calcula: el peligroso es de orden uno (R8682, R8684). La ventana «entre 1,6·10¹² y 4·10¹⁴ GeV de media» no vale; la sustituye R8687. Las desigualdades de las secciones 1 y 2 no cambian.

Tarea `triangle`, `opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs propuestos R8660 a R8671; solo propuestas. Continúa [relations-3.md](relations-3.md), [m15-physics.md](m15-physics.md) y [t3-gh1.md](t3-gh1.md).

# Resultado

**1. No hay una relación inevitable entre las tres cosas.** Los contraejemplos ya estaban guardados. En M1, con las masas del octeto y del triplete débil elegidas, fuerzas y protón (dimensiones 5 y 6) pasan en más de la mitad de los sorteos ([551d-real.md](551d-real.md), coeficientes en parte sorteados). En M3 también, con cinco masas elegidas: tres tripletes subidos y dos más ([chosen-review.md](chosen-review.md)). El caso general es de Bachas, Fabre y Yanagida (1995): un octeto y un triplete débil hacia 10¹² o 10¹³ GeV unen las fuerzas sin tocar las parejas d.

**2. Sí hay una relación condicional, exacta a un lazo y anterior a elegir vacío.** Si por debajo de la escala de cuerdas no hay ninguna pareja u, ningún octeto ni triplete t, las parejas d tienen que cumplir

    Σ_d ln(M_s/m_d) ≥ 25,6        (compañeras a 3 TeV, M_s = 6,6·10¹⁷ GeV)
    Σ_d ln(M_s/m_d) ≥ 45,8        (lo mismo, con una pareja Q ligera como en M15)

Cuanto más ligeras las d, más rápido decae el protón, si se acoplan a él. **Ese «si» es la condición que falla más a menudo.**

**3. La razón de que las d decidan.** Hay una combinación de las tres fuerzas que las parejas Q no mueven nada. En ella solo empujan en el sentido correcto las parejas d, u, t y el octeto. Y de todas las parejas corrientes, la d es la única que puede desintegrar el protón por un solo intercambio.

**4. Lo que ayuda a las fuerzas sin tocar el protón:** el octeto (el que más), las parejas u, las t de T3, y las d «seguras» por simetría. La salida más barata es **una Q hacia 7·10¹³ GeV y un octeto hacia 4·10¹⁴ GeV, con todas las d a la escala de cuerdas**. M1, M2, M3, M7, M9 y M11 tienen las dos parejas.

**5. En M15 la tensión es menos dura de lo que parecía.** Las fuerzas dejan una media de 4·10¹⁴ GeV para sus seis d. Por dimensión 6, la única abierta allí por intercambio de las d, y con acoplos del tamaño de las masas de los quarks, el protón solo pide 1,6·10¹² GeV. Chocan cuando el producto de acoplos pasa de unas 0,03. En los puntos guardados el fallo viene de alguna d muchísimo más ligera que la media.

| pregunta | respuesta | estado |
|---|---|---|
| ¿relación inevitable? | no; hay contraejemplos | *literature* y *numerical* |
| ¿relación condicional? | sí, seis desigualdades para las fuerzas y una cadena con el protón | *symbolic* (fuerzas, un lazo); *heuristic* (vida del protón) |
| ¿la viola algún punto guardado? | no, en 803 contenidos, 9 puntos de M15, 217 casos de M3 y 186 de T3 | *numerical*; las pruebas de M3 y T3 no aprietan (sección 4) |
| ¿predicción? | ninguna sin condiciones | – |

## 1. Las tres condiciones escritas

**Notación.** L_p = ln(M_s/m_p) es el logaritmo de lo ligera que es la pareja p; vale 0 a la escala de cuerdas y 33 a 3 TeV. m_S es la masa de las supercompañeras. x es la inversa del acoplo común, y M_s = 5,27·10¹⁷ GeV·√(4π/x).

**Fuerzas.** Dos combinaciones no dependen del acoplo común. Cada pareja las mueve con dos enteros, k y l, los mismos de R8446:

| pareja | Q | u | d | L | e | octeto | triplete débil | f | t | n |
|---|---|---|---|---|---|---|---|---|---|---|
| k | 1 | 0 | 1 | −1 | −1 | 4 | −1 | −1/4 | 5/4 | −1/2 |
| l | 1 | −1 | −1 | 1 | 0 | −3 | 2 | 0 | −1 | 1 |

(f, t y n son las parejas de carga fraccionaria de T3.) Las fuerzas se juntan si

    Σ k L = T₁ ≈ 38,3        Σ l L = T₂ ≈ −12,8        (3 TeV, x = 8)

T₁ y T₂ salen de las tres fuerzas medidas, m_S y M_s. El error de α₃ mueve T₁ y T₂ menos de 1. *Symbolic, un lazo.*

**Protón.** Una pareja d tiene dos mitades: D̄, que se acopla a Q L y a u d, y D, que se acopla a Q Q y a u e. Con M la matriz de masas de las parejas:

* dimensión 5: amplitud ∝ (acoplo de D) · M⁻¹ · (acoplo de D̄);
* dimensión 6: amplitud = (acoplo a Q L) · (M M†)⁻¹ · (acoplo a u d)*;
* dimensión 4: u d d y Q d L entre quarks ligeros. No contiene ninguna masa de pareja por sí misma, así que no entra en la relación. Se supone prohibida; en T3 no lo está.
* contacto a la escala de cuerdas: unos 10⁴⁴ años; no limita.

| masa mínima de la d | valor (GeV) |
|---|---|
| dimensión 6, acoplos como las masas de s y d, tan β = 2 / 10 / 50 | 3,6·10¹¹ / 1,6·10¹² / 8·10¹² |
| dimensión 6, producto de acoplos 0,01 | 2,3·10¹⁴ |
| dimensión 5, m_S = 3 TeV, tan β = 2 / 10 | 6·10¹⁶ / 10¹⁸ |
| dimensión 5, m_S = 100 TeV | 2·10¹⁵ / 3·10¹⁶ |
| dimensión 5, m_S = 10⁷ GeV | 2·10¹³ / 3·10¹⁴ |

La dimensión 5 usa la fórmula de Hisano y otros (1304.3651), hecha para m_S de 100 TeV a 10⁵ TeV; a 3 TeV es una extrapolación. A 1 TeV da 2·10¹⁷ GeV. El valor de Murayama y Pierce, 7,6·10¹⁶ GeV con el límite de entonces, pasa a unos 2·10¹⁷ con el de ahora.

**Masas de los fermiones.** ¿Fijan los acoplos de la d?

* En SU(5) sí: el acoplo del triplete es el de Yukawa.
* **En T3** todo término cúbico vale g, pero los quarks ligeros son mezclas. La igualdad es entre campos de partida, no entre las masas medidas y el acoplo de la d. No sale una cota inferior.
* **En A2³ lo que queda es una regla de selección, no un número.** Una pareja d con la misma clase que H_d puede acoplarse a Q L y a u d siempre que las Yukawas estén permitidas y la materia tenga una sola clase. La simetría que protege al Higgs no distingue ese triplete del doblete. El tamaño queda libre. En dos puntos de M15 con Yukawas guardadas, el producto efectivo de acoplos es 0,2 y 4 veces el producto de las Yukawas de las familias ligeras. Son dos puntos con coeficientes sorteados: *heuristic*.

## 2. Qué queda al eliminar los parámetros

**Las fuerzas son exactamente seis desigualdades.** Las parejas solo pueden sumar (cada L es positivo y tiene tope). Entonces las dos ecuaciones tienen solución si y solo si se cumplen seis cotas, una por cada lado del polígono que forman los vectores (k, l). Una pareja con número positivo ayuda; con negativo o cero no puede ayudar.

| cota | Q | u | d | L | e | octeto | triplete débil | t | lo que hay que sumar (3 TeV, x = 8) |
|---|---|---|---|---|---|---|---|---|---|
| k − l | **0** | 1 | 2 | −2 | −1 | 7 | −3 | 9/4 | 51,1 |
| −l | −1 | 1 | 1 | −1 | 0 | 3 | −2 | 1 | 12,8 |
| k | 1 | 0 | 1 | −1 | −1 | 4 | −1 | 5/4 | 38,3 |
| 2k + l | 3 | −1 | 1 | −1 | −2 | 5 | 0 | 3/2 | 63,8 |
| k + l | 2 | −1 | **0** | 0 | −1 | 1 | 1 | 1/4 | 25,5 |
| 3k + 4l | 7 | −4 | −1 | 1 | −3 | 0 | 5 | −1/4 | 63,7 |

*Symbolic*, y comprobado con un programa lineal en 300 casos al azar. Las parejas t, f y n solo están añadidas a la tabla; con ellas aparece un séptimo lado.

Tres lecturas:

* **Primera fila: por qué deciden las d.** La Q desaparece, y las sfermiones también. Sin u, octeto ni t, solo queda la d: 2·Σ_d L ≥ 51,1.
* **Segunda fila: por qué M15 pide tanto.** Una Q ligera resta 33, y las d tienen que ponerlos: 12,8 + 33 = 45,8. Es la Q que exige la protección del Higgs.
* **Quinta fila: las d solas no bastan.** Un contenido hecho solo de parejas d, u, L y e falla siempre por 2,6 o más, pesen lo que pesen, con compañeras a 3 TeV o más. Hace falta Q, octeto, triplete débil, n o t. Es el caso de M6, y explica los fallos de 2,6 a 2,9 de su tabla.

**Quién puede tocar el protón.** He listado todos los términos cúbicos de una pareja con quarks, leptones y Higgs, y los operadores de cuatro fermiones que da su intercambio:

| pareja | ¿ayuda a las fuerzas? | ¿desintegra el protón por un intercambio? | por qué |
|---|---|---|---|
| **d** | sí | **sí** | se acopla a Q L, u d, Q Q y u e |
| **octeto** | sí, el que más | no | no tiene acoplo cúbico con dos campos ligeros |
| **u** | sí en dos filas, estorba en tres | no | se acopla a d d y a Q H_u, nunca a un leptón |
| **Q** | sí en cuatro filas, nada en la primera, estorba en la segunda | no | conserva el número de quarks |
| triplete débil | en dos filas | no | solo toca leptones y Higgs |
| L, e | casi nunca | no | conservan el número de quarks |
| t | sí, como la d | no | su carga fraccionaria le impide acoplarse sola a dos campos ligeros |

*Symbolic*, con estas suposiciones: acoplos cúbicos, una sola clase de pareja en cada intercambio, y u d d y Q d L ausentes entre los ligeros. Si estuvieran, u, Q o L también contribuirían. Los términos de la cuerda divididos por M_s quedan fuera; son los que dan el límite de 12 TeV para la Q de M15.

**Combinaciones que cierran las fuerzas sin ninguna d** (suma de L necesaria, 3 TeV, x = 8):

| parejas | L de cada tipo | masas si hay una de cada |
|---|---|---|
| **Q y octeto** | 9,1 y 7,3 | 7·10¹³ y 4·10¹⁴ GeV |
| octeto y triplete débil | 12,8 y 12,7 | 2·10¹² GeV las dos (el caso conocido) |
| Q y t | 9,9 y 22,7 | 3·10¹³ y 9·10⁷ GeV; con ocho t, 4·10¹⁶ |
| Q y u | 38,3 y 51,1 | hacen falta dos de cada |

**La cadena con el protón.** Si la d se acopla a Q L y a u d con el mismo vector de acoplos, repartido por igual entre las n parejas, la amplitud de dimensión 6 es una suma de términos positivos. No puede cancelarse. Es al menos |c|² dividido por el cuadrado de la **media geométrica** de las masas, que es justo lo que acotan las fuerzas. *Symbolic, comprobado con matrices al azar.*

| parejas d peligrosas | media geométrica máxima (GeV) | dimensión 6 con masas reales | m_S mínima por dimensión 5, tan β = 2 / 10 | media máxima con una Q ligera |
|---:|---:|---|---|---:|
| 1 | 1,4·10⁸ | **excluida** | – | ninguna |
| 2 | 7·10¹² | pasa | 6·10⁸ / 3·10¹⁰ | 2·10⁸ |
| 3 | 3·10¹⁴ | pasa | 3·10⁶ / 10⁸ | 2·10¹¹ |
| 4 | 2·10¹⁵ | pasa | 3·10⁵ / 6·10⁶ | 8·10¹² |
| 6 | 10¹⁶ | pasa | 3·10⁴ / 6·10⁵ | 4·10¹⁴ |
| 8 | 3·10¹⁶ | pasa | 10⁴ / 2·10⁵ | 3·10¹⁵ |

La media está calculada a 3 TeV, tomando el acoplo común que más favorece. «Pasa» quiere decir que esta cadena no lo excluye. Con una Q ligera, también dos parejas quedan excluidas por dimensión 6, y tres quedan en el borde.

**Lectura.** Una sola d no puede hacer el trabajo. Con seis u ocho, y acoplos pequeños, caben las dos cosas. La relación aprieta cuando hay pocas d, dimensión 5 abierta o acoplos grandes.

## 3. Qué escapa y qué cuesta

| escape | qué cambia | precio |
|---|---|---|
| **octeto, u o t ligeros** | la primera cota se cumple sin d | que el contenido los tenga y que el vacío les dé esa masa; las t son fraccionarias y tienen que quedar confinadas |
| **una d segura** (clase sin acoplos, trialidad exacta, paridad) | una a 3 TeV aporta 33 de los 25,6 | una simetría que la distinga. En A2³ el patrón {d} pide un elemento de orden 9 que no aparece (R8441); M4 lo consigue con una trialidad exacta, sin proteger el Higgs |
| **ceros en M⁻¹** (compañero ausente) | dimensión 5 fuera | no toca la suma de logaritmos, ni la dimensión 6 si los dos acoplos coinciden |
| **doblete y triplete con acoplos distintos** | la vida del protón va como 1/(acoplo)⁴ | nada lo garantiza; es lo que hay que calcular |
| **muchas d** | la media sube | contenido; de los 386 sin u ni octeto, 201 podrían cerrar con todas las d por encima de 10¹⁶ GeV |
| **k_Y distinta de 5/3** | quita solo una de las dos ecuaciones | haría falta k_Y/k₂ ≈ 1,41, y sigue faltando la diferencia débil−color: 12,8. T1 y T2 (8/3 y 11/3) van en sentido contrario |
| **sfermiones pesadas, gauginos ligeros** | dimensión 5 fuera; las cotas de las d **no cambian nada** | m_S elegida en dos escalas |
| **sin supercompañeras** | no hay dimensión 5 | Σ_d L ≥ 63 en vez de 25,6: mucho peor |
| **umbrales de cuerda** | cada cota se afloja en 27·ε, siendo ε el error de cada 1/α | quitar todas las cotas pide ε = 3,8. El umbral calculado de M1 da diferencias de una décima |

Con las compañeras separadas, la primera cota se mueve solo por gauginos y Higgs: +14/3 por cada factor e en la masa del gluino, −2 en la del wino, −4/3 en la del higgsino, −1/3 en la del segundo Higgs. Con todas a la vez, +1.

**Lo que pide cada protección del Higgs** (parejas ligeras a 3 TeV, sin u, octeto ni t pesados): sin parejas, 25,6; {Q}, 45,8; {L,e}, 75; {W,W}, 145. Las que A2³ permite sin d ligera peligrosa son las que más cargan a las d pesadas. {u,d} da cero, pero ya cayó en R8621.

## 4. Contra todo lo guardado

| datos | prueba | resultado |
|---|---|---|
| 803 contenidos A2³ (de 838; el resto tiene otras parejas) | la cota no puede pasar del mejor fallo de su programa lineal | se cumple en los 803; la cota queda entre 0 y 0,44 por debajo |
| M15, 9 filas | fallo calculado desde las mismas masas | 4,67 frente a 4,69; 3,31 frente a 3,34; en las dos filas de acoplo 1, 1,97 y 2,04 frente a 2,16 y 2,25 |
| M15, tabla de d peligrosas | cinco d a M_s y la sexta a 10⁻⁴ | la segunda cota da 2,9; el dato es 2,97 |
| M3, 217 casos | fallo guardado contra la cota desde d, u y octeto | ninguna violación, pero **la cota vale cero en todos**: su octeto es muy ligero |
| T3, 186 filas a dos lazos | lo mismo con cotas por arriba de las masas | ninguna violación, y tampoco aprieta |

**Contraejemplos a la relación sin condiciones:** en 24 casos de M3, los tripletes peligrosos se suben a 2·10¹⁶ GeV y las fuerzas cierran con fallo 0,48 o menor. Lo hacen con el octeto cerca de 10¹⁰ GeV y una o dos parejas más elegidas. No he vuelto a calcular el protón con esas últimas movidas; tomo el resultado de `chosen-review`. No es una violación de la relación condicional: es el escape del octeto. M2, M5 a M14 y M16 solo entran por su lista de parejas, no por un punto con masas.

**Por qué fallan los puntos de M15.** El producto efectivo de acoplos va de 10⁻¹³ a 2·10⁻⁵, que pediría masas de 10⁹ a 10¹³ GeV. Las d más ligeras pesan de 4·10⁶ a 9·10¹² GeV. La media geométrica de las tres de ese tipo va de 10¹² a 10¹⁵. El problema es el reparto, no la suma: las fuerzas solo ven el producto de las masas, y el protón ve la más ligera.

## 5. Veredicto

**Relación condicional.** Condiciones:

1. k_Y = 5/3 y umbrales de cuerda pequeños (ε bastante menor que 1).
2. Ninguna pareja u, octeto ni t por debajo de M_s.
3. Ninguna d segura ligera.
4. Acoplos de la d a Q L y a u d comparables entre sí y con las Yukawas. Para dimensión 5, además, los de Q Q o u e sin un cero en M⁻¹.
5. Supersimetría con gauginos y Higgs a una escala común.

De las cinco, 2 y 3 se leen en el contenido y sus cargas. La 4 es la que no sabemos calcular.

**Qué medida la probaría.** p → νK⁺ y la escala de las compañeras, juntas. Vida máxima si las n parejas se acoplan como el triplete de SU(5), con m_S = 100 TeV:

| n | tan β = 2 (años) | tan β = 10 (años) |
|---:|---:|---:|
| 3 | 4·10³¹ | 10²⁹ |
| 4 | 2·10³³ | 7·10³⁰ |
| 6 | 10³⁵ | 4·10³² |
| 8 | 10³⁶ | 4·10³³ |

Hoy el límite es 5,9·10³³ años. Hyper-Kamiokande espera llegar a 3,2·10³⁴. Con compañeras a 100 TeV, cuatro parejas o menos quedarían excluidas **bajo las cinco condiciones** ya con el límite de hoy. Con seis, Hyper-Kamiokande decidiría la franja de tan β entre 3 y 5; por encima ya está excluida. Un solo dato no la refuta: cada condición es una puerta abierta.

**Predicción, elección y ajuste.** *Predicho sin condiciones:* nada. *Deducido:* las seis cotas, qué pareja puede tocar el protón y el mínimo de 2,6 sin Q, octeto ni triplete débil. *Elegido:* m_S, tan β, el contenido. *Ajustado:* nada en esta tarea.

## 6. Qué había ya y qué es nuevo

* **Hisano, Murayama y Yanagida** (hep-ph/9207279): en SU(5) mínimo, una combinación de las fuerzas fija la masa del triplete sin las demás masas pesadas. Es la idea central, para una pareja y sin escala de cuerdas.
* **Murayama y Pierce** (hep-ph/0108104): esa masa choca con el protón, y hacer pesadas las dos primeras familias de sfermiones no lo salva. **Hisano y otros** (1304.3651): con todas las compañeras muy pesadas sí se salva.
* **Bachas, Fabre y Yanagida** (hep-th/9510094): octeto y triplete débil. **Martin y Ramond** (hep-ph/9501244) y el repaso de **Dienes** (hep-th/9602045): materia extra para subir la unificación a la escala de cuerdas.
* **En este repositorio:** los enteros k y l (R8446), el programa lineal por contenido y la tabla de d peligrosas de M15 (R8627).
* **Lo que añado, hasta donde he mirado:** la lista cerrada de seis cotas para cualquier contenido, el papel especial de la Q y de las sfermiones en la primera, y el paso de la suma de logaritmos a la vida del protón por la media geométrica. Son consecuencias algebraicas cortas. No he hecho una búsqueda exhaustiva y no afirmo que nadie las haya escrito.

## 7. Límites

* Un lazo. Con dos lazos, sin parejas extra y a la misma M_s, la primera cota sube de 43 a 49 y la segunda de 10,6 a 13,9: la relación aprieta más, no menos. Las otras cambian entre 1 y 7 unidades, y dos de ellas bajan.
* Las seis cotas olvidan que el acoplo común tiene que salir coherente con M_s. Por eso son necesarias; son suficientes solo a M_s dada.
* La vida del protón: elemento de matriz 0,1 GeV², masas de quarks a M_Z (55 y 2,8 MeV, valores habituales sin fuente abierta), sin evolución. Un factor de unas pocas unidades en la masa de la d.
* La tabla de la vida máxima aplica la dimensión 5 a la media geométrica. En dimensión 5 no hay suma de positivos: puede cancelarse, y entonces la vida es mayor. *Heuristic.*
* Que una d de A2³ tenga acoplos repartidos por igual es una suposición. En M15 no se cumple.
* Un autor, un código, sin revisar.

## 8. Siguiente paso exacto

1. **Buscar el octeto y la Q, no las d.** En M1, M2, M3, M7, M9 y M11, pedir un vacío con la Q hacia 10¹⁴ GeV, el octeto hacia 4·10¹⁴ y las d peligrosas con masa cúbica. Es una condición sobre los grados de tres masas, se decide con enteros antes de resolver nada.
2. **En M16** (dos Q, una u, cinco d, dos de ellas peligrosas) y con el patrón {Q}: con las dos peligrosas en 10¹⁶ GeV, la segunda cota pide 37 entre la u y las tres d seguras. Son unos 6·10¹³ GeV cada una. Es una condición necesaria; faltan las otras cinco cotas.
3. **Un número que decide la condición 4:** el cociente entre el acoplo Q L D̄ y la Yukawa Q d H_d en un término cúbico exacto de A2³ donde los dos existan.

## Títulos propuestos para el registro

* R8660 (symbolic, one loop): *At a given string scale the three forces meet for some masses of the extra pairs if and only if six linear inequalities in the logarithms of the masses hold*
* R8661 (symbolic, one loop): *One of them does not contain the Q pairs nor the sfermions: 2 d + u + 7 octet - 2 L - e - 3 weak triplet, in sums of ln(M_s/m), must reach about 51 at 3 TeV*
* R8662 (symbolic, one loop): *Without u, octet or t pairs below the string scale the d pairs must add up to 25.6 in ln(M_s/m_d) at 3 TeV, and to 45.8 with one light Q pair*
* R8663 (symbolic and numerical, one loop): *A content whose extra pairs are only d, u, L and e misses the forces by at least 2.6 whatever their masses, with superpartners at 3 TeV or above*
* R8664 (symbolic): *Among Q, u, d, L, e, octet and weak triplet pairs only the d pair gives a four-fermion operator with one unit of baryon and lepton number by one exchange with cubic couplings*
* R8665 (symbolic): *With equal and evenly spread couplings the dimension-six amplitude is bounded below by the geometric mean of the d masses, the quantity that the forces bound from above*
* R8666 (numerical): *Largest geometric mean of n dangerous d pairs allowed by the forces; one pair coupled like the quark masses is excluded by dimension six*
* R8667 (heuristic): *Least superpartner scale for n d pairs coupled like the SU(5) triplet, from 6e8 GeV for two pairs to 1e4 GeV for eight at tan beta 2*
* R8668 (numerical): *One Q pair near 7e13 GeV and one octet near 4e14 GeV close the forces with every d pair at the string scale*
* R8669 (numerical): *There is no unconditional relation: stored points of M1 and M3 with chosen pair masses pass forces and proton together*
* R8670 (numerical): *The inequalities hold in 803 stored contents and at every stored point of M15, M3 and T3 with masses; the tests in M3 and T3 are not restrictive*
* R8671 (symbolic, one loop): *Raising the sfermions alone does not change the first inequality; without superpartners the d pairs must add up to 63 instead of 25.6*
* R8672 a R8679: libres.

## Archivos

Prueba dirigida, desde `agents/opus-5.5-high/scripts`: `python triangle_test.py`. Pasa (enteros, polígono contra programa lineal, portadores, medias, datos guardados).

* [triangle.py](../scripts/triangle.py): cotas, acoplos y vidas. [triangle_data.py](../scripts/triangle_data.py): datos guardados y tablas; cuatro minutos. [triangle_test.py](../scripts/triangle_test.py).
* Datos: [triangle.json](../data/triangle.json).

De las referencias he abierto el texto de los pasajes usados. El límite de p → νK⁺ (1408.1195) es el que abrió `m15-physics`; el alcance de Hyper-Kamiokande sale de su informe de diseño (1805.04163, tabla de canales).

## Línea del mapa

Triángulo masas, protón y fuerzas: **relación condicional**. No hay relación inevitable; sin octeto, u ni t ligeros, las d deben sumar 25,6 en logaritmos (45,8 con una Q ligera), y el protón las limita solo si se acoplan a él.
