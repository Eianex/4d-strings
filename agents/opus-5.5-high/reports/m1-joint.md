**Decisión de la construcción en 4D que cambia: M1 no pasa a ser la base. Ninguno de sus 80 conjuntos de campos completos admite a la vez dos neutrinos con masa pequeña, mezcla de quarks y las tres familias con masa. Lo prohíbe su propia simetría, así que mover el punto no lo arregla. M1 queda en reserva, y la línea sigue con M14 o con otra cuerda.**

# M1: las fuerzas se pueden mover; los neutrinos y la mezcla de quarks, no

> **Nota del 30 de diciembre de 2026, integración 79.** **ALCANCE** (`core-fair1`, R12900 a R12902): lo dicho aquí vale para conjuntos con el Higgs ligero por simetría, no para la cuerda M1. Con el Higgs ajustado a mano, como en M56, y un campo más encendido, caben a la vez las nueve masas, la mezcla y tres neutrinos.

> **Nota del 30 de diciembre de 2026, integración 78.** **PRECISIÓN** (`core-forces1`, R12828): el choque entre fuerzas y protón solo existe si todas las supercompañeras pesan igual. **PRECISIÓN** (`core-octet`, R12881): octete y triplete pesan igual en los productos que mandan, no en todos los términos.

> **Nota (integración 51, 29 de diciembre de 2026).** Registrado como R10160 a R10168. Recontado desde la tabla guardada: 15, 21, 2 y suma máxima 8. **Precisión:** hay otros seis conjuntos con dos neutrinos por balancín y alguna mezcla, pero dejan un N sin pareja y el tercer neutrino pesaría como un quark. **Alcance:** los 80 conjuntos y los dos de R8031. Los puntos más antiguos de M1, que no están en esa lista, no han pasado estas dos pruebas. M1 queda **en reserva**.

> **Nota (integración 52, 29 de diciembre de 2026).** Con la supersimetría rota, las clases **sí permiten** masa para los dos neutrinos que faltaban. Lo que cierra M1 es otra cosa: un quark up y un leptón cargado cuestan dos potencias de m_S/M, y en ninguno de los 80 conjuntos bastan con una (R10226, [light-masses.md](light-masses.md)). M1 sigue **en reserva**.

Tarea `m1-joint`, `opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs propuestos R10160 a R10168 (R10169 a R10179 libres). Sin PR. Un autor, sin revisar.

M1 = 551D40AD725A. M14 = 40658D881442. «Vev» = campo neutro encendido. «Conjunto» = la lista de campos encendidos. «Dirección plana» = movimiento que conserva F = D = 0. «Pareja extra» = pareja de más, fuera de las tres familias. m_S = masa de las supercompañeras. «Fallo» = mayor error de 1/α entre las tres fuerzas; se tolera 0,5.

| Impuesto | Deducido | Contraejemplo |
|---|---|---|
| La cuerda M1, supersimetría N = 1 en D = 4, los 80 conjuntos de `m1-exact` (μ en K, un par de Higgs, todas las parejas extra con masa permitida) | Ninguno tiene a la vez dos neutrinos con masa por balancín, mezcla con la tercera familia y Yukawas de abajo a orden razonable | Bastaría uno con las cuatro matrices completas. Mirados los 80 y los dos de R8031: la suma de los cuatro rangos nunca pasa de 8 y hacen falta 11 |
| El conjunto de 35 vevs y sus ceros guardados (cuatro sorteos de W) | Las dos diferencias entre fuerzas se mueven por separado: no hay predicción | Un punto donde la derivada tuviera rango menor que 2: no aparece en 8 casos |
| Lo mismo, y la cota del protón de dimensión 5 | Fuerzas y protón no se cumplen juntos en ninguno de los 8 casos | Un descenso con fallo de 0,5 o menos y m_S suficiente. El mejor se queda en 2,6 |

## Resultado

1. **La prueba de las fuerzas en la rama estructural no estaba hecha.** `m1-exact` solo las leyó en el punto guardado (R8178). El encargo partía de los conjuntos de 30 y 31 vevs de R8031. Los he mirado (sección 3) y no sirven de base, así que he usado el de 35 (R8173).
2. **Las cargas no fijan las fuerzas.** Quedan 4 direcciones planas reales y las dos diferencias independientes de 1/α cambian a lo largo de ellas, cada una por su lado. No hay predicción. *(numerical)*
3. **Las fuerzas solas se juntan en 1 de 8 casos**, con fallo 0,17 y sin poner ninguna masa a mano. Pero sale de una cancelación de mil a uno en la masa del octeto, y con otros coeficientes en el mismo punto el fallo vuelve a 1,6–2,2. **Es un ajuste, no un éxito.** *(numerical)*
4. **Fuerzas y protón juntos: 0 de 8.** El mejor fallo es 2,6 con la cota suave y 4,5 con la dura. *(numerical)*
5. **Neutrinos: imposible en este conjunto, a todo orden.** Su simetría deja dos de los tres sin masa en W. *(symbolic, por clases)*
6. **Mezcla de quarks: exactamente trivial, a todo orden.** V_us = 1 y V_cb = V_ub = 0. *(symbolic, por clases)*

Los puntos 5 y 6 deciden. El descenso conjunto que pedía el encargo no podía salir bien en ningún punto del conjunto; lo hice igualmente para fuerzas, protón, parejas y top, porque dice qué parte depende del punto.

## 1. Qué masas entran en las fuerzas

Las tres fuerzas dan dos comparaciones que no dependen del acoplo común. Cada pareja extra las desplaza según el logaritmo de su masa m (en unidades de la cuerda):

    ln J1 = ln(det L · det e · m_W3) − ln(det Q · det d · m_8⁴)     desplaza 1/α₂ + 1/α_Y − (8/3)/α₃ en −ln J1/π
    ln J2 = ln(det d · m_8³) − ln(det Q · det L · m_W3²)            desplaza 1/α₂ − 1/α₃ en ln J2/2π

Aquí det x es el producto de las masas de las parejas de tipo x, m_8 la del octeto de color y m_W3 la del triplete débil. En M1 hay 1 Q, 8 d, 2 e, 5 L, un octeto y un triplete.

* **Octeto y triplete pesan lo mismo.** Tienen los mismos monomios y el mismo integrando (R7685 lo calculó en el término de grado 6; aquí lo extiendo a todos). Un factor común s los mueve juntos: J1 cambia en −3 ln s y J2 en + ln s.
* **¿Se pueden mover con F = D = 0? Sí.** De 70 números reales (35 vevs complejos) quedan 4 tras las ecuaciones y las 14 direcciones de gauge. La derivada de (ln J1, ln J2) en esas 4 direcciones tiene rango 2 en los ocho casos: el menor valor singular va de 0,03 a 0,64 y el mayor de 0,58 a 2,8. *Control:* un giro de gauge no cambia ninguna masa.
* **Lo que haría falta** con supercompañeras a 2,5 TeV es ln J1 ≈ 43 y ln J2 ≈ −18. Los puntos guardados dan de 6 a 26 y de −3 a −15.

Queda contestada la pregunta 1 del encargo: solo octeto y triplete están atados entre sí. No basta para fijar las fuerzas.

## 2. El descenso acotado

Cuatro sorteos de los coeficientes de W y dos de los acoplos con carga; seis salidas por caso y como mucho 60 pasos. El protón fija la m_S mínima en cada punto con los operadores que la cuerda permite (uude y QQQL, directos y por tripletes). «Dura» usa el mayor acoplo; «suave» lo multiplica por 0,04, una estimación mía del precio de cambiar de familia *(heuristic)*.

| se pide | fallo, de 8 casos | pasan 0,5 | m_S |
|---|---|---:|---|
| punto de partida, solo fuerzas | 2,0 a 3,3 | 0 | 2,5 a 6 TeV |
| fuerzas solas | **0,17** a 3,1 | 1 | 2,5 TeV |
| fuerzas, protón (suave), parejas y top | 2,6 a 9,2 | 0 | 2,5·10⁹ a 10¹¹ GeV |
| fuerzas, protón (dura), parejas y top | 4,5 a 10,1 | 0 | 4·10¹⁰ GeV o más |

**El caso que junta las fuerzas.** V = 1,5·10⁻¹¹⁸, mayor vev 0,48, términos altos al 6 % de los exactos. El octeto baja a 1,6·10¹³ GeV aunque sus términos suman 1,6·10¹⁶: se cancelan. Su logaritmo cambia 411 veces por unidad de recorrido plano, y con otros doce sorteos de los acoplos la cancelación desaparece. El top queda en 0,11, por debajo de la ventana pedida (0,3 a 1,2), y m_S = 2,5 TeV choca con el protón, que pide 4·10⁹ GeV (suave) o 10¹¹ (dura).

**¿Y si se elige la masa del octeto?** Es el único número que tiene el tamaño adecuado para las fuerzas:

| con el factor común de octeto y triplete libre | fallo | octeto (GeV) | pasan 0,5 |
|---|---|---|---:|
| fuerzas solas | 0,00 a 0,15 | 7·10¹¹ a 2·10¹³ | 8 de 8 |
| con protón, suave | 0,43 a 1,1 | 10⁶ a 6·10⁹ | 2 de 8 |
| con protón, dura | 0,29 a 1,8 | 5·10³ a 6·10⁶ | 1 de 8 |

* Con las fuerzas solas se eligen un número (octeto) y m_S para cumplir dos relaciones: no predice nada. El coeficiente tendría que ser entre 5·10³ y 7·10⁵ veces menor que el sorteado.
* Con el protón dentro, los tres casos que pasan necesitan un factor de e⁻¹⁷ a e⁻²⁶. No lo doy por bueno.

## 3. Lo que la simetría prohíbe

Los vevs dejan sin romper una simetría de orden 6: orden 3 que actúa sobre W, por orden 2. Reparte los campos neutros en 6 clases. Un término aparece en W solo si sus clases suman la de W, sea cual sea el número de vevs. Si hay campos pesados intercambiados, las potencias pueden ser negativas; por eso miro clases y no el número de vevs.

**Neutrinos (35 vevs).** La masa ligera viene de L_i L_j H_u H_u:

    permitido por clases:   (1 0 0 / 0 0 0 / 0 0 0)

* Un solo neutrino puede pesar; sale por debajo de 10⁻¹⁵ eV. Los datos piden al menos dos, de 0,009 y 0,05 eV.
* Los otros dos L tienen 19 campos N con los que acoplarse, pero todos encuentran pareja pesada y el número leptónico no se rompe.
* *¿Y la ruptura de supersimetría?* Puede dar entradas prohibidas en W. Con las masas de este punto estimo menos de 10⁻³ eV incluso con m_S = 6·10¹¹ GeV: Y² v² m_S/M_N², con Y = 1,6 y M_N = 2·10¹⁴ GeV. No está calculado. *(heuristic)*

**Mezcla de quarks (35 vevs).** Los tres Q ligeros están en tres clases distintas. Entonces M·M⁺ es diagonal para los up y para los down, y la matriz de mezcla solo tiene ceros y unos. El top va con el bottom, y el segundo up se empareja con el down sin masa. *Es una consecuencia exacta de las clases, y los 24 puntos la reproducen.*

**Los 80 conjuntos.** La misma cuenta en todos:

| condición | conjuntos |
|---|---:|
| dos o más neutrinos con masa por balancín, y ningún N sin pareja | 15 |
| dos Q ligeros en la misma clase (alguna mezcla) | 21 |
| las dos cosas | 2, con QdL permitido y Yukawas de abajo a 26 y 41 vevs |
| suma de rangos (u, d, e, ν) | 8 como máximo; hacen falta 11 |

* **«N sin pareja» importa.** Trece conjuntos parecían buenos por el rango y no lo son: por ejemplo, el de 36 vevs con rango de neutrinos 3 deja dos N sin masa. Ese neutrino recibe una masa como la de los quarks, no una pequeña.
* **Los 15 no dan un vacío utilizable.** En nueve la última pareja extra solo pesa a 16 vevs o más. De los otros seis, dos permiten QdL y uno no admite vevs pequeños según `m1-exact`. En los tres restantes (32, 30 y 30 vevs) hay ceros hasta grado 8 y ninguno al añadir las ecuaciones tardías: 0 de 96 arranques. Es una búsqueda, no una prueba.

**Los dos conjuntos de R8031.** El de 31 vevs es el mejor de todos por clases: rangos (2, 2, 2), dos neutrinos con masa y un ángulo de mezcla. Pero:

* **QdL le sale cúbico**, LLe con 3 vevs y uude sin ningún vev. udd sigue prohibido a todo orden.
* **Su equilibrio no aguanta.** Se calculó con el signo malo de un intercambio (aviso de R8100). Con el signo bueno y los coeficientes exactos no encuentro ningún cero con W hasta grado 8, 10 ni 12: 0 de 12 arranques en cada grado. Es una búsqueda corta; el original pedía grado 13.
* El de 30 vevs no puede dar ceros a grado 8, 10 ni 12: siempre le queda alguna ecuación con un solo término (puede ganar otros más arriba). Además le sobra un N ligero.

También en ellos la suma de rangos es 8 o menos.

El patrón es siempre el mismo: la simetría que mantiene ligero un solo par de Higgs reparte las familias en clases, y al separarlas borra masas o mezclas.

## 4. Comprobaciones reservadas

Congeladas en `data/m1_joint_reserved.json` (commit 1c70f0d3), antes del descenso. Son diez cocientes: masas ligeras, charm/top, tau/bottom y mezclas.

* **En el punto que junta las fuerzas: 0 de 10.** El charm/top (0,001) se queda justo en el borde. s/b sale 1,3·10⁻⁴ (0,02) y tau/bottom 0,002 (1,5).
* **En los 24 finales:** el mejor acierta 2 de 10. Los tres cocientes que pueden salir bien son charm/top, s/b y tau/bottom; los otros siete fallan por clases.
* No eran del todo ciegas: `m1-exact` ya había publicado esos tres en otros puntos, y que u, d, e y μ no pesan. Lo nuevo es la mezcla.

## 5. Elegido, reproducido y reservado

| | números |
|---|---|
| **Elegido** | 4 direcciones planas, m_S y el acoplo común; opcional, la masa del octeto. Además, el conjunto y el sorteo de coeficientes |
| **Reproducido** | fuerzas solas: dos relaciones en 1 de 8 casos. **Menos de lo elegido: es un ajuste** |
| **No reproducido** | protón junto con las fuerzas; neutrinos; mezcla; u, d, e y μ sin masa |
| **Reservado** | 0 de 10 en ese punto |

## 6. Correcciones y límites

* **R8031 necesita una nota.** Sus dos conjuntos no reaparecen como ceros con el signo corregido hasta grado 12, y el de 31 vevs permite QdL ya en el cúbico.
* **R8178 se mantiene** como lectura de un punto (repetida: 3,26 frente a 3,1–3,5), pero no es el mínimo del conjunto: hay puntos con 0,17.
* **Un aviso sobre R8177.** Aquí sumo a la matriz de los L los términos de 8 y 9 vevs que faltaban y la menor masa L pasa de 1,6·10¹⁵ a 5·10¹⁶ GeV. Las masas a tantos vevs no han convergido. El fallo de las fuerzas cambia poco.
* **Que octeto y triplete pesen igual** está calculado en un término de grado 6 (R7685); a 9–11 vevs lo supongo. Con sorteos separados la conclusión no cambiaba en la tabla del descenso conjunto: ningún caso pasaba, el mejor 3,9.
* Los coeficientes desde grado 5 siguen sorteados. Los puntos 5 y 6 del resultado no dependen de ellos.
* La cota dura del protón es pesimista: toma el mayor acoplo entre familias. En la malla, m_S llega a 6·10¹¹ GeV; donde el protón pide más, el fallo es un mínimo optimista.
* **Los 80 conjuntos no son toda M1.** Salen de 1925 de 3123 conjuntos con μ en K (R8170). No cierro la clase ni hace falta para decidir.
* Fuerzas a un lazo, sin umbrales de cuerda, con normalización canónica de los campos. No hay ruptura de supersimetría calculada.
* Los valores de las comprobaciones reservadas están escritos de memoria; de ahí las ventanas de factor 2 o 3.

## 7. Títulos propuestos para el registro

* **R10160** *(numerical)* 551D40AD725A (M1), 35-vev set: ln J1 and ln J2, the two pair-mass combinations in the differences of 1/alpha, move independently along its 4 real flat directions (rank 2 in 8 of 8 cases), so its forces are not fixed by charges. *Depende de R8173, R8248.*
* **R10161** *(numerical)* On that set a bounded descent meets the three forces (miss 0.17, V = 1.5e-118) in 1 of 8 cases with no mass fixed by hand, by a cancellation of a thousand to one in the common mass of octet and weak triplet that other coefficients undo. *Depende de R10160, R7685.*
* **R10162** *(numerical)* On that set forces and the dimension 5 proton bound are not met together in any of 8 cases: least miss 2.6 with a flavour factor 0.04 and 4.5 without it. *Depende de R10160.*
* **R10163** *(numerical)* With the common mass of octet and weak triplet chosen, between 7e11 and 2e13 GeV, the forces of that set meet within 0.15 in 8 of 8 cases; with the proton bound included only 2 of 8 (flavour factor) and 1 of 8 pass 0.5. *Depende de R10160.*
* **R10164** *(symbolic)* On that set the classes allow one entry of L L H_u H_u at any order and any sign of the powers: two neutrinos stay massless in W. *Depende de R8170.*
* **R10165** *(symbolic)* On that set the three light Q lie in three classes, so the quark mixing matrix has only zeros and ones to every degree (V_us = 1, V_cb = V_ub = 0). *Depende de R8170.*
* **R10166** *(symbolic)* Of the 80 complete vev sets of 551D40AD725A (M1), 15 allow two seesaw neutrino masses with no neutral field left over and 21 any quark mixing; the two with both allow QdL, and the ranks of the four fermion mass matrices never add up to more than 8. *Depende de R8170.*
* **R10167** *(numerical)* Three of those 15 sets (32, 30 and 30 vevs) have zeros of F to degree 8 and none in 96 starts once the later F equations are added. *Depende de R8172.*

* **R10168** *(numerical)* With the corrected hidden sign and W to degree 8, 10 or 12, the 31-vev set of R8031 shows no zero of F and D in 12 starts each and the 30-vev set keeps an equation with a single term; the 31-vev set, whose classes allow two neutrino masses and one quark mixing, also allows a cubic QdL. *Depende de R8031, R8100.*

## Siguiente paso exacto

**No buscar más puntos en M1.** Pasar a las demás cuerdas las dos pruebas por clases de `m1_joint_classes.py` antes de resolver ningún vacío; tardan un segundo: (1) dos Q ligeros en la misma clase; (2) dos entradas de L L H_u H_u y ningún N sin pareja. Empezar por el conjunto de 21 vevs de M14 y las clases que deje `m14-vacuum`. El programa está atado hoy a los ficheros de etiquetas de `generic_count_labels.py`.

## Reproducir

`PYTHONPATH=src:agents/opus-5.5-high/scripts`, con los ficheros de etiquetas, campos y ceros de `m1-exact`:
`m1_joint_classes.py` (clases), `m1_joint_zeros.py` (búsquedas cortas de ceros), `m1_joint_moduli.py tangent | descent | octet | reserved`, `m1_joint_store.py store`. Prueba dirigida, sin ficheros externos y en segundos: `m1_joint_store.py test` (pasa). Datos: `data/m1_joint.json`, `data/m1_joint_reserved.json`.
