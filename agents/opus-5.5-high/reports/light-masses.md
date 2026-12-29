**Decisión de la construcción en 4D que cambia: ni M14 ni M1 vuelven como base. La clase del giro 1/3 sigue en reserva y el esfuerzo principal sigue en el giro 1/6 (M30). Queda una sola comprobación corta pendiente en la clase 1/3: la cuerda 16379E18B17C, carácter 1.**

# ¿Pueden venir las masas pequeñas de la ruptura de la supersimetría?

> **Nota (integración 53, 29 de diciembre de 2026).** El tope de 5·10¹¹ GeV para m_S supone que por debajo solo está el Modelo Estándar (R10268, [hidden-scale.md](hidden-scale.md)). No se ha calculado si las parejas ligeras de M14 lo moverían.

> **Nota (integración 52, 29 de diciembre de 2026).** Registrado como R10220 a R10229. Recontado desde los datos: 348 caracteres, 40, 4; en M1, 0 de 80 y 53 de 80. **Precisión sobre 16379E18B17C, carácter 1:** por clases, el intercambio de d cuesta allí una potencia de m_S/M, igual que en la clase 61. Que quede siete órdenes por debajo del límite es una estimación para el quark up más ligero, con vevs de 0,2; no es una regla.

Tarea `light-masses`, `opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs propuestos R10220 a R10229 (R10230 a R10239 libres). Sin PR. Un autor, sin revisar.

M14 = 40658D881442, M1 = 551D40AD725A, M30 = giro (1/6,1/6,1/3) con desplazamiento (0,23,37,3,15). «Vev» = campo neutro encendido. «W» = superpotencial. «m_S» = masa de las supercompañeras. M = 4·10¹⁷ GeV, la escala de cuerdas. «Clase 61» = la simetría R de orden 3 de M14 que protege el protón. «Pareja extra» = pareja de más, fuera de las tres familias. λ' = acoplo Q d L, rompe el número leptónico. λ'' = acoplo u d d, rompe el bariónico.

| Impuesto | Deducido | Contraejemplo |
|---|---|---|
| M14, clase 61, todas las parejas con masa de W, un solo m_S | Electrón y muon reciben masa con una potencia de m_S/M. λ'' también, con la misma potencia | No hace falta: es una existencia |
| Lo mismo, y λ' sin suprimir | El protón pide m_S por encima de 2·10¹⁴ GeV y el Higgs no deja pasar de unos 5·10¹¹ | Un punto con λ' por debajo de 1,6·10⁻³ en los quarks ligeros. No buscado |
| M1, los 80 conjuntos de `m1-joint`, μ de K | En ninguno llegan todas las masas de quarks y leptones cargados con una sola potencia | Uno entre los 80: mirados todos, ninguno |

## Resultado

1. **Sí, la ruptura puede dar masa al electrón y al muon en M14.** Las dos entran con una potencia de m_S/M. *(symbolic, por clases)*
2. **Pero abre el protón con la misma potencia.** λ' ya está en W sin ninguna potencia, y λ'' aparece con una. Con λ' de orden 1, el protón pide m_S por encima de 2·10¹⁴ GeV y el Higgs no deja pasar de unos 5·10¹¹. *(heuristic en los tamaños)*
3. **Hay una ventana solo si se eligen cinco cosas:** m_S entre 10¹⁰ y 5·10¹¹ GeV, dos parejas ligeras a medida, λ' pequeño y los sneutrinos alineados. Se reproducen a cambio dos masas, una masa de neutrino y las fuerzas. **Es un ajuste, no una predicción.**
4. **M1 falla por otra razón.** Su protón está mucho mejor: en 53 de los 80 conjuntos λ' y λ'' siguen prohibidos con la supersimetría rota. Pero alguna masa cuesta dos potencias. En su punto guardado el up sale 10⁶ veces ligero y el electrón 10⁶ a 10⁷. *(symbolic las potencias; heuristic los tamaños)*
5. **La ruptura no rescata el vacío de M14.** Una pareja sin masa de W puede ganar una masa de m_S²/M, pero la tercera Q se queda en unos 50 GeV.
6. **Aparece una candidata mejor dentro de la misma clase**, 16379E18B17C, carácter 1. Solo le falta un quark down y el intercambio de d queda muy por debajo del límite. No tiene vacío conocido (sección 6).

## 1. De dónde puede salir una masa prohibida en W

La regla es de cargas. Sea w la clase de W; tres veces w es cero. Un operador de clase s = w(1 − k) aparece con k potencias de m_S/M:

| k | clase | de dónde sale | tamaño |
|---|---|---|---|
| 0 | w | W | 1 |
| 1 | 0 | potencial de Kähler con el campo que rompe la supersimetría, o la masa del gravitino | m_S/M |
| 2 | 2w | segundo orden | (m_S/M)² |

**Las tres fuentes del encargo:**

* **(a) Kähler.** Es la fila k = 1. La M del denominador puede ser la masa de una pareja extra, y entonces la masa crece: acoplo ≈ m_S / M_pareja.
* **(b) Un lazo con supercompañeras.** El encargo esperaba una masa que no baja al subir m_S. **Eso solo ocurre si W ya permite la clase.** Los términos A y las masas de los escalares llevan las mismas cargas, así que un cero por clases queda otra vez en m_S/M, con el factor del lazo encima. *(heuristic, por espuriones)*
  - Para los quarks de la clase 61 sí sirve: los nueve elementos up y los nueve down están permitidos. Las masas de los escalares pueden mezclar las tres familias y un lazo puede subir el rango a 3, con un factor del orden de α₃/4π ≈ 2·10⁻³ sobre top y bottom. No lo he calculado.
  - Para el electrón y el muon no sirve.
* **(c) Neutrinos.** En M14, L H_u está permitido con k = 1 para dos de los leptones. Eso da vev a los sneutrinos y masa a un segundo neutrino: m_ν ≈ M_Z² cos²β ξ² / m_S. Aquí ξ es el ángulo entre ese vev y el término L H_u. El tercero solo pesa por lazos, muy poco; los datos lo permiten.

**Una trampa que conviene recordar.** Que cada entrada de la matriz tenga k ≤ 1 no basta. Dos entradas con k = 1 pueden dar una masa de orden 1 y otra de orden (m_S/M)². Hay que sumar las potencias en los menores de la matriz. Mi primera cuenta de M1 cayó en eso y daba 24 conjuntos buenos; la correcta da cero.

**Potencias de cada masa, de mayor a menor:**

| | up | down | leptones | neutrinos (L L H_u H_u) |
|---|---|---|---|---|
| M14, clase 61 | 0, 0, 0 | 0, 0, 0 | 0, **1, 1** | 0, 1, 1 |
| M14, clase 69 | 0, 0, **2** | 0, 0, 1 | 0, 1, **2** | 0, 1, 1 |
| M1, punto guardado (R8173) | 0, 0, **2** | 0, 0, 1 | 0, 1, **2** | 0, 1, 1 |
| 16379E18B17C, carácter 1 | 0, 0, 0 | 0, 0, **1** | 0, 0, 0 | 0, 0, 1 |

## 2. El otro lado: el protón

Una identidad de cargas ata los dos lados. Vale para cualquier asignación de cargas, porque es una suma:

    k(uude) + k(QQQL) = k(up) + k(up') + k(down) + k(leptón) − 2 k(μ)     (módulo 3)

La comprobé también en los 348 caracteres de siete cuerdas. Con μ de K (k = 1) y los quarks en W:

* si el leptón pesa en W, uude y QQQL suman 1: uno de los dos está en W, o los dos cuestan dos potencias;
* si el leptón cuesta una potencia, suman 2: en la clase 61 cada uno cuesta una.

**Los operadores de dimensión 5 no son el problema** en la clase 61: salen por debajo de 10⁻³⁹ GeV⁻² frente al límite de 8·10⁻³³. m_S se cancela.

**El problema es el intercambio de un escalar d**, con amplitud λ'·λ''/m_S². Con λ'' ≈ m_S/M queda

    amplitud ≈ λ' / (M · m_S).

Sube cuando m_S baja. De ahí sale la cota inferior: m_S > λ' · 3·10¹⁴ GeV.

**¿Es inevitable la relación entre masas ligeras y protón?**

* *Sí en las potencias.* En la clase 61 no se puede tener una sin la otra: las dos aparecen a primer orden.
* *No en los números.* El electrón y el muon dependen de las masas de las parejas L y e. λ'' depende de una pareja d. Son masas distintas.
* *No en otras cuerdas.* 16379E18B17C no tiene el choque.

Con el límite del Higgs queda una condición sencilla para la clase 61: **λ' con quarks ligeros menor que 1,6·10⁻³**. En W hay términos λ' cúbicos, sin ningún vev, así que lo natural es que sea grande. Si tuviera el tamaño de las masas down, unos 4·10⁻⁵, pasaría. Es razonable esperar algo así: los tres L de esa clase son la misma clase que H_d. No está calculado.

## 3. Tabla sobre m_S para M14

Órdenes de magnitud. Acoplos de orden 1 no calculados. «Pareja del muon» = lo más que puede pesar la pareja que le da masa (y = 6,1·10⁻⁴; electrón, 2,9·10⁻⁶).

| m_S (GeV) | m_S/M | pareja del muon | pareja del electrón | neutrino con ξ = 1 | vida, λ' = 0,7 | vida, λ' = 4·10⁻⁵ | fallo de fuerzas* |
|---|---|---|---|---|---|---|---|
| 3·10³ | 8·10⁻¹⁵ | 5·10⁶ | 10⁹ | 10⁹ eV | 5·10¹² años | 10²¹ | – |
| 10⁵ | 3·10⁻¹³ | 2·10⁸ | 3·10¹⁰ | 4·10⁷ eV | 5·10¹⁵ | 2·10²⁴ | – |
| 10⁷ | 3·10⁻¹¹ | 2·10¹⁰ | 3·10¹² | 4·10⁵ eV | 5·10¹⁹ | 2·10²⁸ | – |
| 10⁹ | 3·10⁻⁹ | 2·10¹² | 3·10¹⁴ | 4000 eV | 5·10²³ | 2·10³² | – |
| 10¹⁰ | 3·10⁻⁸ | 2·10¹³ | 3·10¹⁵ | 400 eV | 5·10²⁵ | 1,5·10³⁴ | – |
| **10¹¹** | 3·10⁻⁷ | 2·10¹⁴ | 3·10¹⁶ | 42 eV | 5·10²⁷ | **10³⁶** | 2,9 / 1,0 / 0,0 |
| **5·10¹¹** | 10⁻⁶ | 8·10¹⁴ | 2·10¹⁷ | 8 eV | 10²⁹ | **4·10³⁷** | 2,7 / 1,0 / 0,0 |
| 10¹² | 3·10⁻⁶ | 2·10¹⁵ | 3·10¹⁷ | 4 eV | 5·10²⁹ | 10³⁸ | 2,7 / 1,0 / 0,0 |
| 10¹³ | 3·10⁻⁵ | 2·10¹⁶ | cualquiera | 0,4 eV | 5·10³¹ | 10⁴⁰ | 3,0 / 1,4 / 0,0 |

*\* Las otras parejas pueden bajar hasta 10⁻², 10⁻³ o 10⁻⁴ de la escala de cuerdas. Se tolera 0,5. «–» = ya falla el protón. El límite de vida usado es 2,4·10³⁴ años.*

* **Protón:** de 1,3·10¹⁰ GeV hacia arriba con λ' = 4·10⁻⁵; de 2·10¹⁴ hacia arriba con λ' de orden 1.
* **Higgs:** hasta unos 5·10¹¹ GeV (dato de `m14-vacuum`, no recalculado).
* **Neutrino:** para 0,05 eV hace falta ξ = 0,03 a 0,08. Si las masas de los escalares no están alineadas, ξ es de orden 1 y el neutrino sale cien veces pesado o más.
* **Fuerzas:** cierran solo si alguna pareja baja casi a 10⁻⁴ de la escala de cuerdas. Hay 14 masas libres: no es un acierto.

**Lo que sale sin elegir masas**, con el número mínimo de vevs de cada término, todos los campos encendidos y vevs de 0,2 (mediana de 11 sorteos), a m_S = 5·10¹¹ GeV:

| | sale | medido o límite | falta |
|---|---|---|---|
| muon | 3·10⁻⁷ | 6,1·10⁻⁴ | un factor 2.000 |
| electrón | 2·10⁻⁸ | 2,9·10⁻⁶ | un factor 150 |
| amplitud del protón | 4·10⁻²⁹ GeV⁻² | < 8·10⁻³³ | sobra un factor 4.500 |

Con vevs de 0,1 empeoran el muon, el electrón y el protón. **La ventana no aparece sola.**

**Cuánto fiarse de estos tamaños: poco, dos o tres órdenes de magnitud.** Los comparé en M1 con las masas guardadas de `m1-exact`, que sí usan sus coeficientes. Las parejas extra salen entre 1 y 20 veces más ligeras y el bottom acierta en un factor 2. Pero el top sale unas 300 veces pequeño y el tau unas 100. Los coeficientes reales crecen con cada vev y yo los tomo de orden 1. El muon podría por eso quedar cerca de su valor; λ'' subiría también, y el protón no mejora. La conclusión descansa en las potencias y en las cotas de la tabla anterior, no en estos tres números.

## 4. ¿Falla para cualquier cuerda de la clase?

Miré los 348 caracteres de siete cuerdas del giro 1/3 donde la cuenta deja tres familias limpias. De 489 quedan fuera 141, porque el conteo de clases no da tres familias exactas.

| condición | caracteres |
|---|---:|
| todas las masas de quarks y leptones cargados con una potencia o ninguna | 40 |
| además, intercambio de d no abierto ya en W | **4** |

Los cuatro:

| cuerda | qué cuesta una potencia | comentario |
|---|---|---|
| M14, clase 61 | electrón, muon | la de este informe |
| M14, otro carácter | dos up, dos leptones | peor |
| 16957C343A8B | dos up, los tres down, dos leptones | demasiadas |
| **16379E18B17C, carácter 1** | **un down** | la mejor |

En los otros 36 el protón pide que λ'·λ'' sea menor que 2·10⁻⁹ por vevs pequeños, aun con m_S = 5·10¹¹ GeV. **No es un teorema sobre la clase 1/3**, y no hace falta para decidir.

## 5. ¿Rescata esto el vacío de M14?

No. Evalué los dos conjuntos con F = D = 0 controlado de `m14-vacuum`.

* **Conjunto de 22 vevs** (tres familias en W, 7 de 14 parejas). A m_S = 5·10¹¹ GeV las parejas que faltaban ganan masa: dos L a 10⁹ GeV, y las d entre 2·10³ y 4·10⁸ GeV. **Pero la tercera Q queda en unos 50 GeV**, porque su masa es m_S²/M y no m_S. Pasar de 1 TeV pide m_S ≈ 3·10¹², fuera del Higgs.
  - *Efecto nuevo:* si faltan masas de W en parejas d, la ruptura las empareja de otra manera y uno de los d ligeros cambia de clase. Ese quark pierde su masa (7·10⁻¹⁰).
  - Las fuerzas fallan por 2,4.
* **Conjunto de 25 vevs** (11 de 14 parejas). La tercera Q llega a unos 300 GeV con 5·10¹¹. Tampoco basta, y un down y un leptón siguen casi sin masa.
* **Búsqueda relajada.** Si un lazo puede dar las masas ligeras de los quarks, ya no hay que pedir las tres familias en W. Repetí el programa entero así, con las Q y d hasta 14 vevs y F hasta grado 8. **No decidió en 20 minutos.** No la sigo: el protón y el muon fallan antes.

## 6. La candidata que sale: 16379E18B17C, carácter 1

Con todos los campos de la clase encendidos (40) y vevs de 0,2:

* el top es cúbico, los up y los leptones cargados tienen las tres masas en W, y dos neutrinos pesan por balancín sin ningún N suelto;
* dos quarks Q comparten clase, así que hay mezcla;
* solo un quark down necesita la ruptura. Para llegar a 1,2·10⁻⁵ haría falta m_S = 5·10¹¹ GeV y una pareja d de unos 4·10¹⁶ GeV. Con los tamaños calculados sale 8·10⁻¹⁰, muy corto;
* la amplitud del protón por intercambio de un escalar d es 8·10⁻⁴⁰ GeV⁻², siete órdenes por debajo del límite, para cualquier m_S.

**En contra:**

* QQQL y uude sí están en W. El contacto directo pasa desde m_S ≈ 2·10⁷ GeV. El cambio de tripletes pesados no está calculado y puede pedir más.
* La cuenta de ecuaciones sale **−3** con todos los campos encendidos, y `m16` no encontró ceros en otra elección de esta cuerda. **Puede que no tenga vacío.**
* El tau y otros acoplos salen demasiado pequeños con vevs de 0,2, aunque la estimación tiende a quedarse corta.

## 7. Elegido, reproducido y reservado

| | |
|---|---|
| **Elegido** (M14, si se usa la ventana) | m_S, masa de la pareja del muon, masa de la del electrón, tamaño de λ', alineación ξ. Además, las otras parejas para las fuerzas |
| **Reproducido** | electrón, muon, una masa de neutrino y las dos relaciones entre fuerzas: menos de lo elegido |
| **Reservado** | nada utilizable todavía. La vida del protón sería la prueba natural, pero depende de λ', sin calcular |

Para convertir M14 en una prueba harían falta los coeficientes de λ' con quarks ligeros y las masas de las parejas L y e en un vacío. No hay vacío donde calcularlos.

## 8. Estado de cada afirmación

* **symbolic:** potencias de m_S/M por clases, identidad de la sección 2, recuentos de 348 caracteres y 80 conjuntos.
* **heuristic (dos o tres órdenes de incertidumbre; sección 3):** que cada clase salga con ese tamaño, el argumento de los lazos, la masa del segundo neutrino y todos los tamaños de las tablas.
* **numerical:** número mínimo de vevs (programa entero en coma flotante; cota inferior) y fuerzas a un lazo.
* **Sin calcular:** ningún coeficiente de Kähler, ninguna masa de escalares, el mecanismo que rompe la supersimetría.

**Límites**

* Supongo que el campo que rompe la supersimetría tiene clase 0. Otro de clase distinta cambiaría las potencias.
* Los términos de W del punto de M1 y de 16379E18B17C solo cumplen cargas y clases, no la regla completa. Sus tamaños son estimaciones por arriba.
* Las direcciones que se comen los bosones de gauge pesados (dos e en M14) se han tomado al azar dentro de su clase.
* La dimensión 5 cuenta el contacto directo, no el cambio de tripletes.
* Las masas y límites medidos (electrón, muon, protón, neutrinos) son los que ya usa la línea. No he abierto referencias nuevas.

**Correcciones**

* La nota de `m14-vacuum`, «basta que la pareja L pese más de 10¹² GeV», vale solo para QQQL. El intercambio de un escalar d es más peligroso y no estaba contado.
* `m1-joint` acierta en que W deja dos neutrinos sin masa. La ruptura sí permite las tres; lo que cierra M1 es el up y el electrón, que cuestan dos potencias.

## Títulos propuestos para el registro

* **R10220** *(symbolic)* In class 61 of M14 (40658D881442) with supersymmetry broken by a class-zero field, the electron, the muon and u d d all appear at first order in m_S / M, while Q d L is already in W. *R10121, R10123, R8150.*
* **R10221** *(symbolic)* k(uude) + k(QQQL) = k(up) + k(up') + k(down) + k(lepton) − 2 k(mu) mod 3 for the powers of m_S / M; a lepton mass that costs one power makes the two proton operators cost two in all when quarks are in W and mu in K.
* **R10222** *(heuristic)* A Yukawa coupling that the R class forbids in W stays of order m_S / M after superpartner loops; loops that do not fall with m_S need a coupling of the same class in W.
* **R10223** *(heuristic)* In class 61 of M14 the exchange of a d scalar gives the proton an amplitude lambda' / (M m_S), so m_S above 3e14 lambda' GeV; with the Higgs limit of 5e11 GeV, lambda' with light quarks must be below 1.6e-3.
* **R10224** *(heuristic)* With least numbers of vevs and vevs of 0.2, class 61 of M14 at m_S = 5e11 GeV gives the muon 2000 times and the electron 150 times too light and a proton amplitude 4500 times too large; the same estimate misses the stored top of M1 by a factor 300. *R10220.*
* **R10225** *(heuristic)* L H_u at first order in m_S / M gives M14 a second neutrino mass M_Z^2 cos^2(beta) xi^2 / m_S; 0.05 eV asks for xi of 0.03 to 0.08 at 1e11 to 5e11 GeV.
* **R10226** *(symbolic)* In none of the 80 complete sets of M1 (551D40AD725A) of m1-joint do all quark and charged lepton masses appear with at most one power of m_S / M; at the 35-vev zero of R8173 one up quark and one lepton cost two. In 53 of the 80 u d d and Q d L stay forbidden. *R8173, R10164.*
* **R10227** *(heuristic)* The controlled 22- and 25-vev sets of M14 are not rescued by supersymmetry breaking: the third Q pair gets m_S^2 / M, about 50 and 300 GeV at m_S = 5e11 GeV. *R10127.*
* **R10228** *(symbolic)* Of 348 R characters of seven A2^3 strings with three clean families, 40 give every quark and charged lepton mass with at most one power of m_S / M and only four of these keep the exchange of a d scalar out of W.
* **R10229** *(symbolic)* Character 1 of 16379E18B17C has the up, lepton and two neutrino masses in W and lacks only one down quark, which costs one power of m_S / M; its count of equations is −3 with every field on and no vacuum is known.

## Siguiente paso exacto

1. **Seguir con M30** (giro 1/6), que ya da masas a primer orden y no depende de esta ventana. Aplicarle primero `powers()` de `light_masses_classes.py`: tarda segundos y dice qué masas y qué operadores del protón cuestan m_S/M.
2. **Una comprobación corta en 16379E18B17C, carácter 1:** ¿hay un subconjunto de los 40 campos con margen de ecuaciones cero o positivo que conserve la tabla de la sección 1? Programa entero de `m14_vacuum_search.py`, una tarde como mucho. Si no lo hay, la clase 1/3 se queda en reserva sin más.

## Reproducir

Desde `scripts/`, con `PYTHONPATH=../../../src:.` y los ficheros de etiquetas y clases de `controlled-sets` y `m1-joint`: `light_masses_orders.py` (12 minutos), `light_masses_scales.py`, `light_masses_window.py`, `light_masses_classes.py`, `light_masses_m1.py` y `light_masses_point.py`. Datos en `data/light_masses_*.json`.
