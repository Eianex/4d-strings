# Protección, fuerza oculta, supercompañeras y unificación: ¿se cierra la cadena?

> **Nota (integración 33, 28 de diciembre de 2026).** (1) En el texto propuesto para R8750 los contenidos son **tres**, no cuatro: D5399B351EE1 tampoco sirve con su SU(3): si se conserva, tres antiquarks d y tres dobletes H_u forman tripletes suyos sin pareja y quedan sin masa (visto al integrar, con sus cargas guardadas). (2) R8827 se registra como *numerical*, porque necesita la lista de grupos de R8826. (3) «Otro código» quiere decir otra cuenta y otro programa del mismo modelo, no una revisión externa.

Tarea `hidden-index`, `opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs propuestos R8820 a R8831; solo propuestas. Continúa [hidden-su3.md](hidden-su3.md) y [high-scale.md](high-scale.md).

**Notación.** W es el superpotencial; de él salen las masas. Un «vev» es el valor de un campo en el vacío. t es la clase de W bajo la simetría que protege el Higgs y el protón; su orden es el menor número de veces que hay que sumarla para volver a cero. C es el número de Coxeter dual de un grupo (N para SU(N)) y k su nivel, el entero con que entra en la cuerda. x es la inversa del acoplo de la cuerda. m_S es la masa común de las supercompañeras. K da masas del tamaño de m_S; W las da grandes. «Suelo» es la masa mínima de las parejas extra, en unidades de la escala de cuerda M_s.

# Resultado

**1. La cadena no se cierra en esta clase.** La simetría fija un solo número, r = C_eff/k, y con él la caída m_S ∝ e^(−2πx/r). Con la pareja Q ligera, todos los grupos ocultos que tienen los contenidos dan **r = 2, o bien 1 o menos**. El único candidato a otro valor, r = 5, pide un SU(5) oculto. Lo tienen dos contenidos y ninguno admite la simetría buena.

**2. Por eso el acoplo queda libre.** Fijar x con W pide dos condensados con r distinto. Aquí tienen el mismo exponente, o el que manda da una m_S demasiado baja. Queda siempre un número elegido.

**3. La regla que hereda la tarea es correcta, y más general.** La he rehecho con otra cuenta y otro código. Vale en los 52 contenidos con archivo de cargas, para todos los caracteres a la vez.

**4. Aparece algo que la tarea anterior no miró.** Un SU(2) oculto sí puede quedarse sin materia ligera con la Q ligera, porque C = 2 ya cumple la regla. **D5399B351EE1** y **M18 = 774B35277CC6** pasan toda la cuenta de enteros con él. No bastan: les falla la escala.

| pregunta | respuesta | estado |
|---|---|---|
| ¿regla C_eff ≡ 2 (mód. 3)? | sí, con la Q ligera, t de orden 3 y nivel 1 | *symbolic*; axión comprobado en 52 contenidos |
| ¿con t de orden 2, 4 o 6? | con nivel 1 no puede haber un condensado sin romper la simetría | *symbolic*; 152 de 152 casos en M6 |
| ¿combinaciones que caben en las fuerzas y el Higgs? | seis con la Q y suelo 10⁻²; tres sin parejas | *numerical*, un lazo |
| ¿contenidos con una de ellas y sin escala elegida? | ninguno | *numerical*, enteros |
| ¿se cierra? | no | *symbolic* más la lista de grupos |

La idea central ya estaba publicada (sección 6). No afirmo novedad.

## 1. La regla, deducida otra vez

**Cuenta.** Un instantón de un grupo tiene 2C modos cero de gauginos y 2T de cada campo cargado. Una simetría cambia su amplitud en la suma de las clases de esos modos:

    A = C t + Σ 2T (clase del campo − t/2)

La amplitud es e^(−2πkS), y S contiene el único axión que se acopla a todos los grupos. Luego **A = k δ, con el mismo δ para todos**.

Una pareja cuyas clases suman s aporta s − t:

| suma s | quién le da masa | aporta |
|---|---|---|
| t | W | 0 |
| 0 | K, masa m_S | −t |
| −t | dos potencias, m_S²/M_s | −2t |

Con n_j parejas de cada tipo (j potencias de m_S), **C_eff = C − Σ j n_j** y A = C_eff t. En estos modelos color y fuerza débil tienen nivel 2, y resulta

    2 C_eff(oculto) ≡ k · C_eff(color)   (módulo el orden de t);   si k es par, C_eff ≡ (k/2) C_eff(color)

**La tabla.** «–» quiere decir que no hay ningún valor posible.

| pareja ligera | C_eff del color | orden 2: k = 1 / 2 | orden 3: k = 1 / 2 | orden 4: k = 1 / 2 | orden 6: k = 1 / 2 | ¿μ fuera de W? |
|---|---:|---|---|---|---|---|
| ninguna | 3 | – / 1 | 0 / 0 | – / 3 | – / 3 | orden 2 y 4 |
| {Q} | 1 | – / 1 | **2** / 1 | – / 1 | – / 1 | orden 3 |
| {u, d} | 1 | – / 1 | **2** / 1 | – / 1 | – / 1 | orden 3 |
| {L, e} | 3 | – / 1 | 0 / 0 | – / 3 | – / 3 | orden 2, 3 y 6 |
| {W, W} | 3 | – / 1 | 0 / 0 | – / 3 | – / 3 | orden 2, 3 y 6 |

Cada entrada es C_eff módulo el orden. *Symbolic.*

**Lectura con la Q ligera y nivel 1.** Un grupo del que no quede materia tiene que ser SU(2), SU(5), SU(8), SO(10)… Nunca SU(3), SU(4) ni SU(6). La materia ligera forzada de `hidden-su3` es el caso N = 3.

**Orden par y nivel impar.** El color da 2δ igual a un múltiplo impar de t. Entonces δ no es múltiplo de t, y e^(−2πS) no puede ser una potencia de m_S. Queda algún doblete sin masa a cualquier orden, o la simetría se rompe. En esos casos la fuerza oculta de nivel 1 no puede dar m_S.

**Condiciones.**

* *Axión universal.* La he comprobado, no supuesto, dejando las clases como vectores en el grupo completo de etiquetas (cargas, sectores, momentos derechos). Una resta que da cero prueba la regla para todos los caracteres de cualquier orden. Sale en los 52 contenidos, 143 factores ocultos. No incluye la media vuelta W → −W.
* *Media vuelta.* En M6, los 152 elementos con W → −W dan color y fuerza débil iguales a 3t. El SU(2) de nivel 2 da lo mismo. El de nivel 1 da ±1/4 de vuelta, siempre fuera de los múltiplos de t, como predice la regla.
* *Gauginos.* Hay que contar los de todas las raíces cargadas. Sin los de las raíces mezcladas con la fuerza débil, siete contenidos fallan; con ellos, ninguno.
* *Grupo sin romper.* Si la simetría gira por dentro al grupo oculto, se le quita ese giro sin cambiar la anomalía. Al contar masas hay que emparejar pesos opuestos; si no, salen valores falsos de C_eff.
* *Hipercarga.* El grupo tiene que ser ortogonal a ella. Si las familias son dobletes suyos no es una fuerza oculta. Pasa en unos dos tercios de los factores mirados en la sección 3.

## 2. De la regla a m_S

**El exponente sale exacto.** Las masas de las parejas ligeras dependen de m_S, que depende del condensado. Resolviendo:

    m_S / M_s ∝ e^(−2πx/r),   r = C_eff / k

Es el mismo número que fija la anomalía. *Symbolic, con m_S igual a la masa del gravitino y W = 0 sin condensado.*

**¿Qué hacen las parejas T T̄ ligeras?** Las de K cambian el exponente de C a C − n: SU(3) con una pareja cae igual que SU(2) sin nada. Hay una lectura mejor. T T̄ tiene clase 0, así que por sí solo no recibe potencial de W, y su vev puede romper SU(3) a SU(2). Esto explica la «grieta» de R8787: es el mismo r visto en otro punto.

**Sensibilidad.** Un cambio de 1 en x mueve m_S 2,73/r décadas: 1,4 con r = 2 y 0,55 con r = 5. Un umbral de cuerda sin calcular en el acoplo oculto hace lo mismo.

**La lista corta, sin mirar contenidos.** Para cada r recorro x, tomo m_S de la curva y calculo cuántas parejas extra a 0,01 M_s harían falta para unir las fuerzas (error 0,3, un lazo). El Higgs admite m_S de 2·10³ a 5·10¹¹ GeV.

| pareja ligera, grupo | r | mejor x | m_S (GeV) | parejas a 0,01 |
|---|---:|---:|---:|---:|
| {Q}: SU(2)₁, SU(3)₁ + 1, SU(4)₁ + 2, SU(4)₂ | 2 | 8,4 | 10⁶ | 8 |
| {Q}: SU(7)₂ | 3,5 | 12,0 | 10^8,6 | 6 |
| {Q}: SU(5)₁ | 5 | 13,2 | 10^10,6 | 7,5 |
| {Q}: SU(3)₃ | 1 | 5,2 | 10^3,6 | 10 |
| {Q}: cualquiera de nivel 2 con C_eff = 1 | 0,5 | ninguna | – | – |
| {u, d}: SU(2)₁ / SU(5)₁ | 2 / 5 | 7,8 / 11,7 | 10^6,9 / 10^11,4 | 8 / 9, casi todas Q |
| {L, e}: SU(3)₁ | 3 | 8,8 | 10^9,6 | 19 |
| {W, W}: SU(3)₁ | 3 | 10,1 | 10^8,4 | 20 |
| ninguna, orden 2 o 4: SU(3)₂ | 1,5 | 7,7 | 10^3,7 | 12 |
| ninguna, orden 2: SU(5)₂ | 2,5 | 11,1 | 10^5,7 | 9 |

Valores con todo lo oculto pesado en M_s, que es lo más favorable. La tabla completa, hasta nivel 4, está en los datos.

**Con las listas de parejas guardadas** (suelo 10⁻²): {Q} cierra en 158 de 553 con r = 2 y en 113 con r = 5. {u, d}, {L, e} y {W, W} no cierran en ninguna, con ningún r. Son listas de parejas, no contenidos que tengan la simetría.

**La lista antes de mirar contenidos** queda en {Q} con r entre 1 y 5, y en «ninguna» con grupos de nivel 2 y r ≥ 1,5.

## 3. Qué contenidos la tienen

**Los grupos que existen.** De los 838 contenidos conozco el grupo en 833. El mayor grupo oculto de nivel 1 es SU(5), en dos contenidos. Le siguen los de rango 3; los demás son SU(3) y SU(2). De nivel 2 o mayor solo hay SU(2) y algún SU(3). Las 65 variantes de torsión tienen el mismo grupo que su base.

| candidato | qué pasa |
|---|---|
| SU(5)₁ en 5795984B7C04 | solo deja la pareja {u, d}, y permite el operador del protón uude |
| SU(5)₁ en 864CF24FB595 | solo deja {L, e}, y permite QQQL y udd |
| nivel 2, C_eff = 4 o 7 | pide SU(4)₂ o SU(7)₂; ningún contenido los tiene ni puede formarlos como diagonal |
| nivel 2, C_eff = 1 | r = 0,5: m_S muchísimo menor que 1 GeV |
| nivel 2 sin parejas (M6) | es SU(2)₂, C_eff = 1: el mismo fallo |
| dos condensados con r distinto | pide el SU(5), o un SU(3)₃ con r = 1, que solo deja m_S de pocos TeV |

**Ninguno pasa.** No he buscado ceros numéricos.

**Lo que sí pasa los enteros con un solo condensado.** Recorrí los 40 contenidos donde encontré la simetría con {Q}, 39 de ellos con archivo de cargas. Los vevs son neutros, D = 0 y las ecuaciones F se cuentan a cualquier orden.

| contenido | grupo | vevs | margen de F | masas | rangos |
|---|---|---:|---:|---|---|
| **D5399B351EE1** | SU(2)₁ sin materia ligera | 44 | +4 | todas; solo queda la Q | 3, 3, 3 |
| **M18** | SU(2)₁ sin materia ligera | 42 | +4 | todas; solo queda la Q | 3, 3, 3 |
| M15 | SU(3)₁ con una pareja | 35 | +9 | ídem | 3, 3, 3 |
| 1AC4FB002B50 | SU(3)₁ con una pareja | 58 | +9 | ídem | 3, 3, 3 |

«D imposible» en D5399B351EE1, de `hidden-su3`, vale para su SU(3), no para este SU(2).

**Y por qué no cierran.** Los cuatro tienen r = 2.

* Con suelo 10⁻² ninguno une las fuerzas en su curva: el error mínimo va de 0,9 a 2,3. Con suelo 10⁻³ sí lo hacen D5399B351EE1, M15 y 1AC4FB002B50, con m_S entre 10⁶ y 10⁷ GeV; M18 se queda en un error de 0,7.
* **La materia oculta pesada también cobra.** Sus masas son productos de vevs, y su producto reduce el condensado. En D5399B351EE1 siete parejas piden 19 vevs en total: con vevs de 0,3, m_S baja cinco décadas.
* Con todas las masas en su potencia más barata y un solo tamaño de vev (0,2 a 0,5), el error es de **3,6 a 5,5** en los tres primeros y mayor de 10 en M18. Para 1AC4FB002B50 da 4,6 a 5,2; el cero que siguió `hidden-su3` daba 4,6 a 4,7. *Heuristic: vevs de tamaños distintos podrían mejorarlo.*

## 4. Veredicto: la relación que lo impide

La protección fija C_eff módulo 3. Con C ≤ 4 en nivel 1, eso deja **un solo valor positivo, 2**. Entonces:

1. **Todos los condensados de nivel 1 caen igual,** como e^(−πx). Sumarlos no crea un mínimo en x.
2. **Añadir uno de nivel mayor empeora las cosas.** Dos condensados se equilibran cuando son iguales, así que m_S queda en la curva del r menor, y ese es 1 o menos.
3. **W no ayuda:** con vevs de clase 0 vale cero a todo orden, así que no hay constante con que equilibrar.

La cadena da una relación entre m_S y x, pero no los dos. **El número que queda libre es el acoplo.** Las salidas son tres: un SU(5) oculto vacío en un contenido con la simetría buena, fijar el acoplo con K, o romper la simetría. La primera es una condición de enteros sobre modelos nuevos. Aun con ella, fijar x con dos condensados pide otro grupo con r = 2, y ese seguiría marcando m_S. El SU(5) tendría que tener masas ocultas que reduzcan su condensado unas 10⁷ veces en x = 8.

**Elegido:** m_S igual a la masa del gravitino, coeficientes de orden uno, x. **Reproducido:** ningún número medido. **Deducido:** r, y la lista de grupos que pueden quedar vacíos.

## 5. Corrección propuesta de R8750 (solo texto)

> *A hidden SU(3) of level 1 with all its matter heavy and a constant in W put by hand would give m_3/2 equal to m_S at 1e8.5-1e9.6 GeV on the line of the forces, in four contents (16379E18B17C removed: its SU(3) carries hypercharge). With the light Q pair and class-zero vevs neither assumption is allowed: the axion forces C_eff = 2 mod 3, so SU(3) keeps a light triplet pair, W has no constant, and the scale falls as exp(-pi x). The coupling is not fixed.*

La frase «hidden SU(2) never does» debe limitarse a m_S cerca de 10⁹ GeV y suelo 10⁻². Con suelo 10⁻³, un SU(2) vacío cruza la recta de las fuerzas en D5399B351EE1 hacia 2·10⁶ GeV, si sus masas ocultas no lo reducen.

## 6. Qué había ya

* **Lee, Raby, Ratz, Ross, Schieren, Schmidt-Hoberg y Vaudrevange** ([1102.3595](https://arxiv.org/abs/1102.3595)), abierto. Ya igualan la anomalía de la Z₄ᴿ con el exponente del condensado y **obtienen una condición sobre 3N_c − N_f del grupo oculto**. Es la misma idea, para orden 2, sin parejas ligeras visibles. Fijan el acoplo con K y citan la carrera de condensados como alternativa.
* **Csáki y Murayama** ([hep-th/9710105](https://arxiv.org/abs/hep-th/9710105)), abierto: anomalías discretas a uno y otro lado de una fuerza fuerte.
* **Lo que añade esta tarea:** la tabla con parejas ligeras y niveles, y su aplicación a los contenidos guardados.

## 7. Límites

* Fuerzas a un lazo, sin umbrales de cuerda. Las curvas usan coeficientes de orden uno y la fórmula de teoría de campos.
* La lista de caracteres cubre 205 contenidos y 19 más que añadí aquí; en el resto solo uso el grupo y la regla. Fuera de los 205 también aparecen simetrías buenas, así que la tabla de la sección 3 puede no ser completa para r = 2.
* Uno de los 40 contenidos con {Q}, el 36, no tiene archivo de cargas y no está contado.
* En cinco contenidos no conozco el grupo oculto: 77AC66683805 y sus dos variantes, w409327232926 y 34D17760649D.
* {L, e} y {W, W} con suelo 10⁻³ cierran en unas pocas listas. En las que miré no aparece la simetría buena; tres de {L, e} con r = 3 no están miradas.
* Un margen positivo no es una solución. No hay vacío nuevo aquí.
* Un autor, sin revisar.

## 8. Siguiente paso exacto

1. **Buscar por enteros un contenido con SU(5) oculto y una pareja Q ligera permitida.** Es la única puerta de esta clase con W. Se decide con grupo y clases, sin coeficientes.
2. Si no aparece, tratar el acoplo como dato y no volver a pedir la escala a un condensado.

## Títulos propuestos para el registro

* R8820 (symbolic): *Hidden index rule for any level and order of t: 2 C_eff = k C_eff(colour), with C_eff = C minus the light pairs weighted by the powers of m_3/2 in their mass*
* R8821 (numerical, exact integers): *The axion couples in proportion to the levels for every character of the full label group in 52 contents, 143 hidden factors*
* R8822 (symbolic): *With t of even order and an odd C_eff of colour no hidden group of odd level can condense without light charged matter that breaks or outlives the symmetry*
* R8823 (numerical): *In M6 all 152 half-turn elements give the level-one SU(2) an anomaly of plus or minus a quarter turn, and level two that of colour*
* R8824 (symbolic): *The superpartner scale from one condensate falls as exp(-2 pi x k / C_eff), the exponent fixed by the anomaly modulo the order of t over the level*
* R8825 (numerical, one loop): *Bands of the superpartner scale and heavy pairs needed for each light pattern, order, level and C_eff, before any content*
* R8826 (numerical): *Among 833 of 838 contents only two have a hidden SU(5) of level one and none a larger simple group; neither has a safe symmetry with one light Q pair*
* R8827 (symbolic with the group list): *With one light Q pair every level-one condensate available has the same exponent, so no race fixes the coupling at a useful scale*
* R8828 (numerical, exact integers): *D5399B351EE1 and M18 keep a hidden SU(2) with no light doublets, D = 0, margin +4, rank-three families and only the Q pair light*
* R8829 (heuristic): *The masses of the heavy hidden matter lower the condensate; at their least powers with one common vev size the forces miss by 3.6 or more in the four contents that pass the integers*
* R8830 (literature): *The link between the discrete anomaly and the beta function of the hidden group was published for Z4^R in 2011*
* R8831 (heuristic): *A light triplet pair of class zero and the smaller pure group have the same exponent, which explains the string-scale triplet condensate of R8787*
* R8832 a R8839: libres.

## Archivos

Prueba dirigida, desde `agents/opus-5.5-high/scripts` con `PYTHONPATH=../../../src:.`: `python hidden_index_test.py`. **Pasa, 3 de 3.** No ejecuté otros tests.

* [hidden_index_rule.py](../scripts/hidden_index_rule.py): regla, tabla y axión. [hidden_index_even.py](../scripts/hidden_index_even.py): M6. [hidden_index_scale.py](../scripts/hidden_index_scale.py): curvas. [hidden_index_count.py](../scripts/hidden_index_count.py): enteros. [hidden_index_masses.py](../scripts/hidden_index_masses.py): tamaños.
* Datos: `data/hidden_index_{rule,even,scale,groups,count,masses}.json`.

**Línea para el mapa:** cadena protección → fuerza oculta → supercompañeras → fuerzas: **descartada en esta clase sin escala elegida**. La Q ligera fija el mismo exponente para todos los condensados disponibles y el acoplo queda libre.
