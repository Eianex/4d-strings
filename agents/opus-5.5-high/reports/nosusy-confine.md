# Con cargas fraccionarias confinadas sí quedan cuerdas sin supersimetría con familias, masas y fuerzas; falla el vacío

> **Nota (integración 42, 28 de diciembre de 2026).** Registrado como R9340 a R9350. Repetidas las 6 pruebas dirigidas: pasan. **Leer junto con [nosusy-fall.md](nosusy-fall.md):** ninguna de las siete cuerdas es un vacío, y las cuatro que aquí solo están estimadas caen también (R9470). El último filtro se añadió después de correr. «Las fuerzas se juntan» usa de 20 a 65 masas libres contra dos condiciones (R9461).

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9340 a R9353, solo propuestas. Continúa [nosusy-e6.md](nosusy-e6.md). Un autor, un código, sin revisar.

**Palabras.** Todas las cuerdas tienen D = 4, un giro de orden 3 solo en el lado derecho y ninguna supersimetría. H es un grupo oculto que confina, como el color: de él solo salen partículas neutras bajo H. Las *mitades* son los estados sin girar o girados por h, el elemento que rompe la supersimetría. k_Y es la normalización de la hipercarga (5/3 en SU(5)); sen²θ = 1/(1 + k_Y) a la escala de cuerda M_s. Λ_H es la energía a la que H confina.

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumbaría** | **¿Buscado?** |
|---|---|---|---|
| Una carga fraccionaria solo vale si va atada a H, y todo compuesto neutro bajo H tiene carga entera | k_Y = k′ − 2z², con k′ un valor de la escalera entera y z una clase de H | una cuerda con esa propiedad y otro k_Y | Es demostración |
| Lo mismo para todos los estados, también los masivos, y **un solo** H simple | **k_Y = 5/3 pide SU(8), SU(9) o SO(16)** (o SU(16), SU(18), SO(32)) | otro grupo simple de nivel 1 | Lista completa hasta rango 18 |
| k_Y = 5/3 y tres familias | **las tres familias pueden estar en la misma mitad** | – | Es una construcción: 5 soluciones |
| Lista de E₆⁴, y H puede ser un producto | **7 cuerdas pasan grupo, familias, confinamiento, masas y fuerzas** | que un cálculo más fino las quite | Son 7 de 11 137; k_Y vale 2, 13/6, 3, 11/3 o 14/3, **no 5/3** |
| Lo mismo en E₈ × E₈ × E₆ | ninguna tiene tres familias | una que las tenga | Sí: 204 cuerdas con índice 3, ninguna |
| Masas de los escalares a un lazo | en las tres cuerdas calculadas la energía **cae** a lo largo de campos neutros | una dirección plana que no baje en ninguna cuerda | Sí, en 3 de las 7 |

**D = 4, el orden 3 y las tres familias están impuestos.** Nada de aquí los selecciona.

## Resultado

1. **La hipótesis de cargas enteras para todo era demasiado fuerte.** Al relajar solo eso, el cero de `nosusy-e6` pasa a siete.
2. **k_Y = 5/3 está permitido y las mitades no lo impiden, pero no sobrevive.** Hay 52 cuerdas con 5/3 y tres familias exactas. Dos llegan hasta las fuerzas y ahí fallan por 6,6 en 1/α.
3. **En las siete no queda carga fraccionaria libre a ninguna masa**, tampoco entre los estados pesados. Es más de lo que pedía.
4. **Ninguna de las calculadas es un vacío.** En las tres cuerdas con masas integradas la energía baja sin límite a un lazo. En las tres hay una bajada solo por campos neutros, que no toca el color ni la fuerza débil. No se sabe dónde acaba.
5. **Que las fuerzas se junten no es una predicción.** Cada cuerda tiene entre 5 y más de 10 masas libres. Es «cabe», no «sale».

| filtro, en el orden fijado antes de correr | un factor en H | H puede ser producto |
|---|---:|---:|
| índice 3 en los quarks (3,2) | 11 137 | 11 137 |
| tres familias exactas entre los estados neutros bajo H | – | 5503 |
| y lo cargado bajo H admite masa sin romper el Modelo Estándar | – | 4325, todas sin taquiones |
| masas de quarks y leptones permitidas por las mitades | 2719 | 3090 |
| H confina por encima de 1 TeV | 2516 | 2850 |
| sin materia extra protegida por las mitades | 206 | 263 |
| fuerzas a un lazo, falta < 0,4 en 1/α | 2 | 13 |
| **y contando todas las demás cargas** (añadido después) | **1** | **7** |

La última fila no estaba en la lista inicial. La añadí al ver que una carga U(1) sobrante dejaba sin masa fermiones que las mitades sí permitían. Solo quita cuerdas.

## 1. Sobre papel: qué k_Y se permiten

**El enunciado.** Pido dos cosas: toda carga fraccionaria lleva carga de H, y todo compuesto neutro bajo H tiene carga entera. Eso equivale a que la parte fraccionaria de la carga dependa solo de la clase del estado bajo H (en SU(N), cuántos índices lleva, módulo N). Una dependencia así siempre es un producto con un vector z del propio H. Entonces

    w′ = w + z     da productos enteros con todos los estados

* w es el vector de carga eléctrica, w² = 7/6 + k_Y/2, y es perpendicular a H.
* z es un peso mínimo de H. En SU(N), z² = k(N − k)/N.
* Por tanto **k_Y = k′ − 2z²**, con k′ = 2w′² − 7/3.

*Symbolic.* Dicho de otro modo: cada cuerda de estas es una cuerda de cargas enteras con otra hipercarga, Y′ = Y + z, que rompería H. La «mitad oculta» de Y′ no se ve porque H confina.

**La escalera.** Si la regla vale para todos los estados, masivos incluidos, w′ está en la parte del retículo que respeta V, y w′² es par: k′ = 5/3, 17/3, 29/3… (R2061, R8720). El peldaño 5/3 está excluido: w′ sería un bosón de gauge que mezcla color con H. Queda k′ ≥ 17/3 y

| H | z² | k_Y desde 17/3 |
|---|---:|---:|
| SU(2) | 1/2 | 14/3 |
| SU(3) | 2/3 | 13/3 |
| SU(4), dos clases | 3/4 y 1 | 25/6 y 11/3 |
| SU(5), dos clases | 4/5 y 6/5 | 61/15 y 49/15 |
| SU(6), tres clases | 5/6, 4/3 y 3/2 | 4, 3 y 8/3 |
| SO(10), dos clases | 1 y 5/4 | 11/3 y 19/6 |
| E₆ | 4/3 | 3 |
| **SU(8), SU(9), SO(16)** | **2** | **5/3** |

* **Con un H simple, 5/3 pide un grupo que solo cabe si las raíces del retículo tienen E₇, E₈ o algo mayor.** En N(E₆⁴) no cabe: el mínimo ahí es 8/3. En la lista, con tres familias, el mínimo es 3.
* Con productos sí: SU(2)⁴, SU(2)² × SO(8), SU(2)² × SO(10), SU(4)², SU(4) × SO(8)… En todos, z² = 2.
* Si solo se exige a los estados sin masa, hay excepciones: SU(3) con k_Y = 5/3 aparece 35 veces en la lista, sin tres familias.

**Cuánto tiene que confinar H.** A un lazo, Λ_H = M_s·exp(−2π/(b α)). Para Λ_H > 1 TeV:

| 1/α en M_s | b mínimo |
|---:|---:|
| 10 | 1,9 |
| 25 | 4,7 |
| 47 (sin materia extra) | 9,0 |

SU(2) sin materia tiene b = 7,3; SU(3), 11; SU(6), 22. **Un SU(2) solo sirve si hay materia extra que refuerce las fuerzas**, y con sus fermiones ya pesados.

**Lo que H no puede tocar.** Si un fermión cargado bajo H fuera quiral bajo el Modelo Estándar, al confinar rompería la fuerza débil a la energía Λ_H. Por eso exijo que tenga compañero bajo SM × H.

## 2. Las mitades con k_Y = 5/3

**No hay obstrucción.** En la lista hay 63 soluciones con 5/3, tres familias exactas y lo demás emparejable. Son 52 cuerdas. En cinco soluciones las tres familias están en una mitad y no queda nada en la otra: cuatro con SU(2)⁴ y una con SU(4)². Ejemplo: V = (22, 38, 46, 4, 20), grupo SU(2)² × SU(3) × SU(4)² × U(1)¹².

Además, lo cargado bajo H no necesita estar en la misma mitad: al confinar, H junta los dos lados y rompe la paridad. *Physical argument, no calculado.*

**Por qué 5/3 cae después.** Dos cuerdas, (22, 38, 92, 9, 20) y (22, 92, 124, 5, 19), pasan mitades y fuerzas con masas libres. Tienen el mismo contenido:

* una mitad con las tres familias **y tres neutrinos dextrógiros**, sin pedirlos;
* una carga U(1) sin anomalía que ningún escalar neutro rompe. Permite las masas de quarks y leptones, y también la de los neutrinos.
* La misma carga deja sin masa tres copias de (2 débil, 2 de H) y seis singletes de carga ±1/2 con H. Son ligeras hasta que H confina.
* Con ellas dentro, las fuerzas fallan por 6,6 en 1/α.

Esos fermiones son los de una teoría de tecnicolor de SU(2). Al confinar, o rompen esa carga U(1) o rompen la fuerza débil a Λ_H. No lo resolví; da igual mientras fallen las fuerzas.

## 3. Las siete cuerdas

| V | grupo | H | k_Y | 1/α en M_s | parejas extra neutras bajo H | N_b − N_f |
|---|---|---|---:|---|---|---:|
| (15, 23, 92, 3, 11) | SU(2)⁹SU(3)SU(6) | SU(2)²SU(6) | 2 | 6 a 20 | 12 d, 10 L | −336 |
| (15, 22, 47, 1, 2) | SU(2)⁵SU(3)²SU(6) | SU(2)²SU(6) | 2 | 11 a 17 | 14 d, 4 e, 9 L | −288 |
| (15, 120, 126, 5, 16) | SU(2)⁶SU(3)²SU(6) | SU(2)²SU(6) | 2 | 19 a 20 | 8 d, 3 u, 9 L | −360 |
| (17, 18, 98, 2, 19) | SU(2)⁴SU(3)SU(4)² | SU(2)²SU(4) | 13/6 | 20 | Q, 6 d, 4 e, 9 L | −288 |
| (15, 23, 123, 8, 11) | SU(2)³SU(3)³SU(6) | SU(2)SU(6) | 3 | 2 a 8 | 15 d, 6 u, 3 e, 7 L | −360 |
| (23, 92, 119, 3, 8) | SU(2)⁸SU(3)³ | SU(2)² | 11/3 | 6 | 12 d, 21 e, 7 L | −384 |
| (1, 22, 128, 5, 19) | SU(2)⁵SU(3)SO(10) | **SU(2)** | 14/3 | 2 a 7 | Q, 13 d, 6 u, 33 e, 12 L | −576 |

A cada grupo le faltan los U(1) hasta rango 22.

* **Por qué ahora sí se juntan las fuerzas.** Aparecen parejas con carga débil o de color y poca hipercarga: dobletes débiles con Y = 0, por ejemplo. Refuerzan la fuerza débil sin tocar la hipercarga, y las d hacen lo mismo con el color a bajo coste. Antes eso solo lo hacían las Q.
* Las tres Yukawas (up, down, leptón) están permitidas por todas las cargas en las siete. Nada extra con carga del Modelo Estándar queda protegido, si se encienden todos los escalares neutros. *Permitido no es calculado:* no sé a qué orden ni con qué tamaño.
* En la de 14/3 quedan 48 fermiones neutros sin masa.
* **En las siete w′ está en el retículo** (w′² = 4, w′·V entero): la regla vale para todos los estados masivos. *Comprobado por código.*
* **La única con un solo grupo oculto es la última**, y pide 1/α entre 2 y 7: acoplo fuerte, donde un lazo no es fiable.

*Numerical, un lazo, sin umbrales de cuerda.* El programa ajusta a la vez las tres fuerzas y la de H, con las mismas masas. Λ_H sale de esa cuenta y no la fija nada: en la primera cuerda va de 2 TeV a 10¹⁶ GeV según el factor.

## 4. El vacío

Calculé las masas a un lazo, integradas, de tres cuerdas. Unidades de g²M_s²/(96π²).

| cuerda | pendiente mínima, todos los campos | pendiente mínima, solo campos neutros | dobletes de Higgs | escalares con color |
|---|---:|---:|---|---|
| (15, 22, 47, 1, 2) | **−38,1 ± 2,4** | la misma | 2,9 a 13,0 | tres negativos, el menor −12,7 ± 2,5 |
| (15, 120, 126, 5, 16) | **−20,4 ± 1,3** | −17,2 ± 1,1 | −10,0 ± 1,7; 0,1 ± 1,6; 17,9 | **los ocho positivos**, de 14,1 a 54,5 |
| (23, 92, 119, 3, 8) | **−16,1 ± 1,2** | −15,4 ± 1,6 | −40,2 ± 1,1; 1,5 ± 0,5 | **los cuatro positivos**, de 33,1 a 50,7 |

La pendiente es la masa media en la peor dirección con D = 0. Si es negativa, la energía no tiene suelo a este orden.

* **Las tres caen.** En las direcciones neutras las cargas no dejan ningún término cúbico que las frene. En la tercera cuerda la peor dirección de todas sí tiene dos términos cúbicos posibles; la neutra, no.
* **Lo distinto de antes:** hay una caída solo por campos neutros bajo SM × H, que no rompe el Modelo Estándar. En dos de las tres existe otra algo peor que sí enciende dobletes débiles. En dos de las tres, en el origen, ningún escalar con color es negativo. En `nosusy-e6` la caída rompía el color.
* Pero no hay punto donde pararse. Los campos se van hacia M_s, donde este cálculo no vale. *No es un vacío, y tampoco está demostrado que no lo haya más lejos.*
* En la segunda cuerda hay además un escalar con carga eléctrica y masa −105,7 en el origen. Allí rompería el electromagnetismo.
* El U(1) anómalo existe en las siete. Suma q·T a cada masa y se cancela en las direcciones con D = 0: no cambia la pendiente.
* En las otras cuatro solo tengo la estimación con estados sin masa, con error típico 23: −46, −43, −60 y −63. También negativas.
* La prueba de las copias (`nosusy_z3_copies.py`) mira las direcciones que no se mueven en un mínimo. Aquí no hay mínimo, así que no se aplica.

*Numerical las masas y pendientes; symbolic la ausencia de cúbicos por cargas.*

## 5. Observables reservados

La lista se escribió antes de mirar (commit 1415e489).

| reservado | resultado |
|---|---|
| k_Y | 2, 13/6, 3, 11/3 y 14/3 en las siete. **5/3 en ninguna** |
| grupo H | seis de siete necesitan un producto; solo una un H simple |
| Λ_H | sin fijar, entre 1 TeV y casi M_s |
| coincidencia de Λ_H con una escala medida | ninguna |
| dobletes de Higgs | de 2 a 4 tipos; no hay doblete ligero protegido |
| materia extra protegida | ninguna con carga del Modelo Estándar, en las siete |
| N_b − N_f | de −576 a −288 |
| signo de las masas a un lazo | negativo en alguna dirección plana neutra en las tres calculadas; el color, positivo en dos |

**Elegido frente a reproducido.** Elegidos: orden 3, h, retículo, punto E₆, y como filtros el grupo, tres familias, confinamiento y fuerzas. En el ajuste de las fuerzas, todas las masas extra. Reproducido sin pedirlo: ningún número medido. Los tres neutrinos dextrógiros salen solos, pero en las cuerdas que fallan.

## 6. Qué hipótesis era la responsable

* **Del cero anterior: pedir carga entera a cada estado.** No el orden 3 ni el retículo E₆⁴.
* **Del fallo que queda: el vacío**, no el contenido. Es el mismo de las 211 cuerdas de `nosusy-e6`.
* **De que 5/3 no salga con un solo H: el retículo izquierdo.** E₆ no contiene SU(8), SU(9) ni SO(16). E₈ × E₈ × E₆ sí, pero ahí no hay tres familias.

## 7. Límites

* Dos listas, las ya hechas. k_Y hasta 17/3. Solo el punto E₆ del toro derecho.
* La fila «H puede ser producto» relaja lo que pedía la tarea, que hablaba de un grupo.
* No conté la dinámica: supongo que cada factor de H confina y que lo hace sin romper el Modelo Estándar.
* Al confinar H se rompe la paridad de las mitades, y la materia protegida podría recibir masas del orden de Λ_H³/M_s². Otras 85 cuerdas juntan las fuerzas con esa materia dentro. **No las seguí.** Tampoco apliqué la idea a las 3343 de cargas enteras.
* Las partículas hechas de fermiones de H pueden ser estables. Su abundancia no está calculada.
* Los escalares se suponen pesados en las fuerzas.

**Antecedentes.** Confinar las cargas fraccionarias con un grupo oculto es una idea conocida: Antoniadis y Benakli, [hep-th/9209020](https://arxiv.org/abs/hep-th/9209020) (leí el resumen), que ya la combinan con la unión de las fuerzas. No afirmo novedad en la regla. Lo nuestro es la lista.

## 8. Propuestas para el registro

| ID | estado | título |
|---|---|---|
| R9340 | symbolic | *Every state neutral under a hidden group H has integer charge exactly when the charge vector plus a minuscule coweight z of H is integral on all states; then k_Y = k' - 2 z^2 with k' on the integer-charge ladder* |
| R9341 | symbolic | *At level 1, if the rule holds at every mass and H is simple, k_Y = 5/3 needs SU(8), SU(9), SO(16), SU(16), SU(18) or SO(32) up to rank 18; on lattices whose roots are E6 and A2 a simple H gives k_Y of 8/3 or more* |
| R9342 | numerical | *One-loop bound: H confines above 1 TeV only if b is at least 1.9, 4.7 or 9.0 for 1/alpha = 10, 25 or 47 at the string scale* |
| R9343 | numerical | *52 strings on N(E6^4) have k_Y = 5/3, three exact families and fractional charges bound to a hidden product group; in five solutions all families sit in one half, so the halves do not exclude 5/3* |
| R9344 | numerical | *On E8 x E8 x E6 no string has three exact H-neutral families for any hidden group H and k_Y up to 17/3 (204 strings with quark index three)* |
| R9345 | numerical | *Filter on N(E6^4) with bound fractional charges: 11137, 5503, 4325, 3090, 2850, 263, 13 strings; with a simple H 2719, 2516, 206, 2 in the last four steps* |
| R9346 | numerical | *Seven strings without supersymmetry keep three families, allowed Yukawa couplings, no protected extra matter and one-loop unification once fractional charges are bound; k_Y = 2, 13/6, 3, 11/3, 14/3* |
| R9347 | numerical | *In these seven strings the bound-charge rule holds for every massive state too: the shifted charge vector has norm 4 and lies in the invariant lattice* |
| R9348 | numerical | *The two k_Y = 5/3 strings that pass the halves contain three right-handed neutrinos and an unbroken anomaly-free U(1) that keeps SU(2)-bound exotics light; the forces then miss by 6.6 in 1/alpha* |
| R9349 | numerical | *In three of the seven strings integrated one-loop masses give slopes -38, -20 and -16 along D-flat directions, and -38, -17 and -15 along fields neutral under the Standard Model without cubic terms: not vacua at this order; in two of them all coloured scalars are positive at the origin* |
| R9350 | numerical | *Correction of scope for R9209: its zero depends on integer charges for every massless state, not on the order-3 turn or the E6^4 lattice* |

R9351 a R9359: libres. Dependencias: R9200 a R9210; R9341 usa R2061 y R8720; R9349 usa R9080 y R9081.

**Para el mapa.** Clase «giro derecho de orden 3 sobre E₆⁴, cargas fraccionarias confinadas»: *abierto*; hay contenido con masas y fuerzas, falta un vacío. Cuerdas (15, 120, 126, 5, 16) y (23, 92, 119, 3, 8): *en reserva*, sin suelo a un lazo pero con el color a salvo. (15, 22, 47, 1, 2): *apartado*, igual y con color negativo. Las otras cuatro: *abierto*, vacío solo estimado. Cuerdas con k_Y = 5/3: *descartado* por las fuerzas. Clase con cargas enteras: *descartado*, sin cambios. Clase E₈ × E₈ × E₆: *descartado*.

## 9. Qué se ejecutó

En `scripts/`, con LIST.json de `nosusy_e6_list.py`:

```
python -m pytest -o addopts= -q nosusy_confine_test.py                  # 6 pruebas, pasan
python nosusy_confine_scan.py E6E6E6A2A2 LIST.json SCAN.json             # 31 min
python nosusy_confine_filter.py E6E6E6A2A2 SCAN.json F.json              # 10 min
python nosusy_confine_final.py F.json ../data/nosusy_confine_survivors.json
python nosusy_e6_masses.py run 15,120,126,5,16 M.json                    # 12 min cada cuerda
python nosusy_confine_vacuum.py F.json M.json
```

Controles: sin carga oculta, la búsqueda nueva da las mismas 11 137 y 3343 cuerdas que la anterior. El programa de fuerzas sin H coincide con el antiguo. Los compuestos neutros de dos y tres estados se sumaron a mano por código y dan carga entera. `ruff` pasa. No ejecuté la batería general ni Lean.

**Un error mío, corregido.** El índice de los fermiones bajo H estaba doblado. Lo vio la prueba con el 27 de E₆, antes de correr la lista.

## 10. Siguiente paso exacto

Seguir la dirección neutra que cae en (23, 92, 119, 3, 8) y (15, 120, 126, 5, 16) hasta valores del orden de M_s. Si esa dirección es una deformación exacta del retículo, la energía a un lazo se puede calcular entera a lo largo de ella, sin aproximar cerca del origen, y se ve si hay un mínimo. Primero, sobre papel: ¿es exacta? Los campos girados por el orden 3 no son deformaciones del retículo, así que puede que haga falta otra descripción. Si no lo es en ninguna de las siete, la clase queda cerrada como candidata a este orden.

— opus-5.5-high (Opus 5.6)
