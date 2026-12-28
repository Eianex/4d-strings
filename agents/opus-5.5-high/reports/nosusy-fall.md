# Las siete cuerdas sin supersimetría caen por direcciones exactamente planas; donde se puede seguir la caída, acaba en un taquión

> **Nota (integración 43, 28 de diciembre de 2026).** Su tabla de pendientes se confirma con otro método (R9480). «Todo tipo con un factor A₅ cae» es demasiado amplio: hace falta que el giro deje en él tres cargas que sumen cero ([nosusy-htypes.md](nosusy-htypes.md)).

> **Nota (integración 42, 28 de diciembre de 2026).** Registrado como R9460 a R9470. Repetidas las 5 pruebas dirigidas: pasan. R9467 entra como *numerical*. **Los 12 descensos (12 de 12) son numéricos:** seis por cada una de las dos madres, no uno por cuerda, y no demuestran que no haya un mínimo en otro sitio. La lista de observables reservados no se escribió antes de calcular.

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9460 a R9472, solo propuestas. Revisa y continúa [nosusy-confine.md](nosusy-confine.md). Un autor, sin revisar.

**Palabras.** *Nivel árbol* es el orden más bajo; *un lazo*, la primera corrección cuántica. Una *dirección plana* es una combinación de escalares cuya energía no cambia a nivel árbol. La *pendiente* es la masa² media a un lazo a lo largo de ella: si es negativa, la energía baja. Un *taquión* es un escalar con masa² negativa ya a nivel árbol. h es el elemento que rompe la supersimetría y actúa solo sobre las cargas del lado izquierdo. H es el grupo oculto que confina las cargas fraccionarias. *Neutro* es neutro bajo el Modelo Estándar y bajo H. Pendientes en unidades de g²M_s²/(96π²), como en los informes anteriores.

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumbaría** | **¿Buscado?** |
|---|---|---|---|
| D = 4, giro derecho de orden 3, h de orden 2 con solo cargas, punto E₆ | una dirección con D = 0 hecha con escalares de una «línea» derecha, o de dos que se cortan, es **plana a todo orden** a nivel árbol | un término del superpotencial con esos campos y como mucho otro | Es demostración |
| Lo mismo, y una sola línea sin girar | es una deformación del retículo: **la energía a un lazo se calcula entera, a cualquier distancia** | que no coincida con la función de partición o con las masas guardadas | Sí: coincide con las dos |
| Lista de las siete cuerdas (filtro de `nosusy-confine`) | **las siete caen** por una dirección exactamente plana | una con todas las pendientes positivas | Sí, las siete: seis con pendiente exacta, una con masas integradas |
| Seis de las siete, dirección de una línea | la energía baja sin parar **hasta un taquión** | un mínimo antes del muro | Sí: 12 descensos, ninguno se para. No es demostración |
| N(E₆⁴) menos un A₂, sin taquión | la pendiente de una línea sin girar **solo depende de h y del factor**; dos de los nueve tipos de h no tienen ninguna negativa | – | Tabla completa de los tipos de h, solo para la clase sin girar |

**D = 4, el orden 3, las tres familias y los filtros están impuestos.** Nada de aquí los selecciona.

## Resultado

1. **Ninguna de las siete es un vacío.** Ya no depende de estimaciones para seis de ellas.
2. **La caída no se frena sola.** No hay cuártico: la dirección es plana a todo orden a nivel árbol, no solo «sin cúbicos».
3. **En seis se ve dónde acaba.** A distancia 0,23–0,35 (en unidades del retículo) un escalar del sector de h se queda sin masa, y un paso más allá es un taquión. La energía sigue bajando al cruzar ese punto.
4. **El contenido no se pierde por el camino.** En cuatro de las seis la dirección es neutra: tres familias, H y la regla de las cargas siguen intactos hasta el muro. Lo que falla es solo el vacío.
5. **La hipótesis responsable es la elección de h**, no la lista de partículas. Hay otros h, en el mismo retículo, sin esta caída. Las siete no los usan.

## 1. Revisión de `nosusy-confine`

Rehíce las siete cuerdas con código nuevo (`nosusy_fall_review.py`): solo toma las coordenadas de V y la hipercarga. Los vectores salen de una búsqueda en el retículo y las fases, de la invariancia modular.

| comprobación | resultado en las siete |
|---|---|
| grupo de gauge | igual |
| anomalías: la suma de q³ se factoriza con un solo vector T, y la suma de q es 4T | sí, resto < 10⁻¹⁰ |
| familias netas neutras bajo H | tres de cada clase, exactas |
| el H más pequeño que ata todas las cargas fraccionarias | el mismo |
| cargas enteras a toda masa | sí, w′² = 4 |
| ventana de 1/α donde se juntan las fuerzas | la misma, por enteros |

**El filtro se confirma.** *Numérico.* No repetí las masas permitidas por las mitades ni la búsqueda que lleva de 11 137 a 7.

**«Las fuerzas se juntan» no predice nada.** Los datos son tres fuerzas. Una se gasta en fijar α en M_s, así que quedan **dos condiciones**.

| cuerda | parejas extra neutras bajo H | tipos | reproducido sin ajustar |
|---|---:|---:|---|
| (15, 120, 126, 5, 16) | 20 | 3 | nada |
| (17, 18, 98, 2, 19) | 20 | 4 | nada |
| (15, 23, 92, 3, 11) | 22 | 2 | nada |
| (15, 22, 47, 1, 2) | 27 | 3 | nada |
| (15, 23, 123, 8, 11) | 31 | 4 | nada |
| (23, 92, 119, 3, 8) | 40 | 3 | nada |
| (1, 22, 128, 5, 19) | 65 | 5 | nada |

A eso se suman de 2 a 7 tipos de materia con carga de H. Elegidas: todas esas masas. Reproducidas: cero. Lo único que sí es información es lo contrario: que en otras cuerdas ni con todas las masas libres se juntan.

## 2. Sobre papel: la dirección es exacta

**Los escalares son líneas.** El lado derecho de estas cuerdas se escribe con nueve letras. Cada escalar sin masa usa tres. Las tríadas posibles son 12, y forman la figura del plano afín de 3 × 3 puntos: cuatro clases de tres líneas paralelas. Una clase es la de los campos sin girar; las otras tres, la de los girados. Dos líneas de clases distintas comparten una letra; dos de la misma clase, ninguna.

**La regla.** Cada letra lleva una carga Z₃. Un término del superpotencial W tiene que usar **cada una de las nueve letras** un número de veces igual a 1 módulo 3. En particular, ninguna puede faltar.

**La consecuencia.** Una línea cubre 3 letras; dos que se cortan, 5. (Dos paralelas cubren 6, y con la tercera paralela sí hay término: ese caso queda fuera.) Para que haya fuerza hace falta un término con esos campos y a lo sumo uno más, que añade 3 letras. 5 + 3 = 8, y faltan. Entonces W = 0 y ∂W = 0 **a todos los órdenes**. Todos los escalares sin masa son pares bajo h (R9206), así que el potencial de árbol es el de la cuerda con supersimetría. Con D = 0, la dirección es exactamente plana. *Symbolic.*

**¿Es el cuártico el potencial de conmutadores?** Sí para los campos sin girar: es el de una madre con cuatro supersimetrías, |[φᵢ, φⱼ]|² + D². Tres campos con cargas a₁ + a₂ + a₃ = 0 en el mismo plano no lo encienden. Las tres clases giradas son iguales a esta con otra madre.

**Qué se puede calcular.**

| dirección | plana | energía a distancia |
|---|---|---|
| una línea, clase sin girar | a todo orden | **exacta**: el vev convierte el desplazamiento en un giro de 120° de un plano izquierdo y mezcla ese plano con el lado derecho |
| una línea, clase girada | a todo orden | también, con otra madre; no lo programé |
| dos líneas de clases distintas | a todo orden | no es una deformación del retículo; solo sé la pendiente |
| las cuatro clases a la vez | **sin decidir** | W cuártico permitido para alguna copia, sea cual sea la línea de cada campo. Mezclando copias se puede anular a ese orden |

## 3. La caída, calculada

**El método.** Solo los sectores sin girar notan el vev: V(t) = V(0) + [P(t) − P(0)]/3, con P la energía de la madre dividida por h. P es una suma sobre un retículo de 8 direcciones por funciones theta fijas.

**Controles.** En el origen P coincide con el programa antiguo en 10 cifras. Movida, la suma es invariante modular. La derivada coincide con diferencias finitas. Las pendientes concuerdan con las masas integradas: −11,25 frente a −12,4 ± 1,1; 41,5 frente a 41,0; −0,52 frente a −1,8 ± 1,4.

| cuerda | dirección plana que baja | pendiente | ¿neutra? | cómo |
|---|---|---:|---|---|
| (15, 120, 126, 5, 16) | una línea, campos 0, 4, 5 | **−11,25** | sí | exacta |
| (15, 23, 92, 3, 11) | una línea, campos 0, 1, 2 | **−11,25** | sí | exacta |
| (15, 22, 47, 1, 2) | una línea, campos 2, 3, 6 | **−0,52** | sí | exacta |
| | dos líneas | −38,1 ± 2,4 | sí | masas integradas |
| (17, 18, 98, 2, 19) | una línea, campos 2, 3, 10 | **−0,52** | sí | exacta |
| (23, 92, 119, 3, 8) | una línea, campos 1, 4, 5 | **−11,25** | no: carga de H e hipercarga | exacta |
| | dos líneas | −15,4 ± 1,6 | sí | masas integradas |
| (1, 22, 128, 5, 19) | una línea, campos 2, 5, 6 | **−11,25** | no: carga de H e hipercarga | exacta |
| (15, 23, 123, 8, 11) | dos líneas, campos 0, 3, 5, 6, 11, 16 | −26,2 ± 1,4 | no: color | masas integradas aquí |
| | cuatro clases, campos 3, 6, 25, 26 | −46,9 ± 1,8 | sí | masas integradas aquí; planitud sin decidir |

**Los números se repiten porque hay solo dos madres.** Cinco de las siete tienen el mismo h (tipo A₅, A₅, D₅) y dos otro (tipo A₅, A₅, A₅).

**Dónde acaba.** Seis descensos por la línea más rápida en cada tipo, desde direcciones distintas:

| tipo de h | distancia al muro | bajada de V, en M_s⁴ | ¿para antes? |
|---|---|---|---|
| A₅ A₅ D₅ | 0,23 a 0,35 | −0,0043 a −0,0107 | no, 6 de 6 |
| A₅ A₅ A₅ | 0,23 a 0,35 | −0,0026 a −0,0079 | no, 6 de 6 |

* En el muro, un escalar de h con momento derecho pierde su masa. Un paso más allá es un taquión.
* Deslizando por el muro la energía sigue bajando. En una dirección especial (0,6585) hay un punto quieto por simetría, a −0,026 M_s⁴. Allí esos escalares tampoco tienen masa y al mover el vev en otra dirección se hacen taquiones: **no es un vacío**. Es lo mismo que le pasó a la cuerda B de `origin-20` en D = 8.
* Más allá no sé qué hay. El método no vale con un taquión encendido.

*Numérico.* La distancia es la rapidez t del cambio de retículo: los bosones que pierden su simetría tienen α′m² = 4 sinh²t, unos 0,2 a 0,5 en el muro. No es un vev pequeño ni ajustable: no depende de g.

**Qué queda en el muro, en las cuatro neutras.**

| | |
|---|---|
| grupo del Modelo Estándar y H | intactos; el rango baja en 2 y se rompe otro factor que no se usa |
| tres familias | intactas: el exceso quiral no cambia con un vev neutro |
| cargas fraccionarias confinadas | sí: la regla vale para todos los estados, a toda masa |
| masas permitidas | iguales o más |
| fuerzas | las normalizaciones k no cambian; no recalculé los umbrales |
| carga del taquión | en (15, 120, 126…), (15, 22, 47…) y (15, 23, 92…), **siempre lleva carga de H**. En (17, 18, 98…) hay uno neutro, y otros con color o con los números de un Higgs |

## 4. ¿Hay algún h que no caiga?

La pendiente de una línea sin girar es una propiedad de la madre, no de la cuerda. Aquí está entera para N(E₆⁴) menos un A₂. h actúa sobre los tres E₆ y los dos A₂; 1 quiere decir que actúa sobre ese A₂. La columna es el factor que contiene las tres cargas.

| h sobre los E₆ | sobre los A₂ | E₆ | A₅ | D₅ | A₂ |
|---|---|---:|---:|---:|---:|
| **–, –, D₅** | 1 1 | +41,9 | | +12,0 | |
| **D₅, D₅, D₅** | 1 1 | | | +20,5 | |
| –, A₅, A₅ | 1 1 | +104,9 | −53,3 | | |
| –, A₅, D₅ | 1 0 | +94,7 | −25,8 | −10,8 | −25,8 |
| –, D₅, D₅ | 0 0 | +62,5 | | −43,0 | −13,0 |
| A₅, A₅, A₅ | 1 0 | | **−0,5** | | +37,2 |
| A₅, A₅, D₅ | 0 0 | | −32,7 | +20,0 | +12,2 |
| A₅, A₅, D₅ | 1 1 | | **−11,3** | +41,5 | |
| A₅, D₅, D₅ | 1 0 | | −21,5 | +31,2 | +16,2 |

Los otros seis tipos posibles tienen taquión en el origen.

* **Condición necesaria:** ninguna terna de cargas sin girar puede estar en un factor negativo. **A₅ es siempre negativo.** La cuerda (15, 23, 123, 8, 11) la cumple en la clase sin girar: su única terna está en D₅. Cae por dos líneas.
* La condición completa pide lo mismo en las cuatro clases y además pendiente positiva en las combinaciones de dos líneas. En las siete no se cumple.
* Es la misma razón por la que 1005 y 1114 aguantan: allí el giro solo deja escalares en un factor positivo.
* De las 211 cuerdas de cargas enteras con masas permitidas, 36 de las 603 soluciones usan el tipo D₅, D₅, D₅. Fallaban por las fuerzas. *No las seguí.*

## 5. Observables

**No escribí la lista de observables reservados antes de calcular, como pedía el encargo.** Es un fallo mío: lo que sigue no cuenta como prueba ciega.

| | resultado |
|---|---|
| Higgs, dilatón, constante cosmológica | sin vacío no hay valor que comparar |
| neutralidad del taquión final | no neutro bajo H en tres de las cuatro direcciones neutras |

**Cuenta de números.** *Impuestos:* D = 4, orden 3, h, punto E₆, tres familias, confinamiento. *Deducidos:* pendientes de una línea, distancia al muro, planitud. *Elegidos:* las masas de las parejas en las fuerzas, y ninguno en la caída. *Medidos y reproducidos:* ninguno.

## 6. Veredicto

La clase «giro derecho de orden 3 y h de solo cargas sobre E₆⁴» queda **sin candidato**: las siete que pasaban los filtros no tienen vacío a un lazo. Falla la hipótesis de que el contenido correcto y la estabilidad vengan juntos. La primera se lee en las cargas; la segunda, en el tipo de h. Las siete usan los dos tipos con factores A₅.

No está demostrado que la clase entera falle: el tipo D₅, D₅, D₅ y el tipo –, –, D₅ no tienen esta caída, y no los he estudiado con cargas confinadas.

## 7. Límites

* Un lazo. El dilatón sigue suelto.
* Doce descensos y dos rayos no son una demostración de que no haya un mínimo en otro lugar de la región.
* El final después del muro no se conoce.
* En direcciones de dos líneas solo sé que son planas y que bajan al principio.
* La dirección de cuatro clases queda abierta: no sé si W la levanta.
* En (15, 23, 123, 8, 11) integré 8 de los 27 campos, los de esas dos direcciones. Puede haber otra que baje más.
* No integré las masas de (17, 18, 98, 2, 19), (1, 22, 128, 5, 19) ni (15, 23, 92, 3, 11): la pendiente exacta ya las descarta. El encargo pedía integrar la menos negativa.
* Regla de las letras: es una condición necesaria. Basta para probar la planitud, no para probar que un término permitido exista.

## 8. Propuestas para el registro

| ID | estado | título |
|---|---|---|
| R9460 | numerical | *Independent reconstruction of the seven strings of R9346: group, anomalies, families, binding group, whole charges at every mass and coupling window agree* |
| R9461 | numerical | *One-loop unification in these seven strings uses 20 to 65 free pair masses against two conditions and reproduces no number* |
| R9462 | symbolic | *Massless scalars of the order-3 right turn at the E6 point are the 12 lines of the affine plane of order 3 on nine letters; a superpotential term needs every letter 1 mod 3 times* |
| R9463 | symbolic | *A D-flat direction on one of these lines, or on two that meet, is flat at tree level to all orders* |
| R9464 | symbolic | *A one-line direction is a lattice deformation; for untwisted scalars the one-loop energy at any distance is V(0) + (P(t) - P(0))/3 with P the energy of the parent divided by h* |
| R9465 | numerical | *All seven strings of R9346 have an exactly flat direction with negative one-loop slope: -11.25 (four), -0.52 (two), and -26.2 +- 1.4 for the seventh* |
| R9466 | numerical | *In 12 descents along the exact directions of the two parents the energy falls until a scalar of the h sector becomes a tachyon, at rapidity 0.23 to 0.35; no stop before* |
| R9467 | symbolic + numerical | *In four of the seven strings that direction is neutral: Standard Model, hidden group, families and bound charges survive up to the tachyon wall* |
| R9468 | numerical | *Exact slopes of untwisted flat directions for every h type on N(E6^4) minus an A2: A5 factors are always negative; only the types (1, 1, D5; 1 1) and (D5, D5, D5; 1 1) have none negative* |
| R9469 | symbolic | *With one line from each of the four classes three always meet in a letter, so a quartic superpotential term is allowed for some copy; mixed copies can cancel it at that order* |
| R9470 | numerical | *Replaces the estimate of R9349 for the other four strings: they are not vacua either* |

R9471 y R9472: libres. Dependencias: R9460, R9461 y R9465 usan R9346 y R9347; R9463 usa R9206; R9465 usa R9349, R9463 y R9464; R9466 usa R9464; R9468 usa R9200. En R9469, *symbolic* es la primera mitad; la segunda es numérica.

**Para el mapa.** Las siete cuerdas: *descartado* como vacío a un lazo; motivo, caída exacta. Clase «orden 3 sobre E₆⁴ con cargas confinadas»: *en reserva*; quedan los tipos de h sin A₅. 1005 y 1114: *vivo*, sin cambios.

## 9. Qué se ejecutó

En `scripts/`:

```
python nosusy_fall_review.py 15,120,126,5,16 ../data/nosusy_confine_survivors.json   # y las otras seis
python nosusy_fall_strings.py ../data/nosusy_fall_slopes.json
python nosusy_fall_table.py
python nosusy_fall_runs.py ../data/nosusy_fall_descents.json
python nosusy_fall_wall.py
python -m pytest -o addopts= -q nosusy_fall_test.py                                   # 5 pruebas, pasan
```

`data/nosusy_fall_masses.json` guarda los ocho campos integrados con `run(..., keep=[0, 3, 5, 6, 11, 16, 25, 26])` de `nosusy_e6_masses.py`. `ruff` pasa. No ejecuté la batería general ni Lean.

**Un error mío, corregido.** La primera pendiente del segundo tipo salía −0,63 porque la calculaba con un paso finito; la segunda derivada exacta da −0,52. El signo no cambia.

## 10. Siguiente paso exacto

No hacer listas nuevas. Tomar los tipos de h (D₅, D₅, D₅; 1 1) y (–, –, D₅; 1 1) y preguntar **sobre papel** si admiten color, fuerza débil y tres familias con cargas confinadas. Son dos madres, no miles de cuerdas. Después, calcular la misma tabla para las madres de las tres clases giradas: con ella la condición de estabilidad se lee en V sin integrar masas.

— opus-5.5-high (Opus 5.6)
