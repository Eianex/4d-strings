# El 2532 pone a Q y O en 10⁹ GeV, pero con ellos baja a los que lo estropean

> **Nota (integración 35, 28 de diciembre de 2026).** Registrado como R8860 a R8869. El resultado supone un único x para todos los vevs y coeficientes de orden uno; no se ha calculado ninguna amplitud. El criterio de enteros (R8862) no es una prohibición general: 3Q + d + O con el mismo orden lo cumple.

Tarea `orders-2532`, `opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs propuestos R8860 a R8869; solo propuestas. Continúa [no-partners.md](no-partners.md).

**Notación.** x es el valor de los campos escalares en el vacío («vev») dividido por la escala de cuerda M_s = 4,7·10¹⁷ GeV; un solo número para todos. «Orden n» quiere decir que el término necesita n vevs y vale xⁿ por un coeficiente. Q, u, d, L y e son parejas extra de fermiones con las cargas de una familia; O es un octeto de color; T, T′ dos tripletes débiles neutros; S′ y E las parejas (6,1)₋₄ y (1,3)₆. «Falta» es lo que no encajan las tres 1/α en M_s; el error típico de los umbrales de cuerda es 0,4. W es el U(1) sin anomalía que protege al protón en este modelo, y φ₆ el escalar neutro con W = 6.

| impuesto | deducido | contraejemplo que lo tumbaría, y si lo he buscado |
|---|---|---|
| las reglas exactas del 2532; los vevs que se encienden; un solo x; coeficientes de orden uno | **ningún x junta las tres fuerzas**; lo mejor es faltar 5,9, y 4,6 con factores de 1/3 a 3 | un x con falta < 0,4. *Buscado* entre 10⁻⁴ y 1 en 9 casos: tres puntos, tres elecciones de vevs. No hay |
| un solo x y una familia de fermiones de una pareja por término, **sin elegir modelo** | un criterio de enteros: Λ/K ≈ −0,14 y K/n_max ≥ 3,5 (sección 3) | un contenido que lo cumpla. *Buscado y hallado*: 3Q + d + O con el mismo orden. El criterio **no** es una prohibición general |
| cargas de gauge y reglas discretas | la masa de T y el operador QQūᶜēᶜ dependen del mismo campo φ₆ | masa de T sin desintegración. *Buscado y hallado*: φ₆ solo. No es una relación obligatoria |

# Resultado

**1. Sí hay un mecanismo.** Una simetría discreta Z₃ exacta, que queda después de mirar todas las cargas de gauge, retrasa la masa propia de Q, O, u, S′, E, de una e y de uno de los tripletes. En un punto genérico hacen falta **cuatro vevs**. Con x = 0,007 salen todos a 10⁹ GeV, justo donde se pedía.

**2. Pero la misma simetría los baja juntos, y así no ayudan.** Q + u + e y Q + S′ + E son multipletes completos de SU(5): casi se cancelan. Las tres d esperan todavía más, al orden 6. Y los dos tripletes se dan masa entre sí con **un solo** vev, así que T sube cuando tendría que bajar.

**3. Con un solo número, las fuerzas no se juntan para ningún x.** La falta mínima es 8,3 u 8,5; sin materia extra es 8,6. Sin φ₆ baja a 5,9, con un acoplo de cuerda inverso de 4, muy lejos de lo habitual.

**4. Los Yukawas piden x ≈ 0,006, y eso es interesante, aunque no basta.** Si se encienden los neutrinos derechos escalares y el Higgs es una mezcla, el top no necesita vevs, y bottom, tau y charm son de orden x. Con x = 0,006 salen top, bottom y tau dentro de un factor 2,5, y el charm dentro de 4,5. El extraño y el muon fallan por factores 45 y 11.

**5. Veredicto: el 2532 no se cierra con un número.** Con una masa más elegida a mano tampoco: faltan al menos 3,7. Con O y T elegidos por separado, además de x, faltan 1,9 o más. Lo aparto como candidato a unificar las fuerzas con las masas que dan sus reglas y coeficientes de orden uno. Queda abierto solo con varias masas ajustadas, que es lo que ya decía `no-partners`.

## 1. Las reglas que he usado

Sin supersimetría no hay superpotencial. Uso las reglas de la amplitud completa: las 14 cargas, las potencias de θ y h, el momento H y el momento derecho, con cualquier reparto de los cambios de imagen. Un campo y su conjugado cuentan los dos, así que los términos no holomorfos están incluidos. Son condiciones **necesarias**: permitido no quiere decir distinto de cero.

* **Lazos.** Las mismas cargas se conservan en un toro, con dos cambios de imagen más por lazo. *Argumento físico.* Esto no adelanta la masa de Q, O, T, S′, E ni u en el punto genérico.
* **Control.** Con uno y dos vevs el código da lo mismo, entrada a entrada, que el de `e6_region_masses.py`, escrito aparte.
* **Peso y multiplete.** Un peso de S′ tiene los números de una u, y uno de E los de una e. Los he quitado de sus listas.

**Qué vevs.** En el 2532 no se sabe cuáles se encienden. He probado estas elecciones:

| nombre | campos (y sus conjugados) |
|---|---|
| todos | los 37 neutros con carga |
| D-planos | los 34 que pueden cancelar los términos D con el U(1) anómalo; quedan fuera los νᶜ |
| todos menos φ₆ | los 36 restantes |
| A | los 15 que conservan W y protegen el protón |
| A + νᶜ | la caída que prefiere `endpoint-2532.md` |

## 2. Las tablas

**Masas de las parejas extra, punto genérico (194 fermiones).** Un número por pareja. «Nunca» es a ningún orden perturbativo.

| | todos | D-planos | todos menos φ₆ | A | A + νᶜ | carga Z₃ |
|---|---|---|---|---|---|---:|
| Q | **4** | **4** | 6 | nunca | 6 | 1 |
| O | **4** | **4** | 6 | nunca | 6 | 2 |
| T, T′ | **1, 1** | **1, 1** | 5, 5 | nunca | 6 y nunca | 2 (T) |
| S′ | 4 | 4 | 6 | nunca | 6 | 1 |
| E | 4 | 4 | 6 | nunca | 6 | 1 |
| u | 1 | 4 | 1 | nunca | 1 | 2 |
| d, tres | 6, 6, 6 | 6, 6, 6 | 6, 6, 6 | nunca | nunca | – |
| L, tres | 2, 2, 2 | 2, 2, 2 | 2, 2, 2 | nunca | 2, 2, 2 | – |
| e, dos | 1, 4 | 4, 5 | 1, 4 | nunca | 1 y nunca | 2 (una) |

*Numerical, exacto sobre los estados guardados.*

* **Qué los retrasa.** Las masas de Q, O, S′, E, u, una e y T son neutras bajo **todas** las cargas de gauge. Lo que las prohíbe es la parte discreta de las reglas: el grupo es Z¹¹ × Z₁₂ y sobre los términos neutros actúa como Z₃. Un par φφ\* tiene carga 0. La primera combinación neutra con carga distinta de 0 lleva cuatro campos, por ejemplo tres de θh y uno de θ³h.
* **Las d y las L** las retrasa el gauge: T anómalo = 24 y W = ∓2.
* **T y T′.** El término φ₆·T·T′ está permitido con un vev. `no-partners` ataba T a O porque sus masas propias llevan las mismas etiquetas. Eso es cierto, pero la mezcla con T′ llega antes y los separa. *Corrige la hipótesis de R8848.*

**Los otros dos puntos** tienen más escalares sin masa, y las masas llegan antes: Q, O, S′, E en 3, 3, 3, 3 y las d en 4 en el de 202 fermiones. Con las mismas tres elecciones de vevs, la falta mínima está entre 6,9 y 8,6. No cambia el veredicto.

**Yukawas de las tres familias ligeras**, después de quitar lo que pesa. Orden de las tres masas, de mayor a menor:

| vevs | Higgs | up | down | leptones |
|---|---|---|---|---|
| todos | un doblete de θ⁵ | **0**, 3, 3 | 5, –, – | 2, 3, 3 |
| todos | un doblete de θ⁵h | 4, 5, – | 1, 1, 5 | 1, 1, 6 |
| todos | un doblete de θh | 1, 1, 2 | 5, –, – | 3, 4, – |
| todos | un doblete de θ³ | 2 o 4, –, – | 3, 3, 3 | 1, 1, 4 |
| todos | mezcla igual de los once | **0, 1, 1** | **1, 1, 1** | **1, 1, 2** |
| D-planos | mezcla igual | 1, 1, 1 | 1, 1, 1 | 1, 1, – |
| todos menos φ₆ | mezcla igual | 0, 1, 1 | 1, 1, 1 | 1, 1, 4 |

El guion es «más allá del orden calculado»: cuatro vevs en cada acoplo.

* **Por qué el top no necesita vevs.** Hay un Q uᶜ H cúbico con el Q de las familias y el uᶜ de una pareja extra. Un vev de νᶜ une a la ū de esa pareja con el uᶜ de las familias, y deja ligero justo al que se acopla sin vevs. Sin νᶜ esto no pasa y el top queda al orden 1, igual que el charm.
* **Ningún doblete solo** da a la vez top y bottom. La mezcla es otra elección: los términos que mezclan dobletes son de orden 2 a 4.

**Escalar de tipo d y protón, punto genérico:**

| | todos y D-planos | todos menos φ₆ | A, A + νᶜ |
|---|---|---|---|
| mediador más peligroso: orden de sus dos acoplos | 1 + 1 | 1 + 3 | falta un acoplo |
| QQūᶜēᶜ | 2 | 4 | nunca |
| QLūᶜd̄ᶜ | 4 | 4 | nunca |
| uᶜuᶜdᶜeᶜ | 4 | 4 | nunca |
| QQQL | > 4 | > 4 | nunca |

Usa los campos de los sectores de las familias, antes de mezclarlos con las parejas extra. Con x = 0,006 los dos acoplos bajan la masa mínima del mediador de 1,7·10¹⁵ a unos 10¹³ GeV. **El protón no es lo que limita aquí.** *Orden de magnitud.*

## 3. Por qué no hay x: una cuenta de enteros

Si cada masa es xⁿ, su logaritmo es n·ln(1/x). Las dos condiciones de las fuerzas son

    (4/6) K ln(1/x) = T₁        (4/6) Λ ln(1/x) = T₂        K = Σ n k,   Λ = Σ n l

con los enteros (k, l) de R8840. **El cociente Λ/K no depende de x.** Tiene que valer T₂/T₁, entre −0,13 y −0,16 para cualquier acoplo de cuerda razonable.

| punto genérico | K | Λ | Λ/K | falta mínima | con factores 1/3 a 3 | en x |
|---|---:|---:|---:|---:|---:|---:|
| **lo que piden las fuerzas** | | | **−0,14** | | | |
| todos | 21 | −21 | −1,0 | 8,3 | 7,2 | 0,4 |
| D-planos | 17 | −24 | −1,4 | 8,5 | 7,4 | 0,6 |
| todos menos φ₆ | 21 | −11 | −0,5 | 5,9 | 4,6 | 0,009 |

*Integers symbolic, dado el espectro; faltas numerical, dos lazos en la parte del Modelo Estándar y uno en la extra.*

Cada masa se mueve por su cuenta dentro del factor: es el mejor caso posible, sin sorteos. Con factores de 100 en vez de 3 siguen faltando 4,8, 5,0 y 1,1. Con los escalares cargados libres por encima de 1,7·10¹⁵ GeV y factores de 3, faltan 6,1, 6,2 y 3,0.

**De dónde sale el fallo.** Q + u + e y Q + S′ + E suman cero. Del grupo de Z₃ solo queda O − Q = (3, −4). Las tres d, cuatro órdenes más tarde que las L, añaden entre las tres (3, −3) por cada orden de retraso. Las dos cosas empujan Λ hacia abajo. Solo T, que suma (−1, 2), lo compensaría, y T es el primero en ganar masa.

| además de x, elijo a mano la masa de | todos | D-planos | todos menos φ₆ |
|---|---:|---:|---:|
| Q | 4,3 | 4,8 | 3,7 |
| O | 7,7 | 7,7 | 5,9 |
| T y T′ | 4,8 | 7,5 | 4,3 |
| las tres d | 8,1 | 8,3 | 4,9 |
| O, T y T′ | 1,9 | 2,1 | 2,0 |

**Lo que vale fuera del 2532.** Sin supercompañeras, con parejas de fermiones de orden n y un solo x:

1. Λ/K ≈ −0,14, sin que importe x.
2. K/n_max ≥ 3,5, para que la más ligera no baje de 1 TeV. n_max es el mayor de los órdenes.
3. Un multiplete completo de SU(5) con el mismo orden no cuenta. **Una simetría que retrase por igual a un multiplete completo no ayuda a las fuerzas**, aunque lo ponga en la escala correcta.

Es una criba rápida para cualquier modelo: solo pide los órdenes. No excluye a todos. 3Q + d + O con un orden común da K = 8n, Λ = −n, cociente −0,125, y cumple las dos.

## 4. La prueba: un número contra varias medidas

Con x = 0,006, «todos» los vevs y la mezcla de dobletes. Valores medidos llevados a 3,9·10¹⁷ GeV, a un lazo salvo el top:

| cantidad | orden | sale | medido | dentro de un factor 3 |
|---|---:|---:|---:|---|
| top | 0 | 1 | 0,40 | sí |
| bottom | 1 | 0,006 | 0,0059 | sí |
| tau | 1 | 0,006 | 0,0093 | sí |
| charm | 1 | 0,006 | 0,0014 | no: 4 |
| muon | 1 | 0,006 | 0,00055 | no: 11 |
| extraño | 1 | 0,006 | 0,00013 | no: 45 |
| fuerzas | – | falta 11; 9,5 con factores 3 | ≤ 0,4 | **no** |

* **Elegidos:** x, qué vevs se encienden, la mezcla de dobletes y el acoplo de la cuerda. **Reproducidos:** tres órdenes de magnitud, uno de los cuales fija x. Es un indicio débil.
* **La coincidencia de escalas es real pero no salva nada:** Q y O caen a 10⁹ GeV con x = 0,007, el mismo x que da bottom y tau. A ese x las d quedan en 5·10⁴ GeV y T en 3·10¹⁵.
* **La segunda familia** no se separa por órdenes en down ni en leptones. Harían falta coeficientes pequeños.
* **Con los D-planos** el top y el charm tienen el mismo orden, 1. Su cociente medido es 280.

## 5. Masas, protón y fuerzas: qué relación hay

| relación | alcance | estado |
|---|---|---|
| Λ/K fijo con un solo x | general, sin supercompañeras y con materia extra fermiónica | *symbolic* a un lazo |
| multipletes completos de SU(5) no cuentan si comparten orden | general | *symbolic* |
| un mismo Z₃ retrasa siete parejas | propio del 2532 | *numerical, exacto* |
| φ₆ da masa a T y abre QQūᶜēᶜ junto a A | propio del 2532; **no es obligatoria** | *numerical* |
| con A, el protón está protegido y Q, O, T, S′, E, u, d, L y e no ganan masa nunca | propio del 2532 | *numerical* |

La última fila es la tensión más clara de este modelo. Los vevs que protegen el protón a todo orden conservan también el Z₃ y dejan **toda** la materia extra sin masa. Añadir νᶜ arregla casi todo, menos las tres d, un triplete y una e. No he demostrado que esa tensión sea inevitable en otros modelos.

## 6. Lo que no se puede calcular

* **Qué escalares se encienden** lo decide un potencial sin supersimetría. El único resultado a un lazo rompe color (`scalar-masses-2532.md`). «Todos» incluye a los νᶜ, que solos no son D-planos.
* **La energía del vacío a un lazo, +0,02 M_s⁴,** y la pendiente del dilatón siguen ahí. Todo lo anterior se refiere a un punto que se mueve.
* **Los coeficientes.** Un cero accidental o un coeficiente de 10⁻³ cambiaría las tablas. No he calculado ninguna amplitud.
* **Un solo x para todos.** Con dos o más escalas de vevs hay más libertad, y deja de ser una prueba.

## 7. Estado y límites

| afirmación | estado |
|---|---|
| órdenes, «nunca» y carga Z₃ | *numerical*, exacto sobre los estados; condiciones necesarias |
| mismas reglas con lazos | *heuristic* |
| ningún x en los casos probados | *numerical*, con coeficientes dentro del factor dicho |
| x ≈ 0,006 para top, bottom y tau | *numerical* los órdenes; *heuristic* los tamaños |
| el 2532 apartado con masas de las reglas | *heuristic*: supone coeficientes de orden uno |

* Órdenes de masa hasta 6 en el punto genérico y 5 en los otros dos; Yukawas y protón hasta 4 vevs. Un «nunca» usa el grupo completo de reglas, sin tope.
* Masas degeneradas dentro de cada tipo; sin umbrales de cuerda calculados para el 2532.
* Un autor y un código, sin revisar.

## 8. Títulos propuestos para el registro

* R8860 (numerical, exact): *Model 2532 at a generic point: orders in the vevs of the masses of Q, u, d, L, e, T, O, S', E for six sets of vevs; Q, O, S', E wait for four vevs and the two triplets for one*
* R8861 (numerical, exact): *A discrete Z3 of the selection rules delays the gauge neutral masses of Q, O, S', E, T and of one u and one e pair of model 2532*
* R8862 (symbolic, one loop): *Without superpartners and with masses x^n, the force conditions fix Lam/K = sum n l / sum n k = -0.14 whatever x is, and ask K/n_max >= 3.5; complete SU(5) multiplets with one order drop out*
* R8863 (numerical): *In model 2532 no single ratio x makes the forces meet: least miss 8.3, 8.5 and 5.9 for three sets of vevs, 7.2, 7.4 and 4.6 with factors 1/3 to 3*
* R8864 (numerical): *One more free mass does not close the forces of model 2532 (least miss 3.7)*
* R8865 (numerical orders): *With right-handed sneutrino vevs the top coupling of model 2532 needs no vev; for a mixture of doublets the orders are 0,1,1 / 1,1,1 / 1,1,2 and x near 0.006 gives top, bottom and tau, not the second family*
* R8866 (numerical): *The mediators of proton decay of model 2532 have couplings of orders 1 and 1, or 1 and 3 without the field of W = 6*
* R8867 (numerical): *The field of W = 6 gives the triplets their mass and, with the set A, opens QQu\*e\*; alone it does not, so the relation is not forced*
* R8868 (numerical): *The vevs that forbid all four decay contacts of the families at every order (set A) leave every extra pair of model 2532 at the generic point massless at every order*
* R8869 (numerical): *The tie between O and T of R8848 is lost at first order through the mixing of the two triplets*
* R8870 a R8879: libres.

## 9. Archivos y siguiente paso

[orders_2532.py](../scripts/orders_2532.py) (`--build CACHE` rehace los datos en 15 minutos; sin él, unos 7), datos en [orders_2532.json](../data/orders_2532.json). Prueba dirigida: [orders_2532_test.py](../scripts/orders_2532_test.py), **pasa, 6 de 6**. No ejecuté otros tests.

**Siguiente paso exacto:** aplicar el criterio de la sección 3 a las 39 filas Z6-I guardadas de `no-partners` que cierran con fermiones de masas libres. Solo pide el orden de cada masa, y descarta o deja pasar cada fila sin elegir ningún número.

**Línea para el mapa:** 2532: **apartado** para unificar fuerzas con un solo número; sus reglas ponen a Q y O en 10⁹ GeV con x = 0,007, pero también a sus compañeros de SU(5) y a tres d, y ningún x junta las fuerzas (faltan 5,9 o más).
