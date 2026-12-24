# Contenidos 16 y 18 de a2cubed: ¿protón protegido y además fuerzas, top y familias?

`opus-5.5-high` (Opus 5.6), tarea a2cubed-16-18, 24 de diciembre de 2026. IDs R7090 a R7097, solo propuestas. Los criterios, escritos antes de calcular, van al final.

Palabras: «vev» es el valor de un campo en el vacío; «orden n» quiere decir n vevs de más; «fallo» es la mayor diferencia en 1/α al unir las tres fuerzas; m_S es la masa de las supercompañeras. Un «no» por cargas vale siempre; un orden es una cota inferior.

## Resultado

**Los dos caen, por razones distintas. Ninguno mejora al 28 ni al 51.**

1. **El 16 cae por las fuerzas y no tiene arreglo dentro de su contenido.** Con todas las masas extra libres falla por 2,8 (se admite 0,5). Es una regla de suma, no una búsqueda. *Symbolic, a un lazo.* Es una pena: es el que mejores familias da.
2. **El 18 cae por el top.** No hay ningún Q u H_u cúbico ni con un vev, aunque se enciendan los 103 campos neutros. El primero lleva dos vevs, y el bottom sí es cúbico: el top sale más ligero que el bottom. *Numerical: reglas exactas, lista completa.* Las fuerzas casarían, con tres masas elegidas.
3. **Las simetrías Z₄ que protegían al protón y dejaban Majorana a dos familias quedan descartadas en los dos:** separan un neutrino de los otros dos para siempre, y las oscilaciones medidas mezclan los tres. *Symbolic, dada la simetría.*
4. **Hexalidad: no.** El 18 la tiene en las cargas, con masas y Yukawas permitidos, pero D = 0 deja entonces dos U(1) de más, y solo hay un campo para romperlos. El 16 ni eso. *Numerical, completo a orden 6 con rango 3.*
5. Lo mejor que queda es la **trialidad bariónica del 18**: protón estable y Majorana para las tres familias, con D = 0 exacto.

No hice la prueba 5 (vacío con F = 0): el criterio pedía parar aquí.

| | **16** | **18** | 28 | 51 |
|---|---|---|---|---|
| pares extra | 9 d, 10 L, 5 e | 6 d, 9 L, 7 e, triplete débil | 9 d, 8 L, 7 e, sextete, triplete | 11 e, 10 L, 5 d, u, 2 tripletes |
| mejor simetría plana | Z₃ B+L−2Y | Z₃ trialidad bariónica | solo paridad | Z₃ B+L−2Y |
| protón | estable en la práctica (como el 51) | estable (ΔB múltiplo de 3) | QQQL y uude permitidos | estable en la práctica |
| neutrinos | sin Majorana | **Majorana las tres** | Majorana | sin Majorana; Dirac demasiado grandes |
| top | cúbico, y_t = 2^(1/6) g o g | **dos vevs**: ≤ 0,13 g por término con v = 0,3 | cúbico, 2^(1/6) g | cúbico, 2^(1/3) g |
| bottom | cúbico, mismo Q que el top | cúbico | cúbico, casi igual al top | orden 5 |
| órdenes up / down / leptón | 0,1,6 / 0,2,3 / 1,4,5 | 3,3,4 / 1,2,2 / 2,3,3 | rango 3 | 0,4,11 / 5,8,12 / 6,7,12 |
| fallo, todas las masas libres, color ≥ 2,5 TeV | **2,8** | 0 | 0 | 0 |
| lo mismo, color ≥ 10¹⁶ GeV | 2,8 | 2,1 | 0 | 2,4 |
| masas elegidas (m_S = 3 TeV) | imposible | 3 | 2 | 3 (con la regla de la hermana, 5 o más) |
| veredicto | **cae: fuerzas** | **cae: top** | sigue | sigue, con sus problemas |

Las columnas 28 y 51 vienen de `a2cubed-28`, `a2cubed-28-challenge` y `a2cubed-51-check`; sus fuerzas las repetí aquí con el mismo programa. Las órdenes del 16 y del 18 son de un conjunto concreto cada uno (sección 3).

## 1. Simetrías

*Numerical, enteros exactos.* Se recorren todos los caracteres con masas para los pares, Yukawas de rango 3 y campos invariantes que admiten D = 0. Los órdenes 6 y 9 están completos para simetrías que prohíban udd, QQQL y uude.

| orden | 16 | 18 |
|---|---|---|
| 2 | 6 planas con udd, QLd, LLe, LH_u prohibidos; todas dejan QQQL y uude | 14, igual |
| 3 | 2, las dos B+L−2Y | 3: dos trialidades bariónicas y una R-simetría |
| 4 | 1 con todo prohibido | 2 con todo prohibido y 2 que dejan violar L |
| 6 | ninguna protege al protón, ni sin pedir D = 0 | 12 lo protegen; **ninguna es plana** |
| 9 | 1, no plana | 2, no planas |

| clase plana | udd | QLd, LLe | LH_u | QQQL, uude | QQu\*e\*, QLu\*d\* | L L H_u H_u |
|---|---|---|---|---|---|---|
| paridad (16 y 18) | no | no | no | **sí** | **sí** | las tres |
| Z₃ B+L−2Y (16) | no | no | no | no | no | ninguna |
| Z₃ trialidad bariónica (18) | no | **sí** | **sí** | no | no | las tres |
| Z₃ con W cargado (18) | no | **sí** | **sí** | no | no | dos; además es R |
| Z₄ (16 y 18) | no | no | no | no | no | dos familias |
| Z₄ que viola L (18) | no | **sí** | **sí** | no | no | una familia |

«no» = prohibido a todo orden, con intercambio de estados pesados.

* **Por qué cae la Z₄.** Las cargas de L son (2, 3, 3), H_u 3, H_d 1. Ni la masa de los leptones cargados ni la de los neutrinos puede unir la familia con 2 a las que llevan 3. La que viola L también separa. Corrige la lectura de R6843, que daba esas Z₄ como ventaja; sus números no cambian.
* **La R-simetría** tampoco sirve: W lleva carga, y el W que da masa al gravitino la rompe del todo. Con ella exacta, el operador de Majorana daría dos neutrinos de igual masa y uno sin masa.
* **Neutrinos con B+L−2Y en el 16.** La regla «3 mod 9» se cumple de otra forma: en un conjunto sobran 3 neutrinos derechos, como en el 51; en el otro sobran **6 singletes de la carga contraria**. En ese caso los N se emparejan todos, y con masas genéricas los tres neutrinos ligeros se quedan **sin masa**. *Numerical el recuento, symbolic el resto.*

**Hexalidad del 18, en detalle.** Hay dos copias equivalentes, con Majorana para las tres familias. Son 23 campos invariantes. D = 0 obliga a uno a valer cero, y los otros 22 son neutros bajo dos U(1) sin anomalía de gravedad. Uno de esos U(1) es del tipo B − L: Q 0, u +1, d −1; los leptones tienen cargas distintas por familia.
El campo 23 solo puede romper uno, pase lo que pase con la supersimetría. Queda al menos un fotón extra sin masa que ve a los quarks. Las otras cuatro protecciones completas de orden 6 y las seis parciales no admiten D = 0 de ninguna manera, con certificado lineal.

## 2. Top y bottom

* **16.** Tres cúbicos Q u H_u: (58, 38, 135) con y_t = 2^(1/6) g = 1,12 g; (120, 70, 30) y (120, 172, 103) con y_t = g. Con un H_u puro hay una sola familia pesada. El informe anterior decía «no, salen dos»: eso era con un H_u mezcla.
  El bottom comparte Q con el top: Q₅₈ tiene dos cúbicos Q d L.
* **18.** Ocho acoplos de dos vevs, con H_u 26, 42 o 69 y uno o dos términos cada uno. Con v = 0,3 y coeficiente 1 dan 0,13 g por término. Para 0,3 g harían falta vevs de 0,46, y para lo que pide un top real (unos 0,6 g o más, *heuristic*), de 0,65 o más. D = 0 no los prohíbe: el espacio plano no está acotado. **Improbable, no imposible**; depende de un coeficiente que nadie ha calculado.
  Los bottom cúbicos (Q₄₅, Q₁₀₅ y Q₁₀₆) quedan por encima. No hay Q ni u extra que mezclar.

## 3. Yukawas, masas y protección del H_u

*Numerical, coeficientes al azar, hasta seis vevs, 120 cifras.* H_d se separa de los leptones por su carga. En la trialidad llevan la misma carga y H_d es la pareja de H_u en μ.

| conjunto | up | down | leptón | μ | pares sin masa |
|---|---|---|---|---|---|
| 16, Z₃ de 38 vevs, H_u = 135 puro | 0, 1, 6 | 0, 2, 3 | 1, 4, 5 | 7 | ninguno |
| 16, Z₃ de 39 vevs | 0, 1, 4 | 0, 0, 2 | 1, 1, 3 | 4 | un e |
| 16, Z₄ de 31 vevs | 0, 2, 4 | 1, 2, 3 | 3, 3, 6 | 3 | dos e |
| 18, trialidad, 37 vevs | 3, 3, 4 | 1, 2, 2 | 2, 3, 3 | 2 | ninguno |
| 18, Z₄ de 31 vevs | 4, 4, 4 | 1, 3, 7 | 3, 7, 9 | 9 | un d, dos L, el triplete débil |

Son órdenes efectivos, con los campos pesados integrados. Las tres matrices del 16 tienen rango 3 también con H_d bien separado.

| v = 0,2, medianas | t, c, u | b, s, d | τ, μ, e |
|---|---|---|---|
| 16, 38 vevs | 1,0 / 0,3 / 2·10⁻⁴ | 0,7 / 0,015 / 0,002 | 0,15 / 0,003 / 2·10⁻⁴ |
| 18, trialidad | 0,05 / 0,02 / 0,002 | 0,3 / 0,16 / 0,004 | 0,05 / 0,01 / 0,004 |

En el 16 la jerarquía down y leptón es razonable con tan β grande; el charm sale unas 100 veces pesado.

**¿Se puede proteger el H_u del top a todo orden?** Programa entero con D = 0 exacto; un solo conjunto por caso, el de más vevs, así que «faltan pares» no es una imposibilidad.

| caso | ¿protegido? | pares que las cargas permiten |
|---|---|---|
| 16, Z₃, H_u 135 o 30 | sí, 34 vevs | todos menos un L y un d |
| 16, H_u 103 (Z₃ y Z₄) | **imposible** con 0,05 ≤ 48π²·v² ≤ 100 | |
| 18, trialidad, H_u 42 | sí, 28 vevs | **todos**; hasta siete vevs el up tiene orden 3 y rango 1, y siguen sin masa un d, dos e y el triplete |
| 18, trialidad, H_u 42 con sus dos vevs del top encendidos | sí, 26 vevs | faltan 2 L, 3 e, 3 d y el triplete |

No usé `a2cubed_51_cone.py`: todavía no está en la rama de la hermana. Este programa es propio y solo mira μ; H_d entra por su carga.

## 4. Fuerzas

*Numerical, un lazo, con los umbrales de cuerda de cada contenido, calculados con la fórmula de la clase.*

**Regla.** Con pesos (2, 3, −3) para color, débil e hipercarga desaparecen el acoplo de la cuerda y los pares d y L. Un par e cuenta −6, un triplete débil +6. En el 16 no hay nada positivo: **fallo ≥ 2,7 para cualquier masa con m_S ≥ 1 TeV**, y crece con m_S. Los umbrales lo empeoran en 0,07. A dos lazos no lo calculé, pero harían falta más de 2 unidades de 1/α.

| fallo con todas las masas libres | m_S 1 TeV | 10 TeV | 10⁶ | 10⁸ | 10¹⁰ GeV |
|---|---:|---:|---:|---:|---:|
| 16 | 2,8 | 3,1 | 3,8 | 4,5 | 5,2 |
| 18, color ≥ 2,5 TeV | 0 | 0 | 0,1 | 1,0 | 1,9 |
| 18, color ≥ 10¹⁶ GeV | 2,1 | 2,4 | 3,1 | 3,7 | 4,4 |

* **18, número de masas elegidas** (las demás en M_s): 1 → 2,9; 2 → 1,7; **3 → 0**: dos d y el triplete débil. Ventana de m_S con tres: de 1 a 130 TeV. Con cuatro (tres d), hasta 8·10⁶ GeV.
* Ejemplo con m_S = 3 TeV: los dos d a unos 10⁴ GeV y el triplete débil a 8·10⁶. Con un suelo de color de 10¹² GeV todavía hay encaje si se mueven más copias; con 10¹⁴ el fallo es 0,6.
* Tripletes de color tan ligeros solo se admiten porque la simetría prohíbe que descompongan el protón. Con la paridad sola no valdría.

## Límites

* Los coeficientes por encima del cúbico son al azar. Un coeficiente nulo cambia órdenes, nunca prohibiciones.
* El orden 6 está completo solo para simetrías con masas y rango 3. Los órdenes 5, 8 y 12 no se miraron. Solo se usó la torsión con tres familias que ya estaba en los datos.
* El «no» del top en el 18 es para un vev o menos; a dos vevs es un argumento de tamaño (*heuristic*).
* Que las oscilaciones mezclan las tres familias es un dato conocido; no abrí ninguna referencia.
* Un solo autor. La lista de campos coincide en dos extracciones (269 y 241 componentes, sin diferencias). No miré F = 0, ni tasas, ni dos lazos.

## Títulos propuestos

* **R7090** (symbolic at one loop; content numerical): *Content 16 cannot unify: weights (2, 3, -3) give a miss of at least 2.7 in 1/alpha for any masses of its extra pairs and superpartners above 1 TeV.*
* **R7091** (numerical, exact selection rules): *Content 18 has no Q u H_u coupling with fewer than two vevs, with all 103 neutral components on, while Q d H_d is cubic.*
* **R7092** (numerical, exact integers): *Content 18 has an exact D-flat baryon triality with the Standard Model group only; it allows Majorana masses for the three families.*
* **R7093** (numerical, complete for order 6 with rank-3 Yukawas): *Hexality is not available in contents 16 and 18; in 18 the invariant fields leave two extra U(1) at D = 0 and at least one in any case.*
* **R7094** (symbolic given the charges): *The Z4 of contents 16 and 18 (R6843) decouples one lepton family from the other two at every order, against observed neutrino mixing.*
* **R7095** (numerical): *Content 16 has three cubic Q u H_u with y_t = 2^(1/6) g, g and g, and a 38-vev set with effective orders (0,1,6), (0,2,3), (1,4,5) and every pair massive.*
* **R7096** (numerical): *Content 18 fits the three forces at one loop with three chosen masses (two d pairs and the weak triplet) for m_S up to 1.3e5 GeV, only if colour triplets far below 1e16 GeV are allowed.*
* **R7097** (numerical count; masses symbolic for generic coefficients): *In that 38-vev set of content 16 there are six more neutral singlets of the charge opposite to the right-handed neutrino, so the light neutrinos stay massless.*

R7098 a R7109 quedan sin usar.

## Siguiente paso exacto

No seguir con el 16. En el 18 lo único que lo reabriría es calcular el coeficiente de Q₄₅ u₁₀₇ H₄₂ con los vevs 52 y 118: tendría que ser de unos 5 con vevs de 0,3. Es mejor pasar a los otros contenidos con trialidad bariónica (7, 21, 27, 32, 65, 68) con dos filtros que cuestan segundos: la suma con pesos (2, 3, −3) y si existe un Q u H_u cúbico. Solo a los que pasen, `a2cubed_16_18_sym.py` y `a2cubed_16_18_hexality.py`.

## Reproducir

`PYTHONPATH=src:agents/opus-5.5-high/scripts`, desde `agents/opus-5.5-high/scripts`; DEF = `../data/a2cubed_definitions.json`, CHECK = `../data/a2cubed_check.jsonl`.
`a2cubed_16_18_forces.py ../data/a2cubed_16_18_thresholds.json OUT` (20 s; umbrales con `a2cubed_thresholds_formula.py scan`), `_sym.py DEF CHECK OUT 18 2,3,6,4,9` (2 min; el 16, 10 min), `_hexality.py DEF CHECK 18`, `_hexagon.py DEF CHECK`, `_dump.py FILA TORSIÓN OUT SYM`, `_top.py FILA`, `_light.py DEF CHECK FILA CONJUNTO 6` (30 s), `_mu.py DEF CHECK FILA CONJUNTO:H_u`. Menos de 1 GB. Datos: `data/a2cubed_16_18_{forces,thresholds,sym,light}.json`, `data/a2cubed_{16,18}_{fields,top}.json`. `ruff` limpio; no pytest, Lean ni GitHub Actions.

---

# Criterios, escritos antes de calcular

**Entrada.** Contenido 16 (orden 0, torsión 2) y 18 (orden 0, torsión 1), los de `data/a2cubed_proton_scan.jsonl`. «Orden n»: n vevs además de los campos nombrados. Coeficientes por encima del cúbico, al azar: un orden es una cota inferior y «prohibido» vale siempre.
De barato a caro. Las pruebas 1 a 4 se hacen en los dos aunque alguna falle, porque son baratas y dan la tabla; la 5 solo si 2 y 4 no fallan claramente.

1. **Simetrías.** Órdenes 2, 3 y 4 de la lista de a2cubed-proton, rehechas; orden 6 como producto de uno de orden 2 y otro de orden 3, **todos** los pares con masas, rango (3, 3, 3) y planitud conjunta; orden 9 si cabe en 10 minutos por contenido.
   Para cada clase: udd, QLd, LLe, LH_u, QQQL, uude, QQu*e*, QLu*d*, y Majorana LLH_uH_u por familia. *Pasa* con un punto D = 0 exacto, solo el Modelo Estándar, y udd, QQQL, uude prohibidos. Hexalidad encontrada o no, con lo cubierto.
2. **Top.** Cúbicos Q u H_u con todas las reglas y su y_t en unidades de g. *Pasa* con un H_u que dé exactamente una familia pesada con y_t ≥ 0,3 g. Sin cúbico: *falla*, salvo que un término de un vev dé y_t ≥ 0,3 g con los vevs de un punto plano real (|v| ≤ 0,3). Se dice si el bottom se une al mismo Q y a qué orden.
3. **Yukawas y masas.** H_d separado por su carga bajo la simetría guardada (si H_d y L llevan la misma carga, se dice y se toma la mejor combinación); álgebra con precisión alta, sin contar ruido.
   *Pasa* si todos los pares extra pesan con ≤ 8 vevs, el H_u ligero es el del top, y bottom y tau tienen orden ≤ 2. Protección del H_u: programa lineal de cargas sobre μ a todo orden.
4. **Fuerzas**, un lazo, k = (2, 2, 10/3): (a) menor fallo en 1/α con una masa libre por copia, m_S de 10³ a 10¹⁵ GeV, con y sin color ≥ 10¹⁶ GeV, sin y con los umbrales de la clase; (b) menor número de copias con masa puesta a mano para fallo ≤ 0,5 y la ventana de m_S.
   *Pasa* con (a) ≤ 0,5 y (b) ≤ 4. *Falla claramente* si (a) > 0,5 en toda m_S también con umbrales. En medio: «solo con masas elegidas».
5. **Vacío.** V mínimo en todos los neutros pares, F = D = 0 hasta grado 6 o 7, varios sorteos; después espectro ligero, jerarquía y neutrinos. Unidad de vev: 1/√α′ = 1,4·10¹⁸ GeV.

**Veredicto** por contenido: *candidato* (pasa 1 a 4), *solo con masas elegidas*, o *cae* con la primera prueba que falla.
