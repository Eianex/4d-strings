# Hermanos de S5c: ¿hay alguno con top pesado, charm ligero y pocos sobrantes?

Tarea `siblings-top`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Sigue a [`susy-siblings.md`](susy-siblings.md) y [`model-3-0.md`](model-3-0.md).

## Resultado

**No he encontrado ninguno, y ahora se sabe qué lo impide.** Los 71 modelos se parten en dos grupos, sin casos intermedios. Cada grupo tiene lo que le falta al otro. «Contenido» es un modelo con una elección de color y fuerza débil; los 71 modelos dan 82.

| | grupo A: 59 contenidos | grupo B: 23 contenidos |
|---|---|---|
| cómo es | los quarks y leptones van en **gemelos**: D con H_u, dᶜ con L, y Q con uᶜ y eᶜ | sin gemelos; hay dos eᶜ más que uᶜ |
| S5c, (1, 0), (3, 0), (2, 1), (10, 1) | aquí | ninguno |
| top a orden 0 o 1 | sí en muchos, pero **siempre da la misma masa a dos familias**: el charm pesa como el top | **sí, a orden 0 o 1 en 21 de 23, y a una sola familia** |
| paridad de materia que deje solo Y | existe en 50 de 59 | **no existe en ninguno de los 23** |
| Higgs ligero | arrastra un par D–dᶜ ligero en el toro genérico | |

Orden n es un término con n vevs. Un vev es el valor de un campo en el vacío.

**Nada se ha construido de nuevo.** Ningún candidato pasó las reglas de selección, así que no había a quién calcular los acoplos (paso 5).

**Recomendación:** cerrar la búsqueda de «top pesado y charm ligero por reglas de selección» en esta familia. No está cerrada del todo: quedan 21 contenidos del grupo A sin búsqueda completa (sección 5), y cuatro de ellos son interesantes. Los detalles, al final.

## 1. Grupo A: los gemelos

**Qué he visto.** Una sola suma de cargas, δ, convierte la lista de los D en la lista de los H_u, y −δ convierte los dᶜ en los L. Coinciden el sector, el momento interno y las etiquetas de los puntos fijos, uno a uno. Pasa en 59 de 82 contenidos, en el toro genérico. *Symbolic* (enteros exactos).

**De dónde sale.** δ tiene norma 1 en los 59, la longitud de las raíces de un SU(5) de nivel 2. Es el nivel que tienen aquí el color y la fuerza débil. El sistema de raíces de la red lo confirma sin excepciones:

* los 59 contenidos con gemelos tienen un factor A₄, A₅, A₆, A₇ o A₈ de nivel 2, donde cabe ese SU(5);
* los 23 sin gemelos solo tienen A₁ y A₂ de nivel 2.

El desplazamiento rompe el SU(5) y quita sus bosones X, pero deja las familias completas. La coincidencia es *symbolic*; la explicación es *heuristic*, no la he demostrado.

**Consecuencia 1: el triplete sigue al Higgs.** La masa de D_i dᶜ_j pide exactamente los mismos vevs que la de H_i L_j. Las dos matrices tienen los mismos ceros, a todos los órdenes y en cualquier vacío. Con coeficientes genéricos:

> número de pares D–dᶜ ligeros = número de pares H–L ligeros.

Un Higgs ligero trae siempre un D ligero. *Symbolic, en el toro genérico y con coeficientes genéricos.* Esto explica el par D–dᶜ que le quedaba a (3, 0). Solo hay dos salidas:

* **un toro ajustado**, donde aparece un doblete de θ² o θ⁴ sin su triplete. El Higgs ligero tiene que contener ese doblete;
* cancelar a mano un determinante, que ninguna regla protege.

**Consecuencia 2: el charm sigue al top.** Q_i y uᶜ_i también son gemelos. Si un término da masa a Q_1 uᶜ_2, da la misma clase de masa a Q_2 uᶜ_1. Son dos familias. Solo se libra un término «diagonal», Q_i uᶜ_i. **A orden 0 y 1 no hay ninguno en los 59.** A orden 2 los hay en parte de ellos. *Symbolic.*

Los dos coeficientes no tienen por qué ser iguales. (3, 0) baja el charm ajustando el toro. Aquí pregunto por modelos que no lo necesiten.

**Consecuencia 3, sin calcular.** El D ligero es gemelo del Higgs, así que se acopla a Q Q y a uᶜ eᶜ con las mismas reglas que el top. Media en la desintegración del protón. Conviene acotarlo en (3, 0) y en S5c antes de darles más trabajo. *Heuristic.*

## 2. Grupo B: el mejor top, sin paridad

Son (2,7), (2,8), (3,11) a (3,15) y (12,0) a (12,4). Tienen los mejores números de la criba y ocupan los primeros quince puestos. En (3, 11) y (12, 2) el top sale a orden 1, el bottom y el tau a orden 2 con el mismo Q, y sobran 9 pares.

**Fallan antes de llegar al vacío.** He probado todas las paridades de dos valores:

| | resultado |
|---|---|
| toro genérico, 23 contenidos | 0 paridades válidas |
| los 58 a 71 toros con doblete ajustado, 21 contenidos | 0 en todos. En 15 siempre sobra una fuerza U(1); en 6 falla D = 0 |
| triplete Z3 en vez de paridad, 23 contenidos, toro genérico | 0 |

*Symbolic.* Los dos contenidos sin mirar en los toros ajustados, (2,8)#1 y (12,1)#1, no tienen top hasta orden 2.

Sin paridad no hay ninguna regla que frene la desintegración del protón. No he probado simetrías Z4 o mayores, ni simetrías R, ni paridades que se rompan muy poco.

## 3. Paso 1: (1, 0) y sus iguales, cerrado

Las reglas del paso 1 estaban escritas antes. He recorrido el toro genérico y todas las clases de toros con un doblete ajustado: 51 en (1,0), 63 en (3,7), 63 en (3,8) y 52 en (4,1). En cada uno, los cinco conjuntos de vevs que permite alguna paridad.

| pregunta | respuesta |
|---|---|
| ¿hay W = 0 a todo orden, D = 0, solo Y, todos los exóticos pesados y un top que dé masa a una sola familia? | **no, en los cuatro** |
| solo en (1, 0): ¿y con cualquier top de orden 2, si se pide un Higgs ligero? | **no**, en 190 casos (toro y paridad) |
| si se permite un D–dᶜ ligero | hay vacíos; en los que encontré, el charm sale al mismo orden que el top o el top baja a orden 3 |

Los dos «no» son búsquedas completas. *Symbolic, con coeficientes genéricos.* La última fila es una muestra al azar: *numerical*.

Además, en (1, 0) un top de orden 0 es imposible en cualquier toro: la regla del A₂ lo prohíbe para Q y uᶜ del mismo sector.

## 4. Paso 2: la criba

82 contenidos, con las reglas escritas antes de mirar. Primeros puestos:

| puesto | contenidos | top | familias que toca | pares de sobra | qué lo elimina |
|---|---|---:|---:|---:|---|
| 1–2 | (3,11), (12,2) | 1 | 1 | 9 | sin paridad |
| 3–5 | (3,13)#1, (3,14)#2, (12,3)#2 | 1 | 1 | 10 | sin paridad |
| 6–10 | (2,8), (3,13)#2, (3,14)#1, (12,1), (12,3)#1 | 0, toro ajustado | 1 | 11 | sin paridad |
| 11–15 | (3,12)#1, (3,14)#0, (3,15)#1, (12,4)#0, (3,13)#0 | 1 o 2 | 1 | 10 | sin paridad |
| 16–18 | (2,1), (3,0), (10,1) | 1 | 2 | 7 | charm como el top |
| con tres familias | (1,0), (3,7), (3,8), (4,1) | 2 | 2 o 1 | 4 | sección 3 |

La prueba de paridad se añadió después de ver la lista. Es la condición 2 de las reglas del paso 1, no una regla nueva.

**(2, 1) y (10, 1) no mejoran a (3, 0).** Con cualquiera de sus paridades y en cualquier toro (62 a 65), todos los términos up de orden 2 o menos dan masa a dos familias. *Symbolic.*

**Tabla doblete a doblete** (criterio añadido a las 05:17). Está en `data/e6_siblings_doublets.json`. «Vivos» son 70 de 82. Es una criba muy floja, porque deja encendidos todos los campos a la vez. Dentro de cada paridad, los mejores del grupo A dan top, bottom y tau a orden 2, 2 y 2.

**Control de la criba.** Las etiquetas sacadas solo de la red coinciden con las de las redes explícitas en 225 campos de (1,0) y 212 de (3,0), sin ninguna diferencia. El contenido coincide con el hamiltoniano en los siete toros ajustados que he comparado.

## 5. Qué queda sin cerrar en el grupo A

Pregunta: ¿hay un vacío con W = 0, D = 0, solo Y, exóticos pesados y un top de una sola familia a orden 2?

| contenidos del grupo A | n.º | respuesta |
|---|---:|---|
| sin paridad válida en el toro genérico: (2,6), (3,3), (3,4), (3,5), (5,0), (5,2), (7,1), (7,6), (13,0) | 9 | no, en el toro genérico; en (2,6), (3,4), (5,0), (5,2) y (7,1) tampoco en los ajustados |
| sin top de una familia a orden 2: (1,2), (2,2), (3,2), (4,4), (7,7), (10,2) | 6 | no |
| la paridad apaga ese top: (2,1), (3,0), (10,1), (2,4), (5,1), (7,0), (3,16), (3,19), (3,21), (10,4) | 10 | no |
| búsqueda completa y vacía: (1,0), (3,7), (3,8), (4,1), (2,0), (7,2), (10,6), (2,5), (10,0), (4,0), (4,5), (7,4) y **(6,0), la clase de S5c** | 13 | **no** |
| búsqueda cortada por tiempo, sin ningún caso: (2,3), (3,1), (3,10), (6,1), (10,3) | 5 | abierto |
| **hay conjuntos con todos los exóticos pesados**: (3,6), (7,3), (7,5), (10,7) | 4 | sí, pero mira debajo |
| sin buscar: (0,0), (1,1), (1,3), (3,9), (3,17), (3,18), (3,20), (3,22), (4,2), (4,3), (4,6), (10,5) | 12 | abierto |

**(3,6), (7,3), (7,5) y (10,7) pasan esa pregunta, pero sin Higgs.** Hay decenas de conjuntos de 24 a 27 vevs con W = 0 a todo orden y **todos** los exóticos pesados. En los catorce conjuntos de (3, 6) que he mirado, las ecuaciones F tienen solución genérica en doce, pero el Higgs también pesa. Al pedir un Higgs ligero aparece el D ligero, como manda la sección 1, y el bottom y el tau salen a orden 1. Son los mejores vacíos sin exóticos que ha dado la familia. Solo les falta un doblete ligero, y tendría que venir de un toro ajustado. Eso no lo he recorrido.

## 6. Límites

* **Coeficientes genéricos.** Todo son reglas de selección. Los rangos son máximos. Un cero de una integral o un ajuste del toro pueden dejar ligero algo que aquí pesa. Es lo que hace (3, 0) con el charm.
* **Paridades de dos valores** y vevs neutros bajo el grupo oculto. En el toro genérico he repetido la prueba con vevs cargados: el grupo B sigue sin ninguna.
* **«Pesado»** quiere decir con masa a orden 5 o menos en las búsquedas de las secciones 3 y 5.
* **Toros ajustados** con un solo doblete a la vez.
* **Los gemelos** los he comprobado en el toro genérico. En un toro ajustado se añade el doblete nuevo.
* **Paso 3 y 5:** no aplican. No hay superviviente que construir ni al que calcular las fuerzas.
* **Paso 4, vectores neutros.** (1, 0) tiene 44 vectores sin masa en el punto racional: 14 neutros, los de Cartan, y 30 cargados, contados en la función de partición. En el toro genérico son 14 + 10. No hay ninguno oculto. *Symbolic.* (3, 0) ya estaba hecho en `model-3-0`. Los demás no se han construido.

## 7. Recomendación y siguiente paso

1. **No construir más hermanos por el top.** El grupo B no tiene paridad y el grupo A no puede tener un top de orden 0 o 1 sin un charm igual.
2. **Si se sigue en la familia, el sitio es (3, 6) y sus tres parecidos**, con un doblete ajustado. Paso exacto: `tuned(s)` de `e6_siblings_top.py` sobre los 64 toros de (3, 6), pidiendo top de una familia. Regla de parada: si no sale un conjunto con (0, 0) pares de sobra en todos los toros, se cierra.
3. **Antes, una cuenta corta que afecta a (3, 0) y a S5c:** el protón con el D ligero gemelo del Higgs.
4. **Para otras familias, una prueba de un segundo:** mirar si la red tiene un A₄ o mayor de nivel 2 que contenga el color y la fuerza débil. Si lo tiene, habrá gemelos: triplete ligero con el Higgs y charm igual al top a orden 0 y 1. Lo que hace falta es un modelo sin gemelos **y** con paridad. En esta familia no existe.

## 8. Ficheros y títulos propuestos

* [`e6_siblings_screen.py`](../scripts/e6_siblings_screen.py): criba y tabla doblete a doblete.
* [`e6_siblings_top.py`](../scripts/e6_siblings_top.py): `twins`, `by_parity`, `every_torus`, `light_charm`, `tuned`.
* Datos: `e6_siblings_screen.json`, `e6_siblings_doublets.json`, `e6_siblings_top.json`.

Títulos para el registro (R6210 en adelante):

1. *symbolic*: "In 59 of the 82 contents of the 71 three-family siblings of S5c the D and H_u, the d^c and L, and the Q, u^c and e^c have pairwise equal labels up to one charge shift of norm 1, and these are exactly the ones whose lattice has a level-2 root system A_n with n >= 4; at the generic torus the D-d^c and H-L mass matrices then have the same zeros to all orders"
2. *symbolic*: "In those 59 contents, with generic coefficients at the generic torus, every vacuum has as many light D-d^c pairs as light H-L pairs; a light Higgs pair without a light triplet needs a tuned doublet of theta^2 + theta^4"
3. *symbolic*: "In those 59 contents every monomial of Q u H_u of order 0 or 1 gives mass to two families; in the other 23 every monomial of order at most 2 gives mass to one family"
4. *symbolic*: "None of the 23 contents without twins has a two-valued matter parity, or a Z3 with the same tests, that leaves only hypercharge with D = 0 at the generic torus; for the two-valued parities the same holds on every torus with one tuned doublet in the 21 with a top of order at most 2"
5. *symbolic*: "(1,0), (3,7), (3,8), (4,1) have no vacuum with W = 0 to all orders, D = 0, only hypercharge, every exotic massive at order at most 5 and a one-family top of order at most 2, at any torus with at most one tuned doublet"
6. *symbolic*: "The same search is empty for (2,0), (2,5), (4,0), (4,5), (6,0) (the class of S5c), (7,2), (7,4), (10,0), (10,6)"
7. *symbolic*: "In (2,1), (3,0) and (10,1), inside every matter parity and at every torus, each up monomial of order at most 2 gives mass to two families"

## 9. Reglas fijadas antes de calcular (24 de diciembre, primer commit)

«Orden n» es un término con n vevs. A es el conjunto de campos neutros con vev.

**Paso 1, los modelos (1,0), (3,7), (3,8), (4,1).** Para cada punto del toro con uno o más dobletes de θ² y θ⁴ sin triplete, cada paridad de materia de dos valores y cada paridad posible del par de Higgs, A **pasa** si cumple a la vez:

1. W sin ningún monomio en A, a todo orden. Versión débil, que se cuenta aparte: sin monomios hasta orden 12.
2. D = 0 con todo A encendido, y solo queda Y.
3. Las ecuaciones F tienen solución genérica (ninguna con un solo término, ningún circuito).
4. Queda ligero exactamente un par de Higgs. Los D–dᶜ pesan todos. Versión débil: queda ligero como mucho uno.
5. Top: el Yukawa del H_u ligero tiene una entrada de orden 2 o menos.
6. Sin inversión: ni el bottom ni el tau salen a un orden menor que el del top.
7. Charm: a ese mismo orden el rango de la matriz up es 1. Rango 2 se anota como «charm demasiado pesado» y no pasa.

Un «no» solo se da si la búsqueda recorre todos los conjuntos máximos sin W y ninguno cumple 2, 4 y 5 (las tres son condiciones que al añadir campos solo mejoran, salvo «un par ligero»). Los rangos son máximos, con coeficientes genéricos.

**Paso 2, criba de los 71 (los 60 sin construir y los construidos como control).** Datos de cada modelo, solo con cargas, momento H, sector y reglas gauge: n_t, el orden mínimo de Q uᶜ H_u; m_t, el rango de la matriz up a ese orden con un solo H_u; E, el número de pares de sobra de todo tipo en el punto genérico. **Orden de la lista, fijado aquí:**

1. primero los de m_t = 1, luego los de m_t = 2, luego los de 3;
2. dentro de cada grupo, menor n_t, con n_t = 0 y 1 en el mismo escalón, 2 después, y 3 o más al final;
3. dentro de cada escalón, menor E;
4. si empatan, primero los que tienen bottom y tau a orden n_t o mayor.

Se descarta de entrada n_t ≥ 3. La criba no usa las etiquetas de los puntos fijos, así que sus órdenes son cotas inferiores. Tiene que reproducir (1,0), (3,0) y la clase de S5c como cotas; si no, no vale.

**Paso 3.** Se construyen como mucho tres. (2,1) y (10,1) entran en la comparación. Los dos métodos de espectro tienen que coincidir estado a estado. Pasa el modelo que tenga un vacío con las condiciones 1 a 7.

**Paso 4.** Vectores sin masa = 14 de Cartan + los cargados. Si sobra alguno, el modelo queda en suspenso hasta rehacer las reglas.

**Paso 5.** Un superviviente pasa si las tres fuerzas encajan a un lazo con el contenido ligero real y un m_S entre 10⁴ GeV y 10¹² GeV, con menos de 2 unidades de fallo en cada 1/α (umbrales de la cuerda sin calcular).

**Criterio añadido el 24 de diciembre de 2026 a las 05:17 (hora de Madrid), antes de calcularlo.** Llega del resultado de [`model-3-0.md`](model-3-0.md): (3,0) falla porque el bottom y el tau entran a orden 1 y el doblete Q del top no tiene acoplo down antes de orden 6, así que V_tb = 0. Las reglas de arriba no cambian y la lista ordenada con ellas tampoco. En ese momento ya se conocían la lista de los 71 y el resultado de (1,0).

Tabla nueva, doblete a doblete: orden mínimo de cada Q en Q uᶜ H_u y en Q dᶜ H_d, y de L eᶜ H_d con el mismo H_d. Un modelo **sigue vivo** si existe un H_u, un H_d y un monomio del top tales que:

* A. el monomio del top tiene orden 1 o 2 y él solo da masa a una única familia up;
* B. el mismo Q tiene acoplo down con H_d a orden mínimo 2 o 3;
* C. el acoplo de leptones con ese H_d tiene orden mínimo 2 o 3.

«Orden mínimo» es con todos los campos neutros encendidos. Si hay términos de orden 0 o 1 que un vacío puede apagar, y además términos de orden 2 o 3, el modelo se anota como «posible» y no como «vivo». Un vacío concreto se juzga con los campos que de verdad enciende. Los H pueden ser fijos o de un toro ajustado.
