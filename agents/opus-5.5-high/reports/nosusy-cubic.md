# Sin supersimetría los acoplos cúbicos no son obligatorios, y solo un giro los prohíbe por sí mismo

> **Nota (integración 38, 28 de diciembre de 2026).** R9071 corregido: las segundas derivadas son +0,561 y −0,116 (R9091). Sigue siendo una silla.

> **Nota (integración 37, 28 de diciembre de 2026).** Registrado como R9060 a R9071. Repetida la prueba dirigida: pasa, 6 de 6. R6103 y R6062 llevan ahora el matiz de la sección 2. El 2532 se registra como «no es un vacío»; el modelo queda apartado, porque el final de su caída no se conoce (R6106).

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9060 a R9079, solo propuestas. Continúa [origin-11.md](origin-11.md) y [cubics-2532.md](cubics-2532.md). Un autor, sin revisar.

**Palabras.** Un *cúbico* es un término φ₁φ₂φ₃ en la energía de tres escalares sin masa. Es impar, así que siempre hay una dirección en la que la energía baja: el punto no es un vacío. *Nivel árbol* es el orden más bajo; *un lazo*, la primera corrección cuántica. Un *gravitino* es la partícula que acompaña a la supersimetría. h es el elemento que la rompe: signo menos a los fermiones y un desplazamiento en las cargas. Un *sector* es una clase de cuerdas cerradas salvo un giro. M_s es la escala de cuerda.

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumbaría** | **¿Buscado?** |
|---|---|---|---|
| Cuerda heterótica, orden más bajo, giros que conmutan | si los sectores de tres escalares conservan juntos un gravitino, su cúbico es **cero** | un cúbico no nulo de ese tipo | Sí: 498 + 9496 + 9432 + 1272 cúbicos permitidos y no nulos o sin decidir. Ninguno es de ese tipo. Los 22 que sí lo son valen cero por otra cuenta |
| Lo mismo, sin supersimetría | **los cúbicos no son obligatorios** | – | El contraejemplo es a la idea contraria, y está construido: 11 espectros en D = 4, 9 de ellos quirales |
| h es solo el signo de los fermiones más cargas; el lado izquierdo es **cualquiera** | el lado derecho prohíbe los taquiones girados solo con grupos de giros de orden ≤ 2 en D = 6 y ≤ 4 en D = 4; en D = 8, nunca | otro grupo | Es demostración. Además, 262 giros comprobados |
| Lo mismo, y que tampoco pueda haber escalares sin masa en los sectores malos | para D ≥ 4 queda **un solo caso: D = 4 y el giro de orden 3 en los tres planos** | otro caso | Es demostración |
| 610, 607 y 2532 | el punto racional **no es un vacío**; en un punto genérico de la región sin taquiones no hay cúbicos | un escalar sin masa de un sector malo en un punto genérico | Sí. En 610 y 2532, espectro exacto; en 607, tabla de clases |

**D no se impone:** en la tercera y la cuarta fila es la variable. Pero son **cotas por arriba**. En D = 2 hay más casos, así que no seleccionan cuatro dimensiones.

## Resultado

1. **La línea sin supersimetría no está muerta por los cúbicos.** La pregunta de origin-11, «¿obliga la falta de supersimetría, con dos planos o más, a tener acoplos cúbicos?», tiene respuesta: **no**.
2. **Hay una razón simple.** Un cúbico solo puede ser distinto de cero si los tres campos, juntos, no conservan ningún gravitino. En 610, 607 y 2532 eso exige un escalar de un sector «malo». Esos escalares solo pierden la masa en lugares especiales, y el punto racional es uno.
3. **Los puntos racionales de 610, 607 y 2532, y la cuerda b, no son vacíos.** Tampoco hay un vacío desplazado cerca al que caer.
4. **Hay una clase en la que no hace falta suerte.** Con el giro de orden 3 en los tres planos, el lado derecho solo prohíbe los taquiones girados y los escalares malos, sea cual sea el resto de la cuerda. En ella el potencial de árbol es el de una cuerda con supersimetría.
5. **No es un vacío completo.** A un lazo la energía es positiva, unas 0,2 M_s⁴, y nada fija el dilatón. Las masas a un lazo de los escalares no están calculadas.

## 1. El recuento en los tres modelos

Las reglas son las exactas: 14 cargas, sector, momento derecho y momento H.

| | cúbicos permitidos | con un campo malo H | con un módulo del toro | con color | los tres neutros |
|---|---:|---:|---:|---:|---:|
| 610, punto racional | 9496 | 9496 | 456 | 6120 | 1492 |
| 607, punto racional | 9432 | 9432 | 456 | – | – |
| 2532, punto racional | 1272 | 1272 | 168 | 1080 | 48 |
| 610, región, dos puntos | **0** | 0 | 0 | 0 | 0 |
| 2532, región, 226 fermiones | 22, todos nulos | 0 | 12 | 0 | 22 |
| 2532, región, genérico | **0** | 0 | 0 | 0 | 0 |

*Numérico, exacto sobre la lista de estados.* Cuento componentes, no multipletes. H son los escalares de h, θ²h y θ⁴h. «Neutro» es neutro bajo el Modelo Estándar. En 607 no he calculado las dos últimas columnas: tiene cargas eléctricas fraccionarias, así que no hay una lectura con el Modelo Estándar.

**¿Son de verdad distintos de cero?**

| clase | valor | estado |
|---|---|---|
| módulo del toro · H · H conjugado (610, 607, 2532) | producto de momentos, exacto (R6060) | *symbolic*; basta para que no sea un vacío |
| los otros, con campos girados | la misma fórmula que en el modelo E, donde ninguno se anuló (R6086) | no recalculado aquí |
| los 498 de la cuerda b | **todos no nulos, λ² = 1/3 cada uno** | *symbolic* |

En la cuerda b el lado derecho es una red. El producto de tres ondas planas nunca se anula, y la supercarga aporta un único término, con coeficiente 1/√3. No hay nada con qué cancelar. La unidad es la de R6060: V₃ = (4/α′) Σ λ φ₁φ₂φ₃ + c.c., con campos de norma 1.

En 610 y 607, otra regla necesaria anula 906 y 876 de los permitidos. No cambia nada: quedan los de los módulos.

## 2. ¿Es obligatorio?

**La regla.** A nivel árbol la superficie de la cuerda es una esfera, sin asas. La amplitud de unos campos solo conoce el grupo que generan sus sectores. Si ese grupo conserva un gravitino, el potencial de esos campos es el de una teoría con supersimetría: |∂W|² + D²/2. Con todos los campos sin masa empieza en grado 4. **El cúbico es cero.** *Symbolic.* El argumento ya estaba en `cubics-2532` para un modelo. Aquí sirve de criterio general.

**Prueba independiente.** En la cuerda b los sectores son ternas (s₁, s₂, s₃) módulo 3. Las que conservan un gravitino cumplen s₁ ± s₂ ± s₃ = 0. La regla predice que ninguno de los 498 cúbicos está dentro de una de esas cuatro familias. El programa que los contó no sabía nada de esto. **Resultado: 0 de 498.** 232 de sus 720 escalares están en sectores que no conservan ninguno. En la cuerda a, supersimétrica, son 0.

**La consecuencia para 610, 607 y 2532.** ⟨θ⟩ conserva un gravitino y ⟨θh⟩ conserva otro. Un trío que no cabe en ninguno de los dos grupos tiene que llevar un campo de h, θ²h o θ⁴h.

* La masa de esos campos es α′m² = 2(p_R² − t), con t = 1 o 1/3. En los 3234 vectores sin masa del 610 y el 607, la parte de p_R que se mueve con el toro **nunca es cero**.
* Por eso en un punto genérico ninguno queda sin masa.
* Si además su parte izquierda móvil no es cero, el punto donde pierde la masa es un muro de taquiones.

**Matiz para R6103.** 254 de los 1614 vectores del 610 (y 252 de los 1620 del 607) tienen parte izquierda móvil cero. Su masa solo puede subir. Podrían ser ligeros en lugares delgados del *interior* de la región, y ahí el argumento no vale. «En ningún punto de la región» debe leerse «en ningún punto donde no haya un H sin masa», que son casi todos.

## 3. Cuerdas sin supersimetría y sin cúbicos

**Primera.** SO(16) × SO(16), la cuerda conocida sin supersimetría en D = 10, sobre el toro SU(3)³. D = 4, 0 taquiones, 1452 escalares, **0 cúbicos**. No es quiral.

**Las siguientes.** La misma, dividida por un giro de orden 3 solo en el lado derecho, con desplazamiento de cargas:

| raíces | escalares | fermiones | N_b − N_f | exceso de una mano | taquiones | cúbicos |
|---:|---:|---:|---:|---:|---:|---:|
| 98 | 716 | 2112 | −1152 | 904 | 0 | 0 |
| 92 | 760 | 2048 | −1056 | 860 | 0 | 0 |
| 164 | 1068 | 2440 | −996 | 984 | 0 | 0 |
| 176 | 1308 | 2560 | −852 | 960 | 0 | 0 |

Son 4 de las 10 filas distintas que salieron en 334 construcciones; ninguna tiene taquiones ni cúbicos. Una de las 10 no es quiral. Los desplazamientos se tomaron al azar de una lista finita, solo para no repetir a mano. En las ocho filas de la segunda tanda, la relación de anomalías de Green y Schwarz se cumple. El giro solo derecho deja el toro sin módulos. *Numérico, con enteros exactos.*

**Qué quita los cúbicos.** No es una simetría discreta añadida ni el número de planos. Es que **todos los escalares sin masa vean la misma supersimetría**, aunque los fermiones y los estados pesados no la tengan. En letras: que haya una elección de nueve signos que haga positivas todas las palabras. En la cuerda a la cumplen 160 de 160. En la b, 60 de 210 como mucho.

**Consecuencia más fuerte que «sin cúbicos».** Si todos los escalares sin masa son pares bajo h, los pesados impares solo aparecen por parejas. Entonces el potencial de árbol es el heredado en todos los órdenes. El cuártico es ≥ 0, y las direcciones planas con F = D = 0 y W = 0 siguen planas hasta que algún estado impar se hace ligero. *Symbolic.*

### El único giro que lo garantiza

Un giro se describe con el ángulo de cada plano interno, doblado a a_i entre 0 y ½ de vuelta. Hay (10 − D)/2 planos. Los dos estados derechos más bajos tienen energía

    E₁ = −½ + (suma de a)/2        E₂ = E₁ + ½ − (el mayor a)

y con h dentro del grupo aparecen los dos. No hay taquión, sea lo que sea el lado izquierdo, si la suma de los a es ≥ 1 en todos los sectores girados.

**Demostración de la cota.** Al recorrer un grupo de N giros que conmutan, el promedio de cada a es ≤ ¼. La suma sobre los N − 1 giros no triviales es entonces ≤ kN/4, con k el número de planos, y tiene que ser ≥ N − 1.

| D | planos k | N permitidos | giros |
|---|---:|---|---|
| 8 | 1 | ninguno | – |
| 6 | 2 | 2 | ½, ½ |
| 4 | 3 | 2, 3, 4 | (½,½,0), (⅓,⅓,⅓), (¼,¼,½) |
| 2 | 4 | sin límite | muchos |

**Lo estricto.** Para que tampoco haya escalares *sin masa* en el sector malo hace falta E₂ > 0. Con un ángulo de ½ sale E₂ = 0. Para D ≥ 4 queda solo **D = 4 con (⅓, ⅓, ⅓)**: E₁ = 0 y E₂ = 1/6. *Symbolic.*

* **Orden 3 y dimensión.** E₁ = −½ + k/6: vale −1/3 en D = 8, −1/6 en D = 6, **0 en D = 4** y +1/6 en D = 2. D = 4 es la mayor dimensión donde este giro no deja taquiones por sí mismo, y justo ahí sus escalares girados quedan sin masa.
* **Familias.** Es el giro cuya materia sale de tres en tres. En el caso simétrico, si uno de los planos no tiene línea de Wilson, sus tres puntos fijos son iguales. Los fermiones quirales sin girar también vienen en ternas, una por plano. Todo exceso quiral es múltiplo de 3. *Symbolic; no usa la supersimetría.*

**Lo que no digo.** No es una selección de D = 4 ni de tres familias. Es una cota para una clase, con h puro impuesto. Otras cuerdas se salvan de los taquiones por el lado izquierdo: el 2532 y las de D = 8 de `origin-11` son ejemplos. Pero es la primera condición de esta línea que junta «sin taquiones», «sin cúbicos», «como mucho D = 4» y «de tres en tres» en un mismo giro.

**Antecedentes, leídos.** Blaszczyk, Groot Nibbelink, Loukas y Ramos-Sánchez, [arXiv:1407.6362](https://arxiv.org/abs/1407.6362), dan la energía E₁ (su ecuación 28) y la tabla de giros con taquiones posibles. En su búsqueda no hay ningún taquión con Z3, Z4 ni Z2 × Z2, justo los grupos de mi cota; con los demás se salva entre el 51 y el 71 %. **Encuentran 128 modelos Z3 con el contenido del Modelo Estándar, tres generaciones y la normalización de SU(5)**, sin supersimetría ni taquiones. Por la regla de arriba, en un toro genérico tampoco tienen cúbicos. Eso último lo deduzco yo; no he reconstruido ninguno. No encontré en ese artículo los cúbicos, la demostración con promedios ni el caso estricto. No he buscado más.

## 4. Qué hacen los cúbicos

**No hay un vacío desplazado al final de la caída.** El punto de partida tiene V = 0. Al bajar, V < 0. A nivel árbol, un punto quieto con dilatón constante necesita V = 0 exacto, por la ecuación del propio dilatón. *Symbolic a este orden.* Puede haber otros puntos con V = 0, como la región del 610, pero están detrás de un muro y no se llega bajando.

| modelo | adónde va la caída |
|---|---|
| 610, 607, 2532 en el punto racional | a un taquión a primer orden; el final no se conoce (`tree-stability`) |
| E | baja a V < 0; final no decidido (`model-e`) |
| cuerda b | por el rayo, a una dimensión más, con 14 taquiones (R8989) |

**¿Puede salvarlo un lazo?** Solo como mínimo local de vida corta. `model-e` da la acción del salto, S ≈ 11,7 c, con masa² = c g²M_s²/16π² y λ² = 1/6. El acoplo se cancela.

* Hace falta S ≈ 400, es decir, c ≈ 35.
* La mayor masa positiva calculada en el 2532 es +25 en sus unidades, que son c ≈ 4 y **S ≈ 50**.
* En la cuerda b λ² es el doble, y S ≈ 5,9 c.

*Heuristic: las masas son de otro punto, no del que cae.*

## 5. El cuártico del 610 en su región

Quitados los cúbicos, el siguiente peligro es −|A|²|B|² entre campos que ven supersimetrías distintas, como en el 2532. Lo he calculado con el mismo programa en el punto que conserva todo el grupo, con m₃/₂ = 0,32 M_s:

| modelo | suma sobre la peor dirección hallada |
|---|---:|
| 2532, seis puntos (R6105) | de −28,5 a −0,6 |
| P, m₃/₂ entre 0,16 y 0,37 M_s (R6118) | negativa, hasta −0,42 |
| **610** | **−0,032** |

En el otro punto guardado del 610 no hay ningún escalar de θ²h con α′m² < 2. Dos direcciones cualesquiera dan −0,004 y +0,011.

Es negativa, pero muy pequeña. Las masas a un lazo ganan mientras el campo no sea del orden de M_s. **El árbol no mata la región del 610; tampoco la salva.** *Numérico; una dirección por par de sectores, elegida con una estimación. Faltan los pares que intercambian escalares de h.*

## 6. Energía a un lazo de las cuerdas sin cúbicos

| cuerda | N_b − N_f | V / M_s⁴ |
|---|---:|---:|
| toro SU(3)³, sin giro | −1968 | +0,586 |
| giro derecho, (1,1,−2,0⁵)/3 | −852 | +0,2321 |
| giro derecho, (1,1,0⁶)/3 y (2,0⁷)/3 | −996 | +0,2133 |
| giro derecho, (1,1,−2,0⁵)/3 y (1,1,−2,1,1,−2,0,0)/3 | −1152 | +0,2477 |

*Numérico.* La invariancia modular se cumple a 10⁻⁶, dos mallas coinciden a 10⁻⁵ y N_b − N_f coincide con el recuento de la red.

**El toro.** En el punto SU(3)³ V es mínima si los tres planos cambian igual. Si se mezclan planos distintos, baja: segunda derivada −0,136 frente a +0,543. **Ese punto es una silla.** Un cociente simétrico conserva esas direcciones, así que hereda el problema. El giro solo derecho las elimina.

## 7. Veredicto

| modelo | veredicto | qué queda en pie |
|---|---|---|
| 610, punto racional | **no es un vacío** | espectro, familias y cargas como punto de partida |
| 610, región | **abierto**: sin cúbicos, cuártico casi nulo; a un lazo solo se conocen sillas (R6058, R6083) | todo lo de la región |
| 607, punto racional | **no es un vacío** | espectro |
| 607, región | **abierto**: sin cúbicos en un punto genérico; sin explorar | – |
| 2532, punto racional | **no es un vacío** | espectro |
| 2532, región | **no es un vacío**, por otras razones: cuártico negativo y color roto a un lazo (R6104, R6124) | reglas de selección |
| cuerda b | **no es un vacío** | su recuento |
| giro derecho de orden 3 | **vacío posible a nivel árbol; abierto a un lazo** | – |

**Entradas del registro afectadas**

* **Se refuerzan.** R8988: los 498 son no nulos. R6062: ahora con razón, y también para el 607. R6103: con el matiz de la sección 2.
* **Se descarta.** La hipótesis abierta de `origin-11`, «sin supersimetría y con dos planos o más siempre hay cúbicos». No tenía número. Sigue abierta en su clase estrecha, tres giros separados, uno por plano, donde el mínimo hallado fue 258.
* **Solo espectro, no vacío.** R6048 a R6051, R6055, R6056, R6063 y R6074; R6053 y R6066 en el valor del punto racional; R8911, R8989 y R8991 en lo que toca a la cuerda b. La mayoría ya lo avisa (R6061, R6086).
* **No cambian.** R6052, R6057, R6058, R6075 a R6084 y R8846 son de la región o valen en todas partes. R6126, R6127, R8848 y R8860 a R8869 son del 2532 en su región: siguen siendo reglas alrededor de un punto que no está quieto.

## Límites

* La regla es de nivel árbol y para giros que conmutan. Con intercambio de planos no la he comprobado.
* La garantía del giro de orden 3 es para los sectores girados. En el sector sin girar los taquiones dependen del lado izquierdo y del toro: ninguno en las cuerdas construidas, ni en un toro grande.
* En 607 la ausencia de H en la región viene de la tabla de clases, con 4 arranques: 3 acaban sin taquiones y con margen.
* Las cuerdas de la sección 3 tienen un U(1) anómalo. Su término a un lazo mueve el punto; no lo he seguido.
* No tienen el grupo del Modelo Estándar: son una prueba de que existen, no candidatas.
* V > 0 empuja al dilatón hacia acoplo débil, como en todos los modelos de la línea.

## Títulos propuestos

| ID | estado | título |
|---|---|---|
| R9060 | symbolic | *Tree-level couplings of scalars whose sectors generate a group with an invariant gravitino are those of a supersymmetric string; in particular their cubic couplings vanish. A non-zero cubic needs three sectors that keep no common gravitino* |
| R9061 | numerical | *Models 610, 607 and 2532 at the rational point have 9496, 9432 and 1272 cubic couplings allowed by the exact rules; every one contains a scalar of h, theta^2 h or theta^4 h* |
| R9062 | numerical | *Every massless scalar of h and theta^2 h of 610 and 607 has a right momentum that the torus moduli move, so none is massless at a generic point and no cubic coupling is left there; for 610 and 607 about one in six can be light on thin loci without a tachyon* |
| R9063 | symbolic | *The 498 cubic couplings of the D = 4 string without supersymmetry of R8988 are all non-zero with lambda^2 = 1/3, and none of their triples keeps a gravitino (upgrades R8988)* |
| R9064 | numerical | *D = 4 heterotic strings without supersymmetry, tachyons or cubic couplings exist: SO(16) x SO(16) on the SU(3)^3 torus and its quotients by a right turn of order 3, chiral and with the Green-Schwarz relation* |
| R9065 | symbolic | *Groups of right-moving turns that leave no tachyon in a turned sector for any left side, with (-1)^F in the group: none in D = 8, order 2 in D = 6, orders 2, 3 and 4 in D = 4* |
| R9066 | symbolic | *If the class removed by supersymmetry must also have no massless scalar, then for D >= 4 only D = 4 with the turn (1/3, 1/3, 1/3) is left* |
| R9067 | symbolic | *If every massless scalar is even under h, the tree potential is that of the supersymmetric parent: quartic terms are non-negative and F = D = W = 0 directions stay flat* |
| R9068 | symbolic | *No static point of the tree potential is reached by descending along a cubic from V = 0: the dilaton equation asks for V = 0* |
| R9069 | numerical | *Model 610 in its region, m_3/2 = 0.32 M_s: the mixed quartic along the worst D-flat pair found is -0.032 g^2, against -0.6 to -28.5 in 2532* |
| R9070 | numerical | *One-loop energy of three chiral strings of R9064: V = +0.2321, +0.2133 and +0.2477 M_s^4* |
| R9071 | numerical | *SO(16) x SO(16) on the SU(3)^3 torus: V = +0.586 M_s^4, a minimum for equal changes of the three planes and a saddle for mixtures of different planes* |

R9072 a R9079 quedan sin usar.

## Siguiente paso exacto

1. **La prueba que decide la clase:** masas a un lazo de los escalares en una cuerda con giro derecho de orden 3, con el U(1) anómalo incluido. Si alguna dirección plana baja sin freno, la clase cae como los 45 espectros Z6-I de `z6i-stability`.
2. **Con el Modelo Estándar:** reconstruir un modelo Z3 de tres familias con desplazamientos exactos, no por sorteo, y comprobar 0 taquiones y 0 cúbicos con `nosusy_letters.py`.
3. **Para el lugar de origen:** ver si «h puro» se puede deducir en vez de imponer. Es la única hipótesis fuerte de R9065 y R9066.

## Cómo repetirlo

Ejecuté `scripts/nosusy_test.py` con `-o addopts=` (6 de 6) y `ruff`. Ningún otro test.

| programa | qué hace | tiempo |
|---|---|---|
| `nosusy_count.py CACHE [ESTADOS607]` | sección 1; datos en `nosusy_count.json` | 1 min, más 7 para los estados del 607 |
| `nosusy_region.py ORB5` | vectores H del 610 y el 607, márgenes de la región | 5 min |
| `nosusy_letters.py [SEGUNDOS]` | cuerda b y cuerdas sin cúbicos | 2 min |
| `nosusy_right.py` | tabla de giros | 1 s |
| `nosusy_torus.py`, `nosusy_z3.py` | energías a un lazo | 1 min |
| `nosusy_quartic.py ORB5` | cuártico del 610; salida en `nosusy_quartic_610.txt` | 6 min |

**Líneas para el mapa.** 610, región — **abierto**: sin cúbicos, cuártico casi nulo. 607 — **apartado**: punto racional inestable y cargas fraccionarias. 2532 — **descartado** como vacío: cuártico y color. Cuerda b — **descartada**: 498 cúbicos no nulos. «Sin supersimetría siempre hay cúbicos» — **descartado**: hay contraejemplos. Giro de orden 3 con SO(16) × SO(16) — **vivo**: estable a nivel árbol; faltan las masas a un lazo.
