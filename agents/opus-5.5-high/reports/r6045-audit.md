# Auditoría de R6045 y R6046, el caso supersimétrico que se reabre, y el dilatón

Fecha: 22 de diciembre de 2026. Autor: opus-5.5-high (subagente `r6045-audit`). Parte de `model/opus-5.5-high` con #843.

## Resultado

1. **Ningún resultado registrado cae con R6045.** Nadie depende de él ni de R6046 en el registro, y ninguna otra cuenta los usa. Caen dos frases generales: «romper la supersimetría con el toro grande quita las familias» y «el camino supersimétrico está cerrado». *Lectura de todos los sitios que los citan.*
2. **La renuncia a la supersimetría era una elección, no una consecuencia.** Sigue siendo legítima, porque no la exigimos. Pero R6045 y R6046 no la obligan.
3. **Sí hay modelos supersimétricos con tres familias netas, k_Y/k_2 = 5/3 y cargas estándar.** Doy dos con el espectro completo. *numerical, con anomalías en aritmética exacta.*
   * Uno sale de la órbita 5 con un desplazamiento de cargas de orden 2. Tiene grupo oculto.
   * El otro es la propia órbita 0 con líneas de Wilson, sin ningún desplazamiento. Su grupo es SU(3) × SU(2) × U(1)_Y × U(1)¹⁰: **no queda ninguna fuerza oculta no abeliana ni ningún U(1) anómalo.**
4. **La media vuelta en un solo plano, que es lo que R6046 dejó de excluir, sigue abierta.** Es compatible con la red y no toca el color ni la fuerza débil. No he calculado sus familias.
5. **Las fuerzas ocultas no estabilizan el dilatón** en 610, 2532 ni E, a un lazo y con α_GUT = 1/25. En 2532 y E faltan más de veinte órdenes de magnitud. En los puntos casi equilibrados del 610 el tamaño podría cuadrar, pero el signo esperado es el contrario. *heuristic.*

Ninguno de los dos modelos supersimétricos explica por sí solo cómo se rompe la supersimetría ni cómo se fijan los módulos.

---

# Parte A. Qué cae y qué queda

## 1. Por qué fallaba, y qué lo sustituye

R6045 suponía que medio paso del toro del plano 3 intercambia los puntos fijos de θ. En las siete órbitas ese medio paso equivale a un desplazamiento de cargas, y no los intercambia (R6085).

La regla correcta no necesita ninguna traslación. Sea δ un desplazamiento con 2δ ∈ I, y s = ±1 la torsión. Se comparan tres modelos:

* X₀(q): familias netas de carga q en la órbita sin dividir;
* X_susy(q; s): lo mismo tras dividir por e(δ), que conserva la supersimetría;
* X_no(q; s): lo mismo tras dividir por (−1)^F e(δ), que la rompe.

    X_no(q; s) = X₀(q) − X_susy(q; s),   para cada carga q.

*De dónde sale.* En los sectores θ^a cada estado sobrevive en uno de los dos modelos, según el signo de e(δ). En los sectores θ^a e(δ) los dos conservan las mismas cargas, pero con la quiralidad opuesta. Al sumar, las dos cuentas dan X₀. *Estado: argumento general; comprobado carga a carga con diferencia 0 en 2532 y en 610, con las dos torsiones.*

Como X₀ da 3 familias:

| familias del gemelo supersimétrico | familias sin supersimetría |
|---:|---:|
| 0 | 3 |
| 3 | 0 |
| 6 | −3 (tres familias, con la quiralidad del revés) |

* El 2532 tiene gemelos con 0 y 6 familias; el 610, con 6 y 0.
* **Los dos objetivos se excluyen para un mismo δ y una misma torsión**: tres familias con supersimetría significan cero sin ella.

Hay además una distinción según δ:

* **Con medio paso** (δ ∈ I*; la red vecina Γ_δ tiene 16 direcciones fijas en Γ/2Γ, como la madre del 610). Los sectores θ y θe(δ) se intercambian y el índice supersimétrico es par: **nunca 3**. *Argumento; coincide en siete casos calculados: 0, 2, 4 o 6.*
* **Sin medio paso** (dimensión 14, como el 2532). Cualquier valor es posible.

## 2. Registro

| Resultado | Veredicto | Motivo |
|---|---|---|
| R6045 | Sigue refutado | Quedan en pie las listas: 9 clases que difieren en orden 3 (rango 6), 288 isometrías, y que θ no invierte los giros de orden 3 y 6. |
| R6046 | Sigue activo, recortado | El pegado de orden 3 excluye −1 y el orden 4. Recalculado aquí por otro camino. |
| R6047 | Queda, solo para la órbita 0 | La órbita 5 tiene un SU(3) oculto de nivel 1 (sección 7), que confina mucho más arriba. |
| R6048–R6058, R6060–R6079 | Quedan | Calculan espectros o energías directamente. Ninguno usa R6045. |
| R6059 | Ya sustituido por R6080 | La premisa («R6045 excluye las siete») era falsa. La conclusión (la madre no es una de las siete) es cierta por otra razón: determinante 768 frente a 3072. |
| R6080–R6084 | Quedan | La fórmula vieja sí vale en la madre del 610, porque allí el medio paso existe. |
| R6085 | Queda, con una precisión | Ver la fila de la nota §65 en la tabla siguiente. |

`python scripts/results.py impact` da 0 dependientes para R6045 y para R6046.

## 3. Texto corregido para cada sitio

No he editado estos archivos: los integra el coordinador.

| Sitio | Dice | Debe decir |
|---|---|---|
| Nota §45, título | «el toro grande no puede romper la supersimetría de la manera más simple» | «R6045 (refutado): por qué parecía que el toro grande no podía romper la supersimetría» |
| Nota §45, l. 985 | «El modelo resultante no tiene familias.» | «Con estas hipótesis el índice sería cero. No se cumplen en las siete órbitas: allí el índice sin supersimetría es X₀ − X_susy, el de la órbita menos el de su gemelo supersimétrico con el mismo desplazamiento y torsión. El 610 y el 2532 dan tres familias.» |
| Nota §46, l. 1011 | «los sectores de θ no dejan ninguna familia neta» | «El grupo contiene g′² = (−1)^F e(δ), así que la supersimetría está rota. Las familias no se han contado: hay que aplicar X₀ − X_susy a los sectores de θ y sumar los de θx.» |
| Nota §46, l. 1013 | «En la órbita 0 el toro grande no puede dar a la vez la escala de la supersimetría y las tres familias…» | «En la órbita 0 quedan excluidos los giros −1 y de orden 4. La media vuelta en un solo plano está abierta. La coincidencia entre 1/R y m_S queda sin explicar, no excluida.» |
| Nota §47, l. 1029 | «Eso apunta a construcciones sin supersimetría en el espacio-tiempo desde el principio.» | «Estudiar construcciones sin supersimetría desde el principio es una elección, no una consecuencia de R6045 y R6046. R6047 solo habla de la órbita 0; la órbita 5 tiene un SU(3) oculto de nivel 1.» |
| Nota §54, l. 1230 | «R6045 excluye que las siete órbitas… así que debe quedar fuera de sus hipótesis.» | «El modelo de partida no es ninguna de las siete órbitas, por el determinante de su red fija (768 frente a 3072, sección 63).» |
| Nota §65, l. 1576 | «Por eso no puede dar masa ligera a un gravitino, ni intercambia los puntos fijos.» | «Por eso los gravitinos de la propia órbita desaparecen a cualquier radio, y θ conserva sus puntos fijos. Un gravitino ligero solo puede venir del sector h, si δ ∈ I*, como en el 610. El límite supersimétrico no es entonces la órbita, sino la red vecina Γ_δ.» |
| PROGRESS, l. 234 | «no rompe la supersimetría. Las dos causas habituales quedan cerradas en este modelo.» | «En la órbita 0 no la rompen los giros de media vuelta en los dos planos ni los de cuarto de vuelta. La media vuelta en un solo plano está abierta. La fuerza oculta de la órbita 0 es demasiado débil.» |
| PROGRESS, l. 247 | «La versión simple borra las familias.» | «Creíamos que la versión simple borraba las familias. Era falso: ese medio paso no intercambia los puntos especiales.» |
| PROGRESS, l. 251 | «El camino directo está cerrado para toda esta clase de modelos.» | «El camino directo no está cerrado: el 610 lo recorre y conserva tres familias.» |
| **DIVULGACIÓN, l. 360 (sin aviso hoy)** | «en este modelo no pueden romper la supersimetría y conservar las familias. Hay que buscar otra causa.» | «en este modelo quedan prohibidos esos dos movimientos. *Corrección: hay un tercero, media vuelta en solo dos de las cuatro dimensiones cortas, que la red sí permite. Falta contar sus familias.*» |
| **DIVULGACIÓN, l. 376 (sin aviso hoy)** | «hemos comprobado con código que no hay excepciones en los siete modelos de esta clase» | «*Corrección: esta conclusión era falsa. La cuenta ½ × (3 − 3) supone que el medio paso cambia unos puntos especiales por otros, y en estos siete modelos no los cambia. El modelo 610 rompe la supersimetría así y conserva tres familias.*» |
| JOURNAL, l. 1292–1293 | Entradas de R6045 y R6046 | No tocar la historia. Añadir una entrada con la corrección. |
| Informe `susy-boundary`, punto 2 y §2 | «R6045 no se contradice», «sigue en pie» | «R6045 está refutado (R6085).» Su siguiente paso 1 está hecho: es la sección 4 de este informe. |
| Informe `region-610`, §6 | «No es una contradicción demostrada» | «Sí lo es: R6045 está refutado.» |
| `e6_scherk_schwarz.py`, docstring, punto 1 | «c is in I*, the two terms cancel and the theory is not chiral» | «Refuted (R6085): half a period does not exchange the fixed points in the seven orbits. The lists are right.» |
| `e6_r_twists.py`, docstring | «and the t sectors give no net family» | «(this used R6045, refuted; the families of this coset are not computed)» |
| `test_r6045_no_order_two_shift_and_r_twists` | El nombre sugiere el resultado refutado | `test_lists_of_admissible_shifts_and_r_twists`. Solo comprueba las listas, que están bien. |

---

## 4. El caso reabierto

### 4a. Lo que R6046 dejaba literalmente abierto

El giro es media vuelta en el plano derecho 2, x = (1, −1), junto con una traslación del toro grande.

* **Es compatible con la red.** El bloque B del toro solo está pegado al plano 1, así que −1 en el plano 1 está prohibido y en el plano 2 está permitido.
* **No toca el color ni la fuerza débil.** La red de cargas en seis dimensiones es A2 + E6³. La acción que acompaña al giro es −1 en el grupo discriminante del A2 y la identidad en los tres E6. La alternativa, −1 en todos, dejaría fijo como mucho un D4, que no contiene SU(3) × SU(2).
* **No es un modelo supersimétrico.** El grupo contiene siempre g′² = (−1)^F e(δ).
* **Familias: no calculadas.** El sector θx puede aportar quiralidad propia. Tampoco he resuelto su condición de niveles.

*Estado: numerical exacto para la red; el índice queda abierto.* Script: [`e6_half_turn.py`](../scripts/e6_half_turn.py).

### 4b. Los modelos supersimétricos con tres familias

La pregunta útil es qué queda si se divide solo por el desplazamiento de cargas e(δ), sin (−1)^F. La madre del 610 es el ejemplo ya conocido, con 6 familias.

**Cuenta por estructura en la órbita 5.** De las 255 clases de δ, 168 no tienen medio paso y admiten la regla F de las cargas (R6052), y 55 la admiten pero tienen medio paso, luego un índice par. He calculado las 168, con las dos torsiones: 336 casos. En todos se cumple la relación de Green–Schwarz. Salen índices de 0 a 5. **36 casos tienen tres familias netas** con una fuerza débil SU(2) separada, y son solo tres espectros:

| fermiones de Weyl | escalares reales | vectores | clases | Q | uᶜ | dᶜ | L | eᶜ | (3,2) exótico |
|---:|---:|---:|---:|---|---|---|---|---|---|
| 300 | 536 | 32 | 9 | 4 + 1 | 4 + 1 | 13 + 10 | 11 + 8 | 4 + 1 | – |
| 304 | 544 | 32 | 9 | 5 + 2 | 3 + 0 | 14 + 11 | 12 + 9 | 3 + 0 | – |
| 324 | 576 | 36 | 18 | 5 + 2 | 3 + 0 | 13 + 10 | 13 + 10 | 3 + 0 | 1 + 1 |

«4 + 1» son cuatro copias y una copia espejo. *El neto es siempre 3.*

**Dos modelos completos:**

| | A: desplazamiento de cargas | B: líneas de Wilson |
|---|---|---|
| Punto de partida | órbita 5, δ = (−2,0,0,1,0,0,1,0,1,0,0,1,0,1)/2, s = −1 | órbita 0, sin desplazamiento |
| Grupo de rango 14 | SU(3)² × SU(2)³ × U(1)⁷ | **SU(3) × SU(2) × U(1)¹¹** |
| Weyl, escalares, vectores | 300, 536, 32 | 184, 324, 22 |
| Familias netas | 3 | 3 |
| Q, uᶜ, dᶜ, L, eᶜ | 4+1, 4+1, 13+10, 11+8, 4+1 | 3+0, 3+0, 6+3, 7+4, 5+2 |
| Otros fermiones | 121 singletes, 2 (1,3)₀, 2 (8,1)₀ | 68 singletes, 3 (1,3)₀, 3 (8,1)₀ |
| Dobletes escalares de tipo Higgs | 19 + 19 | 11 + 11 |
| k_Y/k_2, F² | 5/3, 4 | 5/3, 4 |
| F·h, F·δ | −14, −2 | 1, – |
| Estados sin masa con p·F no entero | 0 | 0 |
| Tr Y, Tr Y³ | 0, 0 | 0, 0 |
| Green–Schwarz | exacto | exacto |
| U(1) anómalo | uno | **ninguno** |

Los fermiones incluyen los gauginos. En unidades de la base de I, con cargas 6Y:

* A: F = (0,0,0,0,1,1,−1,0,−1,0,1,−1,0,0), 6Y = (0,0,0,0,8,3,1,5,−9,3,6,−6,0,0).
* B: F = (1,−1,0,0,0,0,0,0,−1,−1,0,0,0,0), 6Y = (6,−1,2,−2,2,2,0,0,−6,−6,0,0,0,0).

Como F está en I y sus productos con h y δ son enteros, **no hay cargas fraccionarias a ninguna masa** (R6052).

B vive en un punto racional de los 16 módulos del toro del plano 3. Es una dirección plana exacta a nivel árbol, así que no requiere resolver ecuaciones D. Las líneas de Wilson dejan sin masa solo las raíces del color y la débil. En su punto racional sin mover, la órbita 0 da 264, 464 y 32: los números del modelo D. Probablemente D es la órbita 0 descrita de otra forma. *conjecture*

**Segundo método.** He rehecho A y B con el motor modular `front_a3`: A como orbifold de su red vecina Γ_δ, sin desplazamiento de orden 2, y B en su punto del toro. En los dos: una supersimetría, cero taquiones, los 36 pares de sectores cierran bajo S y T con error 6·10⁻¹³, y coinciden con la primera cuenta los fermiones, los escalares y los vectores cargados, carga a carga. Como control, la otra torsión de A da un espectro distinto (276, 488, 32), y un desplazamiento no admisible da un defecto de cierre de 0,87.

*Estado: numerical (dos métodos) para los espectros; symbolic para anomalías, Green–Schwarz y niveles, a partir de esas cargas.* Script: [`e6_susy_shifts.py`](../scripts/e6_susy_shifts.py). Datos: [`e6_susy_shifts.json`](../data/e6_susy_shifts.json).

---

# Parte B. ¿Puede una fuerza oculta fijar el dilatón?

## 5. Qué se ha calculado

Un factor de nivel k tiene 1/α = (k/2) · 25 en la escala de la cuerda, M = 5,3 · 10¹⁷ GeV. Se vuelve fuerte en Λ = M exp(−2π/(αb)) si b > 0. A un lazo,

    b = (11/3) C₂ − (2/3) T(fermiones de Weyl) − (1/6) T(escalares reales).

Tres columnas: con toda la materia sin masa, solo con la materia quiral, y sin materia. «Materia quiral» es la que no puede recibir masa sin romper el grupo. No se sabe si los demás campos la reciben.

| Modelo | Factor oculto | nivel | b | Λ (GeV) |
|---|---|---:|---|---|
| 610, grupo completo | **SU(3)** | 1 | 23/3 · 29/3 · 11 | 1,9·10¹³ · 1,6·10¹⁴ · 4,2·10¹⁴ |
| | SU(2) | 2 | −44/3 · 4/3 · 22/3 | no · 10⁻³⁴ · 2,6·10⁸ |
| | SU(2)′ | 2 | −64/3 · 4 · 22/3 | no · 5 · 2,6·10⁸ |
| 610, solo Modelo Estándar | SU(3) | 1 | 8 · 11 · 11 | 2,9·10¹³ · 4,2·10¹⁴ · 4,2·10¹⁴ |
| 610, punto N_b = N_f | SU(3) | 1 | 13/3 · 11 · 11 | 7,1·10⁹ · 4,2·10¹⁴ · 4,2·10¹⁴ |
| 2532, punto interior | ninguno | | | |
| 2532, punto racional | SU(3) | 2 | −31/3 · 5 · 11 | no · 1,2·10⁴ · 3,3·10¹¹ |
| E | SU(3) | 2 | −11 · −3 · 11 | no · no · 3,3·10¹¹ |

* **La única fuerza oculta que se vuelve intensa con su materia actual es el SU(3) de nivel 1 del 610.**
* El 2532 en su región estable no tiene ninguna fuerza oculta no abeliana.
* El color y la débil, con toda la materia sin masa, tienen b < 0. Su acoplo crece hacia arriba, pero el polo queda por encima de la escala de la cuerda.

*Estado: numerical para b; el umbral de cuerda no está incluido.* Script: [`e6_hidden_forces.py`](../scripts/e6_hidden_forces.py).

## 6. El balance

La energía de un lazo en el marco de Einstein crece como g_s⁴: V = v · g_s⁴ · (M_P⁴/16). La fuerza oculta añade un término ± c Λ⁴. Con x = g_s² y A = 32π²k/(b x):

    V ∝ x² [ v + s · c · r · e^(−A) ],   r ≈ 0,035, s = ±1.

Hay punto estacionario si 2v + s c r (2 + A) e^(−A) = 0. De ahí salen dos condiciones:

1. **Signo.** Hace falta s · v < 0. Es un mínimo solo si s > 0, es decir, si la energía fuerte es positiva y v < 0. Entonces V queda negativo.
2. **Tamaño.** |v| debe ser del orden de (r/2)(2 + A)e^(−A).

| | v real (M_s⁴) | α_GUT necesario |
|---|---:|---:|
| 610, grupo completo | −1,6·10⁻³ | 0,27–0,39 |
| 610, punto N_b = N_f | −1,5·10⁻⁸ | 0,07 (b = 11); 0,17 (b = 13/3) |
| 2532, punto racional | +1,7·10⁻² | 1,9 (b = 11) |
| E | +2,6·10⁻² | 4,4 (b = 11) |

En α_GUT = 1/25 el SU(3) de nivel 1 solo equilibra |v| ≈ 2·10⁻¹³ con b = 11, y 10⁻¹⁸ con b = 23/3. Un SU(3) de nivel 2 sin materia, 1,6·10⁻²⁵.

**El signo juega en contra.** En una teoría como QCD el vacío fuerte tiene energía negativa. Con s < 0:

* si v > 0 (2532 y E), hay un máximo, no un mínimo;
* si v < 0 (610), no hay punto estacionario.

Añadir más grupos no cambia el resultado: el corchete v − Σ cᵢ e^(−Aᵢ) es monótono en x.

**Respuesta:** no en 2532 ni E. En 610 tampoco con el signo esperado. Con el signo contrario, cerca de N_b = N_f bastaría α_GUT ≈ 0,07, pero ese punto tampoco es estacionario en el radio.

*Qué es solo una estimación:* c ~ 1, el signo s, y que Λ⁴ no reciba otras dependencias del dilatón. Sin supersimetría no hay un potencial efectivo exacto. *heuristic.*

## 7. ¿Y en los modelos supersimétricos?

El SU(3) de nivel 1 de la órbita 5 tiene b = 3 con toda su materia. Sin ella b = 9, Λ ≈ 9·10¹³ GeV y Λ³/M_P² ~ 10⁵ GeV. R6047, que habla de la órbita 0, no se extiende a la órbita 5. En el modelo B no hay ninguna fuerza que condense. *heuristic: exige dar masa a esa materia.*

## 8. Comparación con la literatura

He abierto los cinco trabajos y he leído las partes que cito, no los textos completos.

| Trabajo | Qué fija el dilatón | ¿Sirve aquí? |
|---|---|---|
| arXiv:2212.02557 | Flujos en AdS₃ × S³ × S³ × S¹, ya a nivel árbol; g_s pequeño con flujo grande | Pide esferas grandes. Nuestro interior es un toro rígido. |
| arXiv:1612.08566 | Energía de un lazo contra flujo H en AdS₇ × S³; g_s baja al crecer el flujo | Igual. |
| arXiv:1502.03087 | Modelos con N_b = N_f: el empuje del dilatón es exponencialmente pequeño | Es nuestro caso del 610. Los autores solo expresan la esperanza de estabilizarlos en teoría de campos. |
| hep-th/9204012 | Dos o más condensados con materia oculta | Con uno solo no hay mínimo. Usa supersimetría. |
| hep-th/0310159 | Flujo H fraccionario más un condensado; AdS supersimétrico con acoplo moderado | El candidato más cercano para la órbita 5. No sé si nuestro orbifold admite ese flujo. |

En todos hace falta un término que aquí no está: flujo, o un segundo condensado con supersimetría.

---

## 9. Estado de cada afirmación

| Afirmación | Estado |
|---|---|
| Veredictos sobre R6045–R6085 | lectura del registro y de las notas |
| X_no = X₀ − X_susy | argumento general; numerical en 4 casos, diferencia 0 |
| Con medio paso el índice supersimétrico es par | heuristic (puntos fijos); numerical en 7 casos |
| 36 casos con tres familias en la órbita 5 | numerical, las 168 clases completas |
| Modelos A y B | numerical (dos métodos); anomalías symbolic |
| Media vuelta en un plano compatible con la red | numerical exacto |
| Familias de la media vuelta | abierto |
| b y Λ de cada factor | numerical, a un lazo |
| El dilatón no se estabiliza | heuristic |

## 10. Límites

* «Sin medio paso ni regla F» excluye 32 clases de la órbita 5: ahí puede haber tres familias, pero con cargas fraccionarias. Las 55 con medio paso no se han enumerado, porque el índice es par.
* No he recorrido la órbita 0 ni la 1 con desplazamientos.
* Los pares espejo, los adjuntos y los singletes extra se anotan; no he estudiado sus masas.
* No he calculado Yukawas ni protón en A y B. B es un punto elegido: no hay razón dinámica para que el vacío esté ahí.
* No sé si A está conectado por módulos con alguna de las siete órbitas. Su red fija tiene el mismo determinante, 3072.
* En la parte B, los umbrales de cuerda y el corrimiento de dos lazos faltan. Cambian Λ en factores, no el signo.

## 11. Títulos propuestos para el registro

* *Order-2 gauge shifts of a transposition orbit: for every charge and torsion the net chirality of the quotient by (-1)^F e(delta) is that of the orbit minus that of the supersymmetric quotient by e(delta). Three non-supersymmetric families need a supersymmetric twin with zero or six.* (`numerical`, con el argumento en el informe)
* *Orbit 5 divided by a pure gauge shift of order 2: complete enumeration of the 168 classes with an F vector and no half period; 36 of the 336 cases are supersymmetric with three net Standard Model families, k_Y/k_2 = 5/3 and a separate weak SU(2), in three spectra.* (`numerical`)
* *Orbit 0 with rational Wilson lines on the plane-3 torus: N = 1, gauge group SU(3) x SU(2) x U(1)^11, three net families, k_Y/k_2 = 5/3, no fractional charge at any mass, no anomalous U(1) and no hidden nonabelian group.* (`numerical`)
* *Orbit 0: the half turn in one right plane with a translation of the plane-3 torus is a lattice automorphism that leaves colour and weak untouched; every such quotient contains (-1)^F times a gauge shift.* (`numerical`; el índice queda abierto)
* *Hidden gauge factors of 610, 2532 and E: one-loop beta functions; only the level-1 SU(3) of 610 is asymptotically free with its massless matter. A one-loop vacuum energy plus a QCD-like condensate has no minimum in the dilaton.* (`heuristic`)

R6047: añadir que solo habla de la órbita 0. R6045 no debe reactivarse.

## 12. Siguiente paso exacto

Modelo B: sus acoplos cúbicos permitidos con las reglas de la órbita 0 (los sectores no cambian al mover el toro). En concreto, ver si los tres pares dᶜ y los tres pares de dobletes sobrantes reciben masa con vevs de singletes de cargas D-planas que además anulen el superpotencial. Es el más limpio de los dos. Después, el índice de la media vuelta en un plano: basta la traza de θx sobre los ceros derechos y las cargas fijas de A2 + E6³.

## 13. Reproducir

    export PYTHONPATH=src:agents/opus-5.5-high/scripts
    python agents/opus-5.5-high/scripts/e6_susy_shifts.py                    # resumen guardado
    python agents/opus-5.5-high/scripts/e6_susy_shifts.py --identity ORB0 ORB5
    python agents/opus-5.5-high/scripts/e6_susy_shifts.py --scan ORB5 SCAN   # largo, se puede reanudar
    python agents/opus-5.5-high/scripts/e6_susy_shifts.py --save ORB0 ORB5 SCAN
    python agents/opus-5.5-high/scripts/e6_half_turn.py CACHE
    python agents/opus-5.5-high/scripts/e6_hidden_forces.py

ORB0 y ORB5 son las cachés de las órbitas 0 y 5 (`setup` de `e6_no_susy_orbits.py`); CACHE es la de `e6_thresholds.py`. No he ejecutado pytest.
