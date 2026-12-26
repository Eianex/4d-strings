# t0-top: ¿los modelos sin U(1) anómalo no pueden tener un top a orden cúbico?

> **Nota de integración (26 de diciembre de 2026).** T2 (R2) no se queda en el Modelo Estándar exacto: sobra siempre un fotón oculto (R8055, `t2-vacuum.md`). El top cúbico de T1 y T2 está calculado y vale g por la mezcla (R8051).

> **Nota de integración (26 de diciembre de 2026).** Los modelos R1, R2 y R3 de este informe se llaman **T1, T2 y T3** en los textos para personas, para no confundirlos con los identificadores del registro.

Tarea `t0-top`, `opus-5.5-high` (Opus 5.6), 26 de diciembre de 2026. IDs propuestos R8010 a R8019 (solo propuestas). Sin PR.
Los criterios se subieron antes de calcular y están al final sin cambios. Un autor, nadie lo ha revisado.

Palabras: **T** = suma de los vectores de carga de los fermiones izquierdos sin masa; T = 0 quiere decir que no hay U(1) anómalo y que la cuerda
no obliga a desplazar el vacío. **Top cúbico** = una terna Q, u^c, H con carga total cero que pasa las reglas exactas. **Permitido no es distinto de cero.**

## 0. Resultado

1. **No es un teorema: la conjetura R7988 es falsa, también en su versión fuerte.** Hay modelos con T = 0, tres familias netas completas, top cúbico
   permitido por todas las reglas exactas que tenemos y un vacío con D = 0 que deja **el grupo del Modelo Estándar** (más un grupo oculto o ninguno).
   Los 18 «no» anteriores eran de las lecturas miradas, no de T = 0. Solo se habían probado hipercargas que no rompen el grupo que rodea a color y débil.
2. **Los tres mejores contraejemplos** (rígidos Z6-II, T = 0 exacto, tres familias exactas; aquí los llamo R1, R2, R3):

| | R1 | R2 | R3 |
|---|---|---|---|
| red y plano | A3⁸ #8 (raíces A3 A2⁵ A1³) | A3⁸ #8, otro desplazamiento | A4⁶ #9 (raíces A4 A3² A2 A1⁵) |
| k_Y (sen²θ_W en la cuerda) | 8/3 (3/11) | 11/3 (3/14) | **5/3 (3/8)** |
| queda con D = 0 | ME × SU(2) × SU(4) | **ME exacto, nada oculto** | ME × SU(3) |
| F = 0 seguro con términos hasta grado | **7** | 5 | 5 |
| campos con carga de Q, u^c | 3 Q, 5 u^c (2 parejas, con masa permitida) | **3 Q, 3 u^c, ninguna pareja** | 3 Q, 5 u^c (2 parejas) |
| top cúbico | 5 ternas; una no toca ningún término de masa | 3 ternas, todas del **mismo** Q: un solo quark pesado | 5 ternas; una no toca ningún término de masa |
| Q dᶜ H cúbico | sí | no | sí |
| uᶜ dᶜ dᶜ cúbico | **sí** (riesgo de protón) | **no** | **sí** (riesgo de protón) |
| carga fraccionaria | 6+6 singletes ±½, 2 (1,2)₀ | 8 (1,2)₀, todos con masa permitida | muchos, también de color |

3. **La versión de grupos tampoco se salva.** El orbifold asimétrico Z3 de la literatura con grupo SU(3) × E6 × E8 × SU(3)³ es semisimple de rango
   completo (22), por tanto T = 0, y tiene acoplo cúbico 27³ **distinto de cero** (Kakushadze, Shiu, Tye, hep-th/9704113, sec. V). No tiene tres familias.
4. **Los puntos semisimples de E6³A2² son una lista cerrada de 5 clases (10 modelos).** Dos tienen lecturas con tres familias de quarks y **ninguno tiene
   top cúbico** en ellas. Aquí la regla es real, pero su causa es el momento derecho, no T = 0.
5. **SU(3)⁷ es el mejor de los semisimples, no el mejor con T = 0.** Es el único de los diez con tres familias, hipercarga y ruptura al Modelo Estándar.
   Le ganan en el top los rígidos R1 a R3. Él gana en una cosa: su vacío es exacto a todo orden (R7963) y el de R1 a R3 no está probado así.
6. **Lo que no se sabe.** Ningún valor de acoplo está calculado; F = 0 está comprobado solo hasta el grado dicho; las parejas de más siguen ahí;
   y el top permitido convive con uᶜdᶜdᶜ y Q dᶜ L en R1 y R3.

## 1. ¿Teorema? (R8010, R8011)

* **Sin hipercarga** (vale para cualquier Y, reglas de giro y momento H; 1592 rígidos con tres familias):

| | con terna (3,2)(3̄,1)(1,2) permitida | sin ninguna |
|---|---:|---:|
| T = 0 (107) | 85 | **22** (sin top ni bottom cúbico para ninguna Y) |
| T ≠ 0 (1485) | 1098 | 387 |

  Son 79 % y 74 %: **T = 0 no quita ternas**. Ninguno de los 107 es semisimple.
* **Con hipercarga que no rompe el grupo vecino** (K = 0): 17 de los 107 tienen una; en 5 hay top cúbico: A4⁶ #11 (2 ternas), A5⁴D4 #24 (18),
  A6⁴ #2 (30), A7²D5² #25 (24), A8³ #5 (16). Comprobado dos veces, la segunda en fracciones exactas. Las cinco son SU(5) con k_Y = 5/3, y ahí D = 0
  no rompe SU(5): los neutros son todos singletes de SU(5). Con esto solo, aún cabía «T = 0 y Modelo Estándar alcanzable ⇒ sin top».
  *A5⁴D4 #24 es el mismo modelo que `exact-point` dio sin top: la hipercarga allí era otra.*
* **Con hipercarga que rompe una raíz simple del grupo vecino** (K = 1, con el top impuesto): **43 de los 107** tienen alguna hipercarga con top (cota inferior: 20 modelos tienen caras cortadas), y en
  **24 lecturas de 14 modelos** hay un vacío explícito con D = 0 y F = 0 (hasta grado 3 o 4) y grupo del Modelo Estándar × oculto. La versión que quedaba también cae.
* **Por qué no puede haber prueba con las reglas.** T es una suma sobre todo el espectro; las reglas miran tres campos. En el ejemplo de la literatura
  las tres 27 del sector sin girar se acoplan con el tensor ε del SU(3) y con momentos H distintos, y nada de eso entra en T.
* **Lo que sí es exacto (lema, symbolic).** En un sector puro de tipo Z3, con giro derecho de 120° sobre planos A2, cada campo lleva en cada plano uno de tres
  momentos e_a, con Σ e_a = 0, fijado por su clase de pegado izquierda. Un acoplo cúbico de tres campos girados pide las tres etiquetas distintas en cada plano.
  Tres 27 del mismo E6 tienen la misma etiqueta: **27³ girado es cero exacto**. Es la «conservación de la carga Q» de hep-th/9704113.

## 2. Los 107 rígidos con T = 0 (R8012, R8013)

Tabla completa en `data/t0_top.json` (raíces, desplazamiento, ternas, hipercargas, niveles, grupo con D = 0, multipletes y parejas).

* K = 0: 90 modelos sin hipercarga de tres familias (7 clases con una cara cortada), 17 con ella. De esos 17: 5 SU(5) con top, 1 de tipo SU(5) con top prohibido por reglas y
  11 que llegan a color y débil del Modelo Estándar, todos sin top cúbico. En 7 de los 11 la mejor lectura deja solo U(1)_Y; en 4 sobran una o dos U(1). Esta cuenta es por pesos, sin rehacer con los D ocultos.
* En esas 11, **el top aparece a grado 4** (un neutro) con todas las reglas en A2¹² #5 (de 9 a 36 ternas según Y), y a **grado 5** (dos neutros) en A2¹² #3 (54),
  A3⁸ #9 (312), A4⁶ #9 (88) y A5⁴D4 #23 (84). En A2¹² #4 y A4⁶ #12, y A4⁶ #9 con 8/3, nada hasta grado 5. *A2¹² #3 es el modelo 12 de R071.*
* K = 1 con top: lista de abajo. «D = 0 completo» cuenta también los D de los factores ocultos no abelianos: un SU(3) oculto con solo dos tripletes neutros
  no los deja encender, y entonces sobreviven U(1) (así pasa en 4 de 40). La cuenta por pesos sueltos (la de los informes anteriores) no ve esto: es una cota superior de lo que se rompe.

**40 lecturas distintas** (19 modelos) llegan al Modelo Estándar en la cuenta por pesos: 24 con vacío explícito hasta grado 3 o 4, 1 solo con D = 0, 11 sin vacío encontrado y
  4 con D = 0 insuficiente. Entre las 11 están las de SU(6)² oculto (A5⁴D4 #23, 7/3) y A5⁴D4 #15 a 5/3. Las 40 dan exactamente tres familias completas netas. De las 24, las de k_Y ≤ 5 (hay 10 más, hasta 41/3):

| red y plano | raíces | k_Y | Q y u^c con esa carga | grupo oculto en el vacío | F = 0 hasta términos de grado |
|---|---|---|---|---|---|
| A4⁶ #9 | A4 A3² A2 A1⁵ | 5/3 | 3, 5 | SU(3) | 4 |
| A3⁸ #8 | A3 A2⁵ A1³ | 8/3 | 3, 5 | SU(2) × SU(4) | 4 |
| A3⁸ #8 | A3 A2⁵ A1³ | 11/3 | 3, 3 | nada | 3 |
| A4⁶ #3 | A4² A2⁴ A1² | 11/3 | 5, 6 | SU(3) | 4 |
| A4⁶ #3 | A4² A2⁴ A1² | 11/3 | 5, 10 | SU(3) | 4 |
| A4⁶ #11 | A4² A3 A2² A1² | 11/3 | 4, 8 | SU(3) | 4 |
| A5⁴D4 #15 | A4 D4 A3² A2² | 11/3 | 4, 9 | SU(3) | 3 |
| A5⁴D4 #26 | A4 D4 A3 A2² A1² | 11/3 | 4, 7 | SO(8) | 4 |
| A5⁴D4 #32 | A5 A4 A2³ A1² | 61/15 | 3, 7 | SU(5) | 4 |
| A5⁴D4 #32 | A5 A4 A2³ A1² | 61/15 | 3, 8 | SU(5) | 4 |
| A4⁶ #11 | A4² A3 A2² A1² | 13/3 | 4, 10 | SU(3) × SU(3) | 4 |
| A4⁶ #11 | A4² A3 A2² A1² | 14/3 | 4, 10 | SU(2) × SU(3) | 4 |
| A5⁴D4 #26 | A4 D4 A3 A2² A1² | 14/3 | 3, 7 | SU(2) × SO(8) | 3 |
| A4⁶ #8 | A4 A3 A2⁴ A1² | 5 | 3, 4 | SU(2) × SU(2) | 3 |

* **Cómo se busca el vacío.** Conjunto S de neutros con Σ w q = 0 y w > 0 (exacto en fracciones), nunca dos pesos del mismo multiplete, ningún monomio permitido con todos sus campos
  menos uno en S, y grupo que fija S = Modelo Estándar × oculto. Programación entera, sin sorteos. Para F = 0 uso más monomios de los que dejan las reglas exactas, así que el sí es seguro.
  «Infactible» no es una prueba: un corte del método puede quitar soluciones raras y no se prueban combinaciones de pesos de un mismo multiplete.
* Con R1 he seguido más arriba: 24 neutros, 10 parámetros libres, y ningún término (solo por carga y giro) por debajo de grado 8. En R2 el grado 4 y el 5 necesitan además la regla del momento derecho.
* **Carga y giro no pueden dar un vacío a todo orden:** si Σ n q = 0 con n > 0 enteros, el monomio Π S^{6n} pasa las dos. Hace falta una regla de tipo R, como en SU(3)⁷.
* La regla del momento derecho se ha pasado al top de 13 de las 40 lecturas (R1, R2 y R3 incluidas): en las 13 queda al menos una terna. En las otras 27 el top está comprobado solo por carga, giro y momento H.
* *Top dentro del vacío* (todas las reglas): en R1 y R3 una de las cinco ternas tiene Q, u^c y H sin ningún término de masa permitido con uno o dos neutros de S; en R2 cada H tiene uno.
  Rango máximo de la matriz cúbica Q–u^c: 2 en R1, 1 en R2, 3 en R3.

## 3. Puntos semisimples de rango completo (R8014 a R8016)

**E6³A2² con dos E6 y dos A2 intercambiados.** Subálgebras de rango máximo por Borel y de Siebenthal: 13 tipos de vértice (E6, A5A1 o A2³ en cada E6). Los que llevan SU(6) × SU(2)
no cumplen la igualdad de niveles; ninguno tiene orden 18. **Quedan 5 clases**, calculadas con los dos giros derechos (10 modelos; cierre < 6·10⁻¹⁴, anomalías y T cero en todos):

| clase | grupo | fermiones (Z6-I) | tres familias de quarks | top cúbico |
|---|---|---:|---|---|
| (E6, E6, 0) | E6₁ × E6₂ × SU(3)₂ | 422 | no: sin quiralidad | – |
| (E6, E6, 1) | igual | 898 | no: **6** familias netas de cada E6, y una 78 quiral | por carga y momento H sí; 27³ lo prohíbe el momento derecho |
| (E6, A2³) | E6₁ × SU(3)₂⁴ | 574 | no: sextetes u octetes quirales, o 12 familias | – |
| (A2³, E6) | E6₂ × SU(3)₁³ × SU(3)₂ | 502 | **sí, quarks**, con color y débil en dos SU(3)₁; hipercarga no encontrada en K = 0 | **cero ya por carga, para cualquier Y** |
| (A2³, A2³) | **SU(3)⁷** | 358 | **sí, con hipercarga** (k_Y 10/3 y 7/3) | **cero**: 18 o 9 ternas por carga, 0 por reglas |

  Con Z6-II no hay tres familias completas en ninguna. *Corrección pequeña a `exact-point`: en estas lecturas de SU(3)⁷ lo que prohíbe el top son las reglas, no las cargas.*
  *Sin decidir:* en (E6, E6, 1) hay términos 78·27·27̄ de los sectores 3, 4 y 5 que pasan carga y momento H; no los he pasado por el momento derecho.

**A2¹¹ (2.3.6).** De `a2-11-build`: orden 6, solo el nulo (sin quiralidad); orden 12, dos clases sin quiralidad; orden 18, nueve. Los semisimples quirales son (3,1,1) = SU(3)₂ × SU(3)₃ × SU(3)₆,
con sextetes y decupletes quirales, y (3,3,3) = (0,3,3) = SU(3)⁷. **No calculado:** las nueve clases de orden 18 con giro derecho Z3.

## 4. ¿Es SU(3)⁷ el mejor de su clase? (R8017, R8018)

| | SU(3)⁷ | R1 | R2 | R3 | E6₃ × SU(2) × U(1)³ (Kakushadze y Tye) |
|---|---|---|---|---|---|
| T = 0 | por simetría | exacto, calculado | igual | igual | sí (literatura; trazas rehechas a mano) |
| familias | 3 | 3 | 3 | 3 | 3 (5 − 2) |
| k_Y/k₂ | 5/3 | 8/3 | 11/3 | 5/3 | 5/3 (E6) |
| top | grado 5 | **grado 3** | **grado 3** | **grado 3** | grado 4, con el adjunto |
| F = 0 | **todo orden** | hasta grado 7 | hasta grado 5 | hasta grado 5 | direcciones planas; ruptura al ME sin calcular |
| extras en ese vacío | todos sin masa | parte con masa permitida | parte con masa permitida | parte con masa permitida | adjunto |
| números elegidos | 0 ajustados, 4 direcciones | 0 ajustados, S con 10 direcciones | S con 14 | S con 15 | – |

* **Lo que distingue a SU(3)⁷:** es el único punto semisimple de la lista donde color y débil están en dos SU(3) con materia común sin representaciones exóticas de color.
  Para el top eso es un defecto: su materia girada es del tipo del lema.
* **Dentro de «T = 0» el mejor para el top es R1 o R3, y R2 el más limpio** (grupo exacto, ni un Q ni un u^c de más, sin protón de dimensión 4 a orden cúbico, un solo quark pesado).
* El modelo de Kakushadze y Tye (hep-th/9610106; acoplos en hep-th/9704113) es de orden 6 y no está en nuestras listas. Sin acoplo de tres puntos; el de cuatro lleva el adjunto.

**Elegidos contra reproducidos.** Elegidos: red, plano, desplazamiento, sitio de color y débil, Y, y el conjunto S (sus tamaños son libres). Reproducido: tres familias completas con sus cargas
(la búsqueda pedía tres familias, así que no cuenta como predicción), grupo exacto en R2, y rango 1 de la matriz cúbica del top en R2, que no se pidió. Ninguna masa calculada.

## 5. Calculado, supuesto y límites

* **Calculado aquí:** todo lo de las secciones 1, 2 y 3 salvo lo marcado. T = 0, contenido neto y ternas de los cinco SU(5) y de R1 a R3 en fracciones exactas con el modelo reconstruido desde la red.
* **Leído:** los 1592 contenidos (R073), `a2-11-build` y los informes de SU(3)⁷. Literatura abierta: hep-th/9610106, hep-th/9607138, hep-th/9704113.
* **Supuesto:** un vértice por carga (como en R075). Si las reglas se cumplen, a orden cúbico el coeficiente es una fase y no cero: *heuristic*, no calculado.
* **Cortes:** en K = 1, 338 caras de 20 modelos se cortaron (15 s por clase). K ≥ 2 no se ha mirado, así que **la lista de modelos con top es una cota inferior**.
* «Masa permitida» es el mayor emparejamiento posible con uno o dos neutros de S: cota superior del rango, no un rango.
* No se ha mirado el control T ≠ 0 con hipercarga, solo sin ella. El que hice se cortó en 15 modelos.

## 6. Títulos propuestos (R8010 a R8019)

* **R8010** (numerical, exact rules): Counterexamples to R7988: T = 0, three complete net families, cubic top allowed by all exact rules, and a D-flat point with gauge group SM x hidden (A3^8 #8 at k_Y = 8/3 and 11/3, A4^6 #9 at 5/3, among others).
* **R8011** (literature + symbolic): A full-rank semisimple point can have a non-zero cubic Yukawa: SU(3)xE6xE8xSU(3)^3 (hep-th/9704113), so semisimplicity and T = 0 do not forbid 27^3.
* **R8012** (numerical): Triples (3,2)(3b,1)(1,2) allowed by twist and H-momentum in 85 of 107 rigid models with T = 0 and 1098 of 1485 with T nonzero; 22 models with T = 0 have no cubic top or bottom for any hypercharge.
* **R8013** (numerical, exact): Five T = 0 rigid models have an SU(5) hypercharge with a cubic top (A4^6 #11, A5^4D4 #24, A6^4 #2, A7^2D5^2 #25, A8^3 #5); D = 0 leaves SU(5) unbroken.
* **R8014** (symbolic + numerical): The level-matched full-rank semisimple shifts of the E6^3 A2^2 exchange class are exactly five; ten models with the right twists Z6-I and Z6-II, all with T = 0.
* **R8015** (symbolic): Right-momentum lemma: twisted 27^3 of one E6 vanishes exactly in a pure Z3 sector with right A2 rotations.
* **R8016** (numerical): None of the ten semisimple models has a cubic top in a three-family reading; only SU(3)^7 with Z6-I has three families with a hypercharge.
* **R8017** (numerical): D = 0 and F = 0 with group SMxSU(2)xSU(4) at k_Y = 8/3 (no F source below degree 8) and SMxSU(3) at k_Y = 5/3 (none through degree 5), with a cubic top whose Q, u^c and H have no allowed mass term with one or two vevs; 24 such readings in 14 of the 107 models.
* **R8018** (numerical): A3^8 #8 at k_Y = 11/3: exactly three Q and three u^c, D-flat point with the exact SM group and no hidden factor, F = 0 through degree 5, cubic top matrix of rank at most one, no cubic udd or QdL.
* **R8019** (symbolic): Weight-by-weight D-flatness overestimates the breaking: a hidden SU(n) with fewer than n fundamentals keeps them off (A2^12 #4 at 13/6 keeps three extra U(1)s).

## 7. Siguiente paso exacto

1. **R2 y R1: vacío a todo orden.** Añadir a `source_degree` una regla de tipo R (momento derecho y H con cambio de cuadro, como en `su3_7_cert.py`) y buscar un S sin ningún término, como en R7963.
2. **Masas de los extra en ese S** a grado 4 y 5, y el bottom de R2. Después unificación con sus niveles.
3. **Los 11 de K = 0 con D = 0 no abeliano** (R8019), las caras cortadas y K = 2 para los 107.
4. Con menos prioridad: construir en nuestro motor el modelo E6₃ de Kakushadze y Tye (ciclo de tres E6).

## 8. Archivos

* `scripts/t0_top_rigid.py` (modos `free`, `hyper`, `block`, `exact`, `higher`), `scripts/t0_top_vacuum.py` (vacíos; modos `survey`, `final`),
  `scripts/t0_top_semisimple.py` (`list`, `run`, `sm`, `read`), `scripts/t0_top_collect.py`. Datos: `data/t0_top.json`.

## Criterios, fijados antes de calcular (26 de diciembre)

1. **T** = suma de los vectores de carga de los fermiones izquierdos sin masa. T = 0 se comprueba exacto o a 1e-9.
2. **Tres familias**: color = SU(3) dentro de un factor simple, débil = SU(2) de una raíz ortogonal, e hipercarga Y para la que el contenido neto es exactamente 3 (Q + u + d + L + e) y nada más quiral.
   Donde Y no se conozca se usa la versión sin Y (contenido neto de color 3 [(3,2) + 2 (3b,1)]) y se dice.
3. **Top cúbico permitido** = una terna de componentes Q, u^c, H con carga total cero (incluida Y) que cumple todas las reglas exactas de cada clase: suma de sectores, momento H / carga R, y regla de grupo espacial si está implementada.
   Primero se cuenta la versión sin Y, (3,2)(3b,1)(1,2). Si es cero, el «no» vale para cualquier Y.
4. **Permitido no es distinto de cero.** Solo se afirma valor no nulo si los tres campos son del sector sin girar (constante de estructura) o si hay un cálculo del coeficiente.
5. **Teorema falso** = un solo contraejemplo con T = 0, tres familias y terna permitida; se dice de qué clase es y si el valor está demostrado. Un contraejemplo sin tres familias refuta solo la versión general.
6. **Listas finitas**: los 107 rígidos guardados; los puntos semisimples de rango completo de las clases 2.3.6 (A2^11) y E6^3 A2^2 en los órdenes de desplazamiento 6, 12 y 18, con la igualdad de niveles comprobada y con Weyl/diagrama cociente. Se dice qué parte de la lista se ha calculado.
7. Una terna es útil para el top solo si el Q y el u^c pueden ser ligeros: se dice si están en una representación con exceso neto. Las parejas extra son preguntas abiertas, no motivos de exclusión.
8. Comparación con SU(3)^7 por propiedades contables: factores, familias netas, top cúbico, parejas extra, direcciones D-planas, números elegidos.
9. Sin sorteos de coeficientes. Un «no» es un resultado.
