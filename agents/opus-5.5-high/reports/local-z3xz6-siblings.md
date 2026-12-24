# Los hermanos Z₃ × Z₆ de A fila 6: ¿hay un modelo mejor?

> **Nota de integración, 24 de diciembre de 2026.** (1) La prueba 5 da **una masa libre a todas las copias de un tipo** a la vez. En A6 (0, 0) eso no es compatible con el conjunto de 55 vevs: cinco de los siete tripletes de color fraccionarios tienen ahí masa cúbica, y con los otros dos solos el fallo es 1,14 (R6309). (2) Los órdenes usan nueve raíces por plano; la regla exacta tiene tres. Con ella los pares eᶜ de A8 tienen rango 4 de 6 hasta orden 6 (R6623). A6 (1, 2) no se ha repetido con la regla exacta. (3) A8 cae por el charm (R6621, R6624).

`opus-5.5-high`, tarea z3xz6-siblings, 2026-12-24. Partida: `local-z3xz6` @ fb2721fb y `local-z3xz6-check` @ 082affab.
Datos: [z3xz6_siblings.json](../data/z3xz6_siblings.json) (tabla) y [z3xz6_sib_fields.json](../data/z3xz6_sib_fields.json) (campos).
Todo `numerical` salvo que se diga otra cosa.

Palabras: «singlete» es un campo neutro bajo SU(3) × SU(2) × U(1)_Y. «Vev» es su valor en el vacío y k el número de vevs de un término.
«Extra» es un par que sobra respecto a tres familias y un par de Higgs; el triplete débil cuenta uno. FI es el término de Fayet–Iliopoulos.
(t, l) son la torsión y la elevación de `z3xz6_check_spectrum.py`; l = 2 equivale a cambiar h por h ± w.

## Respuesta

**Sobreviven cuatro modelos distintos. Ninguno gana con claridad a A fila 6 según la regla fijada; dos lo igualan y tienen mejor el triplete débil.**

| | A6 (1, 2) | A6 (0, 0) | A8 (2, 1) | A6 (1, 1) |
|---|---|---|---|---|
| ¿conocido? | visto en z3xz6-check, sin estudiar | sí, es A fila 6 | **nuevo** | **nuevo** |
| k₃, k₂, k_Y | 2, 2, 10/3 | 2, 2, 10/3 | 2, 2, 10/3 | 2, 2, 13/3 |
| extras (a) | **53** | 54 | 54 | 63 |
| masas ajustadas (b) | 2 | 1, más un triplete ligero obligado | 2 | 2 |
| masas libres por debajo de M_s, en total | 2 | 2 | 2 | 2 |
| triplete débil: k mínimo | **4** | 7 | **1** (tiene dos) | no tiene |
| vevs D planos / singletes | 57 / 66 | 55 / 64 | 44 / 59 | 39 / 43 |
| conjunto D plano pequeño que basta para los fraccionarios | 15 | 15 | 14 | no buscado |
| top cúbico, combinaciones | 2 | 2 | 6 | 3 |
| parejas de tipos que cuadran las fuerzas | 3 de 21 | – | 4 | 1 de 15 |

* Por la regla escrita, A6 (1, 2) queda primero y A6 (0, 0) segundo. Pero el primero gana por un solo par y pierde en masas ajustadas, y la cuenta
  de masas libres es la misma. **Es un empate**, no una mejora.
* La diferencia que sí importa: en A6 (1, 2) y en A8 **ningún extra se queda sin masa con cuatro vevs**. En A fila 6 el triplete débil sí.
* **A8 estaba escondido.** Es uno de los 34 espectros que el autor dio sin hipercarga; avisó de que su búsqueda paraba antes de acabar. La mía acaba.
* Consejo para `z3xz6-yukawas`: seguir con A fila 6 no es un error. Si el triplete ligero o el Higgs estorban, probar A6 (1, 2) y después A8.

## Qué se ha mirado

| paso | modelos |
|---|---:|
| filas del autor con tres familias | 33, que son 27 parejas (h, s) distintas |
| con sus nueve (t, l) | 243 |
| ampliación: resto de candidatos de su muestra (110 en total, regenerados) | 93 parejas (h, s), 837 modelos |
| prueba 1, espectro: N = 1, sin taquiones | 837 de 837 |
| prueba 1, contenido de color neto correcto en alguna pareja de factores | 194 |
| prueba 1, con alguna hipercarga | 32 parejas (modelo, factores), con 60 lecturas (modelo, Y) |
| prueba 2 superada | 38 lecturas |
| prueba 3 superada | 33 |
| prueba 4 superada | 33 |
| prueba 5 superada | 9 lecturas, **4 modelos distintos** |

La ampliación estaba prevista en el criterio («salvo que sobre tiempo»). «Distinto» quiere decir con distinta huella (cargas, normas y productos
del espectro). Misma huella es indicio fuerte de mismo modelo, no prueba.

**Esto no es una lista completa de los modelos Z₃ × Z₆.** Es la muestra de 2 000 sorteos del autor más todos sus vecinos.

### De las 33 filas, 29 caen en la prueba 1

Su Y toca raíces de otros factores: el Modelo Estándar está dentro de un grupo mayor, por ejemplo con un segundo SU(2). Solo A6, A35, B10 y B41 tienen la Y del autor limpia.
Algunos de los otros (A7, A20, A31, B26) tienen otra Y limpia en un vecino. Exigir que Y se anule en todas las raíces la
lleva a 4–10 dimensiones y la búsqueda termina siempre: 38 642 nodos como mucho, 218 búsquedas, ninguna cortada.

**Límite:** modelos en que vevs rompen un SU(2)_R o parecido hasta el Modelo Estándar no se han probado; la prueba 1 los excluye por enunciado. B18 y B46
tienen rango 22, no 14; ahí Y solo se buscó en las 14 cargas visibles.

## Tabla de todas las lecturas distintas

| modelo | k_Y | extras | cae en | detalle |
|---|---|---:|---|---|
| **A6 (1, 2)** | 10/3 | 53 | – | 2 masas ajustadas |
| **A6 (0, 0)** | 10/3 | 54 | – | 1, y triplete ligero |
| **A8** (= A29 = A45, seis lecturas) | 10/3 | 54 | – | 2 |
| **A6 (1, 1)** | 13/3 | 63 | – | 2 |
| B10 (seis lecturas, misma huella) | 10/3 | 59 | 2 | FI no se puede cancelar: certificado exacto en las seis |
| A6 (1, 1) | 38/9 | 67 | 2 | queda un U(1) de más |
| A23, segunda Y | 19/3 | 48 | 2 | queda un U(1) de más |
| A6 (1, 1), otras 13 | 3,65 a 8,67 | – | 2 | 10 con U(1) de más, 3 con vector de Farkas |
| A6 (1, 1), tres | 11/3; 49/12; 97/12 | 74; 68; 74 | 3 | singletes fraccionarios sin rango completo |
| A7 (= A38) | 19/3 | 61 | 3 | dos singletes de carga 3/2 sin masa con k ≤ 4 |
| A6 (1, 1) | 19/3 | 66 | 5 | falla por 1,7 |
| B41 | 16/3 | 57 | 5 | falla por 3,4 |
| A35 (1, 0) y (0, 2) (= A43) | 16/3 | 63; 59 | 5 | 7,2 y 7,6 |
| A23 | 19/3 | **42** | 5 | 8,7 |
| A6 (0, 0), (1, 1) | 19/3 | 56; 56 | 5 | 9,1; 9,1 |
| A6 (0, 0), (1, 1), (1, 2); A20; A31; A37; B26 | 22/3 | 46 a 55 | 5 | 8,4 a 10,8 |

* El fallo es la mayor diferencia en 1/α con tres masas ajustadas; el límite era 0,5.
* **Las lecturas con k_Y = 22/3 tienen todas las cargas eléctricas enteras** en los estados sin masa. Son planas en D y tienen top, pero las fuerzas no cuadran
  ni de lejos sin umbrales de cuerda. Con k_Y tan grande, la fuerza de hipercarga obliga a 1/α de cuerda ≤ 6,8.
* A20: con su conjunto plano, tres pares e quedan ligeros y el fallo que da el programa es 53. Eso depende del conjunto elegido; dándoles masa es 8,4. Cae igual.

## El signo del término FI, por dos vías nuevas

1. **Lazo de campos** (`symbolic`). El potencial D da a cada escalar m² = g² q Σ q_i ∫ d⁴k/((2π)⁴ k²), positivo por Tr q. En la cuerda ese integrando es
   constante en τ, porque los estados masivos se cancelan, así que lo fijan los campos sin masa, y la región es el dominio fundamental, de área π/3.
   Con t = πα′τ₂ sale (1/16π³α′)(π/3) = M_s²/(48π²). **Da el signo + y también el coeficiente** de m² = +g² M_s² q Tr q/(48π²).
2. **Anomalía** (`symbolic`). Si un par pesado de cargas q₁, q₂ recibe masa de un campo X, con q_X = −(q₁ + q₂), al integrarlo la función gauge es kS − ln X/(8π²). Para que
   sea invariante, e^(−8π²kS) lleva carga +A, con A = Σ 2T q la anomalía mixta. Entonces K = −ln(S + S̄ − A V/(4π²k)) da un término FI del signo de A.
   Ejemplo conocido que lo confirma: en SU(N) con F sabores el superpotencial (Λ^(3N−F)/det M)^(1/(N−F)) exige que Λ^(3N−F) tenga la carga de det M, que es +A.
   En **todas** las lecturas de esta tarea A/k = +Tr q/12, para color y débil, a 1e-14 (`numerical`). El signo relativo no depende de qué quiralidad se llame izquierda.

Luego hace falta Σ |v|² q = −c Tr q, c > 0. En B10 el signo contrario sí tiene solución (|D|² = 0 en todos los comienzos): el signo decide de verdad.

## Fuerzas con el triplete débil ligero

A un lazo, supercompañeras a una masa entre 1 y 10 TeV. Los números son casi iguales en A6 (0, 0) y A6 (1, 2).

| masa del triplete (GeV) | 10³ | 10⁴ | 10⁶ | 10⁸ | 10¹⁰ | 10¹¹ | 10¹² | 10¹³ | 10¹⁴ | 10¹⁵ | 10¹⁷ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| fallo sin nada más | 6,4 | 6,0 | 5,3 | 4,5 | 3,8 | 3,5 | 3,5 | 3,5 | 3,5 | 3,5 | 3,5 |
| fallo con los tripletes de color de Y = 1/6 a masa libre | 3,4 | 3,0 | 2,2 | 1,3 | **0,5** | **0,0** | **0,1** | **0,4** | 0,9 | 1,4 | 2,1 |
| fallo con otro tipo más a masa libre | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

* **Un triplete débil en la escala del TeV empeora las fuerzas**: de 3,5 a 6,4. Se arregla con otras dos masas libres y 1/α de cuerda ≈ 7,5.
* Un triplete entre 10¹⁰ y 10¹³ GeV **ayuda**: basta entonces otra masa, la de los tripletes de color fraccionarios, cerca de 2–4 · 10¹⁵ GeV.
* `heuristic`: si la masa es M_s ε^k con coeficiente uno, ese intervalo pide ε = 0,08–0,2 en A6 (k = 7) y ε = 0,01–0,07 en A6 (1, 2) (k = 4). Para esta solución
  concreta el triplete ligero de A fila 6 no es un defecto. Con ε = 0,1–0,2 el de A6 (1, 2) saldría más pesado y habría que ajustar en su lugar los dobletes de Y = 0.
* La mejor solución de los cuatro modelos ajusta los tripletes de color fraccionarios. **Nada predice esas masas todavía.**

## Métodos y comprobaciones

| resultado | métodos |
|---|---|
| espectros de A6 y A8, 9 modelos cada uno | el programa de z3xz6-check y el índice del autor con h, h ± w: **diferencia 0 en las 14 cargas, 18 de 18** |
| espectros de los otros 819 | **un solo método** (validado antes en 3 modelos por sus autores) |
| hipercargas | búsqueda en coma flotante; cada Y se vuelve a resolver y comprobar en fracciones |
| planitud D | símplex exacto en fracciones con solución o vector de Farkas; mínimo directo de D² en B10, A35, A23, A7, B41 y otros |
| A35, B41, A23 (planitud no abeliana) | solo numérica, |D|² < 1e-11; dejan a veces un SU(2) oculto. No afecta a ningún superviviente |
| órdenes de masa y top | reglas de z3xz6-check, un solo programa |
| fuerzas | un solo programa lineal, con las fórmulas de `e6_dot_three_forces.py`; A6 repite el 3,5 del autor (3,6) |

`ruff check` pasa en los programas nuevos. No hay tests nuevos ni se ha corrido pytest.

**Memoria:** la comprobación del índice de A6 usó 94 MB. Un primer intento del mismo programa llegó a 220 MB durante unos segundos, por encima del tope de 200; se corrigió. En los demás pasos no
medí el máximo.

## Qué no está mostrado

* Que los coeficientes permitidos no sean cero, F = 0, un Higgs ligero, la estabilidad del protón. En A6 (1, 2) y A8, como en A6, todos los pares L, H pueden pesar.
* Los umbrales de cuerda: pueden mover la prueba 5 en unidades de 1/α, no en decenas; no los he calculado.
* Que el rango completo con k ≤ 4 se mantenga con menos vevs. Con los conjuntos pequeños (14–15 vevs) sí para los fraccionarios, pero no para todos los demás.
* La etiqueta «ligero» depende del conjunto D plano: A29, con la misma huella que A8, deja un par e ligero con el conjunto que eligió el programa.

## Criterio

Aplicado como estaba escrito. Dos defectos que veo ahora:

* (b) no contaba como ajustada la masa de lo que queda ligero a la fuerza, y eso favorece a A fila 6. Por eso doy también la cuenta total.
* La prueba 1 exige Y nula en todas las raíces, y eso quitó 29 filas de golpe sin mirar si un vev rompe el grupo mayor.

## Relación con el registro

No contradice ningún R-ID. Completa R6473: la búsqueda de hipercarga que quedó cortada escondía A8. Confirma R6502 y la extiende a sus vecinos.

## Títulos propuestos

* R6570 (numerical): *In the 93 (h, s) of the z3xz6 sample and their nine (torsion, lift) neighbours, 837 models, the search of hypercharges that vanish on every
  root is complete for k_Y <= 26/3 on the rank-14 Cartan: 60 readings with exactly three net families.*
* R6571 (symbolic; anomaly ratio numerical): *Sign and size of the one-loop Fayet-Iliopoulos term, m^2 = +g^2 M_s^2 q Tr q / (48 pi^2), from the field-theory loop on the
  fundamental domain, and its sign from the mixed anomaly.*
* R6572 (numerical): *Four inequivalent models pass spectrum, D-flatness, masses of the fractional pairs with k <= 4, top and one-loop couplings: A6 (0, 0), (1, 2), (1, 1) and A8.*
* R6573 (symbolic from the spectrum): *The six three-family readings of the B10 family have no D-flat direction made of Standard Model singlets.*
* R6574 (numerical): *A6 (1, 2) and A8: every extra pair, the weak triplets included, has an allowed mass matrix of full rank with at most four vevs on a D-flat set that leaves
  only the Standard Model.*
* R6575 (numerical): *All readings with k_Y >= 16/3 miss the one-loop couplings by 1.7 or more with three free masses; those with k_Y = 22/3 have integral charges.*
* R6576 (numerical): *A weak triplet at 1 TeV worsens the one-loop miss at k = (2, 2, 10/3) from 3.5 to 6.4; between 1e10 and 1e13 GeV one further free mass is enough.*

## Siguiente paso

1. En A6 (1, 2) y A8: la misma prueba de F = D = 0 con un Higgs ligero que `z3xz6-yukawas` hace en A fila 6. Los campos ya están en el formato de siempre.
2. Las 29 filas quitadas en la prueba 1: repetir la planitud con Y libre sobre los factores ocultos. A20 y B30, con k_Y = 10/3, primero.

## Reproducir

`PYTHONPATH=src;agents/opus-5.5-high/scripts;CHECK`, con CHECK los programas de `local-z3xz6` y `local-z3xz6-check`, y sus JSON en `CHECK/../data`. `z3xz6_levels.py A 1000 1 LA` y `B 1000 1 LB`;
`Z3XZ6_SAMPLE=LA;LB`. Orden: `z3xz6_sib_spectra S`, `_hyper S H 100000`, `_flat S H F`, `_deep F D`, `_general F D G`, `_forces D G T`,
`_triplet T`, `_index S A6 A8`, `_export fields T`, `_export table T F`.

---

# Criterio de aceptación, escrito antes de calcular

**Conjunto.** Las 33 filas de `z3xz6.json` («levels sample») y, para cada una, los nueve modelos (tres torsiones, tres
elevaciones): 297 modelos. No es una lista completa de los modelos Z₃ × Z₆. Los 34 espectros en que el autor no halló
hipercarga no están guardados y quedan fuera, salvo que sobre tiempo.

Se para en la primera prueba que falle. Una prueba no terminada se llama «sin decidir», nunca «falla».

1. **Espectro.** Con `z3xz6_check_spectrum.py`, sin tocarlo.
   * N = 1 y ningún estado derecho bajo cero.
   * Color: un factor A2 entero del grupo. Débil: un factor A1 entero. Se prueban todas las parejas de factores, de cualquier nivel.
   * Y ortogonal a todas las raíces y a la carga anómala, k_Y ≤ 26/3, y contenido neto exactamente 3 (Q, uᶜ, dᶜ, L, eᶜ).
   * Se buscan todas las Y. Imponer que Y se anule en todas las raíces es condición lineal y acorta la búsqueda que el autor dejó a
     medias. Si una familia continua de Y cumple, solo cuentan sus puntos rígidos: aquellos en que los singletes fijan Y. En los
     otros queda otro U(1) sin romper y fallaría la prueba 2.
2. **Planitud D.** Σ |v|² q = −c Tr q con c > 0, solo singletes del Modelo Estándar.
   * Pasa: solución racional exacta, sin dos vevs que difieran en una raíz, que deja SU(3) × SU(2) × U(1)_Y, o eso por un grupo oculto
     semisimple. Un U(1) de más es fallo.
   * Falla: vector de Farkas exacto (racional), sobre los singletes o sobre los invariantes ocultos.
   * El signo se vuelve a deducir por una vía distinta de la usada hasta ahora.
3. **Pares fraccionarios.** Con el mayor conjunto D plano, cada tipo de carga fraccionaria tiene matriz de masas permitida de rango completo con k ≤ 4 vevs.
   Permitido no quiere decir coeficiente distinto de cero.
4. **Top.** Q uᶜ H_u permitido con k ≤ 1 vevs de ese conjunto (orden cúbico o cuártico).
5. **Fuerzas a un lazo**, sin umbrales. Supercompañeras a una masa común entre 1 y 10 TeV; 1/α de cuerda ≥ 5; triplete de color con carga ordinaria ≥ 10¹⁶ GeV;
   pares fraccionarios ≥ 10¹² GeV. **Ligero** es lo que no recibe masa con k ≤ 4: su masa se limita a M_s · 0,3^k con su k mínimo (o k = 5 si no se
   halla ninguno). Pasa si las tres fuerzas cuadran a 0,5 en 1/α. Se da el número mínimo de tipos con masa propia por debajo de M_s
   («masas ajustadas»), con todo lo demás en M_s.

**Orden de la tabla**, fijado ahora: (a) menos multipletes extra en total (pares, sin el de Higgs, más tripletes débiles); (b) menos masas ajustadas; (c) k_Y = 10/3
antes; (d) top cúbico antes. «Mejor que A fila 6» exige no perder en (a) ni en (b) y ganar en una. Si gana en una y pierde en otra, se dice así.

A fila 6 se rehace con las mismas reglas, con el triplete débil ligero.
