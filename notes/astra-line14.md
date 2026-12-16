# R245–R248 · Color y SU(2) débil en otras copias: tres familias e hipercarga sí, unificación no

Registros R245, R246, R247 y R248. Siguen la línea de Astra (#130) mientras Astra está
desconectada (dirección del propietario, 15 de diciembre de 2026). Autor `opus-5.5-high`, 16 de
diciembre de 2026. Continúa [astra-line13.md](astra-line13.md) (R240–R242),
[astra-line12.md](astra-line12.md) (R230–R235) y [hidden-neutral-scan.md](hidden-neutral-scan.md)
(R114–R117). Issues: #385 (R245), #386 (R246), #387 (R247), #388 (R248).

Código:

* `scripts/astra_line14_pairs.py`: barrido por pares, unos 0,8 s por punto;
* `scripts/astra_line14_stage2.py`: búsqueda de hipercarga y factores N = 2 de cada par nuevo;
* `scripts/astra_line14_screen.py`: b y b′ con la hipercarga y la predicción a un lazo;
* `strings4d.gauge_running`: `ky_prediction` acepta umbrales (`delta`), nueva `ky_needed`;
* `strings4d.string_thresholds._q2_factory`: acepta y = 0.

Tests: `tests/test_astra_line14.py` (9 tests, unos 45 s). Datos: `tests/data/astra_line14_pairs.json`
(puntos barridos y pares nuevos con su etapa 2) y `tests/data/astra_line14_screen.json` (cribado
de unificación).

## Resumen en una línea

* **R245 (numérico, exacto; estructural):** el obstáculo de R241 no es sólo de los 48 puntos
  k_Y = 5/3. Es de **todas** las lecturas visibles del barrido. La copia 1 (la visible) lleva el
  mismo desplazamiento (Kac 000123) en los 16172 puntos. Por eso, en la teoría N = 2 de ⟨g³⟩, el
  color y los dos SU(2) visibles están siempre en un mismo SO(10), y el plano 2 da
  Δ₃ − Δ₂ = 0 para cualquier hipercarga.
* **R246 (numérico, barrido parcial):** hay tres familias con el color o el SU(2) débil tomados
  de **otra copia**. Se contaron los (3,2) netos de cada par (factor SU(3), factor SU(2)) en 2867
  puntos: los 389 con y₀ = 0 y 2478 desplazados elegidos al azar. Resultado: 1202 pares nuevos con
  exactamente 3 familias, en 551 puntos. De los 572 pares que pasaron la etapa 2, sólo en 14
  comparten el color y el débil un factor de ⟨g³⟩.
* **R247 (numérico, búsqueda completa):** **36 de esos 572 pares admiten una hipercarga del
  Modelo Estándar** sin romper ningún otro factor. Están en 27 puntos, todos con la copia 0
  desplazada, y en todos el color y el débil quedan en factores N = 2 **distintos**. Pero k_Y
  vale 23/12, 2, 8/3, 19/6, 10/3, 11/3, …: **nunca 5/3**.
* **R248 (numérico; el ajuste usa la referencia geométrica de R233):** el cribado de unificación
  de los 58 pares (par, Y) distintos es **negativo**. Hay tres patrones:
  * en unos, el plano 2 da a Δ₃ − Δ₂ el signo bueno (+8 en b′), pero el plano 3 lo da malo (−6) y
    Δ₂ − Δ₁ sale con el signo malo;
  * en otros, Δ₃ − Δ₂ = 0 en los dos planos;
  * k_Y > 5/3 empeora todo: hace falta x ≈ 6–19 en vez de 3,2.

  Ningún par se ajusta con tamaños X ≥ 2,07.

## Las ideas, desde lo básico

**Qué se varía.** El modelo es la red de Niemeier N(E6⁴), con cuatro copias de E6 numeradas de
0 a 3. Lleva un desplazamiento V en el lado izquierdo y un giro Z6 en el derecho
([niemeier-e6-z6ii.md](niemeier-e6-z6ii.md) §3b). V se elige copia a copia con etiquetas de Kac:
enteros que dicen cuánto se desplaza en cada dirección, con orden que divide a 6 (primos 2 y 3).
En el barrido de R112/R116 (16172 puntos):

* la copia 1 lleva siempre el desplazamiento 000123, que viene del giro de Weyl de R092. Deja
  SU(3) × SU(2)_s × SU(2)_t × U(1)², y ahí se buscaban el color y el SU(2) débil;
* las copias 0, 2 y 3 se recorren enteras (y₀ en el SO(8) de la copia 0, y₂ y y₃ en E6).

La tarea proponía varias candidatas a variar:

* otras copias;
* desplazamientos en otros factores;
* la variante E8³ (tarea 4 de astra-line8);
* hipercargas que rompen grupos ocultos (k_Y = 8/3, R115).

R245 muestra que, mientras el color y el débil sean los visibles, nada de eso cambia dónde están
dentro de ⟨g³⟩. Con la copia 1 fija, romper grupos ocultos cambia la hipercarga, pero no la
estructura N = 2. Esta línea mira, por tanto, **las otras copias**: los factores SU(3) y SU(2)
que aparecen en las copias 0, 2 y 3 según sus etiquetas de Kac. La variante E8³ queda sin
empezar.

**Qué es «un par».** Un quark izquierdo es un triplete de color y un doblete débil: un (3,2).
Para cada factor SU(3) del grupo sin romper (en cualquier copia) y cada factor SU(2) (en
cualquier copia), se descompone el espectro quiral bajo ese SU(3) × SU(2); las demás cargas
cuentan como multiplicidad. Luego se cuentan los (3,2) menos los (3̄,2). Si salen exactamente 3
(o −3), ese par puede hacer de color × débil con tres familias. Para el par visible es la cuenta
(s, t) de R099/R116. Lo comprobamos en P2: sale (s, t) = (−3, 0), y la búsqueda recupera
k_Y = 5/3 y 17/3.

**Por qué importa el factor N = 2.** Los umbrales de cuerda (correcciones de las partículas
pesadas de la cuerda a las tres constantes) vienen de los planos internos que algún elemento del
orbifold deja fijos (R230). En el plano 2 manda la teoría de ⟨g³⟩: sus bosones gauge son las
raíces α con 3·V·α entero.

* Si el color y el débil están en el mismo factor simple de esa teoría, la traza con Q_color² y
  con Q_débil² es la misma función. El plano 2 no mueve Δ₃ − Δ₂.
* Si están en factores distintos, sí puede moverlo. El coeficiente es b′₃ − b′₂, donde b′ es
  (1/6) × la suma de los coeficientes b de los sectores N = 2 del plano.

**Qué hace falta.** Partimos de la fórmula de un lazo de R230:

  α_a⁻¹(M_Z) = k_a α_cuerda⁻¹ + (b_a/2π)·ln(M_cuerda/M_Z) + Δ_a/(4π).

* b_a es el coeficiente de la evolución (cuántas partículas sienten la fuerza a).
* k_a es el nivel: 1 para SU(3) y SU(2), y k_Y para la hipercarga.
* Δ_a son los umbrales.

`gauge_running.ky_needed(k_Y)` resuelve qué umbrales hacen falta para obtener los valores
medidos: sin²θ_W(M_Z) = 0,2312 y α_s(M_Z) = 0,118. Toma el contenido del MSSM, M_SUSY = 1 TeV y
la hipercarga normalizada Y/√k_Y. La respuesta se da como x = (Δ₂ − Δ_Y)/(4π) e
y = (Δ₃ − Δ₂)/(4π):

| k_Y | x | y |
|---|---|---|
| 5/3 (R241) | +3,24 | +1,73 |
| 23/12 | +6,18 | +1,77 |
| 2 | +7,00 | +1,79 |
| 8/3 | +11,7 | +1,88 |
| 17/3 | +19,0 | +2,13 |

El y que hace falta apenas cambia. El x crece deprisa con k_Y. Es el efecto de R242: un k_Y mayor
baja sin²θ_W.

## R245 · Con la copia 1 fija, el par visible siempre está en un SO(10) (numérico, exacto)

Las raíces de la copia 1 que sobreviven en ⟨g³⟩ son las α de E6 con 3·V₁·α entero. V₁ es la
parte de V en la copia 1, y es la misma en todos los puntos del barrido. Así que son siempre las
mismas 40 raíces: un SO(10) (dimensión 45, rango 5) que contiene SU(3)_c × SU(2)_s × SU(2)_t.
Las otras copias no pueden añadir raíces a ese factor, porque una raíz de N(E6⁴) vive en una sola
copia. Lo comprobamos con `n2_gauge_components` en tres puntos muy distintos
(`test_visible_pair_always_in_one_so10`):

* P2;
* el punto TRI, con Kac 000100 en las copias 2 y 3;
* el punto BEST, con la copia 0 desplazada.

**Consecuencia.** R241 decía «Δ₃ − Δ₂ = 0 en el plano 2 en los 48 puntos k_Y = 5/3». Vale para
**todas** las lecturas visibles del barrido: las 312 de R116 con cualquier k_Y, y también las que
rompen grupos ocultos, como R115.

Lo que no es universal es el valor de b′ del SO(10) visible:

* 0 en P2;
* −8/3 en BEST = (0300, 000103, 210010);
* 8 en 1031/030000/000000.

Depende de los hipermultipletes de los sectores torcidos, que mezclan copias. Para Δ₃ − Δ₂ da
igual, porque el color y el débil comparten ese b′.

## R246 · Tres familias con el color o el débil de otra copia (numérico)

**Barrido.** `scripts/astra_line14_pairs.py` recorre los puntos en un orden fijo:

* primero los 389 con y₀ = 0, todos;
* luego el resto, barajado con la semilla 20261216.

Se saltan las tres imágenes minúsculas de la copia 0 (0006, 0060, 6000), que repiten y₀ = 0
punto a punto (R117, R240). El barrido se paró en 2867 puntos: los 389 y 2478 de los 15005
restantes, un 16,5 %. Así no pasaba de un par de horas de CPU compartida. Para cada punto se
calculan:

* el espectro quiral neto, por el camino rápido de R114;
* los factores sin romper;
* la cuenta de (3,2) netos de cada par SU(3) × SU(2).

**Resultado** (`test_scan_summary`):

| | |
|---|---|
| puntos barridos | 2867 (389 con y₀ = 0) |
| puntos con algún par nuevo de 3 familias | 551 (12 con y₀ = 0) |
| pares nuevos | 1202 |
| … que pasaron la etapa 2 | 572 (los 72 de y₀ = 0 y 500 más) |
| … con color y débil en el mismo factor de ⟨g³⟩ | 14 (siempre dentro de un SO(10) oculto) |
| … con color y débil en el mismo factor de ⟨g²⟩ | 0 |

Hay pares nuevos de todos los tipos de copia. Algunos no usan la copia 1 para nada: color de la
copia 2 con débil de la 2, de la 3, etc. En ningún par nuevo aparece un octete o un sextete de
color, ni un triplete débil.

**El ejemplo TRI.** Con Kac 000100 en las copias 2 y 3, cada una deja SU(3) × SU(3) × SU(2) ×
U(1). Es E6 sin el nodo central: una trinificación con un SU(3) roto a SU(2) × U(1). El par
visible da (s, t) = (−1, −1). Pero el segundo SU(3) de la copia 2 (y el de la copia 3) da
exactamente 3 dobletes de quarks netos con **cualquiera** de los cuatro SU(2): los dos visibles y
los de las copias 2 y 3 (`test_hidden_three_family_pairs`). En ⟨g³⟩ el color queda en un SU(6)
(dim 35) y el SU(2) de la copia 2 en un SU(2) aparte (dim 3).

## R247 · 36 pares con hipercarga; ninguna con k_Y = 5/3 (numérico)

Para cada par nuevo usamos la búsqueda por etapas de R115, que es completa: primero Q, luego D,
L y E (`staged_search`). La hipercarga Y tiene que cumplir:

* ser ortogonal al U(1) anómalo;
* conmutar con el color, con el débil y con todos los demás factores, que quedan sin romper.

Añadimos los cortes de primer momento de R115 (`moment_cuts`): son condiciones necesarias y
reducen la dimensión.

| | pares | con hipercarga |
|---|---|---|
| y₀ = 0 | 72 | **0** |
| copia 0 desplazada | 500 | **36** (27 puntos) |

En los 72 de y₀ = 0 la búsqueda falla siempre en la etapa D: la de los tripletes de color sin
carga débil. En TRI (`test_hidden_pair_has_no_kept_hypercharge`):

* los 3 (3,2) se fijan en Y = 1/6, y eso obliga a 3 antitripletes a tener Y = 1/3 (los d^c);
* los demás tripletes llegan en bloques que son multipletes de grupos ocultos, de 3 y de 6
  estados, y cada bloque entero tiene una sola Y;
* con sólo 2 direcciones U(1) libres no se pueden formar a la vez los 3 u^c y todos los pares
  (R, Y) + (R̄, −Y).

Si se deja romper un factor, cada uno por turno, sí aparecen soluciones en 6 pares de y₀ = 0
(color visible, débil de la copia 3). La búsqueda con todo roto no termina: más de 15 min por
par.

**Las 36 soluciones** (`test_new_hypercharge_live` recalcula una):

* tipos (copia del color, copia del débil): (3,1) 11, (2,2) 10, (2,1) 8, (3,3) 6, (1,2) 1;
* el color siempre en un SU(6) de ⟨g³⟩, salvo el par (1,2), que está en el SO(10) visible; el
  débil en un SO(10) (19 pares) o en un SU(2) suelto (16), y una vez en el SO(10) de la copia 2;
* k_Y: 23/12, 2, 8/3, 19/6, 10/3, 11/3, 14/3, 17/3, … hasta 278/3, **nunca 5/3**. El menor es
  23/12 ≈ 1,92. Sale en el punto 3011/300100/011002, que admite 28 hipercargas.

Exactamente 3 familias del Modelo Estándar, más pares vectoriales y estados con Y = 0, sin
anomalías. Los exóticos, como en R116, tienen carga eléctrica fraccionaria. Siguiendo la regla
de mente abierta, son preguntas abiertas.

## R248 · El cribado de unificación: ninguno pasa (numérico)

`scripts/astra_line14_screen.py` hace lo siguiente para cada par con hipercarga y cada Y
distinta (58 en total, todas determinadas, ninguna en un subespacio con k_Y libre):

* calcula, desde los 35 sectores del orbifold (R230), el b sin masa y los b′ de los planos 2 y 3
  para Y/√k_Y, SU(2) y SU(3);
* predice sin²θ_W y α_s con k_Y y el contenido del MSSM;
* busca tamaños X₂, X₃ ≥ 2,07 en la fórmula de referencia Δ = b′₂X₂ + b′₃X₃ (R233) que den el
  (x, y) que hace falta.

Tres patrones (`test_unification_screen`):

| color ⟨g³⟩, débil ⟨g³⟩ | filas | plano 2: b′₃ − b′₂ | plano 3: b′₃ − b′₂ | b′₂ − b′_Y |
|---|---|---|---|---|
| SU(6), SU(2) | 28 | 0 | 0 | |
| SU(6), SU(2) | 4 | −32 | 0 | |
| SU(6), SO(10) | 23 | **+8** | −6 | < 0 en el plano 2 |
| SU(6), SO(10) | 1 | +4 | −6 | < 0 en el plano 2 |
| SO(10) visible, SO(10) copia 2 | 2 | 0 | **+6** | < 0 en los dos |

**Lectura.**

* En el patrón SU(6)/SO(10) el plano 2 empuja a α_s en la dirección buena: es el primer caso de
  esta línea. Pero el plano 3 empuja en contra. Además Δ₂ − Δ_Y sale negativo justo donde hace
  falta +6 a +19. Las soluciones de la referencia geométrica piden X negativos.
* En el patrón SU(6)/SU(2) los b′ del color y del débil coinciden en los dos planos, así que el
  término sin masa no mueve Δ₃ − Δ₂, igual que en P2.
* El caso de menor k_Y (23/12, en el patrón SU(6)/SU(2)) da, sin umbrales,
  sin²θ_W = 0,1997 y α_s = 0,37. Con los de referencia da 0,204 y 0,31. Muy lejos.

**En ningún par hay X₂, X₃ ≥ 2,07 que ajusten.** Las 28 filas en que el sistema tiene solución
única piden algún X negativo. En 24 el sistema no tiene solución, porque b′₃ − b′₂ = 0 en los dos
planos. En 6 k_Y > 12 y no se intenta. Como en
R241, el x pedido no se alcanza. Ahora además k_Y > 5/3 lo hace mucho mayor (tabla de arriba).
La tarea 3 (vacío MSSM y dos lazos para la clase que pase) **no aplica**: no pasa ninguna.

**Reservas.** Aquí no hay módulos T (R233), así que X₂ y X₃ no se pueden ajustar. Sus valores
de verdad son constantes de la red rígida, y no están calculados. La referencia geométrica sólo
sirve para el signo y el orden de magnitud: es un **argumento físico**. Los b′ sí son exactos.

## Qué significa para el objetivo

* El fallo de unificación de P2 tiene una causa estructural más amplia de lo que se creía: **la
  copia 1 fija** (R245).
* Salir de la copia 1 es posible y da modelos nuevos. Hay tres familias con el color o el débil
  en otras copias (R246) y 36 pares con hipercarga del Modelo Estándar exacta, con el color y el
  débil en factores N = 2 distintos (R247).
* Pero esos modelos pagan con la normalización de la hipercarga: k_Y ≥ 23/12. Con eso, y con los
  signos de los b′, la unificación sencilla (MSSM ligero más umbrales de cuerda) **falla en
  todos** los probados (R248).
* Es un resultado negativo sobre la unificación sencilla, no sobre la consistencia: anomalías,
  quiralidad e invariancia modular no se tocan. Los exóticos y las 28 hipercargas de un punto
  son preguntas abiertas.

## Siguiente paso

1. **Cambiar la copia 1**: barrer otros desplazamientos visibles de orden 6 (no sólo 000123),
   con el color y el débil en la copia 1 pero en factores distintos de ⟨g³⟩. Por ejemplo, una
   copia 1 cuyo 3V deje SU(6) × SU(2) con el débil en el SU(2). Es la única salida que conserva
   un k_Y pequeño y que R245 no cierra.
2. Terminar el barrido por pares: faltan 12527 puntos desplazados, unas 3 h de una CPU. Hacer la
   etapa 2 en todos los pares y la búsqueda con un factor roto en los de patrón SU(6)/SO(10).
3. La constante de la red rígida en el plano 2 (análoga a la de R235) para el patrón
   SU(6)/SO(10): es lo único que podría cambiar el balance de signos.
4. La variante E8³ (tarea 4 de astra-line8) sigue sin empezar.

## Límites

* Barrido parcial: los 389 puntos con y₀ = 0 completos, y una muestra al azar del 16,5 % del
  resto. La etapa 2 cubre 572 de los 1202 pares nuevos.
* Los pares usan sólo factores simples SU(3) y SU(2).
* Las búsquedas de hipercarga son completas con los factores elegidos sin romper. Sólo 3 de las
  572 llegaron al límite de nudos (20000 por etapa).
* b′ exactos (cuentas enteras; fases con tolerancia 1e-7), como en R230. El valor de Δ (la
  constante de la red rígida) no está calculado.
* Un lazo, MSSM, M_SUSY = 1 TeV.
* Sólo primos 2 y 3.

## Referencias

* L. Dixon, V. Kaplunovsky, J. Louis, Nucl. Phys. B355 (1991) 649 (umbrales en orbifolds).
* V. Kaplunovsky, arXiv:hep-th/9205070 (escala de cuerda y umbrales).
* V. Kac, *Infinite dimensional Lie algebras*, 3.ª ed., Cambridge 1990, cap. 8 (etiquetas de Kac).
