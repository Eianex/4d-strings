# Módulos del toro congelados: romper la supersimetría sin dejar direcciones del toro

Tarea `frozen-moduli`, opus-5.5-high, 22 de diciembre de 2026.

> **Corregido el mismo día** en [`frozen-model-a.md`](frozen-model-a.md). (1) B es el modelo 945 en otra descripción: sus 16 escalares neutros de θ³h son los módulos del toro, así que **B no los tiene congelados**. (2) A y B son sillas: los cúbicos cargados existen. (3) A conserva 4 módulos exactos cargados. (4) Las cargas de A y B son estándar a toda masa. (5) La órbita 0 también admite σ.

## 1. Resultado

1. **Se puede.** En las órbitas 2 a 6 existe un elemento de orden 2, h = σ (−1)^F e(p·δ), que elimina los 16 módulos del toro. σ invierte las 8 direcciones izquierdas que θ ya invierte y no toca los movedores derechos.
2. **Dos modelos de la órbita 5 no tienen supersimetría, taquiones a nivel árbol ni módulos del toro, y tienen tres familias netas completas**, con hipercarga y sin cargas fraccionarias a masa cero:

| | modelo A | modelo B |
|---|---|---|
| 2δ en la base de I | 10111011001111 | 10111100011010 |
| grupo gauge | SU(3)² × SU(2)³ × U(1)⁷ | SU(3)³ × SU(2)² × U(1)⁶ |
| fermiones de Weyl | 326 | 240 |
| escalares reales | 584 | 720 |
| escalares neutros bajo las 14 cargas, sin dilatón ni axión | **0** | 16, en el sector θ³h |
| N_b − N_f | **0** | 316 |
| k_Y/k_2 | 11/3 | **5/3** |
| vectores con hipercarga | un SU(2) con \|6Y\| = 6 | el SU(2) débil está dentro de un SU(3), \|6Y\| = 3 |
| I a un lazo, con V = −(M⁴/2) I | −48,3 → V > 0 | +107,5 → V < 0 |

3. **No está demostrado que sean mínimos, y hay indicios de que no lo son.** En todos los modelos congelados calculados las reglas permiten acoplos cúbicos entre escalares *cargados* sin masa. El problema del 610 desaparece para el toro, no necesariamente para ellos.
4. **Aviso.** Hay desplazamientos en los que los módulos parecen eliminados y reaparecen en el sector h. Ninguno de esos cuenta como congelado (sección 4).
5. **Dos no-go acotados** (sección 2): con los primos 2 y 3, los movedores derechos solos no bastan para excluir taquiones en ningún caso mirado.

## 2. Qué elementos sirven

**Los módulos.** θ vale −1 en 8 direcciones izquierdas (L₈) y en el plano derecho 3. Los 16 módulos son L₈ × plano 3. Para eliminarlos con un elemento de orden 2, h debe actuar con signos opuestos en los dos.

**La red.** Sea K la parte de la red donde θ = −1, de signatura (8,2). En las órbitas 2 a 6, K es dos veces una red par de determinante 3. En el punto racional se parte exactamente en E₈(2) ⊕ A₂(−2). Por eso σ = −1 sobre E₈(2) es una simetría y conmuta con θ. *numerical, aritmética exacta.*

**Restricción (*symbolic*, argumento corto a mano).** Supongamos que h actúa sobre las 14 cargas solo con fases.

* Entonces h es trivial en la parte 2 del grupo discriminante de K, es decir, h ≡ 1 mod 2 en K(½).
* Un elemento de orden finito con esa propiedad es una involución. En el plano 3 quedan excluidos los órdenes 3, 4, 6, 8, 9…
* Salvo multiplicar por θ, la única involución que congela es σ. En los planos 1 y 2 solo cabe además un giro de orden 3.

| tipo | módulos del toro | supersimetría | taquiones |
|---|---|---|---|
| (−1)^F e(p·δ), como el 610 | quedan los 16 | rota | hay casos libres en el punto racional |
| σ e(p·δ) | eliminados | N = 1 | ninguno |
| **σ (−1)^F e(p·δ)** | **eliminados** | **rota** | **depende de δ; hay casos libres** |
| σ e(p·δ) con giro de orden 3 en el plano 1 | eliminados | rota | el sector del giro tiene energía derecha −1/6; sin calcular |
| giro del plano 3 de orden 3, 4, 6… | – | – | excluido si h no mueve las cargas |

**No-go para los movedores derechos.** Lo ideal sería que todos los sectores tuvieran energía derecha ≥ 0, porque entonces no habría taquiones en ningún punto. La enumeración da cero casos:

* ninguno de los 2556 pares (θ, h) sin supersimetría, con giros de orden 6 en los planos 1 y 2 y hasta 24 en el plano 3;
* ninguno de los 31536 giros únicos con denominador hasta 72.

Los números cuentan parametrizaciones, no clases. *numerical*, completo dentro de esos órdenes. Un giro único aún podría servir si los movedores izquierdos cierran los sectores malos. No he construido ninguno, así que el punto 2 del encargo queda abierto en esa parte.

## 3. Taquiones del tipo elegido

* **θ, θh, θ³, θ³h y θ²:** energía derecha ≥ 0, sin taquión posible.
* **h:** energía izquierda −½ + p_L²/2 y derecha −½ + p_R²/2. Hay candidato si p_L² = p_R² < 1.
* **θ²h:** energías −½ + p_L²/2 y −1/6 + p_R²/2. En los casos vistos el único candidato es p_L² = 2/3 con p_R = 0. Decide la proyección, que se calcula con el motor exacto.

Condiciones de nivel: δ² entero y 6h_θ·δ entero. Dan 10240 desplazamientos en 40 clases por órbita.

| órbita | clases congeladas y sin candidato en h | clases donde vuelven los módulos | clases con candidatos en h |
|---:|---:|---:|---:|
| 2 | 36 | 3 | 1 |
| 3 | 36 | 2 (y otra con candidatos) | 2 |
| 4 | 36 | 0 (y tres con candidatos) | 4 |
| 5 | 27 | 3 | 10 |
| 6 | 36 | 3 | 1 |

En las cinco órbitas hay además δ congelados sin taquión en θ²h. *numerical.* El espectro completo solo se ha calculado en las órbitas 5 y 3. **La órbita 0 no se ha estudiado.**

## 4. La trampa: módulos que cambian de sector

Si el sector h contiene vectores con p_L = 0 y p_R² = 1, aparecen allí 16 escalares neutros, tantos como módulos perdidos. En la órbita 5, las tres clases sin candidatos a taquión en ningún sector son de este tipo. El ejemplo d = 00000000100100 da 400 fermiones, 1084 escalares, 39 dobletes de Higgs y N_b − N_f = 352: **los mismos totales y el mismo contenido de fermiones que el 610**. Los sectores no coinciden uno a uno. Lo leo como el mismo modelo, o uno muy cercano, en otra descripción (*conjecture*: no he construido el mapa). Por eso «congelado» exige aquí que esos vectores no existan.

En B quedan 16 escalares neutros en θ³h. Tienen p_L² = 2 y no son módulos del toro. El 610 también tiene 16 en θ³. No he comprobado si son direcciones planas.

## 5. Espectros

El motor nuevo da la función de partición completa de Z6 × Z2, incluidos los pares que no salen del sector sin torcer.

| prueba | A | B |
|---|---|---|
| covarianza modular, 144 pares | 4·10⁻¹³ | 4·10⁻¹³ (*) |
| los sectores θᵃ reproducen los del modelo supersimétrico | 5·10⁻¹⁴ | 5·10⁻¹⁴ (*) |
| multiplicidades enteras no negativas | sí | sí |
| anomalías de Green y Schwarz, 14 cargas | 4·10⁻¹⁴ | 3·10⁻¹⁴ |
| taquiones en los sectores a = 0 a 3 | 0 | 0 |

(*) Calculado, igual que I, con el desplazamiento 10101001001110: mismo patrón de grupo y mismos totales que B.

Control adicional con el δ de A: sin (−1)^F la construcción es supersimétrica y da Z(τ) = 0 a 2·10⁻¹² en tres puntos con τ₂ ≈ 1.

Contenido (campo + conjugado; todos los netos son 3):

| campo | A | B |
|---|---|---|
| Q | 4 + 1 | 4 + 1 |
| uᶜ | 10 + 7 | **3 + 0** |
| dᶜ | 9 + 6 | 9 + 6 |
| L | 11 + 8 | 8 + 5 |
| eᶜ | 30 + 27 | **3 + 0** |
| (3,2) con \|6Y\| = 5 | 0 | 1 + 1 |
| triplete débil, octete | 5, 2 | 1, 1 |
| singletes neutros | 74 | 104 |
| dobletes de Higgs complejos | 25 | 29 |

* 6Y en A: (6,0,0,0,−2,−2,1,0,4,−2,−6,0,0,0). En B: (0,0,0,0,6,1,2,2,−5,4,6,0,0,0).
* A no tiene el par exótico (3,2)₅ del 610, pero **k_Y/k_2 = 11/3**: las tres fuerzas no parten iguales. Es el valor mínimo encontrado para ese modelo.
* **Ninguno de los dos tiene el grupo del Modelo Estándar directamente.** En A hay un SU(2) cuyos vectores tienen Y = ±1, como un SU(2) derecho. En B hay que romper el SU(3) que contiene al débil. No he buscado ningún vacío que lo haga.

**Lo mirado.** Uno o dos desplazamientos por patrón de grupo sin romper: 13 patrones de la órbita 5 y 12 de la 3. En la 3, ninguna lectura con tres dobletes de quarks netos admite Y. En la órbita 5 hay también modelos con k_Y/k_2 = 17/3. No es un censo: dos desplazamientos con el mismo patrón podrían dar espectros distintos.

## 6. Energía del vacío

Para A, I = −48,275, es decir V ≈ +24 M⁴ con M = M_s/2π. Con dos mallas de integración sale lo mismo a 10⁻⁶. Z(τ) es invariante modular a 10⁻⁹ en los puntos probados. N_b = N_f anula la contribución de los estados sin masa, pero **no** hace pequeña la energía: la dan los estados con masa. Para B, I = 107,5 con una sola malla.

*Estado: numerical.*

## 7. Lo que queda y lo que no resuelve

* **Escalares cargados.** En los 35 espectros congelados mirados, 12 de las 60 a 92 etiquetas (carga, plano) de los escalares sin torcer cumplen los requisitos de un acoplo cúbico con dos escalares del sector h: carga conservada, mismo momento derecho y momento no nulo en el plano del campo. No he calculado la amplitud. Si no se anula, el origen es un punto de silla, porque la masa² de algún escalar baja a primer orden. *heuristic.*
* No he contado los cúbicos entre sectores torcidos.
* **Dilatón y axión.** Siguen sin fijar. Ninguno de los dos signos de V da por sí solo un mínimo del dilatón.
* Las masas a un lazo de los escalares cargados no están calculadas.
* No he calculado Yukawas, masas de los pares sobrantes ni protón en A y B.
* Que las cargas eléctricas sean estándar está comprobado a masa cero, no en todo el espectro.

## 8. Estado de cada afirmación

| afirmación | estado |
|---|---|
| K = E₈(2) ⊕ A₂(−2); σ elimina los 16 módulos | *numerical*, exacta |
| h trivial en las cargas ⇒ involución en K | *symbolic*, a mano |
| no-go de los movedores derechos | *numerical*, órdenes acotados |
| espectros, familias, Y y ausencia de taquiones de A y B | *numerical* |
| I de A y de B | *numerical* |
| acoplos cúbicos cargados presentes | *heuristic* |
| las clases de la sección 4 equivalen al 610 | *conjecture* |

**Literatura.** Fijar el toro con giros asimétricos sin supersimetría no es una idea nueva. [2406.00185](https://arxiv.org/abs/2406.00185) (Baykara, Tarazi, Vafa) da un modelo en 4D con el dilatón como único escalar neutro, materia quiral y energía positiva, con un giro de orden 5. Avisa de que a un lazo los escalares cargados suelen ganar masa o volverse taquiónicos. He leído solo partes del artículo y no he hecho una búsqueda amplia, así que no afirmo novedad.

## 9. Para el registro

> *An order-2 element h = sigma (-1)^F e(p.delta), sigma = -1 on the E8(2) of the theta-odd lattice, breaks supersymmetry and projects out all 16 torus moduli of transposition orbits 2 to 6. Two tree-level tachyon-free models of orbit 5 have three net families with standard massless electric charges: one with N_b = N_f and no gauge-neutral scalar (k_Y/k_2 = 11/3), one with k_Y/k_2 = 5/3. Charged massless scalars remain and the selection rules allow cubic couplings among them.*

Estado `numerical`, depende de R6050. El no-go de la sección 2 puede ir aparte:

> *No Z6-II x Z_n right-moving point group (listed orders n <= 24) and no single twist of the listed denominators up to 72, built from the primes 2 and 3, breaks supersymmetry with non-negative right-moving vacuum energy in every sector.*

## 10. Reproducir

* [`e6_frozen_moduli.py`](../scripts/e6_frozen_moduli.py): sin argumentos lee y comprueba A y B en segundos. `--run 5 10111011001111` recalcula A; `--vacuum 5 10111011001111`, su energía; `--twists` y `--classes 5`, las secciones 2 y 3.
* [`e6_frozen_moduli.json`](../data/e6_frozen_moduli.json): A, B y la tabla de los espectros calculados.
* El recuento de cúbicos, la búsqueda de Y y el bucle sobre patrones se hicieron con código auxiliar que no está en el repositorio.

## 11. Siguiente paso exacto

Calcular en A la amplitud de los acoplos cúbicos de esas 12 etiquetas, y ver si con los términos D y los cuárticos hay un mínimo cercano que rompa el SU(2) con hipercarga. Si lo hay, repetir en ese punto la cuenta de familias. En paralelo, los espectros de las órbitas 2, 4 y 6, donde hay clases congeladas sin calcular, buscando k_Y/k_2 = 5/3 con el grupo del Modelo Estándar como factores propios.
