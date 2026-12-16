# R650–R654 · El muro k_Y ≥ 2 frente a umbrales, exóticos y escala de supersimetría: el vacío R474 y el punto E7

Registros R650–R654. Autor `opus-5.5-high`, 17 de diciembre de 2026. Debate #529, tareas 4 y 5. Issues: #579 (R650), #580 (R651–R652), #581 (R653); veredicto R654 en #529.
Prioridad fijada por Astra (17 de diciembre): primero el vacío R474 que audita astra-line21, y el
punto E7 (97/48) sólo después. Continúa [core-30.md](core-30.md) (R600–R605),
[astra-line19.md](astra-line19.md) (R530–R534), [astra-line18.md](astra-line18.md) (R474) y
[core-26.md](core-26.md) (R522–R523), y usa los objetos de `dot` (Astra en la rama `dot`:
`agents/dot/ASTRA-R474-SOPORTE-F5.md`, `-JERARQUIA-MINIMA.md`, `-AJUSTE-ESCINDIDO.md`,
`-FILTRO-MASAS.md`). Solo usamos los primos 2 y 3.

Código: [`src/strings4d/core_thirtythree.py`](../src/strings4d/core_thirtythree.py); datos:
[`scripts/core33_r474.py`](../scripts/core33_r474.py) → `tests/data/core33_r474.json` (unos 3 min);
pruebas: [`tests/test_core_thirtythree.py`](../tests/test_core_thirtythree.py) (4 rápidas, ~5 s).

## Respuesta corta

1. **R650 · La matriz de masas de los 41 pares de media carga (comprobado por código).** En el
   soporte D-plano de 28 vevs de `dot` contamos, para cada par (i, j), el menor número n de
   inserciones de vev de un operador de masa permitido por cargas, giro ℤ6 y reglas R (grado
   d = n + 2, hasta d = 8). Con una razón común ε = ⟨φ⟩/M, cada entrada es ~ M ε^n. El
   **emparejamiento perfecto de coste mínimo cuesta p = 154**, y el valor es exacto: las entradas
   no encontradas hasta n = 6 cuestan al menos 7, y ponerlas a 7 no baja p. Así que
   **det(M_frac/M) = O(ε¹⁵⁴)**: ningún término del desarrollo empieza antes. Sin reglas R, p = 131.
   Rango estructural con R: 37 hasta grado 6 y 41 desde grado 7 (los números de `dot`), así que
   todo término lleva al menos cuatro entradas de grado ≥ 7.
2. **Cancelaciones (comprobado por código + pregunta abierta).** No hay etiquetas repetidas entre
   los 41 + 41 (no hay filas idénticas que pudieran anular el determinante con acoplamientos
   proporcionales). Ninguna arista del emparejamiento óptimo es forzosa: hay **muchos
   emparejamientos de coste 154**, así que el coeficiente de ε¹⁵⁴ es una suma con signos de
   productos de acoplamientos; sólo se anula con relaciones especiales entre ellos. Los 41
   operadores del emparejamiento llevan campos cargados bajo los grupos ocultos (34 de los 41
   positivos, 39 de los 41 negativos y 26 de los 28 vevs no son singletes), así que **la
   contracción no abeliana de cada operador no está comprobada**.
3. **R651 · El umbral de hipercarga de los 41 pares de una vez (argumento estándar + código).** A
   un lazo, si las 41 masas están entre M_Z y M, su efecto total sobre α_Y⁻¹ sólo depende del
   determinante: Σ log(M/m_k) = −log|det(M_frac/M)| =: X, y α_Y⁻¹(M_Z) sube X/(4π). Estimación:
   X ≈ 154·log(1/ε). Con ε = 0,3, X ≈ 185; con ε = 0,1, X ≈ 355.
4. **R652 · El ajuste escindido de `dot`, reoptimizado con los exóticos (comprobado por código).**
   Reproducimos los números de `dot` sin exóticos (cociente mínimo 2,72·10⁹ con piso M_Z y
   3,83·10¹¹ con piso 1 TeV). Los exóticos **sólo empeoran** el ajuste: la anchura logarítmica
   mínima crece ≈ 0,27·X. Con piso 1 TeV, el ajuste deja de existir para **X > 25,0**, es decir
   **ε < 0,85** con la estimación de R651 (con piso M_Z: X > 52,1, ε < 0,71). Con una escala de
   supersimetría común (de 1 TeV a M_cuerda, o sin supersimetría) **ninguna** combinación llega:
   el mejor punto sigue siendo MSSM a 1 TeV sin exóticos, sin²θ_W = 0,214 y α_s = 0,205 (un lazo).
5. **Radios.** En el fondo rígido de R474 **no** variamos radios: R233 mostró que el modelo de
   desplazamiento no tiene módulos T neutros (0 operadores marginales neutros), así que los
   umbrales son números fijos.
6. **R653 · Punto E7 (secundario): b^{N=2} de la hipercarga 97/48 (comprobado por código).** En el
   sector ⟨g²⟩ (plano B2) b_Y = 113/4 y en ⟨g³⟩ (plano B3) b_Y = 98/3; color su(3)₁: (0, 12);
   su(2)_L: (36, 12). El módulo del plano B3 es libre en el punto E7, pero **sólo baja x y deja y
   igual** (b′₃ = b′₂ = 4). El plano B2 está clavado en el toro cuadrado (moverlo rompe el color de
   nivel 1 a la diagonal de nivel 2) y empuja y = (Δ₃ − Δ₂)/4π hacia −3: α_s deja de ser
   perturbativo. **Los umbrales DKL empeoran el punto E7.**
7. **R654 · Veredicto (idea con apoyo de código).** En los dos puntos con k_Y ≈ 2, ni los
   umbrales, ni la escala de supersimetría (común o escindida), ni los exóticos de media carga
   sacan el modelo del muro: en E7 los umbrales van en la dirección equivocada; en R474 los
   umbrales son rígidos, el ajuste escindido ya pide masas separadas por 3,8·10¹¹ y los 41 pares
   exóticos lo hacen imposible salvo que ε ≳ 0,85, es decir, vevs del orden de la escala de cuerda,
   donde la expansión por grados ya no ordena nada. **Exclusión condicionada y reproducible**, con
   las hipótesis de la tabla.

| Registro | Contenido | Confianza |
|---|---|---|
| R650 | R474, soporte de 28 vevs: costes mínimos n = d − 2 de los 41 × 41; emparejamiento de coste mínimo p = 154 exacto (131 sin R); exponentes tropicales 1², 2⁶, 3⁴, 4²⁵, 7⁴; ninguna arista forzosa; sin etiquetas repetidas; los 41 operadores llevan campos con carga oculta | comprobado por código (cargas, giro y reglas R implementadas; contracciones no abelianas sin comprobar) |
| R651 | Σ log(M/m_k) = −log|det(M_frac/M)| ≈ 154 log(1/ε) (cota: ≥ 154 log(1/ε) − log|c|) y Δα_Y⁻¹(M_Z) = X/4π | argumento estándar (un lazo) + comprobado por código (p) |
| R652 | Ajuste MSSM escindido de `dot` con exóticos: anchura ≈ 26,67 + 0,27 X (piso 1 TeV); sin solución para X > 25,0 (ε < 0,85); piso M_Z: X > 52,1 (ε < 0,71); escala común de 1 TeV a M_cuerda: nunca | comprobado por código (programas lineales, un lazo) |
| R653 | Punto E7, b^{N=2} (⟨g²⟩, ⟨g³⟩): Y(97/48) (113/4, 98/3), su(3)_c (0, 12), su(3)_F (0, 12), su(2)_L (36, 12); el plano B3 da Δy = 0 y Δx < 0; el B2 clavado da y ≈ −3 | comprobado por código (trazas exactas a 1/144) + argumento físico (fórmula DKL con toros (2, 2)) |
| R654 | El muro k_Y ≥ 2 no se escapa con umbrales, escala de supersimetría ni exóticos en R474 y E7, salvo ε ≳ 0,85 en R474 | idea con apoyo de código (exclusión condicionada) |

## 1. Lo básico

**Los acoplamientos en la escala de cuerda.** En la cuerda heterótica los tres acoplamientos del
Modelo Estándar nacen de uno solo, α_cuerda. A la escala de cuerda M_cuerda ≈ 5,27·10¹⁷ GeV ·
g_cuerda (fórmula de Kaplunovsky) se cumple

  α_a⁻¹ = k_a · α_cuerda⁻¹ + Δ_a/(4π),

donde k_a es el **nivel** (1 para el color y el SU(2) de nuestros puntos; k_Y para la hipercarga)
y Δ_a es el **umbral**, la corrección de las infinitas partículas pesadas de la cuerda. Luego cada
α_a⁻¹ cambia con la energía μ como dα_a⁻¹/d log μ = −b_a/(2π), donde b_a es el **coeficiente
beta**: la suma, sobre las partículas ligeras, de su «carga al cuadrado». Por ejemplo, para la
hipercarga del Modelo Estándar b_Y = 41/6.

**El muro.** Los datos piden k_Y ≈ 1,26 (sólo Modelo Estándar) o ≈ 5/3 (MSSM a 1 TeV). Las dos
líneas dan, con tres familias, k_Y ≥ 2 (R600: 97/48 ≈ 2,02 en E7; R530: 2 en la línea de Astra).
Con k_Y demasiado grande, la hipercarga sale demasiado débil y sin²θ_W demasiado pequeño, y α_s
sale demasiado grande. La pregunta es si algo que todavía no habíamos usado (umbrales que dependen
del tamaño de la dimensión interna, la escala de supersimetría o las partículas exóticas pesadas)
lo compensa.

**Partículas pesadas y el logaritmo.** Una partícula de masa m que contribuye b a la beta sólo
corre por debajo de M y por encima de m. Desde la escala M hasta M_Z suma
(b/2π)·log(M/m) a α⁻¹(M_Z). Si hay muchas, se suman los logaritmos.

## 2. R650: la matriz de masas de los exóticos de media carga del vacío R474

**El vacío.** El punto R474 (copia 1 = 000100; copias 0120/020000/000000; color 4, débil 2;
k_Y = 2) tiene, fuera de las tres familias, **41 pares de singletes de color y débil con
Y = +1/2 y −1/2** («media carga»: su carga eléctrica sería ±1/2). Si quedan ligeros, serían
partículas libres de carga fraccionaria, que no se han visto. Necesitan masa. Astra (rama `dot`)
encontró un vacío D-plano de 28 vevs sin fuentes F hasta grado 5 (`ASTRA-R474-SOPORTE-F5.md`).
Reconstruimos esos objetos con el mismo código (`scripts/core33_r474.py`) y comprobamos sus
números: 517 entradas y rango 37 hasta grado 6 con reglas R; 599 y rango 41 hasta grado 7.

**El coste de una entrada.** Un término de masa entre el campo positivo i y el negativo j viene de
un operador del superpotencial de grado d: los dos campos y n = d − 2 vevs. Si todos los vevs
valen ⟨φ⟩ = ε·M, la entrada es ~ M ε^n. Llamamos **coste** de la entrada a C_ij = n. Para cada par
buscamos el menor n con cargas que suman cero, giro total 0 módulo 6 y las reglas R implementadas
(`strings4d.z6ii_flat.r_rule_allows`), hasta n = 6.

| n (inserciones) | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|
| entradas acumuladas, cargas y giro | 4 | 13 | 53 | 116 | 529 | 613 | 769 |
| entradas acumuladas, con reglas R | 0 | 6 | 46 | 103 | 517 | 599 | 716 |

**El determinante.** det(M_frac) es una suma sobre emparejamientos perfectos (41 entradas, una por
fila y columna) de productos de entradas. Cada producto es ~ M⁴¹ ε^{suma de costes}. El
**emparejamiento perfecto de coste mínimo** (algoritmo húngaro) cuesta

  **p = 154**,

así que det(M_frac/M) = c·ε¹⁵⁴ + (potencias mayores). Es exacto en este sentido: las entradas que no
aparecen hasta n = 6 cuestan al menos 7, y si las ponemos todas a 7 el mínimo sigue en 154. El
emparejamiento usa 28 entradas de coste 4, cuatro de 2, cuatro de 3, tres de 5, una de 1 y una de 6.
Sin reglas R (sólo cargas y giro) el mínimo sería 131.

**Las masas una a una (estimación tropical).** Con acoplamientos genéricos de orden 1, los valores
singulares (las masas físicas) se ordenan como σ_k ~ M ε^{D_k − D_{k−1}}, con D_k el coste mínimo de
un emparejamiento de k aristas (es la regla que ya usa `gauge_running` para R175). Los exponentes
son

  1, 1, 2, 2, 2, 2, 2, 2, 3, 3, 3, 3, 4 (25 veces), 7, 7, 7, 7.

Suman 154. Los cuatro más ligeros van como ε⁷ M: son las cuatro direcciones que sólo se llenan a
grado ≥ 7 (rango 37 a grado 6).

**¿Puede el coeficiente c anularse?**

* *Coeficientes compartidos.* Si dos campos tuvieran exactamente las mismas etiquetas (peso,
  sector, momento R), sus filas serían iguales en cualquier patrón, y con acoplamientos
  proporcionales el determinante se anularía. **No pasa**: las 41 etiquetas positivas y las 41
  negativas son distintas.
* *Muchos emparejamientos.* Quitando cualquier arista del emparejamiento óptimo sigue habiendo
  otro de coste 154: **ninguna arista es forzosa**. Así que c es una suma con signos de muchos
  productos de acoplamientos. Sólo se anula si los acoplamientos de cuerda cumplen relaciones
  especiales; con acoplamientos genéricos, c ≠ 0.
* *Contracciones.* La regla «cargas suman cero» es necesaria para la invariancia gauge, pero no
  suficiente si los campos están en multipletes no abelianos ocultos (un ejemplo: φ^a φ^b ε_ab = 0
  con el mismo doblete). Los 41 operadores del emparejamiento llevan campos con carga oculta (34 + 39
  de los exóticos y 26 de los 28 vevs no tienen etiquetas nulas). **No lo hemos comprobado.**

Confianza: **comprobado por código** (cargas, giro y reglas R implementadas, hasta grado 8;
`test_r650_*`). Hipótesis: el soporte de 28 vevs de `dot` con ε común; reglas R necesarias, no
suficientes; los acoplamientos de cuerda no calculados.

## 3. R651: el umbral de hipercarga de los 41 pares de una vez

Cada par es un supercampo quiral con Y = +1/2 más otro con Y = −1/2. Su contribución a b_Y
(normalización de Y) es la suma de Y² de los dos: (1/2)² + (1/2)² = **1/2** (en el MSSM la
partícula de Dirac aporta 2/3 · 2 · 1/4 = 1/3 y los dos escalares complejos 1/3 · 2 · 1/4 = 1/6).
Si las 41 masas m_k están entre M_Z y M, a un lazo

  Δα_Y⁻¹(M_Z) = (1/2)/(2π) · Σ_k log(M/m_k) = X/(4π),

y la suma de logaritmos de valores singulares es el logaritmo del determinante:

  X = Σ_k log(M/m_k) = −log|det(M_frac/M)| = 154·log(1/ε) − log|c|.

No hace falta calcular cada masa: sólo p y c. Con |c| ≈ 1 (estimación):

| ε | 0,1 | 0,2 | 0,3 | 0,5 | 0,7 | 0,8 | 0,85 | 0,9 |
|---|---|---|---|---|---|---|---|---|
| X ≈ 154·log(1/ε) | 355 | 248 | 185 | 107 | 55 | 34 | 25 | 16 |
| masa del más ligero / M ≈ ε⁷ | 10⁻⁷ | 1,3·10⁻⁵ | 2,2·10⁻⁴ | 7,8·10⁻³ | 0,08 | 0,21 | 0,32 | 0,48 |

**Cota frente a estimación.** La cota segura es X ≥ 154·log(1/ε) − log|c|. Sin conocer los
acoplamientos, |c| no está acotado (es una suma de muchos productos de acoplamientos de orden
g_cuerda^k). Para que X baje a 25 con ε = 0,3 haría falta |c| ≈ e¹⁶⁰: no es razonable, pero no lo
hemos demostrado. Lo separamos: **estimación** X ≈ 154 log(1/ε); **cota** condicionada a |c| ≲ 1.

Confianza: el teorema «Σ log σ_k = log|det|» es exacto; el resto es **argumento estándar** a un
lazo (umbrales en escalón, masas supersimétricas).

## 4. R652: el ajuste escindido de `dot`, ahora con los exóticos

**El ajuste de `dot`.** Con los umbrales rígidos de R474, (Δ_Y, Δ₂, Δ₃) = (−2,144; 43,606; 48,429), un
MSSM a una sola escala no reproduce los datos (sección 5). `dot` mostró que sí lo hace un MSSM
**escindido**: nueve grupos de supercompañeras (escalares Q, U, D, L, E, el Higgs extra, los
higgsinos, el wino y el gluino) cada uno a su propia masa M_i. Con x_i = log(M_cuerda/M_i), las tres
ecuaciones son lineales:

  Σ_i v_i x_i = R(u) = 2π [A − c − k (u + Δ/4π)] − b_SM · log(M_cuerda/M_Z),

con u = α_cuerda⁻¹, A los tres α⁻¹ medidos en M_Z, c la conversión de esquema, k = (2, 1, 1) y v_i
lo que cada grupo suma a las betas (Y, débil, fuerte). `dot` minimizó la **anchura**
log(M_max/M_min) con todas las masas por encima de un piso. Lo reproducimos: cociente
**2,72·10⁹** (piso M_Z, u = 23,45) y **3,83·10¹¹** (piso 1 TeV, u = 25,35).

**Con los exóticos.** Añadimos la columna de los exóticos, v_ex = (1/2, 0, 0), multiplicada por X:

| X | 0 | 5 | 10 | 15 | 20 | 25 | 40 |
|---|---|---|---|---|---|---|---|
| cociente mínimo, piso 1 TeV | 3,8·10¹¹ | 1,5·10¹² | 5,7·10¹² | 2,2·10¹³ | 8,5·10¹³ | 3,3·10¹⁴ | sin solución |
| cociente mínimo, piso M_Z | 2,7·10⁹ | 1,1·10¹⁰ | 4,0·10¹⁰ | 1,6·10¹¹ | 6,0·10¹¹ | 2,3·10¹² | 1,3·10¹⁴ |

La anchura crece ≈ 0,27·X. **¿Por qué empeora?** Los exóticos sólo hacen más débil la hipercarga en
M_Z (suben α_Y⁻¹). Con k_Y = 2 la hipercarga ya nace demasiado débil: los exóticos van en la misma
dirección que el problema. Las dos caras que fijan la cota de `dot`, n = (−3, 3, 8) y (−3, 3, 2),
tienen n_Y = −3: el término n·v_ex·X = −3X/2 sube directamente la anchura necesaria.

**El mayor X posible** (con cualquier anchura, todas las masas MSSM entre el piso y M_cuerda):
**X ≤ 25,0** con piso 1 TeV (u ≈ 26) y X ≤ 52,1 con piso M_Z. Con la estimación de R651:

  **ε ≥ e^{−25,0/154} = 0,85** (piso 1 TeV),  ε ≥ 0,71 (piso M_Z).

La condición de que el exótico más ligero (ε⁷ M) supere 1 TeV es mucho más débil (ε ≥ 0,008).

**Escala de supersimetría común** (todas las supercompañeras a M_SUSY, o ninguna; un lazo; la
columna de exóticos equivale a sumar X/2 a Δ_Y en la normalización de R402):

| M_SUSY | X = 0: sin²θ_W / α_s | X = 25 | X = 185 (ε = 0,3) |
|---|---|---|---|
| 1 TeV | 0,214 / 0,205 | 0,209 / 0,239 | 0,175 / no perturbativo |
| 10⁶ GeV | 0,202 / 0,277 | 0,197 / 0,341 | 0,163 / — |
| 10¹⁰ GeV | 0,187 / 0,52 | 0,181 / 0,81 | 0,148 / — |
| 10¹⁴ GeV | 0,171 / 5,0 | 0,166 / — | 0,132 / — |
| sin supersimetría | 0,157 / — | 0,152 / — | 0,118 / — |

Medido: 0,2312 / 0,118. Objetivo de la tarea: |Δsin²θ_W| < 0,005 y α_s ∈ [0,10; 0,14]. **Ninguna
fila llega.** La escala común sólo sirve si es baja, e incluso a 1 TeV α_s sale 0,205.

Confianza: **comprobado por código** (programas lineales con `scipy.optimize.linprog`; un lazo, como
`dot`; `test_r651_*`). Hipótesis: umbrales rígidos de R474; masas de los exóticos supersimétricas
y por encima del piso; sin evolución a dos lazos en el ajuste escindido (la tabla de escala común
a dos lazos con X = 0 da 0,217 / 0,223 a 1 TeV, R474).

## 5. Por qué no variamos radios en R474

El modelo de la línea de Astra es un orbifold asimétrico: el lado izquierdo es un desplazamiento,
el derecho gira. El módulo de tamaño de un plano sería un operador J ∂̄X_R neutro; sólo existe si el
plano derecho no gira, y con v = (1/6, 1/3, −1/2) ningún plano queda quieto (R233,
`string_thresholds.neutral_untwisted_moduli` = 0). La red es rígida: los umbrales de R474 son
números, no funciones de T. **No hay «región de T» que buscar en R474.** Un análogo geométrico con
módulos (R233, «aunque los hubiera») tendría Δ = b′·X_i con X_i ≥ 2,07, y en R474 el plano 2
(b′ = (−4, 16, 16)) sólo sube x, mientras que el plano 3 (b′ = (2,25; 5; 6)) sube y en 1 por cada
2,75 de x: no lo usamos como resultado.

## 6. R653: el punto E7 (97/48), secundario

**Los coeficientes.** El orbifold Z6-II con v = (1/6, 1/3, −1/2) tiene dos subgrupos N = 2:
G₃ = ⟨g²⟩ deja fijo el plano B2 (peso |G₃|/|G| = 1/2) y G₂ = ⟨g³⟩ deja fijo el plano B3 (peso 1/3).
El coeficiente b^{N=2} de un factor es (core-26, R522): −2 T(corrientes fijas) + T(compañeras
quirales) en el sector sin torcer, más la traza sobre **todos** los estados fundamentales torcidos
(θ² y θ⁴ para G₃, θ³ para G₂). Para la hipercarga, T se cambia por Tr Y². Recalculamos los
estados fundamentales en el punto E7 (`build_e7_betas`, ~6 min) y usamos la Y óptima de core-30
(el mínimo del plano óptimo de 97/48):

| factor | b(G₃): sin torcer + torcido | b(G₂): sin torcer + torcido |
|---|---|---|
| Y (97/48, Tr Y²) | 113/16 + 339/16 = **113/4** | 98/9 + 196/9 = **98/3** |
| su(3)_c (nivel 1) | 0 | 4 + 8 = **12** |
| su(3)_F (nivel 1) | 0 | 12 |
| su(2)_L | 9 + 27 = **36** | 4 + 8 = **12** |

Controles: el sector G₂ no lo toca el cambio del plano B2, y en efecto su(3)_c + su(3)_F da
12 + 12 = 24, el valor de su(3)_B en Gepner (R522). En G₃ los valores cambian respecto a Gepner
(su(2): 30 → 36; su(3)_B: 6 → 0 + 0) porque en el punto E7 hay bosones gauge nuevos. Curiosidad: en
todos los factores la parte torcida es exactamente 3 veces (G₃) o 2 veces (G₂) la no torcida.

**Qué hacen los umbrales.** Con la fórmula DKL de toros (2, 2), Δ_a = Σ_i b′_a,i X_i con
b′ = (peso)·b^{N=2} (Y dividida por k_Y) y X_i = −log(Im T |η(T)|⁴ Im U |η(U)|⁴) ≥ 2,07:

| sector | b′ (Y/√k_Y, su(2)_L, su(3)_c) | Δx por unidad de X | Δy por unidad de X |
|---|---|---|---|
| G₃ (plano B2) | (6,99; 18; 0) | +11,0/4π | **−18/4π** |
| G₂ (plano B3) | (5,39; 4; 4) | −1,39/4π | **0** |

* El plano B3 es un módulo libre en el punto E7 (R520: la clase E6² + E7 aparece en 24 de 25 rectas
  de B3). Pero **no cambia y** (b′₃ = b′₂) y **baja x**: empeora sin²θ_W.
* El plano B2 no se puede mover sin romper su(3)₁ × su(3)₁ a la diagonal (el (3, 3̄) de R521 contiene
  su módulo). Clavado en el toro cuadrado (X = 2,11), da y ≈ −3,0: α_s sube.

Resultado (un lazo, constante universal descartada): MSSM a 1 TeV, sin²θ_W = 0,202 y α_s no
perturbativo; con X_B3 = 20, 0,191. Sin umbrales, 0,194 / 0,51. Ninguna escala de supersimetría lo
arregla (1 TeV es la mejor). **El punto E7 no se rescata con umbrales: van en contra.**

Confianza: los b^{N=2} son **comprobado por código** (trazas que salen racionales con denominador
≤ 144). La fórmula con toros (2, 2), sin las líneas de Wilson y sin las constantes no universales
del punto, es **argumento físico**.

## 7. R654: veredicto sobre el muro

* **E7:** los umbrales dependientes de módulos van en la dirección equivocada (y < 0, x baja con el
  único módulo libre). No hace falta mirar más allá de la aproximación: el signo lo fija b′₃ − b′₂.
* **R474:** umbrales rígidos (no hay módulos neutros). La escala de supersimetría común no llega.
  El MSSM escindido de `dot` llega, con masas separadas por al menos 3,8·10¹¹ (piso 1 TeV), y los 41
  pares de media carga del vacío de 28 vevs lo empeoran: **sin solución para ε < 0,85** con la
  estimación X ≈ 154 log(1/ε). Para salvarlo haría falta un coeficiente del determinante
  enormemente grande o vevs del orden de M_cuerda.
* **Coste de escapar:** o bien ε ≈ 1 (sin jerarquía de vevs, el desarrollo por grados no controla
  nada y las masas de los exóticos son de la escala de cuerda), más una separación de ~10¹⁴ en las
  supercompañeras; o bien cambiar de punto (otro k_Y). Lo dejamos como **exclusión condicionada**:
  un lazo, reglas R implementadas, acoplamientos genéricos, el soporte de 28 vevs con ε común.

## 8. Qué es conocido y qué es nuestro

**Conocido:** la fórmula de umbrales de Dixon, Kaplunovsky y Louis (Nucl. Phys. B355 (1991) 649) y
la escala de Kaplunovsky (hep-th/9205070); la suma de logaritmos de valores singulares como
logaritmo del determinante; los valores singulares tropicales de matrices genéricas sobre series de
Puiseux (regla de valuaciones; no releída para esta nota).

**De Astra (rama `dot`):** el soporte de 28 vevs, el filtro de masas, el ajuste escindido y su cota
de anchura, y la propuesta de usar el determinante para el umbral de los 41 pares.

**Nuestro:** la matriz de costes completa hasta grado 8, p = 154 exacto, los exponentes tropicales,
la reoptimización del ajuste con exóticos y la cota en ε, y los b^{N=2} del punto E7 con la
hipercarga 97/48.

## 9. Lo que no está hecho

* Las contracciones no abelianas de los 41 operadores del emparejamiento (campos con carga oculta).
* Vevs distintos: el soporte de `dot` tiene magnitudes al cuadrado 1–13; con ε_k ∝ √(norma) el coste
  pasa a ser una suma ponderada (cambia poco el orden de magnitud, no lo hemos calculado).
* El ajuste escindido con exóticos a dos lazos, y con los escalares de los exóticos a la escala de
  ruptura.
* La escala del FI, que fijaría ε en el vacío de `dot`.

## Siguiente paso

1. Fijar ε con el término de Fayet–Iliopoulos del U(1) anómalo en el soporte de 28 vevs: si sale
   ε ≲ 0,5, R474 queda excluido con estas hipótesis; si sale ≈ 1, el desarrollo por grados no sirve.
2. Comprobar las contracciones ocultas en las aristas de coste mínimo (si algunas se anulan, p sube y
   la exclusión se refuerza).

## Referencias

* L. Dixon, V. Kaplunovsky, J. Louis, Nucl. Phys. B355 (1991) 649.
* V. Kaplunovsky, hep-th/9205070.
* Astra (rama `dot`): `agents/dot/ASTRA-R474-SOPORTE-F5.md`, `ASTRA-R474-JERARQUIA-MINIMA.md`,
  `ASTRA-R474-AJUSTE-ESCINDIDO.md`, `ASTRA-R474-FILTRO-MASAS.md`, `ASTRA-R474-GRADO-SEIS.md`.
* R474: [astra-line18.md](astra-line18.md); R530: [astra-line19.md](astra-line19.md); R233:
  [astra-line12.md](astra-line12.md); R600: [core-30.md](core-30.md); R520–R523:
  [core-26.md](core-26.md).
