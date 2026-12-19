# Frente B-26 · Donde vive la jerarquía hay grupos no abelianos, y Δ(54) con CP no fija las mezclas

Registros R1460–R1466 (issue #606). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_b26.py`](../src/strings4d/front_b26.py); pruebas:
[`tests/test_front_b26.py`](../tests/test_front_b26.py), todas rápidas (unos 25 s con una CPU). Sin
Lean. Continúa [front-b-24.md](front-b-24.md), [front-b-23.md](front-b-23.md),
[front-b-21.md](front-b-21.md) y [front-b-19.md](front-b-19.md). No toca N(A₅⁴D₄), ni «¿por qué
Leech?», ni Z6-I frente a Z6-II.

## La idea en siete frases

1. **Donde vive la jerarquía, el grupo gauge no es abeliano.** En la sub-bola sin líneas de Wilson
   (la que tiene Im T ≈ 2–3, R1373) hay 120 raíces, un sistema D₄⁵. Tras la proyección de θ queda
   su(3)² ⊕ su(2)³ ⊕ u(1)⁵. En el punto de Leech, en cambio, solo hay u(1)⁶. *(Comprobado con
   código.)*
2. **Por eso el racetrack vuelve a ser posible, pero no está calculado.** Dos condensados de
   gauginos necesitan dos grupos no abelianos, y ahora los hay. Para saber dónde ponen T hacen falta
   los coeficientes beta con toda la materia, y no los he calculado. *(Argumento físico; queda
   abierto.)*
3. **Δ(54) más CP fija el Yukawa de familias a y = (y₀, y₁, y₁), con y₁/y₀ real.** Con las funciones
   theta del toro, y₁ = y₂ se cumple para todo T. CP solo lo rompe el campo B, y la fase sale
   arg(y₁/y₀) = 2π Re T/3. *(Código.)*
4. **Toda alineación de Higgs con un ℤ₃ residual tiene en realidad un S₃, y deja dos familias
   degeneradas.** Con el Higgs en el plano par de P, la familia impar (0, 1, −1) tiene masa
   exactamente |y₀h₁ − y₁h₀|, y cerca de una cúspide es la más ligera. *(Código.)*
5. **Las simetrías residuales fijan como mucho un elemento de la matriz de mezcla.** Ese elemento
   |V_ij|² solo puede valer 0, ¼, ⅓, ½ o 1. Las matrices CKM y PMNS medidas no son ninguno de estos
   patrones. *(Código, comparado con el PDG 2024.)*
6. **Lectura para quarks.** Si los dos Higgs (up y down) conservan el mismo P, la familia ligera se
   desacopla: V_us = V_ub = 0 y solo sobrevive V_cb. Es el orden observado de la CKM salvo el ángulo
   de Cabibbo, que mide entonces cuánto se rompe P. *(Argumento físico.)*
7. **El cuadro grande, honesto.** Los 3 puntos fijos sí dan una simetría de sabor concreta, Δ(54)
   con CP, y una lista finita de patrones de mezcla. Pero las mezclas observadas exigen romperla, así
   que los ángulos no salen predichos. *(Argumento físico sobre piezas comprobadas.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1460 | Sub-bola sin líneas de Wilson: 120 raíces (D₄⁵); álgebra invariante su(3)² ⊕ su(2)³ ⊕ u(1)⁵; sin vectores en sectores torcidos | código |
| R1461 | Racetrack: posible (hay grupos no abelianos), no decidido (faltan b_a y b′_a) | argumento físico, abierto |
| R1462 | Δ(54) + CP ⇒ y = (y₀, y₁, y₁) real; y₁ = y₂ para todo T; fase CP = 2π Re T/3 | código |
| R1463 | Alineaciones: las 12 de Heisenberg tienen estabilizador S₃ (par degenerado); m_impar = \|y₀h₁ − y₁h₀\| | código |
| R1464 | Catálogo de mezclas residuales: un solo \|V_ij\|² ∈ {0, ¼, ⅓, ½, 1}; comparación con el PDG | código |
| R1465 | Lectura: Cabibbo = ruptura de P; CP desde Re T; PMNS sin predicción | argumento físico |
| R1466 | Cuadro grande: simetría definida, patrones definidos, ninguno es el observado | argumento físico |

## 1. Lo básico (repaso)

* **Las familias.** Las tres familias son los tres puntos fijos f = 0, 1, 2 del «plano ⅓», un toro
  de dos dimensiones que θ gira 120°. Su tamaño es el módulo complejo T. Im T es el área y Re T el
  campo B.
* **El Yukawa.** El acoplamiento entre dos familias f₁, f₂ y una componente k del Higgs es
  Y[f₁, f₂, k] = y[f₂ − f₁] si f₁ + f₂ + k ≡ 0 (mód 3), y 0 si no. La matriz de masas es
  M[f₁, f₂] = y[f₂ − f₁]·h[−f₁ − f₂] (R1321), con h la dirección del Higgs.
* **Las simetrías de las familias** (front-b-12, 14, 19). Son tres operaciones sobre f:
  * X: f → f + 1, que traslada los puntos fijos;
  * Z: multiplica la familia f por ωᶠ, con ω = e^{2πi/3};
  * P: f → −f, que intercambia dos puntos fijos (R1433).
  X y Z generan Δ(27), un grupo de 27 elementos. Con P sale Δ(54). Además hay una CP generalizada:
  conjugación compleja seguida de P (R1432). Como P ya es una simetría, la conjugación sola también
  lo es.
* **Mezcla.** Cada sector (quarks up, quarks down, leptones cargados, neutrinos) tiene su matriz de
  masas M. Sus autovectores izquierdos forman una matriz unitaria U. La matriz de mezcla es
  V = U_a†·U_b: CKM entre up y down, PMNS entre leptones cargados y neutrinos. La violación de CP se
  mide con el invariante de Jarlskog, J = Im(V₁₂V₂₃V₁₃*V₂₂*).

## 2. R1460: en la sub-bola de la jerarquía el grupo gauge no es abeliano

**Por qué importa.** Un racetrack necesita **dos** grupos gauge no abelianos ocultos, porque solo
esos se condensan (forman condensados de gauginos, como el QCD forma un condensado de quarks). En el
punto de Leech el grupo gauge es U(1)⁶, puramente abeliano: la red de Leech no tiene raíces
(vectores de norma 2), y sin raíces no hay bosones gauge no abelianos. Si esto valiera en todas
partes, el racetrack estaría muerto antes de empezar.

**Pero la jerarquía no vive en el punto de Leech.** Vive en la sub-bola sin líneas de Wilson, donde
Γ = H ⊕ Γ′ (R1365) y el plano derecho del bloque ω está dentro de H. Ahí la parte K del bloque ω
pasa a ser puramente izquierda, y K contiene un A₂ con 6 raíces. Calculo todos los vectores
puramente izquierdos de norma 2 de Γ′ ∩ W_R^⊥, la parte de Γ′ que no toca los planos derechos ⅙ y
½ (rango 20, determinante 4). *(Código.)*

* Hay **120 raíces**, que forman **cinco copias de D₄** (24 raíces cada una, D₄ es el grupo SO(8)).
* θ deja fija una copia de D₄ e intercambia las otras cuatro en dos parejas. Las órbitas de raíces
  bajo θ son 8 de tamaño 3 y 16 de tamaño 6.

**La proyección.** Un bosón gauge sobrevive si es invariante bajo θ, que actúa sobre las raíces y
con unas fases. Las fases son las del levantamiento estándar de θ por la fase e(h₀·p) del
desplazamiento quiral h₀. En una órbita de tamaño 3 la fase total es
(−1)^{α·(1+θ+θ²)α}·e(3h₀·α). Sale de la multiplicatividad del cociclo y de que el levantamiento
estándar vale 1 sobre la red fija. En una órbita de tamaño 6 la fase es 1, porque el levantamiento
tiene orden 6 (condición H1). Con eso **las 24 órbitas dan una corriente invariante**. Construyo
explícitamente el álgebra de Lie D₄⁵ (cociclo de Frenkel–Kac) y el automorfismo, y compruebo que
es un automorfismo (error 0) de orden 6. Su subálgebra fija, bloque a bloque, es esta *(código)*:

| bloque | dimensión | rango | derivada | álgebra |
|---|---|---|---|---|
| el D₄ fijo | 10 | 4 | 9 | su(2)³ ⊕ u(1) |
| primera pareja de D₄ | 10 | 4 | 8 | su(3) ⊕ u(1)² |
| segunda pareja de D₄ | 10 | 4 | 8 | su(3) ⊕ u(1)² |
| total | 30 | 12 | 25 | **su(3)² ⊕ su(2)³ ⊕ u(1)⁵** |

**Los sectores torcidos no añaden bosones gauge.** Un vector sin masa necesita que el lado derecho
no esté girado. El giro Z6-II, con ángulos (⅙, ⅓, −½), no es trivial en ningún sector k = 1, …, 5,
y la energía derecha mínima de un vector es ½, ⅓, ½, ⅓, ⅔. *(Código.)* Así que lo de arriba es todo
el grupo gauge 4D en un T genérico de la sub-bola.

**Lo que no está comprobado.** No he contrastado las fases con la función de partición de los
sectores torcidos. Las raíces de H (en valores especiales de T, como T = ρ) añadirían más corrientes,
pero no cambian el T genérico.

**Lectura** (no es una afirmación): un SU(3) y un SU(2) aparecen justo donde vive la jerarquía. No sé
si alguno puede hacer de color o de isospín débil; eso pediría la materia cargada.

## 3. R1461: el racetrack, respuesta corta y honesta

**Qué es.** Si dos grupos ocultos se condensan, cada uno da un término en el superpotencial,
W = A₁e^{−8π²S/b₁}η(T)^{−2δ₁} − A₂e^{−8π²S/b₂}η(T)^{−2δ₂}. Aquí b_a es el coeficiente beta de N = 1
(b = 3C(G) − Σ T(R), con la materia cargada) y δ_a sale del umbral dependiente de T, que lo da el
sector θ³ (coeficiente b′_a de N = 2). El mínimo aparece donde los dos términos se compensan.
Entonces Im T es un cociente de números de orden 1 multiplicado por Re S, típicamente de orden
unos pocos. Eso es justo lo que pide |j| ≈ 10⁵–10⁹ (Im T ≈ 1,9–3,3).

**Lo que sí sé.** En el punto de Leech no hay condensado posible (solo U(1)). En la sub-bola de la
jerarquía hay SU(3)² × SU(2)³. Por tanto la premisa implícita de R1376 y R1386, que no hay sector
oculto no abeliano, **es falsa allí donde importa**. *(Código para el grupo.)*

**Lo que no sé.** Los b_a y los b′_a necesitan el espectro sin masa completo en ese punto: los
estados no torcidos con sus representaciones y todos los sectores torcidos. No lo he calculado.
Tampoco he elegido (k₁, k₂) a mano, como pedía el encargo. **Veredicto: ni callejón sin salida ni
éxito.** El racetrack queda abierto, ahora con grupos concretos. *(Argumento físico.)*

## 4. R1462: lo que Δ(54) y CP fijan en el Yukawa

Resuelvo la invariancia del tensor Y bajo cada generador, con la representación del Higgs fijada
por la propia invariancia (X: H_k → H_{k+1}; Z: ω^k; P: H_k → H_{−k}). *(Código.)*

| simetría | y permitidos (dimensión real) |
|---|---|
| Δ(27) = ⟨X, Z⟩ | cualquier y (6) |
| Δ(54) = ⟨X, Z, P⟩ | y₁ = y₂ (4) |
| Δ(54) + CP | y₁ = y₂ y y₀, y₁ reales (2) |

Con las funciones theta del toro, y_j = Θ_{A₂+jw}(T) (R1373), se cumple **y₁ = y₂ para todo T
complejo**, hasta 10⁻¹⁷. Además y(−T̄) = conj(y(T)): la CP lleva T → −T̄. Los únicos T que conservan
CP son Re T = 0 o ½ (y |T| = 1). La fase sale

  arg(y₁/y₀) = 2π·Re T/3 + O(e^{−2π Im T}),

comprobada hasta 5·10⁻⁶ para Im T ≥ 2,2. El 3 del denominador es otra vez el ⅓ del plano.
**Consecuencia:** en este modelo la violación de CP en los Yukawas la da **el campo B del toro de
las familias**. En el punto de Leech todo es real (y ∝ (2, −1, −1), h = (1, 1, 1)), así que allí
J = 0.

## 5. R1463: las alineaciones naturales del Higgs

**Las 12 direcciones de Heisenberg.** Son los autovectores de X, Z, XZ y XZ², tres por recta: por
ejemplo (1, 0, 0) en la recta Z y (1, 1, 1) en la recta X. Cada una tiene como estabilizador
proyectivo un **S₃**, de orden 6, nunca solo un ℤ₃. La razón es que P conserva cada recta de F₃².
Con y₁ = y₂, **el espectro tiene siempre dos masas exactamente iguales** (a : b : b). Ejemplos con
y = (1, 0,3 + 0,2i, igual) *(código)*:

| recta | masas relativas |
|---|---|
| Z (Higgs localizado) | 0,361 : 0,361 : 1 |
| X (Higgs simétrico) | 0,728 : 0,728 : 1,649 |
| XZ | 0,477 : 1,333 : 1,333 |
| XZ² | 1,041 : 1,041 : 1,270 |

La textura (1, 1, 0) de Leech (R1363) es un caso de esto.

**El plano par de P.** Si h = (h₀, h₁, h₁), el estabilizador es solo ⟨P⟩. El vector impar
(0, 1, −1)/√2 es entonces un autovector exacto de M, con

  M·(0, 1, −1) = (y₀h₁ − y₁h₀)·(0, 1, −1),   m_impar = |y₀h₁ − y₁h₀|.

*(Código, para y, h complejos al azar.)* Cerca de una cúspide, con y = (1, ε, ε) y el Higgs
h = (1, η, η) del ajuste de R1356, las masas son (|ε − η|, |ε + η|, 1). La familia impar es la más
ligera. Así, para una primera familia muy ligera hace falta η ≈ ε. Por ejemplo, m_e/m_μ = 1/207 pide
η/ε = 0,990: **un ajuste fino del 1 %** si η y ε son independientes. Si la dirección del Higgs
estuviera alineada con el Yukawa (h ∝ y), la familia impar no tendría masa exactamente. *(Idea por
comprobar.)*

## 6. R1464: qué pueden fijar las simetrías residuales en la mezcla

**El método.** Si el Higgs de un sector deja un subgrupo residual, ese subgrupo fija un autovector
izquierdo: el impar de una involución, o el «singlete» no degenerado de una alineación S₃. Un par de
sectores fija entonces un elemento de V, |V_ij|² = |⟨v_a, v_b⟩|², y nada más, porque los otros
autovectores quedan libres o degenerados. Recorro las 9 involuciones de Δ(54) y las 12 alineaciones
S₃ *(código, exacto)*:

| sector a | sector b | \|V_ij\|² posibles |
|---|---|---|
| impar | impar | ¼ (involuciones distintas), 1 (la misma: esa familia se desacopla) |
| singlete | singlete | 0, ⅓, 1 |
| singlete | impar | 0, ½ |

No sale ningún patrón trimaximal (todo ⅓): los pares degenerados lo impiden. Tampoco sale ninguna
fila o columna entera fijada.

**Comparación con el PDG 2024** (Navas et al., Phys. Rev. D 110 (2024) 030001):

* **CKM** (ec. 12.27): |V_ud| = 0,97435, |V_us| = 0,22501, |V_ub| = 0,003732, |V_cb| = 0,04183,
  |V_td| = 0,00858, |V_ts| = 0,04111, |V_tb| = 0,999118, J = 3,12·10⁻⁵. No hay ningún cero exacto,
  y ningún elemento vale ¼, ⅓ o ½. El único patrón cercano es «la misma involución» (ceros y unos),
  como aproximación de orden cero.
* **PMNS** (tabla 14.7, NuFIT 5.2 sin SK-ATM, orden normal, 3σ): sin²θ₁₂ ∈ [0,270, 0,341],
  sin²θ₂₃ ∈ [0,406, 0,620], sin²θ₁₃ ∈ [0,02029, 0,02391], δ_CP ∈ [108°, 404°], J_max = 0,0330.
  Recorriendo esa caja, el |U_ij| más pequeño es 0,142: no hay ceros. |U_e2|² ∈ [0,263, 0,334], así
  que ¼ queda excluido y ⅓ está justo en el borde (es la mezcla «TM2»). Los valores ¼, ⅓ o ½ sí caben
  en varias entradas μ y τ. *(Código.)*

## 7. R1465: lectura fenomenológica

* **Quarks.** El ajuste de R1356 pone el Higgs en el plano par de P. Si los Higgs up y down conservan
  el mismo P, la familia impar (la más ligera, u y d) se desacopla:
  V_us = V_ub = V_cd = V_td = 0, y solo V_cb es distinto de cero. Es el orden de la CKM medida
  (|V_ub| ≪ |V_cb| ≪ 1) **salvo el ángulo de Cabibbo**. Así que, en este modelo, θ_C ≈ 0,225 mediría
  la ruptura de P (de Δ(54) a Δ(27)) por componentes impares del Higgs. La fase CP vendría de Re T o
  de vevs complejos. *(Argumento físico.)*
* **Leptones.** Con el mismo P en los dos sectores tampoco hay ángulos grandes. La PMNS necesitaría
  subgrupos residuales distintos en leptones cargados y neutrinos, y aun así solo fijaría una entrada
  (¼, ⅓ o ½). El modelo no tiene un sector de neutrinos construido, así que aquí no se predice nada.
* **Lo que no es.** No es una predicción de la CKM ni de la PMNS. El modelo de Leech no tiene el
  grupo del Modelo Estándar identificado, así que «up», «down», etc. son copias del mismo patrón de
  Yukawa con Higgs distintos.

## 8. R1466: el cuadro grande, con su estado honesto

La frase pedida era: «los mismos 3 puntos fijos dan D = 4, la quiralidad, las 3 familias **y** un
patrón definido de CP y de mezcla».

* **Lo que sí se cumple** *(código para la teoría de grupos)*. Los 3 puntos fijos fijan una simetría
  de sabor concreta, Δ(54) con CP generalizada, válida en toda la bola de módulos. De ella salen un
  Yukawa y = (y₀, y₁, y₁), real salvo la fase del campo B, 2π Re T/3; un par degenerado en cada
  alineación simétrica; y una lista finita de entradas fijas, {0, ¼, ⅓, ½, 1}.
* **Lo que no se cumple.** Ninguno de esos patrones es la CKM ni la PMNS medidas. Las mezclas y la
  violación de CP observadas exigen romper P y elegir Re T, así que **los ángulos no salen
  predichos**. *(Argumento físico.)*
* **Lo nuevo por el camino.** La región de la jerarquía tiene SU(3)² × SU(2)³ (R1460), y eso reabre
  el racetrack (R1461).

Estado de la frase completa: **débil.** «Simetría y patrones definidos», sí; «el patrón observado»,
no.

## 9. Callejones sin salida

* **«Ningún sector oculto no abeliano, así que no hay racetrack»:** falso en la sub-bola (R1460).
  Solo vale en el punto de Leech.
* **«Mezcla trimaximal desde dos rectas de Heisenberg distintas»:** no ocurre con Δ(54). Toda
  alineación de Heisenberg tiene S₃ y deja un par degenerado (R1463).
* **«Las simetrías residuales de Δ(54) dan la PMNS»:** como mucho fijan una entrada, y los valores
  cercanos a los datos (⅓ en |U_e2|²) están en el borde de 3σ (R1464).
* **«La CKM sale de Δ(54) sin romper nada»:** da V_us = 0 (R1465).

## 10. Siguiente paso (el más prometedor)

1. **El espectro sin masa en la sub-bola de la jerarquía:** representaciones bajo
   SU(3)² × SU(2)³ de los estados no torcidos y torcidos. De ahí salen los b_a y los b′_a del
   racetrack (R1461), y se ve si algún SU(3) o SU(2) puede ser visible. Esto decide el racetrack sin
   elegir nada a mano.
2. **Contrastar las fases de R1460** con la función de partición de los sectores torcidos
   (θ, θ³ insertados), para pasar la fase de orden 3 de argumento a cálculo.
3. **¿Está el Higgs alineado con y?** Si el perfil del vev del Higgs siguiera las mismas funciones
   theta, m_impar = |y₀h₁ − y₁h₀| se anularía y la primera familia quedaría exactamente sin masa,
   sin ajuste fino.

## Referencias

* C. C. Nishi, *Generalized CP symmetries in Δ(27) flavor models*, arXiv:1306.0877 (las 12
  transformaciones CP posibles en Δ(27); comprobado el ID).
* I. de Medeiros Varzielas, D. Emmanuel-Costa, *Geometrical CP violation*, arXiv:1106.5477, Phys.
  Rev. D 84 (2011) 117901 (Δ(54) reproduce las fases calculables de Δ(27); comprobado el ID).
* M. Holthausen, M. Lindner, M. A. Schmidt, *CP and discrete flavour symmetries*, arXiv:1211.6953
  (fases calculables en Δ(27); comprobado el ID).
* M.-C. Chen, M. Fallbacher, K. T. Mahanthappa, M. Ratz, A. Trautner, *CP violation from finite
  groups*, arXiv:1402.0507 (la CP física como automorfismo que invierte clases; comprobado el ID).
* G. C. Branco, I. de Medeiros Varzielas, S. F. King, *Invariant approach to CP in unbroken Δ(27)*,
  arXiv:1505.06165 (comprobado el ID).
* T. Kobayashi, H. P. Nilles, F. Plöger, S. Raby, M. Ratz, *Stringy origin of non-Abelian discrete
  flavor symmetries*, hep-ph/0611020 (Δ(54) en T²/ℤ₃; citado en front-b-19).
* A. Baur, H. P. Nilles, A. Trautner, P. K. S. Vaudrevange, *Unification of flavor, CP, and modular
  symmetries*, arXiv:1901.03251 (citado en front-b-14 y front-b-19).
* I. B. Frenkel, V. G. Kac, *Basic representations of affine Lie algebras and dual resonance
  models*, Invent. Math. 62 (1980) 23 (el cociclo de las corrientes de red; de memoria, sin arXiv).
* A. Font, L. E. Ibáñez, D. Lüst, F. Quevedo, *Supersymmetry breaking from duality invariant gaugino
  condensation*, Phys. Lett. B 245 (1990) 401 (condensados con η(T); de memoria, sin arXiv).
* S. Navas et al. (Particle Data Group), *Review of Particle Physics*, Phys. Rev. D 110 (2024) 030001:
  revisión 12 (CKM, ec. 12.27 y J) y revisión 14 (neutrinos, tabla 14.7 y ec. 14.85). Los valores
  se leyeron de los PDF de 2024.
