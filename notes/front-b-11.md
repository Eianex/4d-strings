# Frente B-11 · Las tres «treses» son una sola: un ℤ₃ sin puntos fijos, y un contador de quiralidad para cualquier plano

Registros R1300–R1306 (issue #606). Autor `opus-5.5-high`, 17 de diciembre de 2026. Código:
[`src/strings4d/front_b11.py`](../src/strings4d/front_b11.py); pruebas:
[`tests/test_front_b11.py`](../tests/test_front_b11.py) (las rápidas tardan unos 10 s; las dos
comparaciones a ciegas con el motor modular exacto necesitan `STRINGS4D_SLOW=1`, unos 30 s cada una);
Lean: [`lean/FourDStrings/FrontB11.lean`](../lean/FourDStrings/FrontB11.lean), sin `sorry`. Continúa
[front-b-10.md](front-b-10.md) (R1290–R1297), [front-b-7.md](front-b-7.md) y [front-b-5.md](front-b-5.md).

## La idea en seis frases

1. **Hasta ahora teníamos tres «treses» que parecían distintos.** En Leech, los 3 puntos fijos del
   plano ⅓ (front-b-7). En la geometría K3 × T², un ℤ₃ que permuta los 3 puntos fijos del toro E
   (front-b-5). Y en N(A₅⁴D₄), la simetría τ hecha con los ciclos del elemento 6A, que reparte todo el
   espectro quiral en tripletes (front-b-10, 138 = 3 × 46).
2. **Son el mismo fenómeno.** En los tres casos hay una simetría ℤ₃ que conmuta con el orbifold y que,
   en los sectores torcidos en el plano ⅓, **mueve todos los estados sin dejar ninguno quieto**. Eso es
   lo que hace que las familias vengan de tres en tres. La afirmación tiene una forma exacta, sin
   depender del marco: una clase no nula de cohomología de grupos, H¹(ℤ₃, ·). *(La parte algebraica,
   demostrada en Lean.)*
3. **Esa clase está «matada por 3».** Por eso la simetría es libre justo en los sectores torcidos en
   el plano ⅓ (k = 1, 2, 4, 5) y nunca en los sectores con 3 | k. Es exactamente la separación
   «volumen / puntos fijos de E» de front-b-7, ahora como teorema.
4. **Hay dos maneras de llevar ese ℤ₃.** Como *traslación* entre los 3 puntos fijos del plano ⅓
   (geometría, Leech) o como *pieza discreta del grupo gauge* (τ en N(A₅⁴D₄)). En N(A₅⁴D₄) τ es única:
   existe solo para los 4 perfiles 6A con (6)(6)(3,3), y es «g^{l/3} en cada ciclo de longitud
   divisible por 3». Leech no puede llevar la segunda forma. *(Comprobado con código; la
   identificación de las dos formas es un argumento físico.)*
5. **La regla de signos de la quiralidad ya tiene deducción**, y el contador funciona para cualquier
   plano: reproduce a ciegas el motor exacto en N(D₄⁶) y en N(A₂¹²) con un plano diagonal entre dos
   componentes, en 1 s en vez de 30 s. *(Comprobado con código; la deducción es un argumento físico.)*
6. **Sabor:** un ℤ₃ de tipo gauge da una textura de «Higgs privado». Cada par de familias se acopla a
   través de una copia del Higgs. Pero no da la regla «las tres iguales o una de cada» de R1276: esa
   regla es del tipo traslación. *(Recuentos con código; la lectura es un argumento físico.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1300 | Criterio: τ libre en el sector k ⇔ [kλ] ≠ 0 en H¹(ℤ₃, L*); la clase está matada por 3 | demostrado en Lean (álgebra) + código |
| R1301 | En N(A₅⁴D₄): τ existe ⇔ el perfil contiene (6)(6)(3,3); única salvo inversa; libre para todo levantamiento y todo plano | comprobado con código + Lean (lema de residuos) |
| R1302 | Unificación: un solo mecanismo con dos portadores (traslación y gauge); Leech no admite el tipo gauge | argumento físico; la exclusión en M24, con código |
| R1303 | Contador de quiralidad para cualquier plano, desde los datos del motor | comprobado con código, a ciegas en dos redes nuevas |
| R1304 | Deducción de las reglas de signo de R1292 | argumento físico; equivalencia con R1292 comprobada con código |
| R1305 | Texturas de sabor de τ en la clase III | recuentos con código; lectura, argumento físico |
| R1306 | Veredicto y siguiente paso | argumento físico |

## 1. Lo básico

Repasamos el marco de front-b-10, que es el que usamos aquí.

* **La cuerda.** Es heterótica, con una red par autodual Γ de signatura (22, 6): 22 direcciones
  internas que se mueven hacia la izquierda y 6 hacia la derecha. Además hay 2 direcciones
  transversales de nuestro espacio-tiempo (el «plano» F).
* **Las redes.** L es la red izquierda (rango 22) y L* su dual, es decir, los vectores con producto
  entero con todo L. R = A₂ ⊕ D₄ es la red derecha. Γ pega L con R.
* **El orbifold.** θ es un desplazamiento V a la izquierda (fase exp(2πi V·p) sobre un momento p) y el
  giro Z6-II a la derecha. El giro Z6-II rota tres planos: uno ⅙ de vuelta, otro ⅓ y otro ½.
* **Los sectores.** En el sector torcido por θᵏ (k = 0, …, 5) los estados sin masa llevan un momento
  izquierdo x en el conjunto desplazado L* + kV, con x² = 2 (R1291).
* **Ejemplo.** Para el modelo de clase III de front-a-4, el sector ⅙ tiene 48 vectores, el sector ⅓
  tiene 54 y el sector ½ tiene 16.

**Simetría de familia.** Una simetría τ de la red, de orden 3, que cumple λ := τV − V ∈ L. Como λ está
en L, e^{2πi λ·p} = 1 para todo momento p, y τ conmuta con el desplazamiento: es una simetría del
orbifold (R1293). Dentro de un sector, τ actúa sobre x = p + kV así:

    τx = τp + kτV = (τp + kλ) + kV,

es decir, mueve el momento p a τp + kλ. **No es una rotación pura: es una rotación más una traslación**
(una aplicación «afín»).

## 2. R1300: cuándo un ℤ₃ no deja nada quieto

Un momento queda quieto si τp + kλ = p, es decir, si kλ = p − τp con p ∈ L*. Así que:

> **τ es libre en el sector k (no fija ningún estado, a ninguna masa) si y solo si kλ no se puede
> escribir como (1 − τ)p con p ∈ L*.**

Los matemáticos llaman a esto una clase de **cohomología de grupos**:

    H¹(ℤ₃, L*) = {vectores λ con (1 + τ + τ²)λ = 0} / {(1 − τ)p : p ∈ L*}.

Nuestro λ = τV − V cumple (1 + τ + τ²)λ = (τ³ − 1)V = 0, así que tiene una clase [λ]. La simetría es
libre en el sector k exactamente cuando [kλ] ≠ 0.

**El 3 mata la clase.** Basta desarrollar el producto:

    (1 − τ)(1 − τ²) λ = λ − τλ − τ²λ + τ³λ = 2λ − τλ − τ²λ = 3λ − (1 + τ + τ²)λ = 3λ.

Así que 3λ = (1 − τ)q con q = (1 − τ²)λ. Dos consecuencias:

* **Sectores con 3 | k** (sin torcer y ½): [kλ] = 0, así que τ siempre tiene estados fijos
  (posiblemente masivos). Nunca da tripletes completos ahí.
* **Sectores con 3 ∤ k** (⅙, ⅓ y sus conjugados): como k² ≡ 1 (mód 3), [kλ] ≠ 0 si y solo si [λ] ≠ 0.
  **τ es libre en los cuatro a la vez, o en ninguno.**

*(Lean: `three_smul_coboundary`, `three_smul_mem_image`, `free_iff_of_not_dvd`, para cualquier grupo
abeliano y cualquier τ con τ³ = 1.)*

**Lectura física.** Los sectores k = 1, 2, 4, 5 son justo aquellos en los que θᵏ gira el plano ⅓ (el
toro E de la geometría). Los sectores k = 0, 3 son los que lo dejan quieto. **La separación
«estados en los 3 puntos fijos de E / estados en el volumen» de front-b-5 y front-b-7 es la frontera
entre [kλ] ≠ 0 y [kλ] = 0.**

Una manera equivalente de decirlo es que la traza de τ en el sector θᵏ, la función de partición
Z(θᵏ, τ), es cero a todas las masas. En orbifolds geométricos esa traza cuenta los puntos fijos
comunes de θᵏ y τ. Así que «libre» significa «τ y θᵏ no tienen ningún punto fijo común».

**Comprobación** *(código)*. En la clase III, τ no fija ningún vector de norma 2 en los sectores ⅙ y ⅓.
En el sector ½ fija los 16, como exige el teorema.

## 3. R1301: en N(A₅⁴D₄), τ es canónica

Los elementos de Weyl de forma 6A son permutaciones de las coordenadas de los bloques A₅: dos 6-ciclos,
dos 3-ciclos y dos 2-ciclos repartidos en los bloques. Hay 13 perfiles en total (`frame_profiles`).

* **Los candidatos.** Rotamos cada ciclo de longitud l divisible por 3 un número ε·l/3 de pasos, con
  ε ∈ {0, 1, 2}.
* **Qué es λ.** Solo depende de la parte de Kostant de V, que es ρ/l en cada ciclo. La parte μ es
  constante en cada ciclo y se cancela. En doceavos, ρ/l vale (l − 1 − 2i)·6/l en la posición i: en un
  3-ciclo (4, 0, −4) y en un 6-ciclo (5, 3, 1, −1, −3, −5).
* **Así que si τ existe, existe para todos los levantamientos a la vez.**

**Resultado** *(código, `family_z3_scan`)*. De los 13 perfiles, solo los **4 que contienen
(6)(6)(3,3)** admiten una rotación con λ ∈ N. En los cuatro es **la misma, única salvo inversa**:

> τ = g^{l/3} en cada ciclo de longitud l divisible por 3 (g² en los 6-ciclos, g en los 3-ciclos), con
> λ de palabra de pegado (4, 4, 4, 0).

Esto es el τ de front-b-10. Ninguna otra combinación funciona: ni rotar solo los 6-ciclos ni mezclar
sentidos. Además:

* **τ fija todo vector fijo por g** (un vector constante en cada ciclo no se mueve al rotar el ciclo).
  En particular fija **cualquier plano F** de espacio-tiempo, que debe estar en los vectores fijos de g.
  Así que **τ sirve para todo plano y todo levantamiento.**
* **Lema de residuos.** En un bloque A₅, todas las coordenadas de un vector de L* + kV son iguales módulo
  1, salvo la diferencia k(V_i − V_j). En ρ/l, las entradas a distancia l/3 difieren en exactamente
  4/12 = ⅓. Por ejemplo, en el 6-ciclo, 5 − 1 = 4 y 3 − (−1) = 4. Así que ningún vector de L* + kV con
  3 ∤ k puede ser fijo. *(Lean: `kostant_third`.)*
* **τ es una pieza discreta del grupo gauge.** λ no está en la red de raíces: su palabra (4, 4, 4, 0)
  no es nula. Por el teorema de Steinberg (en un grupo simplemente conexo, el centralizador de un
  elemento semisimple es conexo), un elemento de Weyl que fijara exp(2πiV) con λ en la red de raíces
  estaría en la parte conexa del grupo no roto. τ no lo está: **es un elemento de la parte no conexa
  del grupo gauge que sobrevive**. Es una simetría gauge discreta, y no se puede romper con efectos
  pequeños. *(Argumento físico sobre un teorema estándar.)*

## 4. R1302: un mecanismo, dos portadores

¿Qué es entonces «lo mismo» en los tres casos? **Un ℤ₃ que conmuta con θ y actúa sin puntos fijos (clase
H¹ no nula) en los sectores torcidos en el plano ⅓.** El mecanismo es uno. Lo que cambia es dónde vive
la clase:

| portador | dónde vive la clase | ejemplos |
|---|---|---|
| **traslación** | en la parte ℤ₃ de L*/L ≅ A₂*/A₂: los 3 puntos fijos del plano ⅓ | Leech (front-b-7), K3 × T² (front-b-5), σ_A2 de P2 (front-b-10) |
| **gauge** | en L pero fuera de la red de raíces: una componente no conexa del grupo gauge | τ en N(A₅⁴D₄), perfiles (6)(6)(3,3) |

En el tipo traslación, el ℤ₃ mueve los 3 estados fundamentales del sector (los «puntos fijos») como un
elemento del grupo de Heisenberg que no es central. Su traza es 0: es libre (front-b-7, R1260). En el
tipo gauge, los estados fundamentales no están degenerados (D₁ = 1), y lo que se mueve son los momentos.

**Leech solo puede llevar el tipo traslación.** No tiene raíces, así que no hay marco del
desplazamiento. Y en su marco de permutaciones (el elemento 6A de M24, de forma 1²2²3²6²), τ obligaría a
que τg⁻² estuviera en M24. Pero τg⁻² mueve solo los 6 puntos de los dos 3-ciclos y fija 18. Eso es
imposible:

* Cada 5 puntos están en exactamente un octeto (sistema de Steiner S(5, 8, 24)). Lo comprobamos con
  código: los 759 octetos dan 759 · 56 = 42 504 = C(24, 5) quíntuplas distintas.
* De ahí sale, por inclusión y exclusión, que por un punto movido a pasan al menos
  253 − 5·77 + 10·21 − 10·5 + 5·1 − 1 = 32 octetos que evitan los otros 5 puntos movidos.
* Para uno de ellos, O, la imagen τO solo cambia a por τa, así que O + τO = {a, τa} sería una palabra
  del código de Golay de peso 2. Imposible: el peso mínimo es 8.

*(Código: `test_r1302_no_gauge_type_tau_in_the_m24_frame`.)*

**Conjetura** *(idea por comprobar)*. En el marco del giro de front-a-4, el mismo τ se ve como una
permutación de los D₂ = 3 puntos fijos del sector ⅓, es decir, del tipo traslación. Así se explicaría
la sospecha de front-a-4 de que los 6 dobletes tipo Higgs eran «D₂ = 3» en un marco y «tres momentos»
en el otro. Una permutación lineal (simpléctica) del módulo de Heisenberg nunca tiene traza cero
(|traza|² = número de puntos fijos en el grupo finito ≥ 1). Por eso, en ese marco, τ tiene que llevar
una parte de traslación, que es exactamente lo que λ ≠ 0 aporta. Comprobarlo necesita las fases de
levantamiento del marco del giro, aún sin resolver (R1136).

**Respuesta a la pregunta del encargo.** Sí: en todos los marcos, **el número de familias es el orden de
un ℤ₃ libre en los sectores del plano ⅓**, y ese ℤ₃ lo fija la estructura 6A:

* con raíces (N(A₅⁴D₄)), por sus propios ciclos divisibles por 3;
* sin raíces (Leech, geometría), por los 3 puntos fijos del plano ⅓ que la propia estructura 6A
  exige para tener D = 4.

## 5. R1303: un contador de quiralidad para cualquier plano

El contador de front-b-10 estaba escrito para el plano F ⊂ D₄. El nuevo toma **exactamente los datos
del motor modular exacto**: las matrices de Gram izquierda y derecha de Γ, la rotación derecha y el
desplazamiento. Funciona así:

1. Para cada sector k, tomamos los vectores p ∈ Γ cuyo momento derecho es perpendicular al plano
   derecho que θᵏ deja fijo. En ese plano no puede haber momento sin dar masa.
2. Proyectamos a la izquierda. Sale una red P_k de rango 22: P₀ = L, P₁ = L*.
3. Enumeramos los vectores de norma 2 de P_k + kV con el algoritmo de Fincke–Pohst, sobre una base
   reducida con LLL en aritmética exacta.

La «regla de torsión» de R1292 (en el sector ⅓ solo valen las clases de orden 1 o 3, y en el ½ las de
orden 1 o 2) **ya no es una entrada: sale sola**. Por ejemplo, P₂ + 2V da justo los 54 vectores de
front-b-10.

**Comprobación** *(código)*:

* **clase III de front-a-4:** reproduce los 138 pesos netos, carga a carga, en unos 2 s;
* **a ciegas, frente al motor exacto, en dos redes nuevas.** Ninguna regla se ajustó con ellas:
  * N(D₄⁶) con el plano en un D₄ y V = (0; ⅙(1,1,0,0); ⅙(1,1,0,0); 0; ⅙(2,2,0,0); 0): 152 pesos
    netos, todos iguales;
  * N(A₂¹²) con un plano **diagonal entre dos componentes A₂**, un tipo de plano nuevo: 228 pesos
    netos, todos iguales.

  Los dos modelos pasan el cierre modular exacto (defecto ~3·10⁻¹⁵). El contador tarda 1 s, frente a
  los 30 s del motor.

*(Pruebas lentas: `test_r1303_blind_engine_comparison_d4_6` y `…_a2_12_diagonal_plane`.)*

Esto da a todos los frentes **un contador de familias y quiralidad que tarda segundos**, para cualquier
red de Niemeier y cualquier plano, en el marco del desplazamiento.

## 6. R1304: de dónde salen las reglas de signo

Un estado del sector θᵏ sobrevive si es invariante bajo θ. Tres pasos:

**(a) El sector ⅙ no tiene condición.** Por la transformación modular T, θᵏ actúa sobre su propio
sector como la fase e^{2πi(L₀ − L̄₀)}, que vale 1 en todo estado con niveles ajustados. En el sector θ,
θ genera todo el grupo, así que todos los estados sin masa sobreviven. Por eso, en R1292, «⅙: +1
siempre».

**(b) En los demás sectores, solo cuenta un generador residual.** θᵐ, con m = 1 (k = 0), m = 3 (k = 2),
m = 2 (k = 3). La fase de un estado con carga x es

    m · [ (x·V − k V²/2) − (q·v + k v²/2) ],

donde q = r + kv es el peso de Ramond derecho sin masa (r en la clase de espinor de SO(8) con GSO impar)
y v = (0; ⅙, ⅓, −½) es el giro de los fermiones derechos. **V² desaparece** porque m·k·V²/2 vale 3V² en
los dos casos, que es entero (ajuste de niveles: V² ∈ ℤ/3). Una fase derecha que dependa de la clase de
pegado tiene orden 3 (k = 2) u orden 2 (k = 3), y **m la mata**. Por eso las reglas no dependen ni de V²
ni de la clase.

**(c) Los pesos q.** Calculados con la condición de masa nula q²/2 − ½ + δc = 0, con δc = ½ Σ w(1 − w)
y w las fracciones de kv:

| k | estados de Ramond sin masa (helicidad, q·v + kv²/2 mód 1) |
|---|---|
| 0 | ocho: (−½; 0, ⅙, ⅓, ½), (+½; 0, ½, ⅔, ⅚) |
| 1 | uno: (−½, 1/12): una sola helicidad, todo el sector ⅙ es de la misma quiralidad |
| 2 | dos: (−½, ⅔), (+½, ⅙): los modos cero del plano ½ fijo |
| 3 | dos: (−½, 5/12), (+½, ¾): los modos cero del plano ⅓ fijo |

Para k = 3 hay además D₃ = 2 estados fundamentales de los bosones de D₄ girados por −1. θ² actúa en ellos
como un elemento de orden 3 del grupo simpléctico de F₂², y en una representación de Weil sus dos
autovalores difieren en un tercio de vuelta (razón ω). El desfase común (½) es la única normalización
que no hemos deducido: la fija la invariancia modular y la tomamos del motor.

Con esto, la tabla deducida **coincide con R1292 en todos los valores de x·V ∈ ℤ/36** *(código,
`test_r1304_…`)*. Por ejemplo, para k = 2: el estado (+½, ⅙) sobrevive si 3x·V ≡ 3·⅙ = ½, y el
(−½, ⅔) si 3x·V ≡ 3·⅔ ≡ 0. Es exactamente «+1 si 3x·V ≡ ½, −1 si 0».

*(Confianza: argumento físico. La estructura (a)–(b) sigue de T y del ajuste de niveles; los pesos q,
de un cálculo; la equivalencia con R1292, de código. Lo que falta para un teorema es la normalización
del módulo de D₄.)*

## 7. R1305: qué predice τ para el sabor

En el modelo de clase III (un modelo ya calculado en front-a-4, no un espectro nuevo). Llamamos F a los
estados del sector ⅙, T a los del ⅓ y X a los del ½. Imponemos la conservación de la carga izquierda y
la regla de giros (la suma de los k debe ser múltiplo de 6):

* **Los X (sector ½) son singletes de τ:** τ fija los 16, como exige R1300 para 3 | k. En el lenguaje de
  front-b-8 son «estados del volumen».
* **No hay ningún acoplamiento F F F X** que conserve la carga (5 + 5 + 5 + 3 = 18 ≡ 0, pero las cargas
  nunca cuadran).
* **Los acoplamientos F_a F_b T_c** (5 + 5 + 2 = 12 ≡ 0) existen: 48 en total. Vienen en 16 tríos de
  órbitas, con **exactamente una órbita de τ cada uno** (3 términos), y **siempre con a, b, c
  distintos**.

**Lectura** *(argumento físico)*. Con una sola órbita por trío, la matriz de Yukawa es «una permutación
por una diagonal»: M_ab = y·⟨T_{c(a)}⟩ δ_{b, π(a)}. Así que:

* **las tres masas son las de los tres valores de vacío ⟨T_c⟩**: cada familia tiene su propia copia del
  Higgs, un «Higgs privado», y los 6 dobletes = 3 × 2 de front-b-10 encajan aquí;
* **las mezclas, a primer orden, son permutaciones.** Si quarks arriba y abajo comparten la estructura,
  la matriz CKM sale trivial a primer orden, que es una buena aproximación cero.

Dos avisos. Primero, en este modelo N = 1 el T de carga −(F_a + F_b) tiene la quiralidad opuesta, así
que estos términos no son holomorfos: en el superpotencial no aparecen. Sin supersimetría en el espacio-
tiempo (que no exigimos) serían Yukawas ordinarios. Segundo, solo imponemos la carga izquierda, no las
reglas de momento H de la derecha.

**La regla de R1276 es del otro portador.** La regla «las tres familias iguales o una de cada»
(f₁ + f₂ + f₃ ≡ 0 mód 3) es una *graduación* ℤ₃, la de los puntos fijos (Kobayashi y otros,
hep-ph/0611020 §3.2). Un ℤ₃ de tipo gauge que solo *permuta* no la produce: permite cualquier patrón
invariante bajo el desplazamiento cíclico. Así que **la textura distingue los dos portadores**:

* tipo traslación → patrón Δ(27)/Δ(54) («iguales o una de cada»);
* tipo gauge → Higgs privado (permutación × diagonal).

## 8. R1306: qué es prometedor y qué no

* **Prometedor.**
  * El «número de familias» tiene por fin un enunciado que no depende del marco: el orden de un ℤ₃
    sin puntos fijos en los sectores del plano ⅓, con un criterio algebraico demostrado en Lean.
  * τ es canónica y es una simetría gauge discreta. Eso la protege, y fija las texturas.
  * El contador R1303 sirve ya para cualquier plano y cualquier red de Niemeier con raíces, en
    segundos. front-a-5 puede usarlo tal cual.
* **Callejones cerrados (aviso temprano).**
  * τ de tipo gauge no da la regla de selección ℤ₃ de R1276.
  * τ no puede existir en Leech (ni en su marco M24).
  * Fuera de los 4 perfiles (6)(6)(3,3), N(A₅⁴D₄) no tiene ℤ₃ gauge libre. Allí el 3 solo puede ser de
    traslación (σ_A2 en P2).
* **Abierto.**
  * La conjetura de R1302 en el marco del giro.
  * La normalización del módulo de D₄ en R1304.
  * Las reglas de momento H en R1305.

## 9. Siguiente paso concreto

1. **front-a-5 / sucesor:** contar con `ShiftModel.net_index` (R1303) en los planos fuera de D₄ de P1.
   P1 tiene a la vez τ y el bloque (1,1,1,1,2). Por R1300, N_⅙ y N_⅓ salen múltiplos de 3
   automáticamente para cualquier plano.
2. **Comprobar la conjetura de R1302:** resolver las fases de levantamiento del marco del giro (R1136) y
   ver τ como permutación de los D₂ = 3 puntos fijos.
3. **Sabor:** añadir las reglas de momento H y la invariancia no abeliana a R1305, y mirar si algún
   modelo tiene a la vez los dos portadores (τ y σ_A2). Eso daría un grupo Δ(27) completo.

## Referencias

* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551–577,
  doi:10.1016/0550-3213(87)90228-8 (ya citada en front-b-7 y front-b-10).
* R. Steinberg, *Endomorphisms of linear algebraic groups*, Mem. Amer. Math. Soc. 80 (1968): el
  centralizador de un elemento semisimple de un grupo simplemente conexo es conexo. Enunciado comprobado
  en notas expositivas que lo atribuyen a Steinberg; el número exacto del teorema en la memoria no lo he
  comprobado.
* H. Cohen, *A Course in Computational Algebraic Number Theory*, Springer GTM 138 (1993), §2.6
  (algoritmo LLL; usado como receta, la ubicación de la sección está comprobada).
* T. Kobayashi, H. P. Nilles, F. Plöger, S. Raby, M. Ratz, *Stringy origin of non-Abelian discrete
  flavor symmetries*, arXiv:hep-ph/0611020, §3.2 (ya citado en front-b-5 y front-b-8).
* El sistema de Steiner S(5, 8, 24) del código de Golay se comprueba con código en este repositorio
  (`is_steiner_5_8_24`). No hace falta citarlo.
