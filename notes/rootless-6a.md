# R185–R189 · 6A izquierdo con un padre sin raíces: CHL ℤ₆ de Leech y un modelo N = 2 nuevo

Registros R185–R189. Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa
[k3-narain.md](k3-narain.md) (R170–R174), en concreto R173: allí m₁, el número de ciclos de longitud
1, dependía de la presentación porque la red madre tenía raíces. Solo usamos los primos 2 y 3. El
código está en [`src/strings4d/rootless_six_a.py`](../src/strings4d/rootless_six_a.py) y las pruebas
en [`tests/test_rootless_six_a.py`](../tests/test_rootless_six_a.py) (8 pruebas, unos 40 s).

## Resumen para quien tenga prisa

| Registro | Contenido | Confianza |
|---|---|---|
| R185 | CHL ℤ₆ con padre de Leech: 6A (forma 1²2²3²6²) actúa sobre Leech ⊕ E8(−1) y la parte torcida (rango 16) no tiene raíces. El ajuste de niveles se cumple en todos los sectores, las degeneraciones valen 1 y el levantamiento tiene orden 6. En 4D: N = 4, supergravedad + 6 multipletes vectoriales, rango 12; los sectores torcidos son masivos en un punto genérico | comprobado por código + literatura |
| R186 | Con padre sin raíces, m₁ **sí** es un invariante: es la traza de g sobre las 24 corrientes izquierdas de peso 1 (m₁ = 2). En R170 esa misma traza invariante vale 26. En puntos especiales del espacio de módulos aparecen raíces «mixtas», pero g las intercambia por pares de forma externa, y eso no cambia la traza sobre el Cartan | comprobado por código + literatura; los puntos especiales con varios pares, por comprobar |
| R187 | Pero A2 sigue siendo una **elección**: el mismo g admite D = 4, 5 y 6 (con el círculo CHL), porque la red invariante contiene al menos cinco planos hiperbólicos U. m₁ = 2 es fijo y D − 2 no | comprobado por código (ℓ = 4) + literatura (Nikulin) |
| R188 | **Nuevo:** existe una red Γ^{22,6} par y autodual con 6A a la izquierda, el giro (1/6, −1/6, 0) a la derecha y parte torcida izquierda **sin raíces** (D4(3) ⊕ A2⊗D4). Ajusta niveles en todos los sectores; degeneraciones 2, 1, 8, 1, 2 | comprobado por código (exacto) |
| R189 | Espectro parcial del modelo de R188: U(1)⁶ izquierdo genérico (n_V = 7 con S), 2 hipermultipletes sin torcer, 4 de θ ⊕ θ⁵; en θ², θ³, θ⁴ hay 30, 64 y 30 estados izquierdos sin masa antes de proyectar. No es un orbifold de desplazamiento disfrazado | conteos: comprobado por código; proyección: por comprobar |

**En una frase.** Con un padre sin raíces, «m₁ = 2» pasa a ser un dato de la teoría y no de la
forma de escribirla, pero sigue sin obligar a D = 4: la cadena P1, C, F ⇒ D = 4 necesita todavía
que los dos ciclos fijos sean el espacio-tiempo (A2 o H4).

## 1. Lo básico

**Forma de ciclos (frame shape).** Si g permuta 24 bosones, ∏ d^{m_d} dice que hay m_d ciclos de
longitud d. Para 6A, 1²2²3²6²: dos bosones fijos (m₁ = 2), dos pares que se intercambian, dos tríos
que giran y dos grupos de seis. Cuenta: 2·1 + 2·2 + 2·3 + 2·6 = 2 + 4 + 6 + 12 = 24. Si g no es una
permutación sino una rotación de la red, la forma se define por su polinomio característico:
(x − 1)²(x² − 1)²(x³ − 1)²(x⁶ − 1)².

**Por qué m₁ es una traza.** La traza de g (suma de los elementos diagonales de su matriz) cuenta
los bosones que g deja en su sitio: solo los ciclos de longitud 1 aportan. Así tr g = m₁ = 2. Para
las potencias, tr g^k = Σ_{d | k} d·m_d, la suma sobre los d que dividen a k. Por ejemplo
tr g² = 1·2 + 2·2 = 6 y tr g⁶ = 2 + 4 + 6 + 12 = 24.

**Raíces.** Vectores de norma 2 en la parte izquierda de la red. Cada raíz da un bosón gauge extra
(una corriente de peso 1). La red de Leech no tiene ninguna: su norma mínima es 4.

**Por qué importan (R173).** Si el padre tiene raíces, sus corrientes forman un grupo de Lie no
abeliano. Dentro de ese grupo se puede «girar» g (conjugarlo) y cambiar su acción sobre los bosones
de Cartan; la forma de ciclos cambia. En R170 pasaba de m₁ = 2 a m₁ = 22. Sin raíces, las únicas
corrientes son los 24 bosones y no hay nada con qué girar.

## 2. R185: CHL ℤ₆ desde la red de Leech

**La construcción** (literatura: Chaudhuri–Polchinski hep-th/9506048; para Co₀ en general,
Persson–Volpato arXiv:1504.07260). En el cono de luz, los 24 bosones izquierdos y 8 derechos de la
heterótica viven en una red par autodual de signatura (24, 8); una realización es Leech ⊕ E8(−1).
g actúa como la permutación 6A de M24 (que conserva Leech, porque M24 conserva el código de Golay)
y como la identidad en E8(−1). Se añade una traslación de orden 6 a lo largo de un círculo (el
desplazamiento CHL).

**Comprobaciones exactas** (`test_chl_z6_on_leech`):

| k | rango de Λ^{g^k} | det | D_k² = ∏d^{m_d}/det | vacío E_L | ajuste de niveles |
|---|---|---|---|---|---|
| 1, 5 | 8 | 1296 | 1296/1296 = 1 | −1/6 | sí |
| 2, 4 | 12 | 729 | 729/729 = 1 | −1/3 | sí |
| 3 | 16 | 256 | 256/256 = 1 | −1/2 | sí |

* Leech: det 1, ninguna raíz. La parte torcida Λ_g (vectores de Leech ortogonales a los fijos) tiene
  rango 16 y ninguna raíz.
* λ·g³λ es par para todo λ, así que el levantamiento tiene orden 6 y no 12.
* La parte E8(−1) es invariante: no cambia ni los discriminantes ni las degeneraciones.
* El desplazamiento δ = f/6, con f isótropo (f² = 0) en un plano U invariante, no cambia el ajuste
  de niveles: los momentos torcidos p₀ + kδ tienen p²/2 = p₀²/2 + k(p₀·f)/6 ∈ (1/6)ℤ.

**¿Caben el espacio-tiempo y el círculo?** Hacen falta tres planos U dentro de la red invariante
Λ^g ⊕ E8(−1) (rango 16, signatura (8, 8)). El grupo discriminante de Λ^g tiene ℓ₂ = ℓ₃ = 4
(comprobado por código). Por el criterio de Nikulin (Math. USSR Izv. 14 (1980) 103, cor. 1.13.5,
literatura), una red par indefinida de rango ≥ 3 + ℓ contiene un U. Aplicándolo en rangos 16, 14,
12, 10 y 8 salen **cinco** planos U.

**Espectro sin masa en 4D** (punto genérico de los módulos):

* Sin torcer: los osciladores izquierdos invariantes son 8 (2 del espacio-tiempo + 6 internos);
  sin raíces invariantes en un punto genérico. La derecha no se toca, así que hay N = 4. Resultado:
  supergravedad N = 4 + **6 multipletes vectoriales**, grupo gauge U(1)⁶ × U(1)⁶ (los seis
  gravifotones), **rango 12**.
* Torcidos: todos los momentos tienen bobinado fraccionario k/6 ≠ 0 en el círculo, así que p_R ≠ 0
  en un punto genérico y son masivos. En puntos especiales dan las simetrías realzadas típicas de
  CHL.
* Comparación: el rango 12 = 2k + 8 con k + 2 = (número de ciclos)/2 = 4 es el valor de la
  literatura de CHL ℤ₆ con forma 1²2²3²6² (Govindarajan–Gopala Krishna, arXiv:0907.1410, sobre
  CHL de N compuesto; Persson–Volpato). **Nada nuevo aquí: es el CHL ℤ₆ conocido**, solo que
  comprobado en nuestro código.

## 3. R186: m₁ es invariante con padre sin raíces

**El argumento** (literatura: Dong–Nagatomo, arXiv:math/9808088). Los automorfismos del álgebra de
vértices de una red L son N·Ô(L): N lo generan las exponenciales de las corrientes de peso 1, y
Ô(L) son los levantamientos de las simetrías de la red. Si L no tiene raíces, las corrientes son
solo los bosones y N es un toro, que actúa con fases y nunca mueve los bosones. Por tanto, al
conjugar g solo cambia su clase dentro de O(L), y el polinomio característico, con él la forma de
ciclos entera, no cambia.

**Enunciado invariante.**

> m₁ = Tr(g sobre las corrientes izquierdas de peso 1) en un punto genérico del espacio de módulos.

Es el coeficiente q⁰ del carácter con g insertado, θ_{Λ^g}/η_g. Para 6A en Leech vale 2
(`test_m1_is_the_weight_one_twining_trace`; las potencias dan 2, 6, 8, 6, 2, 24). En el modelo de
R170 la **misma** traza vale 26 (2 + 0 + 24 raíces fijas de E8_a; R173). Así que, en forma
invariante, el modelo de R170 tiene «m₁ = 26», no 2, y no cumple A2.

**Puntos especiales.** Λ_g* (la proyección de Leech sobre la parte torcida) tiene norma mínima 1 < 2.
En puntos especiales del espacio de módulos aparecen raíces mixtas a + b, con a ∈ Λ_g* de norma 1 y
b invariante de norma 1. El código encuentra 12 de esos a. Forman dos hexágonos (A2 reescalado) y
**todos** cumplen g a = −a (`test_mixed_roots_only_from_the_minus_one_eigenspace`). Por eso g lleva
la raíz a + b a −a + b, que es otra raíz ortogonal: genera SU(2) × SU(2) y g los intercambia. Ese
intercambio es un automorfismo externo, y todos los elementos de su clase (σ, σs₁, σs₂, σs₁s₂) tienen
traza 0 sobre el Cartan de SU(2)². En los puntos con un solo par, m₁ = 2 se mantiene en cualquier
presentación. Cuando hay varios pares a la vez pueden formarse álgebras mayores, y eso **no está
comprobado**.

## 4. R187: A2 sigue siendo una elección

Lo que fija la teoría es m₁ = 2. D − 2 es el número de planos U invariantes que se declaran
espacio-tiempo no compacto, y R185 deja hasta cinco. Con el círculo CHL caben D = 4, 5 y 6 con
**el mismo** g. En D = 6 es el CHL ℤ₆ de seis dimensiones, dual al tipo IIA en K3 con un
automorfismo simpléctico de orden 6 (6A está en M23; argumento físico + literatura). En D = 6 el giro
interno tiene forma 1⁻²2²3²6²: no es una permutación de los 26 − D bosones internos. Es decir:

* **dentro** de la clase de permutaciones (H4 de R134), D − 2 ≤ m₁ = 2 obliga a D ≤ 4 y la cadena
  P1, C, F ⇒ 6A ⇒ D = 4 se mantiene, ahora con m₁ invariante;
* **fuera** de ella, la red sin raíces no cambia nada: D = 4 requiere elegir A2 («los únicos ciclos
  fijos que no se compactan son los dos 1-ciclos»).

**Enunciado preciso de A2 en forma invariante:** D − 2 = Tr(g | corrientes izquierdas de peso 1
del padre en el cono de luz, en un punto genérico). Con padre sin raíces la cantidad de la derecha
es un invariante (= 2 para 6A). La igualdad es una **condición de selección**, no una consecuencia.
Confianza: comprobado por código (ℓ = 4, trazas) + literatura (Nikulin, Dong–Nagatomo).

## 5. R188: el giro (1/6, −1/6, 0) con parte torcida sin raíces

**Por qué no basta con Leech.** Si la parte izquierda es Leech ∩ F⊥ (todo izquierdo) y la derecha
una red negativa M (todo derecho), g actúa trivialmente sobre el discriminante de M. Para un giro
con polinomio Φ₆²Φ₁², la parte Φ₆ de M debería ser par, unimodular y definida de rango 4, y eso no
existe. Esto ya estaba en S5 de [leech-spacetime-test.md](leech-spacetime-test.md) y vale para todo
plano F por P1 de [leech-spacetime-plane.md](leech-spacetime-plane.md). La salida es que la parte
Φ₆ mezcle izquierda y derecha, como los bloques B de R170.

**Lo que obliga la aritmética** (demostración elemental). Los trozos de la red con autovalores de
tipos distintos solo se pegan a través de grupos cuyo orden divide la resultante de los polinomios.
Res(Φ₁, Φ₆) = Φ₆(1) = 1, así que la parte Φ₆ no se pega a la parte fija. Res(Φ₂, Φ₆) = 3 y
Res(Φ₃, Φ₆) = 4. Si la parte Φ₂ (rango 4, g = −1) solo se pegara a la parte fija, sería
2-elemental de det ≤ 16 y tendría raíces por la cota de Hermite (mínimo ≤ √2·16^{1/4} ≈ 2,8 < 4).
Lo mismo pasa con la parte Φ₃ (rango 8): det ≤ 3⁴ y mínimo ≤ 2·81^{1/8} ≈ 3,5 < 4. Las dos tienen que
pegarse a la parte Φ₆ para no tener raíces.

**La construcción.** Cuatro bloques, pegados por sus grupos discriminantes:

| bloque | red | g | signatura | det |
|---|---|---|---|---|
| K2 | D4(3) | −1 | (4, 0) | 324 = 2²·3⁴ |
| K3 | A2 ⊗ D4 | ω ⊗ 1 (giro de 240° en A2) | (8, 0) | 1296 = 2⁴·3⁴ |
| G6 | A2 ⊗ (U ⊕ U(2)) | giro de 60° en A2 | (4, 4) | 1296 |
| G1 | D4 ⊕ U(3) ⊕ U(3) | 1 | (6, 2) | 324 |

Pegados: la parte 3 de K2 con la de G6, la parte 2 de K3 con la de G6, y la parte 2 de K2 y la
parte 3 de K3 con G1. El código encuentra en cada caso un isomorfismo que invierte la forma
cuadrática y conmuta con g.

**Resultados (exactos).**

* Γ es entera, par, de det 1 y signatura (22, 6); g la conserva y tiene orden 6. El polinomio
  característico es (x − 1)⁸(x + 1)⁴Φ₃⁴Φ₆⁴: a la izquierda (x² − 1)²(x³ − 1)²(x⁶ − 1)² sobre los 22
  internos (forma 6A) y a la derecha (x − 1)²Φ₆², el giro (1/6, −1/6, 0).
* Ajuste de niveles en todos los sectores, con todas las clases GSO: el vacío es como en R170
  (E_L = −1/6, −1/3, −1/2; E_R = 0) y n_k·p²/2 ∈ ℤ para todos los momentos torcidos. λ·g³λ es par.
* Degeneraciones NSV: D_k² = 4, 1, 64, 1, 4, es decir **D = 2, 1, 8, 1, 2**. Por ejemplo, para
  k = 1: det′(1 − g) = 2⁴·3⁴·1 = 1296 y |disc G1| = 324, así que 1296/324 = 4 = 2².
* La parte izquierda que ningún módulo puede levantar, Γ ∩ (autovalores Φ₂ y Φ₃), es exactamente
  K2 ⊕ K3 (det 324 · 1296) y **no tiene raíces** (mínimos 6 y 4).

Es, que sepamos, una realización nueva: el 6A izquierdo de R170 con su giro N = 2 a la derecha, pero
con la parte torcida sin raíces. **No hemos buscado** a fondo en la literatura de orbifolds
asimétricos N = 2 si ya aparece: **idea por comprobar**.

## 6. R189: espectro (parcial) y por qué no es un desplazamiento disfrazado

**No es R171 otra vez.** En R171 el giro de E8 era interno al grupo E8 y por eso equivalía a un
desplazamiento. Aquí, en un punto genérico, las corrientes de la parte torcida son abelianas (K2 ⊕ K3
sin raíces), y por R186 la forma 6A no se puede cambiar conjugando. El modelo es un orbifold
asimétrico de verdad, no la heterótica en (T⁴/ℤ₆) × T² con desplazamiento gauge. Confianza:
argumento + literatura (Dong–Nagatomo).

**Lo que está calculado** (punto genérico de los módulos):

| sector | estados izquierdos sin masa | comentario |
|---|---|---|
| sin torcer | 8 osciladores invariantes, ninguna raíz | U(1)⁶ izquierdo (incluye los dos del T²); con S, n_V = 7 |
| sin torcer, Φ₆ | 2 modos izquierdos de fase ±1/6 × 2 derechos de fase ∓1/6 | 8 escalares reales = **2 hipermultipletes** |
| θ, θ⁵ | 2 osciladores α_{−1/6} × D₁ = 2 → 4 | gcd(1, 6) = 1: la proyección solo exige espín entero, que se cumple; **4 hipermultipletes** (argumento físico) |
| θ², θ⁴ | 6 osciladores α_{−1/3} + 24 momentos de norma 2/3 en K2*, × D₂ = 1 → 30 | los 24 momentos son las raíces de D4 divididas por 3; proyección por g³ **por calcular** |
| θ³ | 8 osciladores α_{−1/2} × D₃ = 8 → 64 | ningún momento rígido de norma 1; proyección por g y g² **por calcular** |

Falta la acción de g sobre los espacios de degeneración de θ², θ³ y θ⁴. Hace falta transformar
modularmente las trazas Z(0, l) con la red indefinida. Sin eso no damos n_H total. Si la red
invariante G1 contiene U ⊕ U, el modelo se descompactifica a 6D y la condición de anomalía
n_H − n_V = 244 sería un control fuerte: **idea por comprobar**.

## 7. Conclusión: ¿se sostiene la cadena con un padre sin raíces?

* **Sí, en la forma de R134 y con m₁ ahora invariante:** P1, C, F (más H8) fijan 6A entre las
  permutaciones, y en el padre de Leech m₁ = 2 es la traza invariante de g sobre las corrientes. Si
  A2 se lee como «D − 2 = esa traza», da D = 4.
* **No, como deducción sin A2:** el mismo g da modelos consistentes en D = 4, 5 y 6 (R187). La
  objeción del árbitro B (las diagonales de los ciclos se pueden descompactificar) sigue en pie.
  La red sin raíces quita la ambigüedad de presentación de R173, pero no la de decompactificación.
* **Lo nuevo:** (i) el enunciado invariante de A2 y su contraste numérico (2 en Leech frente a 26 en
  R170); (ii) el análisis de raíces mixtas (todas en el autoespacio −1, intercambio externo);
  (iii) la red explícita de R188, con 6A izquierdo sin raíces y giro N = 2, que es un orbifold
  asimétrico genuino.
* **Lo conocido:** CHL ℤ_N y su rango (Chaudhuri–Hockney–Lykken hep-th/9505054,
  Chaudhuri–Polchinski hep-th/9506048, Persson–Volpato arXiv:1504.07260, Govindarajan–Gopala Krishna
  arXiv:0907.1410), la estructura de Aut(V_L) (Dong–Nagatomo) y los criterios de Nikulin.

**Siguiente paso.** Calcular la proyección de los sectores θ², θ³ y θ⁴ del modelo de R188 (trazas
Z(k, l) por transformaciones modulares, como en [leech-6a-orbifold.md](leech-6a-orbifold.md) pero con
la red indefinida), y buscar U ⊕ U en G1 para tener el control de anomalías en 6D.

## Referencias (IDs comprobados el 16 de diciembre de 2026)

* D. Persson, R. Volpato, *Fricke S-duality in CHL models*, arXiv:1504.07260 (JHEP 12 (2015) 156).
* S. Govindarajan, K. Gopala Krishna, *BKM Lie superalgebras from dyon spectra in Z_N CHL orbifolds
  for composite N*, arXiv:0907.1410.
* C. Dong, K. Nagatomo, *Automorphism groups and twisted modules for lattice vertex operator
  algebras*, arXiv:math/9808088.
* S. Chaudhuri, J. Polchinski, arXiv:hep-th/9506048; S. Chaudhuri, G. Hockney, J. Lykken,
  arXiv:hep-th/9505054 (comprobados en R153).
* V. V. Nikulin, *Integral symmetric bilinear forms and some of their applications*, Math. USSR Izv.
  14 (1980) 103 (cor. 1.13.5; libro/artículo, no releído).
* K. Narain, M. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B288 (1987) 551 (no releído).

## Continuación (R195–R198)

La proyección de θ², θ³ y θ⁴ que faltaba en R189 está en
[rootless-spectrum.md](rootless-spectrum.md). En 4D quedan n_V = 7 y n_H = 32. La parte invariante
G1 contiene U ⊕ U, y el modelo viene de 6D con SO(8) de nivel 3, donde n_H − n_V = 272 − 28 = 244.
