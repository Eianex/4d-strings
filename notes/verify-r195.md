# R298–R299 · Verificación independiente del espectro de R195–R197 (modelo 6A sin raíces)

Registros R298–R299. Autor `opus-5.5-high` (verificador independiente), 16 de diciembre de 2026.
Comprueba las afirmaciones de [rootless-spectrum.md](rootless-spectrum.md) (R195–R197) sobre el
modelo de [rootless-6a.md](rootless-6a.md) (R188). Solo usamos los primos 2 y 3.

Código: [`src/strings4d/verify_r195.py`](../src/strings4d/verify_r195.py). Pruebas:
[`tests/test_verify_r195.py`](../tests/test_verify_r195.py) (3 pruebas, unos 7 s). El código
**no** importa `strings4d.rootless_spectrum`: no usa series theta, ni palabras S y T, ni la
representación de Weil. Del módulo `rootless_six_a` solo toma los datos de la red: los cuatro
bloques, el plan de pegado y el buscador de isometrías del grupo discriminante.

## Veredictos

| Afirmación | Veredicto | Cómo |
|---|---|---|
| 4D: n_V = 7 | **CONFIRMADO** | 6 corrientes U(1) izquierdas invariantes, ninguna raíz rígida, + S |
| 4D: n_H = 2 + 4 + 14 + 12 = 32 | **CONFIRMADO** | conteo explícito; las dos fases que la enumeración no fija salen del módulo de Heisenberg de θ³ y de la anomalía de 6D (ver §3) |
| 6D: SO(8) de nivel 3 | **CONFIRMADO** | 72 raíces, 24 órbitas de 3, fase +1 con un levantamiento estándar explícito; las cargas forman D4 con norma 2/3 = 2/k, k = 3 |
| 6D: n_V = 28 | **CONFIRMADO** | 4 + 24 |
| 6D: n_H = 272 y 272 − 28 + 29 = 273 | **CONFIRMADO (consistente)** | 266 hipermultipletes no dependen de ninguna fase. Los 6 restantes dependen de dos fases de estado fundamental; de las 20 elecciones posibles, solo una es compatible con el módulo de Heisenberg y la anomalía, y es la de R195–R197 |
| 6D: contenido 32 + 10 × (8v + 8s + 8c) | **CONFIRMADO** | 24 cargas de norma 1/3, cada una con 2 + 4 + 4 = 10 hipermultipletes |

No hemos encontrado ninguna discrepancia. Matiz importante: el reparto **14 + 12** entre θ² y θ³
no sale solo de la enumeración. Sale de la enumeración más dos datos: el módulo |Tr g²| del espacio
de degeneración de θ³ (una fórmula de la literatura para representaciones de Heisenberg y Weil) y
la anomalía de 6D. El total **32** en 4D, en cambio, lo fuerza la anomalía de 6D por sí sola.

## 1. El método, desde lo básico

**Estados y proyección.** En el sector torcido θ^k (k = 0, …, 5), un estado sin masa es un producto
(parte izquierda) × (parte derecha). La parte izquierda tiene tres piezas: osciladores, un momento
p de la red y un vector del espacio de degeneración, de dimensión D_k. El orbifold conserva los
estados invariantes bajo g, y su número es la media sobre el grupo, (1/6) Σ_l Tr(g^l). Aquí no
calculamos esa media con funciones de partición. La calculamos **órbita a órbita**:

* g mueve los momentos: p → g p. Si la órbita de p tiene m elementos, su estabilizador es ⟨g^m⟩, y
  el número de combinaciones invariantes es igual al número de estados de una sola fibra fijados por
  g^m.
* En el sector θ^k, g^k actúa como e^{2πi(L₀ − L̄₀)}, que vale 1 en los estados que cumplen el
  ajuste de niveles. Por eso, si g^m está en el subgrupo ⟨g^k⟩ (es decir, si mcd(k, 6) divide a m),
  **toda** la fibra sobrevive una vez por órbita, sin que importe ninguna fase.
* Solo quedan sin fijar las fases de g sobre los estados con p fijado por g (p = 0 y, en 6D, los
  momentos puros de la parte D4(3)). La enumeración no puede darlas: son la fase global con que g
  actúa sobre el estado fundamental torcido. Las recorremos todas.

**Vacío izquierdo.** Cada dirección real que g^k gira por e^{2πia}, con 0 < a < 1, sube el vacío en
a(1 − a)/4. Para θ: 4 direcciones con a = 1/2 (bloque K2), 8 con a = 1/3 (K3) y 4 con a = 1/6 (parte
izquierda de G6). Eso da E_L = −1 + 4·(1/16) + 8·(2/36) + 4·(5/144) = −1 + 1/4 + 4/9 + 5/36 = −1/6. Del
mismo modo, θ² da −1/3 y θ³ da −1/2. El código lo recalcula a partir de los autovalores de g
(`left_vacuum`).

**Degeneraciones.** D_k² = det′(1 − g^k) / |Γ^{g^k}* / Γ^{g^k}|. Es decir, el producto de los
autovalores no nulos de 1 − g^k dividido por el orden del grupo discriminante de la red invariante.
Sale 4, 1 y 64, así que D = 2, 1 y 8 (`degeneracy_sq`, recalculado con un núcleo entero propio).

**Momentos rígidos.** En el sector θ^k los momentos están en la proyección de Γ sobre los bloques
fijos por g^k: G1 para k = 1, K2 ⊕ G1 para k = 2 y K3 ⊕ G1 para k = 3. En 4D, G1 = D4 ⊕ U(3)²
tiene módulos, así que un momento con parte en G1 es masivo en un punto genérico y nos quedamos con
Γ ∩ G1^⊥. En 6D, G1 = D4(3) es rígido e izquierdo, y entra. Los vectores cortos se enumeran con
Fincke–Pohst y se comprueban en aritmética exacta.

## 2. Conteos sin proyectar (coinciden con R189 y R197)

| sector | 4D: osc. + momentos, × D | 6D: osc. + momentos, × D | órbitas de momentos (6D) |
|---|---|---|---|
| θ | (2 + 0) × 2 = 4 | (2 + 24) × 2 = 52 | 24 de tamaño 1 |
| θ² | (6 + 24) × 1 = 30 | (6 + 240) × 1 = 246 | 108 de tamaño 2, 24 de tamaño 1 |
| θ³ | (8 + 0) × 8 = 64 | (8 + 72) × 8 = 640 | 24 de tamaño 3 |

Las redes de 4D (signatura (22, 6)) y de 6D (G1 → D4(3), signatura (20, 4)) son pares y de
determinante 1, y g es una isometría entera de ambas (`lattice_ok`).

## 3. R298: el espectro de 4D

**Sin torcer.** Hay 8 osciladores izquierdos invariantes: 2 del espacio-tiempo y 6 internos. No hay
raíces en Γ ∩ (K2 ⊕ K3), porque el código no encuentra ningún vector de norma 2. Los 6 internos dan
U(1)⁶, y con S queda **n_V = 7**. Los osciladores izquierdos de G6 (fases e^{±iπ/3}) por los
fermiones derechos girados (fases e^{∓iπ/3}) dan 8 escalares reales, es decir **2 hipermultipletes**.

**θ ⊕ θ⁵.** mcd(1, 6) = 1, así que todo sobrevive: 4 estados izquierdos, **4 hipermultipletes**.

**θ² ⊕ θ⁴.** Los 24 momentos forman 12 parejas {p, −p}. Su estabilizador es ⟨g²⟩, que actúa
trivialmente, así que sobreviven 12, sin ninguna fase. Los 6 osciladores α_{−1/3} son 4 del bloque K3
(g³ = +1) y 2 de G6 (g³ = −1). El estado fundamental lleva una fase s con s² fijado por el ajuste de
niveles, y quedan dos opciones: sobreviven los 4 de K3 o los 2 de G6. Total: **14 o 16**.

**θ³.** p = 0: 8 osciladores α_{−1/2} con fases −1 (4, en K2) y e^{±iπ/3} (2 + 2, en G6). Sobre los 8
estados de degeneración, g tiene autovalores −1, e^{iπ/3} y e^{−iπ/3} con multiplicidades b₀, b₁ y b₂.
Por CPT (θ³ es conjugado de sí mismo), b₁ = b₂. Los invariantes son 2·(4b₀ + 2b₁ + 2b₂) = 4b₀ + 32, y
eso da **b₀ + 8 hipermultipletes**.

**Fijar b₀ sin transformaciones modulares (R298, nuevo).** g³ = −1 en N = Γ ∩ E₋ (rango 12). Los
estados fundamentales de θ³ forman el módulo irreducible del grupo de Heisenberg de
V = (N/2N)/radical, con conmutador (−1)^{⟨a,b⟩}. El código encuentra dim V = 6, es decir 2³ = 8 = D₃
(comprobación). σ = g² actúa sobre V con un subespacio fijo de dimensión 2. Para una representación
de Heisenberg y Weil y un automorfismo de orden impar, |Tr σ|² = |V^σ| (resultado estándar
para grupos extraespeciales; **no** hemos localizado ni releído la referencia exacta). Por tanto |Tr g²| = |b₀ − b₁| = 2, y con b₀ + 2b₁ = 8 la única solución es **b₀ = 4**:
**12 hipermultipletes** en θ³. Sin la hipótesis CPT, las soluciones (2, 4, 2) y (2, 2, 4) también
tienen módulo 2, pero no son simétricas bajo conjugación.

**Resultado.** n_H = 2 + 4 + {14 o 16} + 12. La anomalía de 6D (§4) elige 14, así que
**n_H = 32 y n_V = 7: CONFIRMADO.** Con esta elección, la traza de g³ sobre θ² sin masa es
2·(2 − 4) = −4 y la de g sobre θ³ es 2·(−2)(−2) = 8. Son exactamente los valores Z(2, 3) = −4 y
Z(3, 1) = 8 que R195 obtuvo por transformaciones modulares. Todas las multiplicidades proyectadas son
enteras para **todas** las elecciones de fase recorridas. La integralidad, por tanto, es necesaria
pero no discrimina nada aquí.

## 4. R299: el padre de 6D

**Raíces y SO(8)₃.** Γ ∩ (K2 ⊕ K3 ⊕ D4(3)) contiene 72 raíces (vectores de norma 2 con p_R = 0).
g las agrupa en **24 órbitas de 3**. Construimos el levantamiento estándar explícitamente: un cociclo
bilineal ε(a, b) = (−1)^{a·B·b} y una función u: Γ → ±1 con u = 1 sobre Γ^g, resolviendo un sistema
lineal en F₂ (`standard_lift`). Con él, g³ actúa con fase **+1** en las 24 órbitas, así que cada
órbita da exactamente un vector invariante, de autovalor 1. Las cargas bajo las 4 corrientes de
D4(3) son 24 vectores de norma 2/3. Multiplicados por 3, sus productos escalares valen 0, ±1 y ±2, y
el conjunto es cerrado bajo las reflexiones w → w − 3⟨v, w⟩v: es el sistema de raíces D4. Una
norma 2/k con k = 3 significa **nivel 3**. Por tanto, **SO(8)₃ y n_V = 4 + 24 = 28: CONFIRMADO.**

**Hipermultipletes.** La parte que no depende de ninguna fase es 2 (sin torcer) + 52 (θ) + 108
(parejas de θ²) + 96 (órbitas de 3 de θ³, 8 × 2 / 4 = 4 cada una) + 8 (θ³ con p = 0, la parte fija
de b₀ + 8) = **266**. Lo que depende de las fases: los osciladores de θ² (2 o 4), los 24 momentos de
θ² con carga de raíz (todos dentro o todos fuera, por simetría de Weyl) y b₀ ∈ {0, 2, 4, 6, 8}. Hay
20 combinaciones (`scan`), y n_H − n_V + 29 vale entre 269 y 303.

* Solo dan 273 las elecciones con las raíces **fuera** y (osciladores de θ²) + b₀ = 6, es decir
  (2, 4) o (4, 2). Si las raíces sobreviven, n_H ≥ 292.
* El módulo de Heisenberg da b₀ = 4, y queda **una sola** elección: θ² = 110, θ³ = 108,
  **n_H = 272**, y 272 − 28 + 29 = 273.
* En 4D, la condición de anomalía sola, sin usar Heisenberg, ya fuerza n_H = 26 + 6 = 32.

**Contenido cargado.** Los hipermultipletes cargados tienen 24 cargas distintas, todas de norma 1/3,
y cada una aparece 2 veces en θ, 4 en θ² y 4 en θ³ (perfil (2, 4, 4)), en total 240. Por 3, son los
24 vectores de norma 1 de D4*, es decir los pesos de 8v, 8s y 8c (literatura). Por tanto,
**10 × (8v + 8s + 8c) + 32 neutros: CONFIRMADO.**

Veredicto para «272 − 28 + 29 = 273»: **CONFIRMADO (consistente)**. Los 266 hipermultipletes que no
dependen de fases y el módulo |Tr g²| de θ³ son independientes de R195–R197. La anomalía, en
cambio, la usamos para fijar el signo de θ², así que no es una comprobación independiente de ese
signo. Lo que sí es independiente es que exista exactamente una elección compatible y que coincida
con la de R195–R197.

## 5. Qué no comprueba esta verificación

* La fase de θ² (s) no sale de la enumeración. Sin la anomalía de 6D, el reparto 16 + 10 en 4D
  también pasa la integralidad. Por eso usamos la anomalía (o las transformaciones modulares de
  R195) para fijarla.
* |Tr σ|² = |V^σ| es literatura que no hemos releído. Que los dos estados derechos sin masa de cada
  sector torcido tengan la misma fase es un argumento físico (supersimetría (1, 0) y (2, 2) de la
  parte derecha).
* No comprobamos bosones = fermiones (sector R), ni el isomorfismo G1 ≅ U ⊕ U ⊕ D4(3) de R196.
  Solo comprobamos que la red de 6D con D4(3) existe, es par, unimodular y conservada por g, que
  es lo que necesita el conteo de 6D.
* La novedad (R198) no se toca aquí.

## Referencias

* C. Vafa, Nucl. Phys. B273 (1986) 592; K. Narain, M. Sarmadi, C. Vafa, Nucl. Phys. B288 (1987) 551
  (orbifolds asimétricos y degeneraciones; no releídos).
* J. Lepowsky, *Calculus of twisted vertex operators*, PNAS 82 (1985) 8295; B. Bakalov, V. Kac,
  arXiv:math/0402315 (estados fundamentales torcidos como módulo de Heisenberg; no releídos).
* |Tr σ|² = |V^σ| para automorfismos de orden impar de un grupo extraespecial: resultado estándar
  de teoría de caracteres; referencia exacta **sin localizar** (por comprobar).
* M. Green, J. Schwarz, P. West, Nucl. Phys. B254 (1985) 327 (anomalía gravitatoria en 6D).
