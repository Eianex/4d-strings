# R265–R269 · Verificación independiente del modelo R220 y del argumento de R219

Registros R265–R269. Autor `opus-5.5-high` (verificador independiente), 16 de diciembre de 2026.
Comprueba [core-h4.md](core-h4.md) (R219, R220) **sin usar** `src/strings4d/core_h4.py`. Solo los
primos 2 y 3. Código: [`src/strings4d/verify_h4.py`](../src/strings4d/verify_h4.py); pruebas:
[`tests/test_verify_h4.py`](../tests/test_verify_h4.py) (5 pruebas, unos 60 s).

## Veredicto

| Afirmación de R219/R220 | Resultado | Registro |
|---|---|---|
| Γ^{22,6} par, autodual (det 1), signatura (22, 6) | **CONFIRMADO** | R265 |
| g de orden 6, polinomio (x − 1)⁸(x + 1)¹⁰Φ₆⁵, forma izquierda 1¹2⁷3⁻³6³ | **CONFIRMADO** | R265 |
| Ajuste de niveles en k = 1…5 (vacíos −1/6, −2/3, 0, −2/3, −1/6; momentos; λ·g³λ par) | **CONFIRMADO** | R266 |
| Degeneraciones 4, 1, 128, 1, 4 | **CONFIRMADO** | R266 |
| Parte rígida sin raíces | **CONFIRMADO** | R265 |
| n_V = 7, n_H = 80 en un punto genérico (segundo método) | **CONFIRMADO** | R267 |
| La red fija no contiene un U (D_max = 4) | **CONFIRMADO** | R268 |
| R219: la parte Φ₆ de R188 y R197 tiene det 1296 | **CONFIRMADO** | R269 |

No hay ninguna discrepancia. Confianza de todo: **comprobado por código** (exacto, salvo las trazas
modulares, que son numéricas con error < 10⁻³ y dan enteros).

## 1. La red, construida otra vez

Los tres bloques son los de R220: P1 = D4 ⊕ U(2) ⊕ U(2) (g = 1), P2 = A2⊗D4 ⊕ A2(2) (g = −1) y
P6 = A2³ ⊕ A2(−1)² (g gira 60° cada A2). Sus grupos discriminantes (el «sobrante» L*/L) son:
P1 → (ℤ₂)⁶; P2 → (ℤ₂)⁶ ⊕ (ℤ₃)⁵; P6 → (ℤ₃)⁵.

Para pegar hace falta una **anti-isometría**: una biyección entre el sobrante de P2 y el de P1 ⊕ P6
que cambie el signo de la forma cuadrática. Aquí hay un detalle que simplifica todo: g actúa como −1
en los tres sobrantes (en P6 porque el giro de 60° es −ω², y ω ≡ 1 en A2*/A2; en P1 porque −1 = 1
en un grupo de exponente 2). Por eso **cualquier** anti-isometría conmuta con g. Nuestro código
busca una por retroceso (backtracking), base a base, primo a primo, sin mirar la de `core_h4`.

Resultado (`test_lattice_even_unimodular_and_frame`): la red pegada es entera, par, de det 1 y
signatura (22, 6); g es entera, conserva la forma y tiene orden 6; su polinomio característico es
(x − 1)⁸(x + 1)¹⁰Φ₆⁵. La parte derecha (el 2-plano negativo de P1 y A2(−1)² de P6) es
(x − 1)²Φ₆². Quitándola y añadiendo las 2 transversas, los exponentes ciclotómicos izquierdos son
e₁ = 8, e₂ = 10, e₃ = 0, e₆ = 3. La inversión de Möbius da m₆ = 3, m₃ = 0 − 3 = −3,
m₂ = 10 − 3 = 7, m₁ = 8 − 10 − 0 + 3 = 1: la forma **1¹2⁷3⁻³6³**. Suma 1 + 14 − 9 + 18 = 24.

## 2. Ajuste de niveles y degeneraciones

Para cada k = 1…5, con n_k el orden de g^k (`test_level_matching_and_degeneracies`):

* El vacío izquierdo, E_L = −(1/24) Σ m_d·mcd(d, k)²/d, vale −1/6, −2/3, 0, −2/3, −1/6. Por ejemplo,
  k = 3: −(1/24)(1 + 7/2 − 9 + 9/2) = 0. Multiplicado por n_k (6, 3, 2, 3, 6) da enteros.
* La red fija I_k = Γ^{g^k} tiene rangos 8, 18, 8, 18, 8 y det 64, 243, 64, 243, 64. La matriz
  n_k·G⁻¹ es entera con diagonal par: los momentos ajustan.
* λ·g³λ es par para todo λ (diagonal par y K + Kᵀ par).
* D_k² = det′(1 − g^k)/|I_k*/I_k| = 1024/64, 243/243, 2²⁰/64, 243/243, 1024/64 = 16, 1, 16384, 1, 16.
  Es decir, **D = 4, 1, 128, 1, 4**.

## 3. Parte rígida, U y momentos de θ²

* Γ ∩ (autovalor −1) tiene rango 10 y det 15552 = P2. Enumeración de Fincke–Pohst: ningún vector
  de norma 2; el mínimo es 4 (78 vectores de norma 4). No hay parte Φ₃. **Sin raíces.**
* **Ningún U** (R268, argumento distinto del de R220): la red fija tiene signatura (6, 2), det 64 y
  sobrante (ℤ₂)⁶ con todos los valores q enteros (0 o 1 módulo 2). Si fuera U ⊕ M, M tendría rango 6 y
  sobrante (ℤ₂)⁶, así que M = N(2) con N unimodular de signatura (5, 1). Una red así es impar (las
  pares necesitan signatura ≡ 0 mod 8), y un vector n de norma impar daría q = n·n/2 semientero.
  Contradicción.
* Momentos sin masa de θ² (los «78 momentos rígidos»): la red P2 + (clases de orden 3 de P2*) tiene
  mínimo 4/3 y **78** vectores de esa norma.

## 4. El espectro por un segundo método

R220 usó la maquinaria simbólica S, T de R195. Aquí hacemos otra cosa: transformamos
**numéricamente** una sola traza. Z(k, l) es la traza en el sector torcido por g^k con g^l insertado.
La invariancia modular dice Z(0, 1)(γτ) = Z((0, 1)γ)(τ). Así, cada sector con mcd(k, l, 6) = 1 sale
de Z(0, 1), que se escribe sin ambigüedad:

Z(0, 1) = (1/τ₂) · Θ_{P1} · 1/η_g(τ) · conj(derecha),

con η_g = η(τ)η(2τ)⁷η(3τ)⁻³η(6τ)³ y la derecha escrita con funciones θ de característica, una por
estructura de espín. El código evalúa esas series en γτ (convergen rápido aunque Im γτ sea pequeño),
multiplica por (cτ + d)^peso y saca el término q⁰ con una transformada de Fourier discreta. El
coeficiente de la red se lee de Θ_{D4}³, que tiene la misma forma discriminante que P1 y la misma
signatura módulo 8. Las estructuras de espín se siguen con la regla afín T: (a, b) → (a, a + b + ½);
solo las que caen en NS cuentan bosones.

**Control:** Z(1, 0) = 24 = 2 (derecha) × 4 (D₁) × 3 (osciladores α_{−1/6}), como debe ser.

| traza | valor numérico | R220 |
|---|---|---|
| Z(1, l), l = 0…5 | 24 | 24 |
| Z(2, 1), Z(2, 3), Z(2, 5) | 6 | 6 |
| Z(3, 1), Z(3, 2), Z(3, 4), Z(3, 5) | −8 | −8 |
| Z(3, 0), Z(3, 3) (desde Z(0, 3)) | 256 | 256 |

Con Z(2, 0) = Z(2, 2) = Z(2, 4) = 2 × (78 + 9) = 174 (conteo directo, D₂ = 1):

* θ y θ⁵: 24 + 24 = 48 estados → 12 hipers;
* θ² y θ⁴: 2 × (3·174 + 3·6)/6 = 2 × 90 = 180 → 45 hipers;
* θ³: (2·256 + 4·(−8))/6 = 80 → 20 hipers;
* sin torcer: 3 hipers (6 osciladores Φ₆ izquierdos con los 4 ψ derechos girados) y 8 vectores:
  6 de las corrientes izquierdas fijas y 2 de α^μ con ψ³, ψ³̄; uno es el gravifotón y el otro va
  con S. Total **n_V = 6 + 1 = 7**. Los sectores torcidos no dan vectores: su vacío NS derecho es
  negativo y ψ^μ lo lleva por encima de 0.

**n_H = 3 + 12 + 45 + 20 = 80.** Coincide con R220.

Una advertencia honesta: la primera versión de este código trataba la acción de γ sobre las
estructuras de espín como lineal y dio Z(3, 1) = +8, lo que habría hecho no entero el sector θ³. El
error era nuestro (T actúa de forma afín); corregido, todo cuadra. Supuesto: g actúa trivialmente
sobre los momentos de su red fija P1 (el levantamiento estándar, permitido por λ·g³λ par).

## 5. R219

Con las redes de R188 (`rootless_six_a.rotation_model`) y R197 (`rootless_spectrum.model_6d`),
Γ ∩ ker Φ₆(g) tiene rango 8, signatura (4, 4) y **det 1296** = 2⁴·3⁴ en los dos casos. El argumento es
correcto: en un punto de T⁴ simétrico, Γ^{4,4} sería un sumando ortogonal (luego primitivo) de rango
8 dentro de la parte Φ₆, que también es primitiva y de rango 8; serían iguales y el det sería 1. El
polinomio de g no depende del punto de los módulos, así que no hay tal punto.

## Qué no se ha comprobado

* El punto derecho A2(−1)² con izquierda D6³ de R219 (no lo pedía esta verificación).
* Los puntos especiales de los módulos de R220.
* Que el modelo no esté ya en la literatura de orbifolds asimétricos N = 2.
