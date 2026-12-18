# R790–R793 · Z6-II con el intercambio E8 ↔ E8: un no-go para el nivel 2

Registros R790–R793 (tarea #130). Autor `opus-5.5-high`, 17 de diciembre de 2026. Continúa
[core-42.md](core-42.md) (R770–R775). Código:
[`src/strings4d/core_fortyfour.py`](../src/strings4d/core_fortyfour.py); pruebas rápidas (≈ 6 s, con
datos guardados y una transformación modular en vivo):
[`tests/test_core_fortyfour.py`](../tests/test_core_fortyfour.py); datos:
[`tests/data/core44.json`](../tests/data/core44.json). Solo usamos los primos 2 y 3.

## Respuesta corta

La idea era la clásica: si el orbifold intercambia los dos E8, lo que sobrevive es la diagonal, un
E8 de **nivel 2**. Un SU(5) de nivel 2 dentro de él tendría k_Y = 10/3 y k_Y/k₂ = 5/3
(sin²θ_W = 3/8 en la escala de cuerdas, como a nivel 1) y, sobre todo, un **escalar adjunto** para
romperlo, lo que falta en todos nuestros puntos de nivel 1 (R622, R750).

El resultado es negativo y limpio:

1. **Lema local** (R790, *simbólico*, con comprobación por código). En la cuerda heterótica
   E8 × E8, el intercambio σ nunca puede actuar en un punto fijo de una rotación supersimétrica.
   La cuenta de *level matching* exige 2(nu)² ≡ S (mód 4), con (nu)² par y S ≡ 2 (mód 4) para
   toda rotación supersimétrica de orden par (Z2 de T⁴, Z4, Z6-I, Z6-II, Z8-I/II, Z12-I/II).
2. **En Z6-II no hay salida** (R791, *simbólico*). Pongamos σ donde lo pongamos (en la torsión o
   como línea de Wilson, con cualquier red del toro), algún elemento (θ, λ) lo lleva y tiene un
   punto fijo, porque θ no deja ninguna dirección invariante. Por tanto **no existe ningún orbifold
   heterótico E8 × E8 en T⁶/Z6-II con el intercambio**. Esto incluye los 27 desplazamientos
   diagonales de orden 6 y, entre ellos, los que habrían dado su(5)₂ × su(4)₂ × u(1),
   su(3)₂ × so(10)₂ × u(1) y su(2)₂ × su(3)₂ × su(6)₂.
3. **Comprobación independiente** (R792, *comprobado por código*). La transformación modular de
   Z(0, 1) (la maquinaria de `strings4d.z6ii_g3`, sin fases puestas a mano) da, para los 27
   desplazamientos, exponentes izquierdos 36e ≡ 0, 2 o 4 (mód 6) frente a 3 a la derecha. Nunca
   hay *level matching* y no aparece ningún estado sin masa en el sector torcido. El mismo código
   pasa los controles: la inmersión estándar da 3 = 3 y recuentos enteros (12 por punto fijo), y
   un desplazamiento malo falla.
4. **Lo que se pierde y lo que queda** (R793, *argumento físico* / *ideas por comprobar*). En el
   modelo (inconsistente) el tercer plano no torcido sí tendría el adjunto (24 + 15 + 1 en el punto
   su(5)₂ × su(4)₂ × u(1)). El nivel 2 todavía puede salir de líneas de Wilson no conmutativas, de
   construcciones asimétricas (como los intercambios 6A de Niemeier del repositorio) o de
   orbifolds con una dirección invariante (intercambio libre, tipo CHL), pero no de Z6-II
   simétrico con σ.

Por tanto los pasos (2)–(4) del encargo (espectro, familias, suelo de k_Y, auditoría de cargas,
vacío con el 24) **no se pueden hacer en este marco**: no hay modelo consistente sobre el que
hacerlos. Lo que falta está en la lista de la sección 5.

## 1. El modelo que se intentó

Cuerda heterótica E8 × E8 en T⁶/Z6-II, con la torsión derecha v = (0, 1/6, 1/3, −1/2) (en
coordenadas H del cono de luz, con la helicidad primero) y la inmersión gauge

  g = (θ ; σ · e^{2πi V·p}),  V = (u, u),  6u ∈ E8.

Aquí σ intercambia los dos E8. ¿Por qué basta un desplazamiento simétrico?

* Todo elemento σ·(a, b) con a, b automorfismos internos de E8 es conjugado de σ·(c, c), con c²
  conjugado de ab: conjugar por (z, 1) lo cambia en σ·(za, bz⁻¹), y con un z adecuado y una
  conjugación diagonal se llega a la forma simétrica. Además c, como elemento de un grupo de Lie,
  es conjugado de un elemento del toro, c = e^{2πi u·H}.
* Una parte antidiagonal del desplazamiento se elimina conjugando por e^{2πi c·p} con c
  antidiagonal, porque σ c − c = −2c.
* Que g⁶ = 1 en el sector no torcido exige (6u, 6u) ∈ Γ, es decir 6u ∈ E8.

Así que los candidatos son los 27 elementos de orden que divide 6 del toro de E8, con etiquetas de
Kac s₀ + 2s₁ + 3s₂ + 4s₃ + 6s₄ + 5s₅ + 4s₆ + 3s₇ + 2s₈ = 6 (`kac_labels`). El grupo que quedaría,
la parte de la diagonal que conmuta con u, se lee en los nodos con s_i = 0 del diagrama extendido.

### 1a. El sector torcido por σ (los «módulos a la mitad»)

* **La red invariante.** Los estados invariantes bajo σ tienen momentos (p, p) con p ∈ E8, así que
  la red invariante es I = {(p, p)}. Su norma es |(p, p)|² = 2p², es decir I = √2·E8, con Gram
  2·C_E8 en la base b_i = (α_i, α_i). Es puramente izquierda, como en los modelos 6A del
  repositorio.
* **Los momentos torcidos.** Pertenecen a la red dual I* + kV, de la forma (Q/2)·(1, 1) con
  Q ∈ E8 + 2ku. Su contribución a la masa es p²/2 = 2·(Q/2)²/2 = **Q²/4**. Esta es la «mitad» de
  la que habla el encargo: el módulo torcido por σ de E8₁ ⊗ E8₁ es un solo E8₁ con L₀ → L₀/2 + 1/2.
* **La energía del vacío.** Los ocho bosones antisimétricos X₁ − X₂ pasan a ser antiperiódicos y
  cada uno sube la energía del vacío en 1/16. En total 8 × 1/16 = **1/2**. Equivale a un
  desplazamiento extra de norma 1: V_ef² = 1 + 2u².
* **La degeneración.** Es la de Narain–Sarmadi–Vafa, D² = det′(1 − g)/|I*/I|. La parte gauge da
  2⁸/2⁸ = 1, así que D₁ = 12, como el número de puntos fijos de θ.

## 2. El lema local (R790)

**Planteamiento.** Tomamos un elemento con un punto fijo, una rotación de orden n par con torsión
derecha w = (n₁, n₂, n₃)/n (con n₁ + n₂ + n₃ = 0, que es lo que significa supersimetría) y parte
gauge σ·e^{2πi u·J}. Al tener un punto fijo, el elemento es conjugado de (θ^k, 0), así que su
orden gauge divide a n y nu ∈ E8.

**Las dos energías.** En su sector torcido:

* a la izquierda, L₀ ≡ u² − 1/2 + Q²/4 + q·u + N (mód 1), donde q²/4 ∈ ℤ/2 y los osciladores
  N ∈ ℤ/2 + ℤ/n;
* a la derecha, L̄₀ ≡ w²/2 + r·w (mód 1), porque r²/2 ≡ 1/2 cancela el −1/2.

**La condición.** Que T^n deje invariante la traza exige n(L₀ − L̄₀) ∈ ℤ. Como n es par, n·q²/4 y
n·N son enteros, y la condición queda

  n(2u² + 1 − w²) ∈ 2ℤ  ⟺  2(nu)² − S ≡ 0 (mód 2n),  con S = n₁² + n₂² + n₃².

Es la condición habitual n(V² − v²) ∈ 2ℤ con V² = 1 + 2u².

**La paridad.**

* (nu)² es par, porque nu ∈ E8 y E8 es una red par. Por tanto 2(nu)² ≡ 0 (mód 4).
* Con n₃ = −n₁ − n₂ queda S = 2(n₁² + n₁n₂ + n₂²). Esto es ≡ 2 (mód 4) salvo que n₁ y n₂ sean los
  dos pares, y entonces la rotación tendría orden n/2 y no n.
* Cambiar de levantamiento (n → n + n·m con Σm par) o cambiar signos no altera S mód 4.

Así que **la condición nunca se cumple**. La tabla `swap_obstruction_table` lo comprueba para Z2
(T⁴), Z4, Z6-I, Z6-II (θ y θ³), Z8-I/II y Z12-I/II con (nu)² ≤ 400.

**Comparación con 10D.** Sin torsión espacial (n = 2, S = 0) la condición sí se cumple. Es el
orbifold σ en 10D, que es consistente, y es la razón por la que la cuerda CHL combina σ con una
traslación libre (Chaudhuri–Hockney–Lykken, hep-th/9505054).

## 3. Toda la Z6-II (R791)

El intercambio define un carácter χ del grupo espacial S en Z2 (¿lleva σ o no?). Si χ no es
trivial, hay dos casos:

* si χ(θ, s₀) lleva σ, ese elemento tiene un punto fijo;
* si no, alguna traslación λ de la red lleva σ, y entonces (θ, s₀ + θλ) también lo lleva.

En Z6-II la rotación θ no tiene autovalor 1, así que todo (θ, s) tiene un punto fijo
x = (1 − θ)⁻¹s. Su orden local es 6, y R790 lo excluye. Esto vale para cualquier red del toro y
cualquier línea de Wilson. Ejemplo: la línea de Wilson σ en el plano SO(4) (la única dirección
donde una línea de orden 2 es posible) aparece en los puntos fijos de θ con media traslación.

Los 27 desplazamientos tienen 36u² par: 0, 2, 4, …, 36, frente al 7 (mód 6) que haría falta. Entre
ellos están los puntos que buscábamos:

| Kac (s₀…s₈) | grupo diagonal (nivel 2) | 36u² |
|---|---|---|
| (1,0,0,0,0,1,0,0,0) | su(5) × su(4) × u(1) | 20 |
| (2,0,0,0,0,0,1,0,0) | su(3) × so(10) × u(1) | 12 |
| (0,0,0,0,0,0,1,0,1) | su(2)² × so(10) × u(1) | 22 |
| (1,1,0,0,0,0,0,1,0) | su(2) × so(10) × u(1)² | 18 |
| (0,0,0,0,1,0,0,0,0) | su(2) × su(3) × su(6) | 30 |

Ninguno tiene *level matching*.

## 4. Comprobación con la transformación modular (R792)

Para no depender de la cuenta de la sección 2 hecha a mano, usamos la maquinaria de
`strings4d.z6ii_g3`. La traza no torcida con g insertado se factoriza porque I es puramente
izquierda:

  Z(0, 1) = θ_I[0, V](τ) / (η(τ)⁻² η(2τ)⁹ η(6τ)) × conj(F_F F_B).

Aquí η(2τ)⁸ es la forma de marco 2⁸ de σ en ℝ¹⁶, y η(τ)⁻² η(2τ) η(6τ) es la de θ en los seis
bosones internos izquierdos. Movemos Z(0, 1) con γ ∈ SL(2, ℤ) hasta el sector g⁻¹ (representación
de Weil y series q exactas) y leemos los exponentes.

| caso | izquierda 36e mód 6 | derecha | ¿*level matching*? |
|---|---|---|---|
| inmersión estándar V = (1/6, 1/3, −1/2, 0¹³) | 3 | 3 | sí; recuentos enteros (12 por punto fijo, defecto 5·10⁻¹⁴) |
| V = (1/3, 0¹⁵) (control malo) | 4 | 3 | no |
| los 27 desplazamientos con σ | 0, 2 o 4 | 3 | **nunca** |

El ½ de σ sale aquí solo, de la transformación de η(2τ)⁸, sin ponerlo a mano.

**Un cambio de velocidad.** Para que el cálculo sea rápido, la subclase `FastFactor` enumera los
vectores de θ_I solo hasta la cota que fija el exponente más bajo del producto de etas (la clase
madre usaba w² ≤ 2·corte + 6), y calcula las cargas con fracciones en lugar de matrices de sympy.
El resultado no cambia: el control estándar reproduce los recuentos enteros.

## 5. Qué se pierde, qué queda y qué falta (R793)

**Qué se pierde** (*argumento físico*). En el sector no torcido, la fase de σ = −1 compensa
v₃ = −1/2. Por eso el tercer plano tendría:

* las combinaciones antisimétricas de raíces con u·α ∈ ℤ y los ocho osciladores de Cartan
  antisimétricos, que juntos forman el **adjunto** del grupo diagonal (24 + 15 + 1 en el punto
  su(5)₂ × su(4)₂ × u(1));
* las simétricas con u·α ≡ 1/2.

Ese era el atractivo. A nivel 2 el SU(5) tendría k_Y = 10/3, que es el k_min de la escalera R770
en (2, 2), y k_Y/k₂ = 5/3. Pero el modelo no es consistente.

**Qué queda** (*ideas por comprobar*, sin modelo construido):

* (a) **Líneas de Wilson no conmutativas.** Son líneas en el plano SU(3), W₃ ≠ W₄ de orden 3,
  con V·W₃·V⁻¹ = W₄ y V·W₄·V⁻¹ = (W₃W₄)⁻¹. La torsión normaliza el grupo A = ⟨W₃, W₄⟩ pero no
  lo centraliza. Todos los elementos son internos, así que el *level matching* local es el de
  siempre, con desplazamientos. El grupo gauge sería el centralizador de ⟨A, V⟩, que puede ser
  diagonal: de nivel 3 si V permuta tres factores del centralizador de A, o de nivel 2 si V³ (que
  conmuta con A, porque θ³ fija el plano SU(3)) intercambia dos factores mediante un elemento de
  Weyl.
* (b) **Construcciones asimétricas.** Por ejemplo los intercambios 6A de N(E6⁴)
  ([niemeier-e6-z6ii.md](niemeier-e6-z6ii.md) §3i), que ya dieron grupos visibles de nivel 2. Allí
  la torsión izquierda no es «θ + σ», así que la hipótesis de R790 no se aplica.
* (c) **Salir de Z6-II.** Un orbifold con una dirección invariante bajo θ permitiría un
  intercambio libre, tipo CHL, aunque con sectores N = 2.

**Qué falta del encargo.** El espectro sin masa con adjuntos, el recuento de familias, el suelo
exacto de k_Y, la auditoría de cargas físicas (R641) y el vacío D-plano con el 24. Todo eso supone
un modelo consistente que, por R791, no existe en Z6-II simétrico con σ. Hay que empezar por
construir (a) o (b).

## Referencias

* Chaudhuri, Hockney, Lykken, *Maximally supersymmetric string theories in D < 10*,
  hep-th/9505054 (el intercambio combinado con una traslación libre).
* Aldazabal, Font, Ibáñez, Uranga, *String GUTs*, hep-th/9410206; Lewellen, Nucl. Phys. B337 (1990)
  61; Font, Ibáñez, Quevedo, Nucl. Phys. B345 (1990) 389. Son los modelos de nivel 2 por
  permutación. **No los hemos releído en esta sesión.** No afirmamos aquí cómo evitan el lema (por
  ejemplo, con traslaciones libres, con grupos Z_N × Z_M o con otras inmersiones). Comprobarlo es
  el primer paso del punto (a)/(c).
* Narain, Sarmadi, Vafa, Nucl. Phys. B288 (1987) 551 (degeneraciones y condiciones de los
  orbifolds asimétricos).
