# Frente B-1 · ¿Por qué 6A? Una regla intrínseca: todas las potencias sin masa y un orden perfecto

Registros R1200–R1206 (issue #606). Autor `opus-5.5-high`, 17 de diciembre de 2026. Solo usamos los
primos 2 y 3 (MANDATE §4.4). Código: [`src/strings4d/front_b.py`](../src/strings4d/front_b.py);
pruebas rápidas (≈17 s): [`tests/test_front_b.py`](../tests/test_front_b.py); Lean:
[`lean/FourDStrings/FrontB.lean`](../lean/FourDStrings/FrontB.lean) (sin `sorry`). Parte de
[permutation-twist-mechanism.md](permutation-twist-mechanism.md),
[leech-6a-orbifold.md](leech-6a-orbifold.md) y [leech-spacetime-test.md](leech-spacetime-test.md).

## Respuesta corta

1. **Por qué 6A (R1200, R1201).** Hasta ahora, 6A salía de la regla de los divisores: un solo
   giro g con un nivel sin masa. Aquí pedimos algo más natural: que **todo el orbifold** sea
   coherente, es decir, que **cada potencia** g, g², g³, … tenga su propio nivel sin masa. Esa sola
   condición fija el número de hebras fijas de un elemento de orden N:

   > **D − 2 = (hebras fijas) = 24 / ψ(N)**, con ψ(N) = N · ∏_{p | N} (1 + 1/p).

   ψ(N) es un número clásico: el índice del grupo modular Γ₀(N) dentro de SL(2, ℤ). Además, la
   condición fija **la forma cíclica entera**, sin usar M24 ni el código de Golay. Las formas que
   salen son exactamente las de M24 con algún punto fijo. Si añadimos la condición
   ½ + ⅓ + ⅙ = 1 del propietario, leída como «los vacíos torcidos suman el vacío sin torcer», queda
   **un solo caso: N = 6, la forma 1²2²3²6² (6A) y D = 4**. El 6 es el primer número perfecto.
   *Comprobado en Lean (la parte con primos 2 y 3) y comprobado con código (todos los N ≤ 40).*
2. **Formas modulares (R1202).** η(τ)²η(2τ)²η(3τ)²η(6τ)² es la única forma nueva de peso 4 y
   nivel 6. Tiene un cero simple en cada una de las 4 puntas de X₀(6), y X₀(6) tiene género 0. La
   otra solución de D = 4 con primos 2 y 3, 8A, tiene peso impar 3, un carácter no trivial y ceros
   de orden ½. «Género 0» o «autoforma de Hecke» no distinguen 6A de 8A; la suma ½ + ⅓ + ⅙ = 1 sí.
   *Comprobado con código.*
3. **Moonshine (R1203).** En el moonshine de Conway (Duncan–Mack-Crane), la función del sector
   torcido de g es **constante, igual a −χ_g**, exactamente cuando g fija un vector de Leech. Aquí
   χ_g es la traza de g sobre las 24 direcciones. Para una permutación, χ_g es el número de hebras
   fijas, así que para 6A vale −2 = −(D − 2). Es el mismo «sin masa ⟺ punto fijo» de nuestra T4,
   visto desde el moonshine. 6A también es una de las pocas formas de «agujero profundo
   generalizado» de Möller–Scheithauer. *Literatura, comprobada leyendo los textos.*
4. **Física sin 10D (R1204–R1206).** La suma del propietario ½ + ⅓ + ⅙ = 1 es, literalmente, la
   condición de que el doblete de quarks Q = (3, 2)_{1/6} sea neutro bajo el ℤ₆ = ℤ₂ × ℤ₃ que el
   Modelo Estándar puede tener en su grupo, (SU(3) × SU(2) × U(1))/ℤ₆: fase ⅓ del centro de SU(3),
   ½ del de SU(2) y ⅙ de la hipercarga. En el orbifold de Leech con agujero profundo, los sectores
   torcidos ⅓ construyen piezas tipo SU(3) y el sector torcido ½ construye piezas tipo SU(2), en la
   misma asignación (3 ↔ color, 2 ↔ isospín). *Lo del ℤ₆ es literatura; las raíces por sector,
   comprobado con código; la conexión entre ambos es una idea por comprobar.* No aparecen ni el
   Modelo Estándar completo ni el número 3 de familias de forma natural. **Veredicto honesto:** el
   «porqué de 6A» es ahora mucho más limpio. La separación entre espacio-tiempo y materia sigue
   necesitando la regla de las hebras fijas, y la obstrucción de leech-spacetime-test.md sigue en pie.

| Registro | Contenido | Confianza |
|---|---|---|
| R1200 | Todas las potencias sin masa ⇒ hebras fijas = 24/ψ(N), con una forma cíclica única para cada N; las soluciones son exactamente las formas de M24 con punto fijo | Lean (primos 2 y 3) + código (N ≤ 40) |
| R1201 | Con ½ + ⅓ + ⅙ = 1 (σ(N) = 2N, número perfecto) queda solo N = 6: 6A, D = 4 | Lean + código |
| R1202 | η_{6A}: peso 4, nivel 6, carácter trivial, cero simple en las 4 puntas; η_{8A}: peso 3, carácter de discriminante −8, ceros de orden ½ | código; identificación con la forma nueva 6.4.a.a: literatura (LMFDB) |
| R1203 | Moonshine: T_{g,tw} = −χ_g para g con punto fijo (Duncan–Mack-Crane, Thm 4.10); χ_{6A} = 2; 1²2²3²6² está en la lista de Möller–Scheithauer; umbral A₅⁴D₄: lambencia 6, G^X = GL₂(3) | literatura (leída) |
| R1204 | ½ + ⅓ + ⅙ = 1 es la neutralidad de Q bajo el ℤ₆ del Modelo Estándar | literatura (Tong) + comprobado con código; la conexión con 6A es una idea por comprobar |
| R1205 | Orbifold con agujero profundo: raíces de los sectores ⅓ = A₂ + A₂ + A₁ + A₁; raíces del sector ½ = A₁⁵ | comprobado con código |
| R1206 | Veredicto del frente B-1: principio limpio para 6A; sin Modelo Estándar ni 3 familias intrínsecos; la obstrucción del giro derecho sigue | argumento físico |

## 1. Lo básico

**Cuerdas largas.** Tomamos los 24 bosones transversales de la cuerda bosónica (26 − 2 = 24) y una
permutación g que los baraja. Un ciclo de longitud ℓ (ℓ bosones que g pasa de uno a otro) se
comporta como **un** bosón sobre un círculo ℓ veces más largo. Sus modos van en pasos de 1/ℓ y su
energía de vacío es −1/(24ℓ). El −1/24 es la de un bosón normal: el famoso −1/24 = ζ(−1)/2.
Escribimos la forma de g como ∏ ℓ^{m_ℓ}: hay m_ℓ ciclos de longitud ℓ. Por ejemplo,
6A = 1²2²3²6² tiene 2 hebras fijas, 2 ciclos de 2, 2 de 3 y 2 de 6, y en total
2 + 4 + 6 + 12 = 24 bosones.

**Sin masa.** El sector torcido por g tiene energía de vacío E = −(1/24) · Σ_ℓ m_ℓ/ℓ. Su primer
nivel está a 1/N por encima, con N el orden de g. Ese nivel tiene masa cero cuando E = −1/N. Para
6A, Σ m_ℓ/ℓ = 2/1 + 2/2 + 2/3 + 2/6 = 2 + 1 + ⅔ + ⅓ = 4, así que E = −4/24 = −1/6 = −1/N. ✓

**La regla de antes.** En las notas del 5 y 6 de diciembre vimos que, para las formas
«uniformes» (cada divisor d de N con la misma multiplicidad m), sin masa equivale a m · σ(N) = 24,
donde σ(N) = Σ_{d | N} d es la suma de los divisores. Ejemplo: σ(6) = 1 + 2 + 3 + 6 = 12, así que
m = 24/12 = 2 y D = 2 + m = 4. Pero eso solo pide que **g** tenga un nivel sin masa.

## 2. R1200: cada potencia sin masa

**La pregunta.** Un orbifold por g no contiene solo el sector torcido por g, sino también los
torcidos por g², g³, …. Si la regla es física, debería valer para **todos**. ¿Qué pasa si pedimos
que cada potencia g^a tenga su nivel sin masa?

**Un paso clave: sin masa = característica de Euler 24.** Pensemos los 24 puntos (las hebras) como
un espacio pequeño en el que actúa el grupo ⟨h⟩, de orden M. La característica de Euler del
orbifold (la que se usa en cuerdas para contar estados de orbifolds) es

  e_orb = Σ sobre órbitas de (número de clases del estabilizador) = Σ_ℓ n_ℓ · (M/ℓ) = M · Σ_ℓ n_ℓ/ℓ,

porque una órbita de ℓ puntos tiene un estabilizador cíclico de orden M/ℓ, con M/ℓ clases. Y sin
masa es justamente M · Σ n_ℓ/ℓ = 24. Es decir: **un sector torcido tiene nivel sin masa ⟺ el
orbifold de las 24 hebras «vuelve a tener 24 hebras»**. *(Comprobado con código, `orbifold_euler`.)*
Es lo mismo que vimos en el Leech: el orbifold 6A simple devuelve la teoría de Leech (O3 de
leech-6a-orbifold.md). En geometría pasa igual con K3: un automorfismo simpléctico de K3 da un
cociente que, resuelto, vuelve a ser K3, con característica de Euler 24.

**La cuenta.** Sea F(d) el número de hebras fijas del elemento de orden d de ⟨g⟩. La
característica de Euler se calcula también como (1/d) · Σ_{(a,b)} (puntos fijos comunes de g^a y
g^b), una suma sobre los d² pares de sectores. El número de pares (a, b) que generan un subgrupo
de orden e es J₂(e) = e² ∏_{p | e}(1 − 1/p²) (función de Jordan). Pedir e_orb = 24 para todos los
subgrupos da

  Σ_{e | d} J₂(e) · F(e) = 24 d   para todo d | N.

Al invertir con Möbius (la inversión que deshace sumas sobre divisores) sale J₂(d) F(d) = 24 φ(d),
donde φ es la función de Euler. Como J₂(d)/φ(d) = d ∏_{p | d}(1 + 1/p) = ψ(d):

> **F(d) = 24 / ψ(d)**.

ψ(d), la función psi de Dedekind, es el índice de Γ₀(d) en SL(2, ℤ). También es el número de
«rectas» de sectores de orden d, es decir, el número de puntos de la recta proyectiva sobre ℤ/d.
Ejemplos: ψ(2) = 2 · 3/2 = 3; ψ(3) = 3 · 4/3 = 4; ψ(6) = 6 · (3/2) · (4/3) = 12 = 3 · 4. Cuando N
no tiene factores repetidos, ψ(N) = σ(N), y la regla vieja D − 2 = 24/σ(N) es el caso particular
sin cuadrados de la nueva.

**La forma queda fijada.** Las hebras fijas de g^a cuentan los ciclos cuya longitud divide a a:
fix(g^a) = Σ_{ℓ | a} ℓ m_ℓ. Otra inversión de Möbius da cada m_ℓ. Para N = 6:

| potencia | orden | hebras fijas = 24/ψ | ecuación |
|---|---|---|---|
| g | 6 | 24/12 = 2 | m₁ = 2 |
| g² | 3 | 24/4 = 6 | m₁ + 2m₂ = 6 ⇒ m₂ = 2 |
| g³ | 2 | 24/3 = 8 | m₁ + 3m₃ = 8 ⇒ m₃ = 2 |
| 1 | 1 | 24 | m₁ + 2m₂ + 3m₃ + 6m₆ = 24 ⇒ m₆ = 2 |

Sale **1²2²3²6²** sin elegir nada. *(Lean `forced_six`, `lm_six`.)*

**Todas las soluciones.** Hacemos lo mismo para cada N. Hace falta que ψ(N) ≤ 24, y como
ψ(N) ≥ N + 1, basta con N ≤ 23; el código mira hasta 40. Una forma existe cuando todos los m_ℓ
salen enteros y no negativos. Las soluciones son **exactamente las 12 formas de M24 con algún
punto fijo**, y M24 no se usa en ningún paso. *(Comprobado con código,
`test_principle_solutions_are_the_m24_shapes_with_a_fixed_point`.)* Con solo los primos 2 y 3 son
N = 1, 2, 3, 4, 6, 8 *(Lean `smooth_solutions`)*. Fallan, por ejemplo, N = 9 (saldría m₃ = 4/3),
12 (m₂ = ½) y 16.

| clase | forma | N | ψ(N) | hebras fijas = 24/ψ | D |
|---|---|---|---|---|---|
| 1A | 1²⁴ | 1 | 1 | 24 | 26 |
| 2A | 1⁸2⁸ | 2 | 3 | 8 | 10 |
| 3A | 1⁶3⁶ | 3 | 4 | 6 | 8 |
| 4B | 1⁴2²4⁴ | 4 | 6 | 4 | 6 |
| 5A | 1⁴5⁴ | 5 | 6 | 4 | 6 |
| **6A** | **1²2²3²6²** | **6** | **12** | **2** | **4** |
| 7AB | 1³7³ | 7 | 8 | 3 | 5 |
| 8A | 1²2¹4¹8² | 8 | 12 | 2 | 4 |
| 14AB | 1·2·7·14 | 14 | 24 | 1 | 3 |
| 15AB | 1·3·5·15 | 15 | 24 | 1 | 3 |
| 23AB | 1·23 | 23 | 24 | 1 | 3 |

(Falta en la tabla una solución más, de orden primo excluido por el MANDATE §4.4. Las 9 formas de
M24 sin punto fijo, 2B, 3B, 4A, 4C, 6B, 10A, 12A, 12B y 21AB, no tienen nivel sin masa: T4 de la
nota del mecanismo.)

**Paralelo en la literatura.** La fórmula «puntos fijos = 24/(n ∏_{p|n}(1 + 1/p))» es la de
Nikulin y Mukai para los puntos fijos de un automorfismo simpléctico de orden n de una superficie
K3: 8, 6, 4, 4, 2, 3, 2 para n = 2, …, 8 (V. Nikulin, Trudy Moskov. Mat. Obshch. 38 (1979);
S. Mukai, Invent. Math. 94 (1988) 183). *Literatura, no releída aquí: los artículos no están en
arXiv. Nuestros valores coinciden con los que se citan habitualmente. Por comprobar en la fuente.*
Nuestra deducción solo usa las 24 hebras y la condición de masa nula, sin geometría.

## 3. R1201: el orden perfecto y D = 4

Con todas las potencias sin masa, el sector torcido por el elemento de orden d tiene energía de
vacío **−1/d** (es su condición de masa nula). Para 6A: g → −1/6, g² → −1/3, g³ → −1/2. Son
exactamente las fracciones del propietario. Su suma es

  −1/6 − 1/3 − 1/2 = −1 = la energía del vacío sin torcer (24 bosones · (−1/24)).

En general, Σ_{d | N, d > 1} 1/d = (σ(N) − N)/N, y vale 1 ⟺ **σ(N) = 2N, es decir, N es un número
perfecto**. Entre todas las soluciones de R1200, el único perfecto es **N = 6** *(Lean
`perfect_unique`)*. Para 8A la suma sería 1/2 + 1/4 + 1/8 = 7/8.

> **Principio (propuesta).** (a) Cada potencia del giro tiene su nivel sin masa, o sea, cada
> sub-orbifold de las 24 hebras devuelve 24. (b) Los vacíos de los sectores torcidos, uno por
> subgrupo no trivial, suman el vacío sin torcer, ½ + ⅓ + ⅙ = 1 (MANDATE §4.3). Entonces el giro
> es 6A y D = 2 + 24/ψ(6) = 4. Las dos condiciones juntas tienen una sola solución, y no hace falta
> excluir a mano ningún primo.

*Confianza:* la aritmética está comprobada en Lean y con código. Que (a) y (b) sean **principios
físicos** es un argumento físico, no un teorema. (a) es natural, porque un orbifold contiene todas
las potencias. (b) es la lectura literal de la dirección 3 del propietario: el sector no bosónico
completo vale lo mismo que un bosón. Antes, ½ + ⅓ + ⅙ = 1 era una curiosidad aritmética. Ahora
**elige** el orden: es lo que deja 6A en vez de 8A.

**Una coincidencia (idea por comprobar).** El peso de η_g es la mitad del número de ciclos. Para 6A
es 8/2 = 4 = D, y entre las soluciones de R1200 solo pasa para N = 6 (para 8A, peso 3 y D = 4).
Esta coincidencia no tiene todavía explicación.

## 4. R1202: las formas modulares de 6A y 8A

| | 6A | 8A |
|---|---|---|
| η_g | η(τ)²η(2τ)²η(3τ)²η(6τ)² | η(τ)²η(2τ)η(4τ)η(8τ)² |
| peso, nivel | 4, Γ₀(6) | 3, Γ₀(8) |
| carácter | trivial | cuadrático, discriminante −8 |
| ceros en las puntas | 1, 1, 1, 1 (las 4 puntas) | 1, ½, ½, 1 |
| género de X₀(N) | 0 | 0 |
| autoforma de Hecke | sí | sí |

Coeficientes de η_{6A}: q − 2q² − 3q³ + 4q⁴ + 6q⁵ + 6q⁶ − 16q⁷ − 8q⁸ + 9q⁹ + …, que es la forma
nueva 6.4.a.a de LMFDB, la única de peso 4 y nivel 6 *(comprobado con código; identificación:
literatura, LMFDB)*. Multiplicatividad y recurrencia de Hecke comprobadas hasta q⁶⁰ para las 21
formas de M24 (Mason 1985, *M24 and certain automorphic forms*, Contemp. Math. 45; literatura, no
releída aquí). Conclusión: «género 0», «autoforma» y «Rademacher/hauptmodul» **no** separan 6A de
8A. Lo que los separa es la paridad del peso y el carácter (6A vive en Γ₀(6) sin carácter), el
cero simple en todas las puntas y, sobre todo, R1201.

## 5. R1203: dónde está 6A en el moonshine

Comprobamos cada referencia leyendo el texto. Nada de lo que sigue es nuestro.

* **Moonshine de Mathieu.** Eguchi–Ooguri–Tachikawa, *Notes on the K3 Surface and the Mathieu
  group M24*, arXiv:1004.0956: «the elliptic genus of the K3 surface has a natural decomposition
  in terms of dimensions of irreducible representations of the largest Mathieu group M24». Las
  funciones torcidas («twining genera») de todas las clases se dan en Cheng, arXiv:1005.5415, y en
  Gaberdiel–Hohenegger–Volpato, arXiv:1008.3778. 6A es una clase de M24 y tiene la suya. Su
  término constante es χ_g = 2, la traza sobre la representación de 24 (estándar; la fórmula
  explícita de T_{6A} no la hemos podido leer, *por comprobar*).
* **Moonshine de Conway.** Duncan–Mack-Crane, *The Moonshine Module for Conway's Group*,
  arXiv:1409.3829. Es un módulo con c = 12 en el que actúa Co₀. Teorema 4.10: «T^s_{g,tw} is
  constant, with constant value −χ_g, when g has a fixed point in its action on the Leech
  lattice». En otro caso es un módulo principal (hauptmodul) de género cero. χ_g es la traza
  sobre Λ ⊗ ℂ (ec. 1.12). La prueba usa t_g(τ) = η_g(τ)/η_g(2τ) (ec. 4.25), con η_g el producto
  eta de la forma de Frame (ec. 4.29). **Para 6A: χ = 2 = D − 2**, y la función del sector torcido
  es la constante −2. Es la versión moonshine de nuestra T4 («nivel sin masa ⟺ punto fijo»). Así
  que **D − 2 = χ_g es la traza de g sobre los 24 estados fundamentales de Ramond** del módulo de
  Conway. *(literatura + lectura nuestra)*
* **Moonshine generalizado.** Gaberdiel–Persson–Ronellenfitsch–Volpato, *Generalised Mathieu
  Moonshine*, arXiv:1211.7074. Hay un 3-cociclo en H³(M24, U(1)) ≅ ℤ₁₂ que controla las fases de
  los sectores torcidos. No encontramos nada específico de 6A en lo que leímos. *Por comprobar.*
* **Agujeros profundos.** Möller–Scheithauer, arXiv:1910.04947, Thm 6.10: 1²2²3²6² está en su
  lista de formas cíclicas de agujeros profundos generalizados (la usamos en leech-6a-orbifold.md
  §4). La lista contiene también 1²2¹4¹8², que es 8A.
* **Moonshine umbral.** Cheng–Duncan–Harvey, *Umbral Moonshine and the Niemeier Lattices*,
  arXiv:1307.5793. Para la red de Niemeier A₅⁴D₄ (número de Coxeter 6, la de nuestras notas
  niemeier-a5d4-*): lambencia ℓ = 6, π^X = 2·6⁵/(1⁵·3), Γ^X = 6E (Tabla 2), G^X = GL₂(3)
  (Tabla 3). El «6» de A₅⁴D₄ es un número de Coxeter y no el orden de un giro. Que ambos
  coincidan es una **pista sin explicar**.
* **CHL.** Govindarajan–Gopala Krishna, *BKM Lie superalgebras from dyon spectra in Z_N-CHL
  orbifolds for composite N*, arXiv:0907.1410, usan productos eta multiplicativos para N compuesto.
  Son modelos de cuerdas **en 4D** (heterótica en T⁶ con N = 4) donde aparecen formas de M24 como
  la nuestra. Solo leímos el resumen, así que el caso N = 6 con η_{6A} está *por comprobar*.

**¿Es nuestro giro 6A la «twining function» de un módulo de moonshine conocido?** Sí, de dos:
la clase 6A de M24 en el moonshine de Mathieu, y su imagen en Co₀ en el de Conway, donde la
función del sector torcido es la constante −2. **¿Qué son ahí −1/6, −1/3, −1/2?** Las energías de
vacío de los módulos torcidos por g, g² y g³ del retículo de Leech, que son los de tipo 0 de
Möller–Scheithauer. Según R1200 son −1/ord, y según R1201 suman −1. *(código + literatura)*

## 6. R1204–R1206: física sin 10D

**El ℤ₆ del Modelo Estándar (R1204).** El grupo del Modelo Estándar puede ser
(SU(3) × SU(2) × U(1))/Γ con Γ ⊆ ℤ₆, y los experimentos no lo deciden (Tong, *Line Operators in
the Standard Model*, arXiv:1705.01853, resumen). Todos los campos conocidos son neutros bajo el
generador (e^{2πi/3}·1₃, −1₂, e^{2πiY}). Es decir, t/3 + d/2 + Y es entero, con t la trialidad
(1 para un triplete, −1 para un antitriplete) y d = 1 para un doblete. Para el doblete de quarks
Q = (3, 2)_{1/6} esto se lee

  **⅓ + ½ + ⅙ = 1**.

Es la ecuación del propietario (MANDATE §4.3), término a término: ⅓ del centro del color, ½ del
centro del isospín y ⅙ de la hipercarga. *(Comprobado con código para Q, u^c, d^c, L, e^c y H.)*
El ℤ₆ del Modelo Estándar es ℤ₂ × ℤ₃, los primos 2 y 3. **Idea por comprobar:** que el ℤ₆ de 6A y
el ℤ₆ del Modelo Estándar sean el mismo, con g³ ↔ centro de SU(2), g² ↔ centro de SU(3) y el
cuanto de hipercarga ⅙ ↔ el primer modo ⅙ del 6-ciclo.

**Dónde viven las raíces (R1205).** En el orbifold con agujero profundo,
V₁ = A₅,₆ ⊕ C₂,₃ ⊕ A₁,₂ (leech-6a-orbifold.md §5). Miramos qué raíces aporta cada sector torcido:

| sectores | raíces | álgebra |
|---|---|---|
| ⅓ (g², g⁴) | 12 de A₅ + 4 largas de C₂ | **A₂ + A₂** (dos su(3)) + A₁ + A₁ |
| ½ (g³) | 6 de A₅ + 2 cortas de C₂ + 2 de A₁ | **A₁⁵** (cinco su(2)) |
| ⅙ (g, g⁵) | 12 de A₅ + 2 cortas de C₂ | (no cerrado: 1 + 5 = 6 ≡ 0) |

*(Comprobado con código, `test_deep_hole_roots_by_twist`.)* Además, la simetría dual ℤ₆ actúa sobre
A₅ como la graduación regular diag(1, ζ, …, ζ⁵), ζ = e^{2πi/6}. Su parte de orden 2 deja
su(3) ⊕ su(3) ⊕ u(1) y su parte de orden 3 deja su(2)³ ⊕ u(1)² *(código, `a5_fixed_blocks`)*.
Lectura: **los sectores ⅓ hacen «color» (SU(3)) y el sector ½ hace «isospín» (SU(2))**, con la
misma asignación 3 ↔ SU(3), 2 ↔ SU(2) que el ℤ₆ del Modelo Estándar. *Idea por comprobar:* no
hemos encontrado un SU(3) × SU(2) × U(1) cuyo ℤ₆ central coincida con el ℤ₆ dual del orbifold,
porque la graduación regular no lo deja como subálgebra fija.

**¿Familias?** No aparece ningún 3 natural que cuente familias. Hay doses y treses por todas partes
(las tres copias de su(2) en A₁³, los 3 puntos de la recta proyectiva sobre 𝔽₂ en ψ(6) = 3 · 4),
pero nada que lleve índice de familia. *(Callejón sin salida por ahora: no inventamos una regla.)*

**Espacio-tiempo frente a materia (R1206).** El módulo de c = 24 no separa por sí solo
espacio-tiempo y materia. La separación que ya teníamos, D − 2 = hebras fijas, sale ahora más
natural de R1200: las 2 hebras fijas son χ_g, los estados de Ramond fijos del moonshine de Conway.
Pero la tensión de leech-spacetime-test.md sigue: el álgebra grande vive a lo largo de esas dos
hebras (S8), y el discriminante ℤ/4 × ℤ/4 del plano fijo prohíbe un giro derecho N = 1 (S4). El
frente B-1 **no** la resuelve. *(argumento físico)*

## 7. Qué significa y siguiente paso

* **Prometedor.** Teníamos «elegimos 6A porque usa 2 y 3». Ahora tenemos un principio de dos
  líneas, «cada sub-orbifold devuelve 24» y «los vacíos torcidos suman el vacío», que da 6A y
  D = 4 como solución única. Lo hace con un invariante clásico, ψ(N) = [SL₂(ℤ) : Γ₀(N)], y está
  ligado a K3 (Nikulin–Mukai) y al moonshine de Conway (Thm 4.10). Es lo más parecido que tenemos
  a **deducir** la regla de un principio (MANDATE §2).
* **No prometedor (por ahora).** Buscar el Modelo Estándar o 3 familias **dentro** del módulo
  c = 24 sin más estructura: las álgebras salen con la asignación 2 ↔ SU(2), 3 ↔ SU(3), pero sin
  hipercarga ni familias.
* **Siguiente paso concreto.** (1) Leer en la fuente la fórmula de Nikulin–Mukai y el «twining
  genus» de 6A (Cheng; Gaberdiel–Hohenegger–Volpato), y comprobar si el principio (a) es la
  condición de un orbifold de K3 que vuelve a ser K3. (2) Probar la idea R1204: buscar un orbifold
  6A con desplazamiento cuya ℤ₆ dual actúe como exp(2πiY), es decir, con autovalores
  e(−⅓)³ e(½)² e(0) en el 6 de SU(6), en vez de la graduación regular. El centralizador de
  exp(2πiY) en SU(5) es exactamente el grupo del Modelo Estándar (estándar), así que ese orbifold
  dejaría SU(3) × SU(2) × U(1) como parte fija. (3) Comparar con A₅⁴D₄ umbral (lambencia 6).

## Referencias

- T. Eguchi, H. Ooguri, Y. Tachikawa, arXiv:1004.0956. M. Cheng, arXiv:1005.5415.
  M. Gaberdiel, S. Hohenegger, R. Volpato, arXiv:1008.3778.
- J. Duncan, S. Mack-Crane, *The Moonshine Module for Conway's Group*, arXiv:1409.3829 (Thm 4.10,
  ecs. 1.12, 4.25, 4.29).
- M. Gaberdiel, D. Persson, H. Ronellenfitsch, R. Volpato, *Generalised Mathieu Moonshine*,
  arXiv:1211.7074.
- M. Cheng, J. Duncan, J. Harvey, *Umbral Moonshine and the Niemeier Lattices*, arXiv:1307.5793
  (Tablas 2 y 3).
- S. Möller, N. Scheithauer, arXiv:1910.04947 (Thm 6.10).
- S. Govindarajan, K. Gopala Krishna, arXiv:0907.1410.
- D. Tong, *Line Operators in the Standard Model*, arXiv:1705.01853.
- G. Mason, *M24 and certain automorphic forms*, Contemp. Math. 45 (1985) — no releído.
- V. Nikulin (1979); S. Mukai, Invent. Math. 94 (1988) 183 — no releídos (no están en arXiv).
- G. Shimura, *Introduction to the arithmetic theory of automorphic functions*, §1.6 (género de
  X₀(N)); fórmula de Ligozat para los órdenes en las puntas.
