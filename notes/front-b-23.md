# Frente B-23 · El ℤ₃ del núcleo no anula el Yukawa de Leech, y el tamaño del toro del plano ⅓ no se fija solo

Registros R1370–R1376 (issue #606). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_b23.py`](../src/strings4d/front_b23.py); pruebas:
[`tests/test_front_b23.py`](../tests/test_front_b23.py) (todas rápidas, unos 55 s con una CPU). Sin
Lean. Continúa [front-b-21.md](front-b-21.md) (R1360–R1366). No toca N(A₅⁴D₄), ni la pregunta «¿por qué
Leech?», ni los modelos Z6-I (eso es front-b-22).

## La idea en siete frases

1. **El núcleo ℤ₃ fija una sub-bola de dimensión 2 que llega a cúspides con familias.** Los 8
   elementos de orden 3 del núcleo (los que no tocan las familias) fijan una red de rango 6. Sus
   cúspides con familias son de tipo det 27, y en ellas la red ciega es K = A₂ ⊕ A₂ ⊕ A₂. *(Comprobado
   con código.)*
2. **Allí el elemento del núcleo es una permutación cíclica de las tres copias de A₂.** Deja fija la
   cúspide punto a punto y gira solo las tres copias, A₂ → A₂ → A₂. *(Código.)*
3. **El acoplamiento tiene allí un límite no nulo, que es un producto de tres factores iguales.**
   Hacia la cúspide, N₀/Im T → (2/√3)·Θ_{A₂}(ρ)³ = 1,066952. *(Código, hasta 10⁻⁶.)*
4. **Por tanto el núcleo actúa sin fase y no anula y en el punto de Leech.** Una permutación de
   factores idénticos no da fase al acoplamiento factorizado, y la fase es la misma en toda la
   sub-bola conexa. Con R1363: y(Leech) ∝ (2, −1, −1) ≠ 0. *(Argumento físico apoyado en código.)*
5. **El cociente de masas es una función algebraica del invariante j del toro.** Se cumple
   j(T) = 27(1 + 8x)³/(x(1 − x)³) con x = (y₁/y₀)³. Así |y₁/y₀| ≈ 3/|j|^{1/3}, y la jerarquía del
   PDG pide |j| ≈ 10⁵–10⁹. *(Código + identidad cúbica de Borwein.)*
6. **Los potenciales naturales para T no llegan ahí.** El umbral de un lazo (Dixon–Kaplunovsky–Louis)
   solo tiene puntos estacionarios en T = i y T = ρ. El potencial de condensación de gauginos tiene su
   mínimo en Im T ≈ 1,2–1,3. En todos esos puntos |y₁/y₀| ≥ 0,19. *(Código.)*
7. **Respuesta honesta: la jerarquía no sale predicha.** Sigue siendo un parámetro libre, el tamaño
   del toro (equivalentemente, |j| grande). Hace falta un ingrediente más, que aquí solo se propone.
   *(Argumento físico.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1370 | Núcleo: 8 de orden 3; red fija de rango 6, det 432, signatura (4, 2); cúspides det 27 con K = A₂³, y el núcleo las permuta cíclicamente | código |
| R1371 | Hacia esas cúspides: N₀/Im T → (2/√3)Θ_{A₂}(ρ)³, y √(N₁/N₀) → κ′·3e^{−2πIm T/3} con κ′ = 0,60845 | código |
| R1372 | El núcleo no anula y(Leech): y ∝ (2, −1, −1) ≠ 0 | argumento físico + código |
| R1373 | j(T) = 27(1 + 8x)³/(x(1 − x)³); la jerarquía pide \|j\| ≈ 10⁵–10⁹; SL(2, ℤ)_T actúa sobre la sub-bola | código |
| R1374 | Umbral DKL: estacionario solo en i (silla) y ρ (mínimo), y ρ da la textura de Leech | código |
| R1375 | Condensado de gauginos: mínimo en Im T = 1,23 (k = 3) o 1,31 (k = 1), o en i y ρ | código |
| R1376 | Cuadro grande: el toro no fija su propio tamaño en los mecanismos mínimos | argumento físico |

## 1. Lo básico (repaso)

* **El bloque ω y la bola.** θ es el giro de orden 6 del modelo (6A a la izquierda, Z6-II a la
  derecha). La parte de la red donde θ actúa como ω = e^{2πi/3} (ω² + ω + 1 = 0) es L_ω. Tiene rango 10
  y signatura (8, 2), y sus deformaciones forman una bola compleja B⁴. El punto de Leech es un punto de
  esa bola. Allí L_ω se parte en una red izquierda L_L ≅ A₂⊗D₄ y una derecha L_R = A₂(−1).
* **Familias y Yukawa.** Las tres familias son los tres puntos fijos del «plano ⅓». El acoplamiento de
  tres familias es Y_abc = y_{b−a} si a + b + c ≡ 0 (mód 3) y 0 si no. Quedan tres números
  y = (y₀, y₁, y₂).
* **Cúspides.** Una cúspide es una recta isótropa I de L_ω (vectores de norma 0, estable por θ). Cerca
  de ella el modelo se parece a un toro grande por una red quiral K = I^⊥/I de rango 6. La **altura**
  Im T mide lo grande que es ese toro. Las «normas de familia» N_j son la theta de Siegel de L_ω en
  τ = ρ, repartida por la traslación de familia a lo largo de I (R1343). En el límite geométrico,
  N_j es |y_j|².
* **Θ_{A₂}.** Θ_{A₂}(τ) = Σ_{v ∈ A₂} e^{iπτ v²}. Con q = e^{2πiτ} es 1 + 6q + 6q³ + …. En τ = ρ,
  q = −e^{−π√3} ≈ −0,0043, y Θ_{A₂}(ρ) = 0,973999.
* **La pregunta abierta de R1364.** El estabilizador del punto de Leech tiene un núcleo de 48
  elementos que no tocan las familias. Si uno de orden 3 actuara sobre el acoplamiento con una fase ω,
  y sería exactamente 0 en el punto de Leech.

## 2. R1370: el núcleo, su sub-bola fija y sus cúspides

* **Los elementos.** De los 48 elementos del núcleo, 8 tienen orden 3. Forman 4 parejas
  (elemento, inverso) con 4 redes fijas distintas. *(Código.)*
* **La red fija F_k** de cada uno tiene rango 6, det 432 y signatura (4, 2), y contiene L_R. En la bola
  es una **sub-bola de dimensión compleja 2 que pasa por el punto de Leech**. *(Código.)*
* **Sus cúspides** (ventana de mayorante ≤ 20) *(código)*:

| tipo de K | raíces | recta de familias | cuántas |
|---|---|---|---|
| det 3 (E₆) | 72 | ninguna | 6 |
| det 27 | 18 | X | 9 |
| det 27 | 18 | Z u otra | 3 |

* **En cada cúspide de det 27** *(código, todas las de la ventana)*:
  * K = I^⊥/I es **exactamente A₂ ⊕ A₂ ⊕ A₂**: tres componentes de 6 raíces, que generan toda K. θ
    actúa como ω dentro de cada copia;
  * el elemento k del núcleo **fija I punto a punto** y **permuta cíclicamente las tres copias de
    A₂**. Fija la diagonal, de rango 2;
  * ⟨I, L_ω⟩ = 2ℤ. No hay un compañero unimodular, así que el toro de esta cúspide es «de nivel 2».
    Por eso det L_ω = 432 = 16 · 27.

## 3. R1371: el camino de Leech a una cúspide de det 27

Muevo el punto de la bola dentro de F_k ⊗ ℂ. Sea z₀ el vector ω de L_R (el punto de Leech) y e el
vector ω de I. Tomo z = z₀ + λe, con λ elegido para que |B(z, z̄)| crezca linealmente. Como k fija L_R
y fija I, **todo el camino está en la sub-bola fija de k**. *(Código.)*

| marco Z/otra | Leech | | | | |
|---|---|---|---|---|---|
| Im T | 0,2165 | 0,4330 | 1,0825 | 1,9486 | 3,6806 |
| N₀/Im T | 1,0122 | 1,0672 | 1,06695 | 1,06695 | 1,06695 |
| \|y₁/y₀\| = √(N₁/N₀) | 1,301 | 0,741 | 0,189 | 0,0308 | 0,00082 |

* **El coeficiente principal** es N₀/Im T → **(2/√3)·Θ_{A₂}(ρ)³ = 1,066952**, en los marcos X y
  Z/otra. *(Código, hasta 10⁻⁶.)* Es la versión det 27 del Θ_K(ρ)·(2/√3) de las cúspides de det 432
  (R1343). Aquí Θ_K = Θ_{A₂}³ es **un producto de tres factores idénticos**, justo los que permuta k.
* **La jerarquía también aparece aquí.** √(N₁/N₀) → κ′·3e^{−2πIm T/3} con **κ′ = 0,60845**, el mismo
  en todos los marcos de det 27. Coincide con 1/(√3·Θ_{A₂}(ρ)²) hasta 2·10⁻⁴, pero no exactamente.
  N₁ = N₂ siempre. *(Código.)*
* **El punto de Leech** está a altura 0,0722 (marcos X) o 0,2165 (marcos Z/otra), con normas de orden
  1. *(Código.)*

**Corrección a R1355/R1357.** Allí se dijo que ningún lugar simétrico, salvo la sub-bola sin líneas de
Wilson, llega a una cúspide de familias. Eso valía para los discos fijos de las transvecciones. **La
sub-bola fija del núcleo (dimensión 2) sí llega**, y a lo largo de ella la jerarquía exponencial
aparece igual. Tiene dos módulos libres, no uno.

## 4. R1372: el núcleo no anula y(Leech) (pregunta 1)

**El argumento** *(argumento físico; las piezas de red, con código)*:

1. k es una simetría en toda la sub-bola F_k. Actúa sobre el canal de Yukawa por un número χ(k), que
   es una raíz cúbica de la unidad. Por R1364, χ no depende de la elección del levantamiento (las
   ambigüedades son caracteres del grupo de giros, que se cancelan en el canal (θ, θ, θ⁴)). Como es un
   número discreto, **es el mismo en toda la sub-bola conexa**.
2. Cerca de una cúspide de det 27 de F_k, el acoplamiento se factoriza en dos partes. Una es la del
   toro, sobre la que k actúa trivialmente, porque fija I punto a punto. La otra es la de la red quiral
   K = A₂ ⊕ A₂ ⊕ A₂. El coeficiente principal es (2/√3)·Im T·Θ_{A₂}(ρ)³, distinto de 0 (§3).
3. Sobre K, k es una permutación cíclica de **tres factores idénticos**. Los estados torcidos de
   V_K = V_{A₂}^{⊗3} son productos tensoriales, y la función de tres puntos factorizada es un producto
   de tres copias de la de V_{A₂}. El levantamiento canónico de una permutación (permutar los factores
   del producto tensorial) deja ese producto invariante, sin fase. **χ(k) = 1 cerca de la cúspide.**
4. Por el punto 1, **χ(k) = 1 también en el punto de Leech**. El núcleo no impone ninguna condición
   nueva sobre y.

**Conclusión.** Junto con R1363, y(Leech) ∝ (2, −1, −1), y no hay ninguna simetría que lo anule. Su
norma de Siegel es 0,961 (R1344). **La alternativa y(Leech) = 0 de R1364 queda descartada**, con la
confianza de un argumento físico.

**Lo que no está comprobado.** El elemento k es un elemento entero de C_Co₀(6A). También actúa sobre
los bloques ζ₆ y −1 de 6A, cuyos vacíos torcidos entran en el canal. Supongo que no añaden fase (sus
determinantes son ±1, R1360), pero no lo he calculado. Tampoco he calculado directamente la función de
tres puntos de los módulos torcidos (Bakalov y Kac). Esto pasaría R1372 de argumento a cálculo.

## 5. R1373: la jerarquía es el invariante j del toro (pregunta 2, preparación)

**La identidad.** Sea r(T) = Θ_{A₂+w}(T)/Θ_{A₂}(T). Es y₁/y₀ en la sub-bola sin líneas de Wilson (marco
Z). Sea x = r³. Entonces

    j(T) = 27 (1 + 8x)³ / (x (1 − x)³),

con j el invariante modular de Klein (j(i) = 1728, j(ρ) = 0). Es la identidad cúbica de los Borwein,
comprobada aquí con error relativo menor que 10⁻⁸ en puntos genéricos. *(Código.)* Así el cociente de
masas es una función algebraica de j, y para Im T grande

    |y₁/y₀| ≈ 3 / |j(T)|^{1/3}.

**Qué pide el PDG** (alturas de R1356) *(código)*:

| ajuste | Im T | \|j\| |
|---|---|---|
| m_μ/m_τ sola | 1,872 | 1,3·10⁵ |
| leptones (Im T, η) | 2,201 | 1,0·10⁶ |
| m_c/m_t sola | 2,869 | 6,7·10⁷ |
| quarks up (Im T, η) | 3,199 | 5,4·10⁸ |

**Por eso la pregunta «¿fija algo Im T?» es la pregunta «¿fija algo j en un valor enorme?».**

**El grupo de dualidad.** En la sub-bola sin líneas de Wilson, el desplazamiento del campo B y la
inversión son isometrías enteras de Γ^{2,2} que conmutan con el giro del toro. Realizan T → T + 1 y
T → −1/T. *(Código.)* Por R1365 (Γ = H ⊕ H^⊥) se extienden a todo Γ. Así **todo potencial físico
para T es invariante bajo SL(2, ℤ)**: una función de j, más términos no holomorfos.

## 6. R1374–R1375: los candidatos a potencial

**Supersimetría.** El giro derecho es Z6-II, con ángulos ⅙ + ⅓ = ½ (R305). Si el modelo conserva N = 1
en el espacio-tiempo, la energía del vacío a un lazo es 0 y T es plano en teoría de perturbaciones.
La dependencia en T entra entonces por dos vías: los umbrales de las constantes gauge, y efectos no
perturbativos como la condensación de gauginos. (No exigimos supersimetría, pero este modelo la tiene.)

**R1374: el umbral DKL.** El único sector en el que el plano ⅓ no está girado es el de θ³, porque
ω³ = 1. Su contribución a los umbrales depende de T a través de

    Δ(T) ∝ −log(Im T·|η(T)|⁴)   (Dixon, Kaplunovsky y Louis),

con η(T) = q^{1/24} ∏(1 − qⁿ) la función eta de Dedekind. Su derivada es proporcional a
Ê₂(T) = E₂(T) − 3/(π Im T), la serie de Eisenstein de peso 2 corregida. Ê₂ se anula en T = i y en
T = ρ, y en ningún otro punto del dominio fundamental (con Im T ≤ 3). *(Código.)* El mínimo global es
T = ρ (Δ = 1,0335 frente a 1,0547 en i, que es un punto de silla).

**Dato curioso.** T = ρ es equivalente por SL(2, ℤ) al punto SU(3) T₀ = ρ − 1 de R1362. Allí
y ∝ (2, −1, −1), **la misma textura que el punto de Leech**: dos familias pesadas y una sin masa
(|y₁/y₀| = ½). El umbral prefiere justo la jerarquía «al revés» de R1366.

**R1375: condensación de gauginos.** Es el mecanismo estándar con dualidad T (Font, Ibáñez, Lüst y
Quevedo). Tomo W = h(S)·η(T)^{−2k} y K = −k·log(2 Im T); el peso −2k es el que pide la invariancia
modular. El potencial de supergravedad es

    V ∝ (2 Im T·|η|⁴)^{−k} · [ (kπ² Im T²/9)·|Ê₂|² − 3 + Λ_S ],

con Λ_S ≥ 0 la contribución del dilatón. Mínimos en el dominio fundamental *(código)*:

| caso | mínimo | \|y₁/y₀\| allí |
|---|---|---|
| k = 3, Λ_S = 0 | T = 1,234 i (el valor de la literatura, reproducido) | 0,226 |
| k = 1, Λ_S = 0 | T = 1,309 i | 0,192 |
| Λ_S ≥ 1 | T = i o T = ρ | 0,366 o 0,5 |

En ningún caso Im T llega a 2–3,5. Allí |j| ≲ 5·10³ y las familias están a distancias de orden 1.

## 7. R1376: el cuadro grande (pregunta 3, respuesta honesta)

La frase que se quería probar era: «el toro cuyos tres puntos fijos dan D = 4, la quiralidad y el 3
también fija su propio tamaño, y ese tamaño da la jerarquía de masas». **Con los mecanismos mínimos,
no se sostiene.**

* Todos los potenciales naturales para T caen en la región autodual, Im T ≈ 0,87–1,3: el umbral en ρ,
  el condensado en 1,2–1,3, o en i y ρ. *(Código.)*
* La jerarquía observada necesita |j(T)| ≈ 10⁵–10⁹. *(Código.)* Dentro de la clase invariante
  modular W = η^{−2k}·H(j), se puede poner el mínimo ahí, pero hace falta un parámetro del mismo
  tamaño (por ejemplo, un cero de H en j_* ≈ 10⁶). **La jerarquía entra a mano; no sale.**
  *(Argumento físico.)*
* **Lo que sí queda**: el exponente es geométrico. log(pesada/ligera) ≈ (1/3)·log|j| + constante, y
  el ⅓ es el del plano ⅓ (R1325, R1346). Bastaría un mecanismo que hiciera |j| grande de forma
  natural.

**Ingredientes que harían falta** *(ideas por comprobar)*:

1. **Dos condensados (carrera, «racetrack») en T.** Dos grupos ocultos con coeficientes beta
   distintos dan exponentes distintos, y su cociente puede poner el mínimo a Im T de orden varios.
2. **Romper la supersimetría.** Un potencial a un lazo no supersimétrico crece como (n_B − n_F)·Im T al
   descompactificar. Si ese término se cancela (n_B = n_F), mandan los términos e^{−2π Im T/3} de los
   estados torcidos del plano ⅓, y su competencia podría dar un mínimo a Im T ≈ 2–3. El 3 de la
   exponencial sería el mismo de las familias.
3. **El segundo módulo de la sub-bola del núcleo (R1371)**, o la desalineación η del Higgs, como
   fuente del cociente m_e/m_μ que T solo no da.

## 8. Callejones sin salida

* **y(Leech) = 0 por el núcleo:** descartado (R1372), salvo que los bloques ζ₆ o −1 añadan una fase.
* **«Ningún lugar simétrico llega a una cúspide de familias» (R1355):** era incompleto. La sub-bola
  del núcleo llega (R1371), pero con dos módulos libres.
* **El umbral DKL como fijador de T:** solo da los puntos autoduales (R1374).
* **El condensado de gauginos con H(j) = 1:** Im T ≈ 1,2–1,3, insuficiente (R1375).
* **«El toro fija su propio tamaño»:** no en los mecanismos mínimos (R1376).

## 9. Siguiente paso

1. **El caso no supersimétrico de verdad:** construir la variante del modelo de Leech con la GSO
   girada, calcular la parte dependiente de T de la energía del vacío a un lazo (solo cuentan los
   sectores (g, h) con g, h ∈ {1, θ³}) y ver si el término de orden Im T se cancela.
2. **Carrera en T:** con los coeficientes beta reales del sector oculto del modelo, ver si dos
   condensados dan un mínimo a Im T ≈ 2–3.
3. **Cerrar R1372 con un cálculo:** la fase de k sobre los vacíos torcidos de los bloques ζ₆ y −1, o
   directamente la función de tres puntos de V_{A₂}^{⊗3} torcida.

## Referencias

* L. J. Dixon, V. S. Kaplunovsky, J. Louis, *Moduli dependence of string loop corrections to gauge
  coupling constants*, Nucl. Phys. B 355 (1991) 649 (umbral −log(Im T |η|⁴); de memoria, sin arXiv).
* A. Font, L. E. Ibáñez, D. Lüst, F. Quevedo, *Supersymmetry breaking from duality invariant gaugino
  condensation*, Phys. Lett. B 245 (1990) 401 (mínimo en Im T ≈ 1,23; de memoria, sin arXiv).
* M. Cvetič, A. Font, L. E. Ibáñez, D. Lüst, F. Quevedo, *Target space duality, supersymmetry
  breaking and the stability of classical string vacua*, Nucl. Phys. B 361 (1991) 194 (la clase
  W = η^{−2k}H(j); de memoria, sin arXiv).
* J. M. Borwein, P. B. Borwein, *A cubic counterpart of Jacobi's identity and the AGM*, Trans. Amer.
  Math. Soc. 323 (1991) 691 (funciones theta cúbicas; la identidad para j está comprobada aquí con
  código).
* B. Bakalov, V. G. Kac, *Twisted modules over lattice vertex algebras*, arXiv:math/0402315.
* C. Vafa, *Modular invariance and discrete torsion on orbifolds*, Nucl. Phys. B 273 (1986) 592.
* S. Navas et al. (Particle Data Group), *Review of Particle Physics*, Phys. Rev. D 110 (2024) 030001
  (cocientes de masas, los de R1356).
