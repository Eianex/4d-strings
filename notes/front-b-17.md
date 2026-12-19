# Frente B-17 · El lado izquierdo de Leech es A₂⊗D₄, las cúspides de det 432 son el toro del plano ⅓, y en el punto de Leech las familias son casi degeneradas

Registros R1340–R1347 (issue #606). Autor `opus-5.5-high`, 17 de diciembre de 2026. Código:
[`src/strings4d/front_b17.py`](../src/strings4d/front_b17.py); pruebas:
[`tests/test_front_b17.py`](../tests/test_front_b17.py) (todas rápidas, unos 75 s con una CPU). Sin
Lean. Continúa [front-b-16.md](front-b-16.md) (R1330–R1337). No toca la red N(A₅⁴D₄) ni el
centralizador de 6A en Co₀ (eso es front-b-15).

## La idea en seis frases

1. **Pregunta 1, resuelta:** la red izquierda L_L del bloque ω en el punto de Leech (rango 8, det 1296)
   **es** A₂⊗D₄. Además el giro θ actúa como la rotación de 120° del factor A₂. Hay una base explícita
   que lo demuestra con aritmética exacta. *(Comprobado con código.)* Hereda así la 6-modularidad
   fuerte de R1403: el «dual parcial en 3» es exactamente (1 − θ)⁻¹L_L, el conjunto de puntos fijos
   de θ en el lado izquierdo.
2. **El 3 de las familias es el mismo 3 a ambos lados.** El vector de pegado de las familias es un
   punto fijo izquierdo (núcleo de la 3-modularidad del factor A₂) emparejado en diagonal con el punto
   fijo w del plano ⅓. *(Las cuentas, con código; la lectura, argumento físico.)*
3. **Pregunta 3, sí:** en las cúspides de tipo det 432 la red se parte **exactamente** en dos piezas.
   Una es el toro ℤ₃ simétrico (la red de Narain Γ^{2,2}), cuyos movimientos derechos son el plano ⅓
   y cuyos 3 puntos fijos llevan todo el grupo de Heisenberg de las familias. La otra es una red quiral
   K ≅ A₂ ⊕ A₂(2) ⊕ A₂(2), ciega a las familias. *(Código.)* Así que la jerarquía de familias es el
   tamaño de ese mismo toro.
4. **Pregunta 2, con definición propia:** en el marco de una cúspide, los Yukawas de familia salen de
   una serie de instantones con líneas de Wilson. Sin líneas de Wilson reproduce exactamente el modelo
   de referencia Θ_K(ρ)·(2/√3) Im T |Θ_{A₂+jw}(T)|². *(Código, hasta 10⁻⁹.)*
5. **En el punto de Leech no hay jerarquía.** Leech está lejos de todas las cúspides (Im T ≤ √3/8 ≈
   0,22) y |y₁/y₀| vale 0,95, 1,08 o 1,26 según el marco. Son números de orden 1, con |y₁| = |y₂|.
   *(Código.)* Las conjeturas 0,085 y 0,007 de front-b-16 no se sostienen.
6. **Para tener jerarquía hay que mover un módulo hacia la cúspide geométrica.** Cerca de ella,
   |y₁/y₀| ≈ κ·3e^{−2πt/3}, con κ ≈ 1/√3 (las líneas de Wilson de Leech solo reescalan el resultado).
   Un cociente de 1/300 pide Im T ≈ 3,0: un toro moderado, entre 14 y 31 veces «más alto» que en
   Leech. *(Código; lectura física.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1340 | L_L ≅ A₂⊗D₄ equivariante; dual parcial en 3 = (1 − θ)⁻¹L_L; pegado en D₄ mod 3 = (0,0,1,2) | código (exacto) |
| R1341 | El 3 de las familias = núcleo de W₃ del factor A₂, emparejado con el del plano ⅓ | argumento físico |
| R1342 | Cúspides de det 432: L_ω = Γ^{2,2}(toro ℤ₃) ⊕ A₂⊗⟨1,2,2⟩; H lleva las 9 clases de Heisenberg, K ninguna | código |
| R1343 | Proyector de familia en el marco de la cúspide; serie de instantones con líneas de Wilson; benchmark exacto | código |
| R1344 | Punto de Leech: alturas ≤ √3/8; \|y₁/y₀\| = 1,0828 / 0,9511 / 1,2569 según el marco | código |
| R1345 | Hacia la cúspide: \|y₁/y₀\| ≈ κ·3e^{−2πt/3}, κ = 0,5747 y 0,5773 (≈ 1/√3) | código |
| R1346 | Cuadro grande: la jerarquía es el tamaño del toro del plano ⅓ | argumento físico |
| R1347 | Callejones y límites | argumento físico |

## 1. Lo básico (repaso)

* **El bloque ω.** θ es el giro de orden 6 del modelo (6A a la izquierda, Z6-II a la derecha). En la
  parte de la red donde θ actúa como ω = e^{2πi/3} (ω² + ω + 1 = 0), la red L_ω tiene rango 10 y
  signatura (8, 2): 8 direcciones reales «izquierdas» (positivas) y 2 «derechas» (negativas, el
  plano ⅓). Sus deformaciones forman una bola compleja B⁴ (R1323). El punto de Leech es un punto
  concreto de esa bola.
* **Red de Narain del toro ℤ₃.** Para un toro T² con métrica G y campo B, los estados tienen momentos
  n y enrollamientos w (vectores enteros). La norma es λ² = 2 n·w. Si el toro tiene simetría de 120°,
  G es proporcional a la red hexagonal A₂ y queda un único número complejo T = B₁₂ + i√(det G), el
  «módulo de Kähler». Im T es el área del toro en unidades de cuerda.
* **Funciones theta de clase.** Θ_{A₂+jw}(T) = Σ_{v ∈ A₂ + jw} e^{iπT v²}. En el modelo de referencia,
  y_j = Θ_{A₂+jw}(T) es la suma de instantones que acopla familias en puntos fijos distintos (R1325).
  Con q = e^{2πiT}: Θ_{A₂} = 1 + 6q + …, y Θ_{A₂+w} = 3q^{1/3} + 6q^{4/3} + … . Por eso
  y₁/y₀ ≈ 3e^{−2π Im T/3} cuando el toro es grande.
* **Altura respecto de una cúspide.** Si se lleva un punto de la bola a las coordenadas de una cúspide,
  su «altura» es Im T = √(det G), donde G es la métrica del toro que se descompactifica. Es invariante
  frente a desplazamientos de B y de las líneas de Wilson. Una altura grande significa que el toro es
  grande y el punto está cerca de la cúspide.

## 2. R1340: L_L es A₂⊗D₄ (pregunta 1)

**Enunciado.** Busco, entre los 72 vectores mínimos (norma 4) de L_L, cuatro vectores v₁…v₄ tales que
los ocho vectores (v₁, …, v₄, θv₁, …, θv₄) tengan exactamente la matriz de Gram de A₂⊗D₄, con
a₁⊗dᵢ ↦ vᵢ y a₂⊗dᵢ ↦ θvᵢ. Aparecen enseguida, y el cambio de base tiene determinante ±1: generan
**toda** L_L. Por construcción θ = R ⊗ 1, con R la rotación de 120° de A₂. *(Código, aritmética exacta;
`test_r1340_…`.)* Es más fuerte que una isometría cualquiera: es un isomorfismo de redes sobre los
enteros de Eisenstein. L_L = ℤ[ω] ⊗ D₄, un «D₄ con coeficientes de Eisenstein», como ya sugería
front-b-16.

**Conexión con R1403.** front-b-13 probó que la red fija Λ^{6A} de 6A en Leech es A₂⊗D₄ y que es
**fuertemente 6-modular**: su dual parcial en d, reescalado por √d, vuelve a ser ella misma, para
d = 2, 3 y 6. La 3-modularidad es la del factor A₂ (√3·A₂* ≅ A₂, multiplicar por 1 − ω), y la
2-modularidad es la de D₄. Por la isometría, L_L hereda todo eso. Aquí lo compruebo de forma directa
en la versión equivariante: el dual parcial en 3, L_L^{#3} = L_L* ∩ ⅓L_L, es exactamente
(1 − θ)⁻¹L_L (los dos tienen índice 81 = 3⁴ sobre L_L). *(Código.)*

Aviso: L_L (la parte ω de Leech) y Λ^{6A} (la parte fija) son **subredes distintas** de Leech que
resultan ser isométricas. Las dos viven dentro de la red fija de θ³ (rango 16), donde son
complementos ortogonales la una de la otra. Esto último es un argumento de valores propios; no lo he
comprobado con código.

## 3. R1341: qué significa para las 3 familias

El vector de pegado de las tres familias, escrito en la base de A₂⊗D₄, es
(0, 1, ⅔, ⅓ | 0, 1, ⅓, ⅔). (1 − θ) lo lleva a la red, así que es un **punto fijo de θ en el toro
izquierdo** R⁸/L_L. Su clase en L_L/(1 − θ)L_L ≅ D₄/3D₄ es d = (0, 0, 1, 2), con norma de D₄ igual a
10 ≡ 1 mod 3. La «forma cuadrática» del pegado vale ⅓·d² ≡ ⅓ a la izquierda y −⅓ a la derecha (el
punto fijo w del plano ⅓). La suma es 0, como debe ser en una red par autodual. *(Código.)*

**Lectura** *(argumento físico)*: una familia es un **par diagonal** formado por un punto fijo
izquierdo y uno derecho. A la izquierda, los puntos fijos son el núcleo de la 3-modularidad (W₃) del
factor A₂ de A₂⊗D₄. A la derecha, son A₂*/A₂ del plano ⅓. **Es el mismo 3 a los dos lados**, y el
factor D₄ (la 2-modularidad, W₂) no distingue familias. Junto con R1316, el objeto único de
front-b-12 se ve ahora a ambos lados de la cuerda: el ℤ₃ de puntos fijos del plano ⅓ (derecha) y el
ℤ₃ de puntos fijos del factor A₂ de Λ^{6A} (izquierda), pegados.

## 4. R1342: las cúspides de det 432 son el toro ℤ₃ por una red ciega (pregunta 3)

Tomo una recta isótropa I de tipo det K = 432 y busco un f ∈ L_ω cuyo emparejamiento con I sea
unimodular. Existe, y entonces H = I + ⟨f, θf⟩ es una red par unimodular de signatura (2, 2) estable
por θ: es **la red de Narain del toro ℤ₃ simétrico**. Como H es unimodular, L_ω = H ⊕ K **exactamente**.
*(Código, en un representante de cada tipo y altura: X, Z/otra a 0,1237 y Z a 0,2165.)*

* **K ≅ A₂ ⊕ A₂(2) ⊕ A₂(2)** con θ = ω en cada sumando (base explícita). *(Código.)* En lenguaje de
  Eisenstein, ℤ[ω]⊗⟨1, 2, 2⟩.
* **Las traslaciones (1 − θ)⁻¹H alcanzan las 9 clases** del grupo de Heisenberg de las familias, F₃²
  (R1311). Las de K solo alcanzan la clase trivial. *(Código.)* Es decir: **las tres familias son
  exactamente los tres puntos fijos del toro H**, tanto la «posición» Z como la permutación X = T_w, y
  K no ve las familias.

En el punto de Leech, la cúspide se ve como un toro con líneas de Wilson. En coordenadas de Narain
(n, w, k) de H ⊕ K, los momentos derechos son p_R = n + (B − G − ½AᵀCA)w − AᵀCk, donde C es la Gram de
K y A (6 × 2) son las líneas de Wilson. Imponiendo que p_R se anule en L_L salen (G, B, A). Por ejemplo,
en una cúspide X: G = (1/18)·[[2, 1], [1, 2]], B₁₂ = 5/3, y A tiene entradas de orden 10–30. Con
estos módulos, la suma de Narain reproduce los números de Leech. *(Código.)*

## 5. R1343: los Yukawas de familia en el marco de una cúspide (pregunta 2)

**La serie.** Sumo por Poisson sobre los momentos n la theta de Siegel en τ = ρ de H ⊕ K:

    N(ρ) = √det G / Im ρ · Σ_{m, w ∈ ℤ²} exp(−(π/Im ρ)(m − ρw)ᵀG(m − ρ̄w) + 2πi mᵀBw − iπ mᵀAᵀCAw)
                                         · Θ_K[Aw](ρ; Am),
    Θ_K[μ](ρ; ν) = Σ_{k ∈ K} exp(iπρ (k + μ)ᵀC(k + μ) − 2πi kᵀCν).

Los enteros (m, w) son los **números de instantón**: cómo se enrolla en el toro la curva que recubre la
esfera con tres puntos de giro. Es la expansión de Fourier–Jacobi en la cúspide: potencias de
q = e^{2πiT}, con coeficientes que son thetas de K con las líneas de Wilson como variable elíptica.

**El proyector de familia.** En el modelo de referencia (K = 0), busqué entre las 80 funciones lineales
de (m, w) módulo 3 la que reparte la suma en las tres familias. Solo una lo hace (salvo cambiar j por −j):
c(m, w) = (1, 2)·m + (2, 1)·w mod 3. La parte de la clase j vale exactamente
(2/√3) Im T |Θ_{A₂+jw}(T)|². *(Código, hasta 10⁻¹².)* Lo llamo N_j. Deshaciendo Poisson, N_j es una
suma sobre la propia red, desplazada y con una fase:

    N_j = ⅓ Σ_{s=0,1,2} ω^{−sj} Z_s,   Z_s = Σ_{λ ∈ L_ω + sδ} e^{−2πi⟨sδ, λ⟩} e^{iπρλ₊² − iπρ̄λ₋²},

donde δ genera (1 − θ)⁻¹I / I. Esto solo depende de la cúspide I, no de cómo elija el complemento. Así
puedo calcularlo en cualquier punto de la bola, el de Leech incluido.

**Comprobaciones** *(código)*:

* sin líneas de Wilson (A = 0), N_j = Θ_K(ρ)·(2/√3) Im T |Θ_{A₂+jw}(T)|², hasta 10⁻⁹. **El límite
  geométrico reproduce exactamente el modelo de referencia**, con un factor común Θ_K(ρ) ciego a las
  familias;
* con las líneas de Wilson de Leech, la serie de instantones explícita coincide con la suma desplazada
  hasta 10⁻⁸ (G escalada por 8).

**Aviso** *(sin resolver)*: fuera de la subbola sin líneas de Wilson, N_j **no** es |función holomorfa|².
Es una suma sesquilineal sobre los momentos de K. Por eso «|y_j|² := N_j» es una definición que depende
del marco: exacta en el límite geométrico, y una elección razonable fuera de él. Esto concuerda con
R1333: los y_j sueltos dependen del marco.

## 6. R1344: el punto de Leech en cada marco

Recorro todas las rectas isótropas de det 432 en la ventana de mayorante ≤ 12, que incluye todas las
de altura ≥ 0,096. Para cada una calculo la altura de Leech y los N_j *(código; error de truncamiento
< 10⁻⁹)*:

| marco (recta ℓ_I) | altura Im T | rectas | N₀ | N₁ = N₂ | \|y₁/y₀\| |
|---|---|---|---|---|---|
| X | 0,0962 | 90 | 0,28731 | 0,33688 | **1,0828** |
| Z u otra | 0,1237 | 84 | 0,34210 | 0,30948 | **0,9511** |
| Z u otra | 0,2165 = √3/8 | 6 | 0,23105 | 0,36500 | **1,2569** |

En todos los casos N₀ + N₁ + N₂ = 0,961061, la theta de Siegel de Leech (R1332).

**Lectura:**

* **El punto de Leech está lejos de toda cúspide.** La altura máxima es √3/8 ≈ 0,22. Como referencia,
  el punto simétrico del toro ℤ₃ tiene Im T = √3/2 ≈ 0,87. Allí |q|^{1/3} ≥ 0,63, así que la serie
  converge (es una suma de red), pero **sus primeros términos no la aproximan**. En el marco de altura
  0,1237, el término dominante solo da 3κ|q|^{1/3} ≈ 1,33 en lugar de 0,95. Por eso no doy un valor «a
  primer orden»: doy la suma completa en cada marco.
* **No hay jerarquía:** |y₁/y₀| ∈ [0,95; 1,26]. Las tres familias son casi degeneradas en el punto de
  Leech, en cualquier marco de cúspide de det 432. Esto encaja con R1337 (en puntos simétricos salen
  números de orden 1). **Las dos estimaciones de front-b-16 (0,085 y 0,007) no se sostienen.**
* |y₁| = |y₂| exactamente en todos los marcos (N₁ = N₂), como en R1332.
* **Observación para front-b-15** *(no demostrada)*: las cúspides Z y las «otras» (XZ, XZ²) de igual
  altura dan sumas Z_s idénticas, mientras que las X dan otras. Es lo que pasaría si el estabilizador
  del punto de Leech permutase las rectas Z, XZ y XZ² dejando fija la X. No lo he comprobado.

## 7. R1345: el camino de Leech a la cúspide

Muevo el punto a lo largo de la geodésica hacia la cúspide: G → λG, con B y las líneas de Wilson
fijadas en sus valores de Leech. *(Código.)*

| marco Z/otra (altura 0,1237) | λ = 1 | 2 | 4 | 8 | 16 | 32 |
|---|---|---|---|---|---|---|
| Im T | 0,124 | 0,247 | 0,495 | 0,990 | 1,98 | 3,96 |
| \|y₁/y₀\| con líneas de Wilson | 0,951 | 0,918 | 0,606 | 0,217 | 0,0273 | 0,00043 |
| \|y₁/y₀\| sin ellas | 1,000 | 1,002 | 0,890 | 0,374 | 0,0475 | 0,00075 |

Lejos de Leech, |y₁/y₀| → κ·3e^{−2πt/3}, con **κ = 0,5747** (marco Z/otra) y **κ = 0,5773** (marco X).
Los dos están a menos del 0,5 % de 1/√3. Las líneas de Wilson de Leech solo reescalan el resultado de
referencia. **Idea por comprobar:** el 1/√3 sería la interferencia de los tres instantones dominantes
con fases (1, 1, ω): |2 + ω|/3 = 1/√3. Las correcciones serían de orden e^{−π√3}, de las 6 raíces de K.
Una jerarquía de 1/300 pide t ≈ (3/2π) ln(900κ) ≈ 3,0, entre 14 y 31 veces la altura de Leech según el
marco.

## 8. R1346: el cuadro grande (pregunta 3)

**Sí hay cúspides cuyo toro que crece es el toro del plano ⅓** *(argumento físico sobre R1342)*. En una
cúspide de det 432:

* los movimientos derechos del toro H son el plano ⅓ (es la única dirección derecha de la bola);
* sus tres puntos fijos llevan **todo** el grupo de Heisenberg de las familias (Z y X);
* el resto, K, es quiral y ciego a las familias.

Las cúspides de recta Z son el marco geométrico: toro grande, con los puntos fijos alejados (Higgs
localizado, R1334). Las de recta X son el marco T-dual. Es el mismo reparto de las 4 cúspides de Γ(3)
del modelo de referencia. Así:

> **La jerarquía de familias mide el tamaño del mismo toro cuyos tres puntos fijos dan D = 4, la
> quiralidad y el 3 (R1316):** log(pesada/ligera) ≈ 2π Im T/3 + log(1/(3κ)).

En el punto de Leech ese toro es más pequeño que la escala de la cuerda (Im T ≤ 0,22) y las familias
son casi degeneradas. Una jerarquía realista pide **mover un módulo del bloque ω** hacia la cúspide
geométrica, unas 14 veces en altura en el mejor marco. Con R1336, eso sigue siendo un toro moderado
en un punto interior, compatible con D = 4.

**Límites honestos.** Solo se descompactifica el bloque ω: el bloque fijo y el bloque ζ₆ no se tocan.
Así que esto es la parte del «toro E» de un límite K3 × T²/ℤ₆, no el límite geométrico completo. Que
los módulos de B⁴ no se levanten es la hipótesis de R1323.

## 9. R1347: callejones y límites

* **No hay estimación de «primer instantón» en Leech:** |q|^{1/3} ≥ 0,63, y el primer término falla en
  un 40 %.
* **Los y_j sueltos no son holomorfos** fuera de la subbola sin líneas de Wilson. La diferencia entre
  marcos (0,95 a 1,26 en Leech) es real, no un error numérico. Un único valor de |y₁/y₀| en Leech
  necesita la dirección física del Higgs, es decir, el estabilizador del punto (front-b-15).
* **Cúspides de det 27 (parecidas a A₂³) y de tipo E₆:** no se parten como unimodular ⊕ K (det H = 16
  para las de det 27). No las he expandido.

## 10. Siguiente paso concreto

1. **Con front-b-15:** ver si el estabilizador del punto de Leech permuta las rectas {Z, XZ, XZ²} y fija
   la X (§6). Si es así, y(Leech) es un autovector de su matriz de Weil, y se puede elegir el marco
   físico.
2. **Demostrar κ → 1/√3** a partir de las fases de las líneas de Wilson de los tres instantones
   dominantes (§7).
3. **¿Qué otro punto de B⁴ es especial y está cerca de la cúspide Z?** Por ejemplo, el punto de la
   subbola sin líneas de Wilson que corresponde a la misma clase de Leech. Ahí la jerarquía la daría
   un solo número, Im T.

## Referencias

* L. Dixon, D. Friedan, E. Martinec, S. Shenker, *The conformal field theory of orbifolds*, Nucl. Phys.
  B 282 (1987) 13 (instantones de campos giratorios; de memoria, sin arXiv).
* A. Giveon, M. Porrati, E. Rabinovici, *Target space duality in string theory*, arXiv:hep-th/9401139
  (red de Narain con líneas de Wilson; las fórmulas usadas aquí están comprobadas con código).
* R. E. Borcherds, *Automorphic forms with singularities on Grassmannians*, arXiv:alg-geom/9609022, §5
  (resumación de Poisson de la theta de Siegel a lo largo de un vector isótropo; usada como guía).
* J. A. Casas, F. Gómez, C. Muñoz, arXiv:hep-th/9110060 (Yukawas de Z_N).
* D. Allcock, J. A. Carlson, D. Toledo, arXiv:math/0007048 (bolas complejas de Eisenstein; solo como
  comparación).
