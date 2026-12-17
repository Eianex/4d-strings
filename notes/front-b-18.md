# Frente B-18 · Recta compleja ⇒ quiral (teorema), las 27 cargas son otras tres rectas complejas, y Leech obliga a ½ + ⅓ + ⅙ = 1

Registros R1420–R1426 (issue #606). Autor `opus-5.5-high`, 17 de diciembre de 2026. Código:
[`src/strings4d/front_b18.py`](../src/strings4d/front_b18.py); pruebas:
[`tests/test_front_b18.py`](../tests/test_front_b18.py) (todas rápidas, unos 50 s con una CPU). Lean:
[`lean/FourDStrings/FrontB18.lean`](../lean/FourDStrings/FrontB18.lean) (la aritmética de los pasos,
sin `sorry`). Continúa [front-b-15.md](front-b-15.md) (R1410–R1417), [front-b-13.md](front-b-13.md),
[front-b-12.md](front-b-12.md), [front-b-8.md](front-b-8.md) y [front-a-7.md](front-a-7.md) (R1505).
No toca la red N(A₅⁴D₄) ni los Yukawas.

## La idea en seis frases

1. **En la red fija de 6A, A₂ ⊗ D₄, todo vector de norma 4 es un «tensor puro» u ⊗ β.** Por eso los
   60 planos posibles para el espacio-tiempo son de solo dos tipos: 12 **rectas complejas** A₂ ⊗ β y
   48 **planos reales** u ⊗ B. *(Demostración en papel; el caso clave, en Lean; los recuentos, con
   código.)*
2. **Recta compleja ⇒ quiral, ahora con mecanismo.** Para una recta compleja, el pegado se come la
   parte de orden 2 del discriminante del plano y deja intacta la de orden 3, que es ℤ[ω]/(1 − ω): los
   3 puntos fijos del plano ⅓. Para un plano real se lo come todo. Así D₁ = 3 o D₁ = 1, y con R1271 y
   R1410 sale «quiral ⇔ recta compleja». La correlación de R1413 pasa a teorema. *(Demostración en
   papel + código.)*
3. **El patrón (3,3,3) de las 27 cargas son las otras tres rectas complejas.** Si α es la raíz del
   espacio-tiempo, las tres raíces β₁, β₂, β₃ perpendiculares a ella dan tres rectas complejas
   internas, y cada carga se proyecta en cada una sobre uno de 3 puntos de un triángulo equilátero.
   3 × 27 = 81 = 3⁴: un ℤ₃ por cada raíz del «marco» α, β₁, β₂, β₃. *(Código.)*
4. **Leech obliga al giro derecho Z6-II, y con él a ½ + ⅓ + ⅙ = 1.** De los dos giros derechos
   posibles (R1505), Z6-I (⅙, ⅙, ⅓) solo se pega a una red con raíces (necesita E₆). Como Leech no tiene
   raíces, queda Z6-II, cuyos ángulos ⅙, ⅓ y ½ suman una vuelta entera. *(Código + teoremas estándar.)*
5. **El ⅓ sale de A₂ y el ⅙ y el ½ salen de D₄.** El lado derecho es A₂ ⊕ D₄, y el giro es el producto
   de los «elementos de Coxeter» de los dos factores. *(Código.)*
6. **La vía de los cuaterniones de Hurwitz no lleva a ½ + ⅓ + ⅙.** El giro de orden 6 natural de los
   cuaterniones da (⅙, ⅙), pero no es un elemento del grupo de Weyl de D₄, y el pegado solo permite
   esos. *(Código; callejón sin salida.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1420 | norma 4 en A₂ ⊗ D₄ ⇒ tensor puro; 60 planos = 12 rectas complejas + 48 planos reales; dos órbitas | papel + Lean (caso clave) + código |
| R1421 | D₁ = 3 (recta compleja) o 1 (plano real); quiral ⇔ recta compleja | papel + código (usa R1271, R1410) |
| R1422 | (3,3,3) = las tres rectas complejas internas A₂ ⊗ βᵢ; 81 = 3⁴ | código |
| R1423 | un giro de orden 6 pegado a Leech es Z6-II: ½ + ⅓ + ⅙ = 1 | código + teoremas estándar (R1416) |
| R1424 | lado derecho = A₂ ⊕ D₄; Z6-II = Coxeter(A₂) × Coxeter(D₄) | código |
| R1425 | callejón: el giro de Hurwitz (⅙, ⅙) no es de Weyl | código |
| R1426 | síntesis que sustituye a R1414 | argumento físico sobre piezas comprobadas |

## 1. Lo básico

**La red fija.** La red de Leech tiene 24 dimensiones y ningún vector de norma 2 («sin raíces»). El
elemento 6A de su grupo de simetrías deja fija una red Λ^g de dimensión 8. front-b-13 probó que
Λ^g ≅ A₂ ⊗ D₄ (R1403), y front-b-15 que es D₄ con coeficientes en los enteros de Eisenstein
ℤ[ω] = {a + bω}, ω = e^{2πi/3} (R1411).

**El producto tensorial.** A₂ es la red hexagonal: base e₁, e₂ con e₁·e₁ = e₂·e₂ = 2 y e₁·e₂ = −1.
D₄ es la red de raíces de SO(8): 24 vectores de norma 2 (las raíces). En A₂ ⊗ D₄ el producto es
(a ⊗ f)·(b ⊗ f′) = (a·b)(f·f′). Un vector cualquiera es x = e₁ ⊗ f + e₂ ⊗ f′ con f, f′ ∈ D₄. Un
**tensor puro** es uno de la forma u ⊗ β.

**Rectas complejas.** Multiplicar por ω es girar 120° el factor A₂ (ω ⊗ 1). Una **recta compleja** es
un plano que ese giro deja en su sitio: ℤ[ω]·x. Por ejemplo A₂ ⊗ β = {a ⊗ β : a ∈ A₂}. Un **plano
real** u ⊗ B (u fijo, B un plano de D₄) no lo es: ω lo lleva a ωu ⊗ B, otro plano distinto.

**El 3 de Eisenstein.** El número 1 − ω tiene norma |1 − ω|² = 1² − 1·(−1) + (−1)² = 3. El cociente
ℤ[ω]/(1 − ω) tiene 3 elementos, y es lo mismo que A₂*/A₂ (A₂* es la red dual: vectores con producto
entero con todo A₂). Son los 3 puntos fijos del giro de 120° en el toro ℝ²/A₂: los «3 puntos fijos del
plano ⅓» de front-b-7.

**D₁.** En el modelo quiral de Leech (front-b-7, front-b-12), K = Λ^g ∩ F es la parte de la red que cae
en el plano del espacio-tiempo F. El número de copias de cada estado del sector ⅙ es (R1262, con
D_L = 1 en Leech)

  D₁ = [K* : π_K(Λ^g)],

el índice de la proyección de Λ^g sobre el plano dentro del dual K*. Dicho de otra forma: el
discriminante K*/K del plano (12 elementos) se reparte entre una parte «pegada» a Λ^g (la imagen
π_K(Λ^g)/K) y una parte que sobrevive, de tamaño D₁. Lo que sobrevive se pega al lado derecho.

## 2. R1420: todo vector de norma 4 es un tensor puro

**Cuenta.** Para x = e₁ ⊗ f + e₂ ⊗ f′:

  x·x = 2 f·f + 2 f′·f′ − 2 f·f′ = |f|² + |f′|² + |f − f′|².

(La última igualdad: |f − f′|² = |f|² + |f′|² − 2 f·f′.) Los tres sumandos son pares (D₄ es par) y no
negativos. Si x·x = 4, o dos valen 2 y uno 0, o uno vale 4 y dos 0. Lo segundo es imposible: si
f = 0 y f′ = 0, también f − f′ = 0. Si uno es 0, los otros dos son iguales. Quedan tres casos:

* f = f′ raíz: x = (e₁ + e₂) ⊗ f;
* f′ = 0, f raíz: x = e₁ ⊗ f;
* f = 0, f′ raíz: x = e₂ ⊗ f′.

En todos, x = u ⊗ β con u un vector mínimo de A₂ y β una raíz. Son 3 × 24 = 72 vectores *(Lean:
`pure_tensor_cases`; código: los 72 de la red)*.

**Los planos.** El espacio-tiempo K tiene que ser A₂(2) = [[4, 2], [2, 4]]: es la única red par de
dimensión 2, sin raíces y con determinante 12 *(Lean: `rootless_binary_det12`)*. La necesita el pegado
con el lado derecho (front-b-7). Lo generan dos vectores de norma 4 con producto ±2:
(u ⊗ β)·(u′ ⊗ β′) = (u·u′)(β·β′) = ±2. Como los dos factores son enteros de valor absoluto ≤ 2, o bien
β′ = ±β y u·u′ = ±1, o bien u′ = ±u y β·β′ = ±1:

* **β′ = ±β:** el plano es A₂ ⊗ β, una recta compleja. Hay 12 (una por raíz salvo signo).
* **u′ = ±u:** el plano es u ⊗ B, con B = ⟨β, β′⟩ un subsistema A₂ de D₄. Hay 3 elecciones de u (salvo
  signo) y 16 subsistemas A₂ en D₄ (24 · 8 / 2 = 96 pares de raíces con producto 1, 6 en cada A₂). En
  total 3 · 16 = 48 planos reales.

Cada plano tiene 12 pares, así que 12 · 12 = 144 y 48 · 12 = 576: **son exactamente las dos clases de
leech_plane** (quiral y no quiral). El grupo de simetrías de A₂ ⊗ D₄ (6912 elementos) tiene
exactamente estas dos órbitas sobre los 60 planos. *(Código.)*

## 3. R1421: recta compleja ⇒ D₁ = 3 ⇒ quiral

**Recta compleja K = A₂ ⊗ α.** Proyectamos un tensor puro a ⊗ f sobre K:

  π_K(a ⊗ f) = a ⊗ (f·α / α·α) α = (f·α) · a ⊗ (α/2).

Como α es una raíz de D₄, hay vectores de D₄ con f·α = 1. Así π_K(Λ^g) = A₂ ⊗ (α/2). El dual de K
es K* = A₂* ⊗ (α/2), porque (a ⊗ α/2)·(b ⊗ α) = a·b. Por tanto

  D₁ = [A₂* ⊗ α/2 : A₂ ⊗ α/2] = [A₂* : A₂] = 3 = |ℤ[ω]/(1 − ω)|.

**Plano real K = u ⊗ B.** La proyección es (a·u/2) u ⊗ π_B(f). Como a·u recorre ℤ, el primer factor
recorre (u/2)ℤ. Y π_B(D₄) = B*, todo el dual de B: si no, B sería un sumando directo de D₄ y su
complemento tendría determinante 4/3, imposible. Así π_K(Λ^g) = (u/2) ⊗ B* = K*, y **D₁ = 1**.

**El mecanismo en palabras.** El discriminante de K = A₂(2) tiene 12 = 4 · 3 elementos: una parte de
orden 2 (4 elementos) y una de orden 3 (3 elementos). *(Código: `glued_part_exponent`.)*

* En una **recta compleja**, Λ^g se pega solo a la parte de orden 2: π_K(Λ^g)/K tiene 4 elementos y
  exponente 2. La parte de orden 3 sobrevive. Es la «(1 − ω)-torsión» de la recta, la clase
  α/(1 − ω) que front-b-15 llamó w ⊗ α (R1412). Al pegar con el lado derecho, el único sitio de orden
  3 del discriminante derecho es el de A₂, los 3 puntos fijos del plano ⅓. **Esos puntos fijos
  sobreviven.**
* En un **plano real**, Λ^g se pega a todo el discriminante (exponente 6). No queda nada para el lado
  derecho, y **los puntos fijos del plano ⅓ desaparecen** en el pegado.

**De D₁ a la quiralidad.**

* **Plano real ⇒ no quiral.** R1271 demuestra, para cualquier red y cualquier desplazamiento, que si 3
  no divide a D₁ el sector ⅙ está emparejado. Aquí D₁ = 1.
* **Recta compleja ⇒ quiral.** Las 12 rectas forman una sola órbita de O(Λ^g) (R1420). Toda simetría de
  Λ^g se extiende a Leech conmutando con 6A (R1410), así que los 12 modelos son el mismo. Ese modelo es
  el de z6ii-chirality, que es quiral (3 × 27 multipletes).

**Así R1413 pasa a teorema: quiral ⇔ recta compleja.** *(Papel + código; la suficiencia usa el cálculo
explícito de z6ii-chirality.)*

**Generalización.** Para una recta compleja A₂ ⊗ v por un vector primitivo v cualquiera de D₄,
D₁ = 3 c(v)², con c(v) el máximo común divisor de los productos v·D₄. Para una raíz, c = 1. Para
v = f₃ + f₄ (norma 4), c = 2 y D₁ = 12. **Toda recta compleja tiene 3 | D₁**; pero solo las que pasan
por una raíz tienen la forma A₂(2) que exige el pegado. *(Código.)*

## 4. R1422: el patrón (3,3,3) son las otras tres rectas complejas

**Pregunta 2 del encargo.** Si α es la raíz del espacio-tiempo, las raíces perpendiculares a α son
±β₁, ±β₂, ±β₃, perpendiculares entre sí. La red de cargas es

  I = Λ^g ∩ K^⊥ = A₂ ⊗ ⟨β₁, β₂, β₃⟩ = A₂(2) ⊕ A₂(2) ⊕ A₂(2),  det = 12³ = 1728.

Sus 18 vectores de norma 4 son los u ⊗ βᵢ (por R1420, y porque (u ⊗ β)·(u′ ⊗ α) = 0 obliga a β·α = 0).
Así los tres planos de I que generan sus vectores cortos son, sin ambigüedad, las tres rectas complejas
A₂ ⊗ βᵢ.

**Comprobación con las 27 cargas** *(código, `charge_planes`)*. En el modelo quiral de Leech tomamos
las 27 cargas de familia (norma ⅓, front_b12) y las proyectamos sobre los tres planos:

* en cada plano la proyección toma **exactamente 3 valores**, de norma 1/9;
* los 3 valores forman un **triángulo equilátero** centrado en el origen: productos 1/9 en la diagonal y
  −1/18 fuera de ella, es decir, ángulos de 120°. Es una órbita del giro ω de esa recta;
* las 27 cargas son **exactamente los 27 tríos** (3 × 3 × 3).

Con eso sale la fórmula de z6ii-chirality: si dos cargas difieren en d planos,
w·w′ = 3 · (1/9) − d · (1/9 + 1/18) = ⅓ − d/6.

**Respuesta.** Sí: los tres planos del patrón (3,3,3) son las tres rectas complejas internas A₂ ⊗ βᵢ,
y cada triplete es una órbita de ω. Junto con las 3 copias que da la recta del espacio-tiempo,
3 × 27 = 81 = 3⁴: **un ℤ[ω]/(1 − ω) por cada raíz del marco** α, β₁, β₂, β₃ de D₄. La recta α da las
familias (puntos fijos), y las rectas βᵢ dan las cargas.

## 5. R1423–R1424: Leech obliga a Z6-II

**La pregunta.** ¿Se puede deducir ½ + ⅓ + ⅙ = 1? En este modelo la identidad aparece en el giro
derecho: Z6-II gira tres planos por ⅙, ⅓ y ½ (es decir, (1, 2, 3)/6), y 1 + 2 + 3 = 6. R1505 ya probó
que un giro derecho de orden exactamente 6, sin plano fijo y cuyo levantamiento a los espinores también
tenga orden 6, es Z6-I (1, 1, 2)/6 o Z6-II (1, 2, 3)/6. Z6-I suma 4/6, no 1. **La pregunta es qué
descarta Z6-I.**

**El lema de pegado** (R1416, para cualquier g de Co₀ y cualquier plano). La red derecha M y el plano
K se pegan en E₈. El giro θ_R tiene que actuar trivialmente sobre el discriminante de M (porque g fija
K punto a punto). Entonces θ_R ⊕ 1 es una simetría de E₈ que fija K. Como O(E₈) = W(E₈) y por el
teorema de Steinberg, **θ_R es un elemento del grupo de Weyl W(R_M)**, con R_M las raíces de M. Como
θ_R no fija nada, R_M tiene rango 6, y

  det R_M = det M · [M : R_M]² ≥ det M = det K ≥ 12,

porque K está dentro de Leech y no tiene raíces.

**El censo** *(código, `right_twist_census`)*. Recorremos todos los sistemas de raíces de rango 6
(sumas de A_n, D_n y E₆). Para cada uno sacamos los polinomios característicos de todos los elementos
de su grupo de Weyl: con tipos de ciclos para A_n, ciclos con signo para D_n, y generando los 51840
elementos de W(E₆). Buscamos Z6-I (Φ₆²Φ₃) y Z6-II (Φ₂²Φ₃Φ₆), donde Φ_n es el polinomio ciclotómico
(Φ₂ = t + 1, Φ₃ = t² + t + 1, Φ₆ = t² − t + 1). Sale:

| sistema | det | elementos de Weyl de tipo | ¿det ≥ 12? |
|---|---|---|---|
| A₂ ⊕ D₄ | 12 | solo Z6-II | sí |
| A₅ ⊕ A₁ | 12 | solo Z6-II | sí, pero forma discriminante equivocada |
| E₆ | 3 | Z6-I y Z6-II | no |

Ningún otro sistema de rango 6 tiene elementos de estos tipos. A₅ ⊕ A₁ cae porque su forma
discriminante no es la opuesta de la de A₂(2) *(código, `find_anti_isometry`)*. Por qué no hay Z6-I en
D₄: en W(D₄), Φ₆ solo sale de un 3-ciclo negativo (t³ + 1 = Φ₂Φ₆), y dos de ellos necesitan 3 + 3 = 6
> 4 coordenadas.

**Resultado (R1423).** *Si un giro derecho de orden 6 (con las condiciones de R1505) se pega a un plano
de la red de Leech, para cualquier elemento g de Co₀, entonces es Z6-II.* Sus ángulos ⅙, ⅓ y ½ suman una
vuelta: **½ + ⅓ + ⅙ = 1 queda forzado por la ausencia de raíces en Leech.** Z6-I solo se puede pegar
a un plano con raíces (det 3, E₆ a la derecha): es posible en redes de Niemeier con raíces, nunca en
Leech. *(Código + los teoremas estándar del lema de R1416.)*

**De dónde sale cada fracción (R1424).** El complemento de A₂(2) en E₈ es siempre A₂ ⊕ D₄: para un
vector u de norma 4 fijo, los 280 vectores v de norma 4 con u·v = 2 dan todos 30 raíces perpendiculares
(6 + 24), y la red de raíces tiene det 12 = det M, así que M = A₂ ⊕ D₄ *(código)*. El giro Z6-II es el
producto de los elementos de Coxeter de los dos factores:

* **⅓ de A₂:** su elemento de Coxeter tiene orden 3 (número de Coxeter 3). Es el mismo ℤ[ω] que la
  estructura compleja de la izquierda;
* **⅙ y ½ de D₄:** su elemento de Coxeter tiene orden 6, con exponentes 1, 3, 3, 5. Los ángulos son
  1/6 (exponente 1) y 3/6 = ½ (exponente 3, dos veces: un plano girado ½).

Comprobación: det(1 − θ_R) = Φ₂(1)² Φ₃(1) Φ₆(1) = 2² · 3 · 1 = 12 = |disc M| *(Lean:
`det_one_minus_theta`)*.

## 6. R1425: la vía de Hurwitz es un callejón sin salida

D₄ es también el anillo de los **cuaterniones de Hurwitz**: los cuaterniones a + bi + cj + dk con
coeficientes todos enteros o todos semienteros. Sus 24 unidades son las 24 raíces. Multiplicar por la
unidad (1 + i + j + k)/2 es una simetría de D₄ de orden 6. Su polinomio característico es Φ₆²: gira dos
planos por ⅙. Es justo la parte D₄ que necesitaría Z6-I. **Pero no está en W(D₄)** (los 192 elementos
generados por las reflexiones en las unidades): es de tipo «trialidad». El lema de pegado solo admite
elementos de Weyl. *(Código.)*

Así que la estructura de cuaterniones no da ½ + ⅓ + ⅙. **Lo que lo da es el grupo de Weyl, es decir,
que E₈ y Leech solo admiten giros hechos de reflexiones.** La estructura de Eisenstein sí entra: da el
⅓ (A₂ = ℤ[ω]).

## 7. R1426: un solo enunciado, con la confianza de cada eslabón

**Enunciado.** *La red de Leech con 6A, cuya red fija es la red de Eisenstein D₄ ⊗ ℤ[ω], con el
espacio-tiempo en una recta compleja ℤ[ω]·α por una raíz α.* Sustituye a R1414.

| consecuencia | de dónde sale | confianza |
|---|---|---|
| D − 2 = 2 | una recta compleja tiene dimensión real 2 | código (R1420) |
| el 3 (D₁ = 3) | \|ℤ[ω]/(1 − ω)\| = 3: la torsión de la recta sobrevive al pegado | papel + código (R1421) |
| quiralidad | recta compleja ⇔ quiral; los planos reales lo pegan todo | papel + código (R1421, con R1271 y R1410) |
| ℤ₃ de familias | w ⊗ α = α/(1 − ω), vía el pegado | código (R1412) |
| 27 = 3³ cargas | las otras tres rectas complejas del marco de D₄ | código (R1422) |
| ½ + ⅓ + ⅙ = 1 | el giro derecho tiene que ser Z6-II porque Leech no tiene raíces; ⅓ de A₂, ⅙ y ½ de D₄ | código + teoremas estándar (R1423, R1424) |

**Lo que sigue siendo una entrada:**

* **el orden 6** (6A). Lo eligen D = 4 con primos 2 y 3 (R1401) y el 3 (R1417);
* **las condiciones de R1505** sobre el giro derecho: orden exactamente 6, ningún plano fijo, y
  levantamiento de orden 6 a los espinores.

**Lo que no se deduce:** la forma K3/ℤ₆ de la identidad (R1230, los tipos de órbitas). Aquí la identidad
sale como los ángulos de Z6-II, no como el recuento de órbitas en K3. Que sean «la misma» ½ + ⅓ + ⅙ = 1
es una lectura: es la misma aritmética (1 + 2 + 3 = 6), pero no he construido el puente entre las dos.

## 8. Las tres vías de la pregunta 3, una por una

* **Atkin–Lehner (R1400): no aporta.** Las involuciones de Atkin–Lehner actúan sobre la función de
  partición del lado izquierdo (la forma 1²2²3²6²). Explican D − 2 = 2 y los cuatro sectores
  1, ½, ⅓, ⅙, pero no dicen nada de los ángulos del lado derecho. El ½ + ⅓ + ⅙ que aparece allí es la
  lista de sectores, no una suma con significado.
* **Eisenstein/Hurwitz: mitad sí, mitad no.** Eisenstein da el ⅓ (A₂ a la derecha, Coxeter de orden 3).
  Hurwitz daría (⅙, ⅙), pero no es de Weyl (R1425). El ⅙ y el ½ salen de la estructura de *raíces* de
  D₄ (su Coxeter), no de su estructura de cuaterniones.
* **El teorema de K3/ℤ₆ (R1230): no lo he usado ni deducido.** La deducción de §5 es independiente: usa
  la geometría de redes (E₈, Steinberg) y no la K3.

**Respuesta a la pregunta 3.** Sí, con un matiz: ½ + ⅓ + ⅙ = 1, leída como los ángulos del giro
derecho, sale de «Leech sin raíces» más el pegado. No sale de «recta compleja» por sí sola: R1423 vale
para cualquier plano y cualquier g. La recta compleja elige la quiralidad. Leech elige Z6-II.

## Callejones sin salida

* **Hurwitz como origen de ½ + ⅓ + ⅙:** no (R1425).
* **Atkin–Lehner como origen de los ángulos derechos:** no; solo ve el lado izquierdo.
* **«La recta compleja da ½ + ⅓ + ⅙ = 1»:** no directamente. Lo que lo da es la falta de raíces de
  Leech, sea cual sea el plano.
* **Rectas complejas por vectores que no son raíces:** dan 3 | D₁ (por ejemplo D₁ = 12), pero tienen
  norma mínima 8 y no tienen la forma A₂(2) que exige el pegado con Z6-II.

## Siguiente paso más prometedor

1. **La simetría que permuta las tres rectas internas.** Los elementos 1 ⊗ w de O(A₂ ⊗ D₄), con
   w ∈ W(D₄) que fija α, permutan β₁, β₂, β₃. Fijan K punto a punto y se extienden a Leech (R1410), así
   que pasan al modelo con la identidad a la derecha. Falta ver si conservan el desplazamiento h. Si lo
   hacen, el patrón (3,3,3) tendría una simetría S₃ entre sus tres planos: un candidato a simetría de
   sabor *además* del ℤ₃ de familias.
2. **Un modelo con Z6-I en una red de Niemeier con raíces** (E₆ a la derecha, K con raíces): ver si es
   quiral y qué espectro da. Así se comprobaría si ½ + ⅓ + ⅙ = 1 es necesario físicamente, o solo una
   consecuencia de elegir Leech.

## Referencias

* V. V. Nikulin, *Integral symmetric bilinear forms and some of their applications*, Math. USSR Izv.
  14 (1980) 103 (pegado de redes; citado de memoria).
* J. E. Humphreys, *Reflection Groups and Coxeter Groups*, Cambridge 1990: §1.12 (teorema de Steinberg),
  §3.16–3.19 (elementos de Coxeter y exponentes; D₄: 1, 3, 3, 5). Citado de memoria.
* R. W. Carter, *Conjugacy classes in the Weyl group*, Compositio Math. 25 (1972) 1 (clases de W(D_n)
  por ciclos con signo; citado de memoria; el código no depende de él: enumera directamente).
* J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, caps. 4, 7, 8 (O(E₈) = W(E₈);
  Leech complejo; citado de memoria).
* J. H. Conway, D. A. Smith, *On Quaternions and Octonions*, A K Peters 2003 (los cuaterniones de
  Hurwitz y D₄; citado de memoria).
* Notas previas: front-b-7, front-b-8 (R1271), front-b-12, front-b-13, front-b-15, front-a-7 (R1505),
  z6ii-chirality, leech-spacetime-plane.
