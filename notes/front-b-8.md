# Frente B-8 · Por qué la quiralidad necesita el plano ⅓: la demostración, el 2ᵇ y los 9 estados

Registros R1270–R1276 (issue #606). Autor `opus-5.5-high`, 17 de diciembre de 2026. Solo los primos
2 y 3. Código: [`src/strings4d/front_b8.py`](../src/strings4d/front_b8.py); pruebas:
[`tests/test_front_b8.py`](../tests/test_front_b8.py) (las rápidas tardan unos 3 s; recalcular
las redes desde los ocho modelos necesita `STRINGS4D_SLOW=1`, alrededor de 1 min); Lean:
[`lean/FourDStrings/FrontB8.lean`](../lean/FourDStrings/FrontB8.lean), sin `sorry`. Continúa
[front-b-7.md](front-b-7.md) (R1260–R1266) y usa [z6ii-chirality.md](z6ii-chirality.md) y
[front-a-3.md](front-a-3.md).

## La idea en cinco frases

1. **Todo lo que decide la quiralidad cabe en una red pequeña.** Es I, la red de los momentos
   que el giro deja quietos, de dimensión 6. El desplazamiento h vive en ella, y los estados sin
   masa del sector ⅙ son los vectores de norma ⅓ de I* + h.
2. **Un lema de una línea fija la forma de I.** Si se suma la órbita de un vector bajo el giro de
   orden 6, el resultado queda quieto. De ahí sale 6·I* ⊂ I, y el «grupo de pegado» I*/I solo
   tiene piezas ℤ/2 y ℤ/3. Con la fórmula del número de copias D₁, los desplazamientos de orden 3
   forman un espacio sobre 𝔽₃ (los enteros módulo 3) de dimensión **1 + 2·v₃(D₁)**. Aquí v₃(D₁)
   es cuántas veces divide 3 a D₁.
3. **Mitad demostrada en general (R1271).** Un desplazamiento de orden 3 sirve solo si es un
   vector «isótropo» (de norma cero módulo 3) de ese espacio. En dimensión 1 no hay ninguno; en
   dimensión 3 hay exactamente 8. Así, **si 3 no divide a D₁, ningún desplazamiento da quiralidad,
   en cualquier red**. Si 3 divide a D₁, hay exactamente 8 candidatos.
4. **La otra mitad, demostrada cuando I = A₂(2)³ (R1273).** En las clases con D₁ = 3, I son tres
   planos hexagonales ortogonales, y cada candidato pone h en el «agujero profundo» de los tres
   planos a la vez. Cada plano aporta 3 vectores, y salen 3³ = 27 estados sin masa: el patrón
   (3, 3, 3). En las clases con D₁ = 1, I es la misma red con los tres planos atados por el
   pegado de E₆, y ese pegado se traga la dirección quiral.
5. **El 2ᵇ y los 9 estados (R1274–R1275).** b cuenta los desplazamientos de orden 2 posibles, y
   en las ocho clases b > 0 justo cuando I tiene raíces (un grupo gauge no abeliano de nivel 1 que
   sobrevive). Los 9 estados del sector ½ no son una cuarta familia. Son los «vértices» de un 10̄
   de cada SU(3) que tendrían los tres planos, y cancelan exactamente la anomalía de las 3
   familias.

| Registro | Contenido | Confianza |
|---|---|---|
| R1270 | 6·I* ⊂ I: el grupo de pegado de I solo tiene ℤ/2 y ℤ/3, con rangos fijados por D₁ | demostración en papel (núcleo en Lean) + código en 8 clases |
| R1271 | **Desplazamientos de orden 3 = vectores isótropos de un espacio sobre 𝔽₃ de dimensión 1 + 2v₃(D₁): 3 ∤ D₁ ⇒ nunca quiral, en cualquier red** | demostración en papel (pasos finitos en Lean) + código en 8 clases |
| R1272 | El recorrido completo de R1263 sale solo de I; cosets sin pareja = 8 × (clases de orden 2) | comprobado con código |
| R1273 | D₁ = 3 ⇔ I = A₂(2)³ (quiral, 27 = 3³ por agujeros profundos); D₁ = 1 ⇔ I = E₆*(6) (el pegado de E₆ mata la quiralidad) | código + demostración para A₂(2)³ |
| R1274 | D₁ = 3ᶜ2ᵇ, D₂ = 3ᶜ, D₃ = 2¹⁺ᵇ; b = 0 ⇔ I = J(2) ⇔ sin desplazamientos de orden 2; en 8/8, b > 0 ⇔ I tiene raíces | código (8/8); la equivalencia con las raíces, observada, no demostrada |
| R1275 | Los 9 estados del sector ½ son los vértices de un 10̄ de cada plano; A(10) = 27 = 3 × 9 | código la aritmética; argumento físico la lectura |
| R1276 | Los 9 se acoplan a las familias como X·F_a F_b F_c, con a = b = c o con a, b, c todos distintos | idea por comprobar |

## 1. Lo básico

**El modelo.** Es el de front-b-7. Γ es una red par autodual de signatura (22, 6): la condición
de consistencia de la cuerda heterótica sin geometría. θ = g ⊕ θ_R es el giro de orden 6: la
clase 6A (forma 1²2²3²6²) a la izquierda y Z6-II, con planos girados ⅙, ⅓ y ½, a la derecha, sobre
(A₂ ⊕ D₄)(−1). Usamos estas redes:

* **I = Γ^θ**, los vectores de Γ que θ deja quietos. Es de rango 6, solo izquierda y definida
  positiva. En el lenguaje de front-b-7, I = K′.
* **I\***, su red dual: los vectores x con x·y entero para todo y de I. Contiene a I, y el
  cociente I*/I es un grupo finito de orden det I (el determinante de la matriz de productos
  escalares, la matriz de Gram).
* **El desplazamiento h** forma parte del elemento del orbifold, g·e^{2πi h·p}. Para que este
  elemento tenga orden 6 hace falta 6h ∈ I. Los momentos del sector ⅙ son p ∈ I* + h. Uno de
  ellos es sin masa si p² = ⅓, porque la energía del vacío izquierdo es −⅙ y p²/2 − ⅙ = 0.

**Cuándo hay quiralidad** (z6ii-chirality, front-b-7). Un estado sin masa p es quiral si −p no
está en el mismo conjunto I* + h. Si 2h ∈ I*, el conjunto es simétrico: −p está siempre, y todo
sale en pares (Lean: `paired_of_two_torsion`). Si 2h ∉ I*, ningún p tiene su opuesto.

**Cuándo es admisible h** (cuantización del espín, Vafa 1986). Las condiciones lineales se
cumplen solas cuando 6h ∈ I. Queda una sola condición: **3h² ∈ ℤ**. Ejemplo: en el modelo
quiral de Leech, de los 6⁶ = 46 656 desplazamientos módulo I, cumplen esta condición 15 552 (un
tercio).

**El número de copias.** Narain, Sarmadi y Vafa dan D₁² = det(1 − θ)/det I, donde det(1 − θ)
se toma sobre los vectores que se mueven. Aquí det(1 − θ) = 1296 · 12 = 15 552 = 2⁶ · 3⁵: 1296
del lado izquierdo (1 · 2² · 3² · 6²) y 12 = 1 · 3 · 4 del derecho (los planos ⅙, ⅓ y ½). Ejemplo:
en el modelo quiral de Leech, det I = 1728 y D₁² = 15 552/1728 = 9, así que D₁ = 3.

## 2. R1270: el lema de la órbita

**Enunciado.** 6·I* ⊂ I. Por tanto, I*/I ≅ (ℤ/2)^{r₂} × (ℤ/3)^{r₃}: solo piezas de orden 2 y 3,
sin ℤ/4 ni ℤ/9. Además, r_p = v_p(det I).

**Demostración.** Γ es autodual e I es primitiva (es la intersección de Γ con un subespacio), así
que la proyección de Γ sobre el espacio de I es exactamente I*: π_I(Γ) = I*. Para x ∈ Γ, la suma
de la órbita x + θx + θ²x + ⋯ + θ⁵x es un vector de Γ que θ deja quieto, así que está en I. Esa
suma vale 6·π_I(x), porque la parte de x que se mueve suma cero sobre la órbita completa. Por
tanto, 6·I* ⊂ I. *(El núcleo algebraico, que la suma de la órbita queda quieta, está en Lean:
`orbit_sum_fixed`. Comprobado con código en las ocho clases: los invariantes de Smith de I son
todos 2, 3 o 6, `test_r1270_*`.)*

**Consecuencia.** Pongamos det I = 2^{r₂} 3^{r₃}. Entonces D₁² · 2^{r₂} 3^{r₃} = 2⁶ · 3⁵, y por tanto

    r₃ = 5 − 2·v₃(D₁),   r₂ = 6 − 2·v₂(D₁).

Ejemplo: en Leech, el modelo quiral tiene I*/I = (ℤ/2)⁶ × (ℤ/3)³ (r₃ = 3, D₁ = 3) y el no quiral
(ℤ/2)⁶ × (ℤ/3)⁵ (r₃ = 5, D₁ = 1). *(Lean: `valuation_table`.)*

## 3. R1271: la demostración de «3 ∤ D₁ ⇒ nunca quiral»

**Paso 1: separar los primos.** Escribimos h = h₂ + h₃, con h₂ ∈ ½I y h₃ ∈ ⅓I (es posible porque
6h ∈ I). La condición 3h² ∈ ℤ se separa: con h₂ = x/2 y h₃ = y/3,

    3h² = 3x²/4 + x·y + y²/3,

y el término cruzado x·y es entero. Así, h es admisible si y solo si cada parte lo es por
separado: x² ≡ 0 (mod 4) e y² ≡ 0 (mod 3). Además, 2h ∈ I* si y solo si h₃ ∈ I*. **La quiralidad
solo depende de la parte de orden 3.**

**Paso 2: el espacio de los desplazamientos de orden 3.** Las clases h₃ = y/3 módulo I* forman
el espacio V₃ = I/(I ∩ 3I*) sobre 𝔽₃, de dimensión 6 − r₃ = **1 + 2·v₃(D₁)**. En él,
q(y) = y²/2 mod 3 es una forma cuadrática no degenerada, y está bien definida: si y ∈ I ∩ 3I*,
entonces y²/2 ≡ 0 (mod 3). La condición de admisibilidad es justo q(y) = 0. Es decir, **los
desplazamientos de orden 3 admisibles son los vectores isótropos no nulos de V₃**.

**Paso 3: contar vectores isótropos en 𝔽₃.** Toda forma no degenerada sobre 𝔽₃ se puede
diagonalizar (resultado estándar).

* Dimensión 1: a·y² = 0 con a ≠ 0 obliga a y = 0, así que no hay ninguno.
* Dimensión 3: siempre hay solución no nula (es el teorema de Chevalley–Warning: una forma de
  grado 2 en 3 > 2 variables tiene un cero no trivial). Contando, hay exactamente 3² − 1 = 8.

*(Lean, con `decide` sobre todas las formas diagonales: `f3_dim_one_anisotropic`,
`f3_dim_three_isotropic`, `f3_dim_three_count`.)*

**Conclusión (R1271).** Como D₁ divide a 12, v₃(D₁) ∈ {0, 1} y dim V₃ ∈ {1, 3}:

* **3 ∤ D₁**: dim V₃ = 1, no hay ningún desplazamiento admisible de orden 3, y todo
  desplazamiento admisible cumple 2h ∈ I*. **El sector ⅙ sale emparejado para todo h, en
  cualquier red N y con cualquier plano.** Esto ya no es «comprobado en 8 clases»: es una
  demostración, cuyas únicas entradas son la fórmula de NSV y det(1 − θ) = 2⁶ · 3⁵.
* **3 | D₁**: dim V₃ = 3, y hay exactamente **8** clases de orden 3 candidatas. Si además hay n₂
  clases admisibles de orden 2, hay 8·n₂ cosets sin pareja.

**Lo que no es general.** Que el coset I* + h de una clase candidata tenga vectores de norma
exactamente ⅓, es decir, estados sin masa. Eso depende de la red. Lo demostramos en §5 para
I = A₂(2)³ y lo comprobamos con código en la clase con D₁ = 6.

**En las ocho clases** *(comprobado con código, `test_r1271_*`, `test_r1272_*`)*:

| red | clase | D₁ | I*/I | dim V₃ | dim V₂ | clases de orden 3 | cosets sin pareja | raíces de I |
|---|---|---|---|---|---|---|---|---|
| Leech | det 1728 | 3 | 2⁶·3³ | 3 | 0 | 8 | 8 (27 estados cada uno) | 0 |
| Leech | det 15552 | 1 | 2⁶·3⁵ | 1 | 0 | 0 | 0 | 0 |
| N(A₁²⁴) | (1,1,2,3,3,6) | 6 | 2⁴·3³ | 3 | 2 | 8 | 24 = 8 × 3 (15 o 12) | 4 |
| N(A₁²⁴) | (6,6) | 1 | 2⁶·3⁵ | 1 | 0 | 0 | 0 | 0 |
| N(A₁²⁴) | (1,3,6,6) | 2 | 2⁴·3⁵ | 1 | 2 | 0 | 0 | 2 |
| N(A₁²⁴) | (2,2,6,6) | 3 | 2⁶·3³ | 3 | 0 | 8 | 8 (27 cada uno) | 0 |
| N(A₂¹²) | (6) | 1 | 2⁶·3⁵ | 1 | 0 | 0 | 0 | 0 |
| N(A₂¹²) | (1,3,6) | 4 | 2²·3⁵ | 1 | 4 | 0 | 0 | 6 |

(En la columna I*/I, 2⁶·3³ quiere decir (ℤ/2)⁶ × (ℤ/3)³.) El recorrido sale entero a partir de
la matriz 6 × 6 de I y reproduce el de front-b-7. Lo que mira el cálculo cabe en I: no hace falta
la red de 28 dimensiones.

## 4. La lectura: por qué el plano ⅓

En front-b-7 vimos que las 3 copias son los 3 puntos fijos del plano ⅓, A₂. Ahora sabemos por qué
el 3 tiene que estar: el único primo que da quiralidad es el 3 (los desplazamientos de orden 2
siempre se emparejan), y la parte 3 de D₁ viene del plano ⅓, porque det(1 − θ) = 12 = 3 · 4 y el
3 es |A₂*/A₂|. Escrito en una fórmula:

    dim V₃ = 1 + 2·v₃(D₁),   y quiralidad necesita dim V₃ ≥ 3.

Que el plano ⅓ sobreviva al pegado (3 | D₁) **es** la condición para que exista un desplazamiento
quiral. El mismo plano que exige D = 4 (R1234) es el que permite la quiralidad. *(Demostrado en el
sentido de §3.)*

## 5. R1273: las dos formas de I sin raíces, y el pegado de E₆

**Las clases con D₁ = 3 tienen I = A₂(2)³.** I tiene exactamente 18 vectores de norma 4, que
forman tres hexágonos ortogonales entre sí, y generan toda I (det = 12³ = 1728). Es decir, I son
tres planos hexagonales independientes. *(Código, `is_scaled_a2_cube`; vale para Leech y para
N(A₁²⁴) (2,2,6,6).)*

**Con I = A₂(2)³, la otra mitad también es un teorema.** Cada plano aporta una dimensión a V₃, y
la forma es q = −(y₁² + y₂² + y₃²) (mod 3), porque un vector de la base tiene norma 4 y 4/2 = 2 ≡ −1.
Los vectores isótropos no nulos son exactamente los que tienen **las tres coordenadas distintas de
cero**: 2³ = 8 (Lean: `sum_of_squares_isotropic`). Es decir, h se desplaza en los tres planos a la
vez. En un solo plano, la mínima norma de A₂(2)* + h es 1/9 y se alcanza en 3 vectores: los tres
vértices de un «agujero profundo», el punto del hexágono más alejado de la red. *(Código,
`plane_deep_hole` = (1/9, 3).)* En los tres planos, 1/9 + 1/9 + 1/9 = ⅓: exactamente la norma sin
masa, con 3 × 3 × 3 = **27** estados. Dos de estos estados que difieren en d planos tienen producto
escalar ⅓ − d/6, que es el grafo de Hamming H(3, 3) de z6ii-chirality R3, ahora deducido. **Así,
para I = A₂(2)³ la equivalencia «quiral ⇔ 3 | D₁» queda demostrada, con el número exacto de
estados.**

**Las clases con D₁ = 1 tienen I = E₆*(6).** En las tres (Leech det 15552, N(A₁²⁴) (6,6) y
N(A₂¹²) (6)), todos los productos de I son pares. J = I/2 cumple que 3J⁻¹ es una red par de
rango 6 y determinante 3 con 72 raíces. Un sistema de raíces de rango ≤ 6 con 72 raíces solo puede
ser E₆, que tiene determinante 3, así que 3J⁻¹ = E₆ y I = E₆*(6). *(Código, `is_scaled_e6_dual`.)*

**Y E₆*(6) es A₂(2)³ con los tres planos atados.** Igual que E₆ contiene A₂³ con índice 3 (la
«trinificación» SU(3)³ ⊂ E₆), E₆*(6) es la subred de índice 3 de A₂(2)³ que corta el pegado
e = (1, 1, 1) de los tres planos. *(Código, `e6_dual_inside_a2_cube`.)* En V₃, el pegado e es él
mismo un vector isótropo con las tres coordenadas no nulas, de modo que **el pegado de E₆ es una de
las direcciones quirales, convertida en vector de la red**. Lo que queda, e^⊥/⟨e⟩, tiene
dimensión 1 y ningún vector isótropo (Lean: `e6_glue_kills_isotropy`). La familia potencial queda
absorbida.

**Lectura.** Las dos formas de I sin raíces son los mismos tres planos hexagonales, sueltos o atados
por el pegado de E₆. Sueltos, dan 3 copias de un patrón (3, 3, 3). Atados, no dan quiralidad.
*(Código la clasificación en las ocho clases; no hemos clasificado I en general.)*

## 6. R1274: ¿qué decide b en 3 × 2ᵇ?

**La respuesta aritmética.** Por R1270, el espacio de desplazamientos de orden 2,
V₂ = I/(I ∩ 2I*), tiene dimensión 6 − r₂ = 2·v₂(D₁). Así que

    b = v₂(D₁) = dim V₂ / 2:

**b cuenta los pares de direcciones independientes en las que se puede poner un desplazamiento de
orden 2** (una «línea de Wilson» discreta de orden 2). b = 0 si y solo si V₂ = 0, es decir, si y
solo si todos los productos escalares de I son pares: I = J(2), con J una red entera. *(Demostración
en papel a partir de R1270; código 8/8.)*

**Los sectores se reparten los primos** *(código, ocho de ocho)*:

    D₁ = 3ᶜ · 2ᵇ,   D₂ = 3ᶜ,   D₃ = 2¹⁺ᵇ.

El sector ⅓ (que gira el plano ⅓ y no gira las direcciones ½ de la K3) solo ve el 3. El sector ½
(que no gira el plano ⅓) solo ve el 2. El sector ⅙ ve los dos. Es la versión sin geometría de lo
que en la geometría es 12 = 3 · 4, 3 y 16 = 4 · 4 (R1261). Por tanto, **b = 0 equivale a un
sector ½ mínimo, D₃ = 2**.

**El criterio físico observado.** En las ocho clases, **b > 0 si y solo si I tiene raíces**
(vectores de norma 2):

* las tres clases con b > 0 tienen 4, 2 y 6 raíces;
* las cinco clases con b = 0 no tienen ninguna.

Una raíz de I es un bosón gauge del sector sin torcer que sobrevive al orbifold con nivel 1, que
viene de un ciclo de longitud 1 de la red de Niemeier (niemeier-a1-z6ii §1). Los factores gauge
que vienen de ciclos más largos (nivel d ≥ 2) no dan raíces en I y conviven con b = 0: la clase
(2,2,6,6) de N(A₁²⁴) tiene SU(2) a niveles 2, 2, 6 y 6 y aun así D₁ = 3. *(Ocho de ocho; no
demostrado. Un argumento posible: una raíz r ∈ I con r·I ⊄ 2ℤ da una dirección de orden 2 en V₂.)*

**¿Hay una condición natural que fije b = 0?** Sí. Hay tres formulaciones equivalentes (las dos
primeras demostradas, la tercera observada):

1. no hay desplazamientos discretos de orden 2 (V₂ = 0);
2. el sector ½ es mínimo (D₃ = 2);
3. I no tiene raíces: ningún factor gauge invariante de nivel 1.

La minimalidad y la ausencia de raíces de Leech no bastan por sí solas: Leech también tiene la clase
no quiral con D₁ = 1. Lo que separa D₁ = 3 de D₁ = 1 es el pegado de E₆ (§5), y lo que separa
D₁ = 3 de D₁ = 6 son las raíces de nivel 1.

**Aviso para front-a-4** *(es una consecuencia, no un resultado nuevo de ese frente)*. Si el grupo
del Modelo Estándar sale de raíces invariantes de nivel 1, en las ocho clases eso viene con b > 0,
es decir, con 6 o 12 copias en vez de 3. Los factores de nivel ≥ 2 (ciclos largos) son compatibles
con exactamente 3.

## 7. R1275: los 9 estados del sector ½

**Qué son.** En el modelo quiral de Leech, el sector ½ aporta 9 multipletes quirales netos, con
cargas U(1)⁶ v = −3u: u es uno de los 3 pesos de un triplete en **uno** de los tres planos de
I = A₂(2)³, y la carga es cero en los otros dos (z6ii-chirality R5/S3; R1124). Así:

    9 = 3 planos × 3 pesos.

No es 3 × 3 «puntos del plano ⅓ × algo». El sector ½ no gira el plano ⅓, así que sus estados no
llevan la etiqueta de las copias. Tampoco es la K3: las 2 etiquetas D₃ de la K3 dan una
multiplicidad neta 1 por carga.

**Qué serían con más simetría.** U(1)⁶ es el «toro de Cartan» (la parte abeliana) de SU(3)³, un
SU(3) por plano. Con esa simetría, las familias (3, 3, 3) serían un triplete en cada plano. El
peso −3u es un **vértice** del 10̄ de SU(3), la representación simétrica de tres índices: sus 10
pesos son u_i + u_j + u_k, y los vértices son 3u₁, 3u₂ y 3u₃. Las cuentas *(código,
`su3_cubic_anomaly`, `three_plane_anomaly`)*:

* la anomalía cúbica del 10 es A(10) = 27 veces la del triplete;
* **los 3 vértices llevan toda esa anomalía**, y los otros 7 pesos suman cero;
* cada plano tiene 3 copias × 9 tripletes = 27 tripletes de las familias. Su anomalía, +27, se
  cancela exactamente con los 3 vértices del 10̄ de ese plano, −27. La cuenta es la misma en los
  tres planos, y todas las anomalías de U(1)⁶ se anulan (Lean: `ten_bar_anomaly`, 27 = 3 · 9).

**Lectura** *(argumento físico)*:

* **No son una cuarta familia**: no llevan la etiqueta del plano ⅓ y tienen otras cargas.
* **No son higgs vectoriales**: son quirales netos. Los pares vectoriales del sector ½ son otros
  (los 18 pares de R1124).
* **Son los compañeros de anomalía de las tres familias**, un vértice de un 10̄ por plano. Es lo
  que en una teoría SU(3)³ completaría 3 × (3, 3, 3) a un espectro sin anomalías.

En el cuadro «3 familias + extras», los 9 son los extras mínimos que la consistencia exige. Su
número, 9 = 27/3, no es libre: lo fija A(10) = 27 y que haya exactamente 3 copias. Con 6 copias
harían falta otros compañeros (R1263, clase D₁ = 6: 15 o 12 estados por coset, un patrón ya no
completo).

## 8. R1276: una idea, cómo se acoplan los 9 a las familias

*(Idea por comprobar.)* La conservación de la carga U(1)⁶ permite un término X·F·F·F, con X uno de
los 9 y F estados del sector ⅙:

* en el plano de X, los tres F llevan el mismo peso u (3u − 3u = 0);
* en los otros dos planos, los tres pesos son distintos (u₁ + u₂ + u₃ = 0).

La regla del grupo puntual se cumple: g·g·g·g³ = g⁶ = 1. Los F están en los puntos fijos f del
plano ⅓, y X no. Con la regla ℤ₃ de los puntos fijos (Kobayashi y otros, hep-ph/0611020 §3.2),
f₁ + f₂ + f₃ ≡ 0 (mod 3): **las tres familias iguales, o una de cada**. Si X tomara un valor de
vacío, daría acoplamientos cúbicos efectivos entre familias con justo esa estructura: diagonal o
«una de cada». Sería una posible fuente de estructura de sabor.

No hemos comprobado las reglas de carga H (la simetría R) ni si el término es renormalizable (es
cuártico). Tampoco hemos comprobado que la regla de los puntos fijos simétricos pase tal cual a las
etiquetas de Heisenberg del modelo asimétrico.

## 9. Qué es prometedor y qué no

* **Prometedor.**
  * La mitad «sin el 3 no hay quiralidad» ya no es una tabla: es una demostración corta (órbita
    → exponente 6 → espacio sobre 𝔽₃ de dimensión 1 + 2v₃(D₁)), válida para cualquier red con la
    forma 6A y la derecha Z6-II.
  * La otra mitad es un teorema cuando I = A₂(2)³, y explica el 27 = 3³ y el grafo de Hamming.
  * La forma no quiral es la misma red atada por el pegado de E₆. Es decir, E₆ aparece como lo que
    *mata* la quiralidad, no como lo que la da.
* **Útil para el programa.** El 3 exacto queda ligado a una condición natural: ningún factor gauge
  invariante de nivel 1, o, lo que es igual en las ocho clases, un sector ½ mínimo. Es una pista
  concreta para front-a-4: el SU(3) × SU(2) × U(1) tendría que venir de factores de nivel ≥ 2 si se
  quieren exactamente 3 copias.
* **No prometedor / callejón cerrado.** Probé si el 3 exacto venía de que el plano de espacio-tiempo
  fuese una «recta compleja» de la estructura de Eisenstein (la ω = e^{2πi/3} del plano ⅓). No
  separa las clases: la clase no quiral de Leech también la tiene, y la clase quiral (2,2,6,6) de
  N(A₁²⁴) no. Lo dejo.
* **Sin barridos.** Todo sale de matrices 6 × 6 y de un lema de una línea.

## 10. Siguiente paso concreto

1. **Estados sin masa en general**: demostrar que, si 3 | D₁, los 8 cosets candidatos alcanzan la norma
   ⅓, sin suponer I = A₂(2)³. Probablemente se puede con la transformación modular S de Z(0, g), que
   fija el número de estados sin masa del sector ⅙.
2. **Demostrar «b > 0 ⇔ I tiene raíces»**, o encontrar un contraejemplo, con otros planos u otras
   redes de Niemeier con la forma 6A.
3. **Para front-a-4**: buscar el grupo del Modelo Estándar con factores de nivel ≥ 2, que respetan
   b = 0. La clase (2,2,6,6) de N(A₁²⁴) es el ejemplo ya disponible.
4. **R1276**: comprobar las reglas de carga H del término X·F·F·F.

## Referencias

* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551–577,
  doi:10.1016/0550-3213(87)90228-8 (fórmula de las degeneraciones; ya citada en front-a-3 y
  front-b-7).
* C. Vafa, *Modular invariance and discrete torsion on orbifolds*, Nucl. Phys. B 273 (1986) 592
  (cuantización del espín de los desplazamientos; ya citado en z6ii-chirality).
* J.-P. Serre, *A Course in Arithmetic*, Springer GTM 7 (1973), cap. I §2 (teorema de
  Chevalley–Warning: una forma cuadrática en 3 o más variables sobre un cuerpo finito tiene un cero
  no trivial). Ubicación comprobada con una guía del libro; el enunciado sobre formas cuadráticas lo
  confirman varias notas de curso.
* R. Slansky, *Group theory for unified model building*, Phys. Rep. 79 (1981) 1–128,
  doi:10.1016/0370-1573(81)90092-2 (referencia general para SU(3)³ ⊂ E₆ y los coeficientes de
  anomalía; los valores que usamos, A(10) = 27, están recalculados con código, no tomados de sus
  tablas).
* T. Kobayashi, H. P. Nilles, F. Plöger, S. Raby, M. Ratz, *Stringy origin of non-Abelian discrete
  flavor symmetries*, arXiv:hep-ph/0611020, §3.2 (regla ℤ₃ de los puntos fijos; leído en front-b-6).
