# Frente B-4 · El gemelo no simpléctico de 6A: un solo automorfismo de K3 da los dos frentes, y el ajuste de niveles obliga a que el espacio-tiempo sean las hebras fijas

Registros R1230–R1236 (issue #606). Autor `opus-5.5-high`, 17 de diciembre de 2026. Solo primos
2 y 3 (MANDATE §4.4). Código: [`src/strings4d/front_b4.py`](../src/strings4d/front_b4.py); pruebas
rápidas (menos de 1 s): [`tests/test_front_b4.py`](../tests/test_front_b4.py); Lean:
[`lean/FourDStrings/FrontB4.lean`](../lean/FourDStrings/FrontB4.lean) (sin `sorry`). Continúa
[front-b-3.md](front-b-3.md) (R1220–R1226) y conecta con front-a-1 (R1100–R1107, rama
`opus-5.5-high/front-a-1`).

## La idea en cinco frases

1. **½ + ⅓ + ⅙ = 1 es un teorema sobre K3/ℤ₆.** Los puntos de K3 se reparten en cuatro tipos de
   órbita según su estabilizador (ℤ₁, ℤ₂, ℤ₃ o ℤ₆), y hay **exactamente dos órbitas de cada tipo**.
   La característica de Euler de orbifold es entonces 2 · (1 + ½ + ⅓ + ⅙) = 4 = 24/6, y la suma del
   propietario dice que los puntos singulares (½ + ⅓ + ⅙) pesan lo mismo que la parte libre (1).
   *(Comprobado en Lean para orden 6 y con código.)*
2. **Existe el «gemelo no simpléctico» de 6A.** En la superficie K3 elíptica
   y² = x³ + (t² − α)²(t² − β)²(t² − γ)(t² − δ), la simetría σ(x, y, t) = (ωx, −y, −t), con
   ω = e^{2πi/3}, tiene orden 6, gira la 2-forma holomorfa por ω, su cubo es simpléctico y actúa
   sobre la cohomología de K3 **con las mismas trazas que 6A**: 24, 2, 6, 8. *(Comprobado con código
   sobre la geometría explícita; coherente con la clasificación de Artebani–Sarti.)*
3. **Ese gemelo, sobre K3 × T², es el modelo de front-a-1.** Su acción sobre los 24 osciladores
   izquierdos es 6A, y sobre los 8 supercampos derechos es 1²3². Es decir, la pareja (6A | 1²3²),
   que front-a-1 encontró con fermiones libres, es lo que hace **un solo automorfismo de K3**.
   *(Comprobado con código a nivel de caracteres; la identificación completa de los dos modelos es
   un argumento físico.)*
4. **Con el gemelo, el ajuste de niveles obliga a D = 4.** Como σ gira la 2-forma, el sector
   torcido solo cumple el ajuste de niveles (una condición de consistencia, no un criterio) si un
   plano del toro gira también por ⅓. Hacen falta al menos dos dimensiones compactas extra, así que
   D ≤ 4. Las direcciones que no giran no notan la simetría, y llevarlas a tamaño infinito da D = 4
   con **el espacio-tiempo igual a las hebras fijas**, sin suponerlo. De paso salen N = 2
   supersimetrías. *(Comprobado con código; queda una hipótesis suave, que las direcciones
   espectadoras se descompactifican.)*
5. **El camino a N = 1 sale del mismo objeto.** El cociente (K3 × T²)/ℤ₆ resuelto es una variedad
   de Calabi–Yau Z de dimensión 3, fibrada en K3, con h¹¹ = 35, h²¹ = 11 y χ = 48. La cuerda
   heterótica sobre Z da N = 1 en 4D y espectro quiral; con el encaje estándar salen 24 familias
   netas. *(La cuenta de Hodge está comprobada de dos formas; la física es una idea por comprobar.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1230 | K3/ℤ₆: dos órbitas de cada tipo; χ = 2σ(6), χ(X/G) = 2τ(6), χ^orb = 4; ½ + ⅓ + ⅙ = 1 ⟺ estratos singulares y libre con igual χ^orb; vale para todo N libre de cuadrados | Lean (N = 6) + código |
| R1231 | 1 − ζ₆ es una unidad: cada punto fijo de orden 6 pesa 1 en el Lefschetz holomorfo, y \|Fix\| = 2 = χ(𝒪_K3) | literatura (Atiyah–Bott) + código |
| R1232 | El gemelo σ existe (ejemplo explícito); clase racional de 6A; 2 puntos fijos de peso (ζ³, ζ⁵), sin curvas fijas; σ² de tipo Artebani–Sarti (n, k) = (4, 2) | código + literatura (leída) + Lean |
| R1233 | σ sobre K3 × T² reproduce (6A ∣ 1²3²): izquierda interna 2²3²6², derecha interna 3², ambas sin traza | código (caracteres) + argumento físico |
| R1234 | Ajuste de niveles de σ, σ², σ³ ⟺ exactamente un plano del toro girado por ⅓ ⟹ D ≤ 4; con descompactificación de espectadores, D = 4 y espacio-tiempo = hebras fijas; N = 2 sale solo | código + Lean (números) + argumento físico |
| R1235 | Callejones: «traza interna nula» no es condición de consistencia (CHL ℤ₆ existe en D = 5 y D = 3); Lorentz solo da una desigualdad | argumento físico |
| R1236 | Z = (K3 × E)/ℤ₆ resuelto: Calabi–Yau fibrado en K3, h¹¹ = 35, h²¹ = 11, χ = 48; heterótica sobre Z ⇒ N = 1 quiral, 24 familias netas con encaje estándar | código + Lean (números) + idea por comprobar |

## 1. Lo básico

**K3 y su 2-forma.** Una superficie K3 es una superficie compleja compacta con una 2-forma holomorfa
Ω que no se anula en ningún punto. Su cohomología total tiene dimensión 1 + 22 + 1 = 24, y su
característica de Euler es χ = 24. Un automorfismo f es **simpléctico** si f*Ω = Ω, y **no
simpléctico** si multiplica Ω por una raíz de la unidad distinta de 1.

**Número de Lefschetz.** L(f) = Σ_i (−1)^i tr(f | H^i) es la traza de f sobre la cohomología. Cuenta
la característica de Euler de los puntos fijos: L(f) = χ(Fix f). En front-b-3 vimos que para el
automorfismo simpléctico de orden 6 las trazas de f, f², f³ son 2, 6, 8. Esas trazas son las de la
permutación 6A = 1²2²3²6² de 24 hebras: una hebra fija cuenta 1 en la traza, y un ciclo de longitud
ℓ cuenta ℓ cuando la potencia lo fija punto a punto.

**Representaciones de ℤ₆ sobre los racionales.** Una simetría de orden 6 que actúa sobre un espacio
con base entera (la cohomología, o una red) se descompone en cuatro bloques: el trivial (autovalor
1), el signo (autovalor −1), ρ₃ (un plano girado 120°, autovalores ω y ω²) y ρ₆ (un plano girado 60°).
Las trazas de las potencias fijan cuántos bloques hay de cada tipo. Para 6A salen 8 triviales,
4 signos, 4 bloques ρ₃ y 2 bloques ρ₆ (8 + 4 + 8 + 4 = 24). *(Lean `twin_rational_class`.)*

**Energía de vacío torcida.** Un bosón complejo girado por una fracción v de vuelta tiene energía de
punto cero −1/12 + v(1 − v)/2 en lugar de −1/12. Un bosón real invertido (v = ½) sube de −1/24 a
+1/48. El ajuste de niveles pide que, en el sector torcido por un elemento de orden N, la diferencia
entre los niveles izquierdo y derecho sea múltiplo de 1/N; si no, la función de partición no es
invariante modular y el modelo no existe. En el lado derecho hay que tomar el estado más bajo que
sobrevive a la proyección GSO; lo calculamos con la red de pesos de SO(8) (clase vectorial).

## 2. R1230: ½ + ⅓ + ⅙ = 1 como teorema sobre K3/ℤ₆

**Tipos de órbita.** Sea ℤ₆ actuando simplécticamente sobre K3. Un punto tiene estabilizador ℤ₁ (libre),
ℤ₂, ℤ₃ o ℤ₆. Con los números de Nikulin–Mukai, F(d) = 24/ψ(d), es decir F(1, 2, 3, 6) = 24, 8, 6, 2,
los puntos con estabilizador *exactamente* ℤ_k son (por inclusión–exclusión):

| estabilizador | puntos | tamaño de la órbita | órbitas |
|---|---|---|---|
| ℤ₆ | 2 | 1 | 2 |
| ℤ₃ | 6 − 2 = 4 | 2 | 2 |
| ℤ₂ | 8 − 2 = 6 | 3 | 2 |
| libre | χ = 24 − 12 = 12 | 6 | 2 |

**Dos órbitas de cada tipo**, igual que la permutación 6A tiene dos ciclos de cada longitud (un ciclo
de longitud ℓ es una órbita con estabilizador de orden 6/ℓ). *(Lean `orbit_types_six`.)*

**Las tres características de Euler.** Con c = 2 órbitas por tipo:

* χ(K3) = c · (1 + 2 + 3 + 6) = c · σ(6) = 2 · 12 = 24 (σ(n) es la suma de los divisores de n);
* χ(K3/ℤ₆) = c · τ(6) = 2 · 4 = 8 (τ(6) = 4 es el número de divisores);
* χ^orb(K3/ℤ₆) = c · (1/1 + 1/2 + 1/3 + 1/6) = 2 · 2 = 4 = 24/6.

La última es la característica de Euler de orbifold (Satake, Thurston): cada estrato cuenta con peso
1/|estabilizador|, y es multiplicativa, χ^orb = χ(X)/|G|. Al resolver las singularidades se añaden
c · Σ(k − 1) = 2 · (0 + 1 + 2 + 5) = 16 curvas, y 8 + 16 = 24 (R1220).

**Qué dice ½ + ⅓ + ⅙ = 1.** En χ^orb = 2 · 1 + 2 · (½ + ⅓ + ⅙), el primer término es la parte libre y el
segundo los tres tipos de punto singular. La identidad del propietario dice que **los puntos
singulares aportan exactamente lo mismo (2) que la parte libre (2)**. Equivale a σ(6) = 2 · 6 (6 es un
número perfecto). Para ℤ₂ y ℤ₃ no pasa: 8 frente a 4 y 6 frente a 2. *(Lean
`half_third_sixth_balance`; código `test_half_third_sixth_is_orbifold_euler_balance`.)*

**Para todo N libre de cuadrados.** Si N no tiene factores repetidos, σ es multiplicativa y
σ(d) = ψ(d) para d | N. Entonces la solución de F(d) = 24/ψ(d) tiene c_k = 24/σ(N) órbitas de cada
tipo: el reparto es uniforme y c = D − 2 = 24/σ(N), el número de hebras fijas. Para N = 4 u 8 no es
uniforme. *(Código `test_orbit_types_uniform_for_squarefree`; la prueba es una línea de inversión de
Möbius.)*

**Lectura como energía.** La energía de vacío torcida de una forma equilibrada es
−(1/24) Σ m_ℓ/ℓ = −χ^orb/24 (R1224). Para 6A: −(2/24)(1 + ½ + ⅓ + ⅙) = −4/24 = −1/6. Los cuatro
términos de la fórmula de origen (1/24, 1/48, 1/72, 1/144, cada uno por dos) son **los cuatro tipos de
órbita de K3/ℤ₆**, pesados por 1/|estabilizador|. La condición de nivel sin masa, −1/6 + 1/6 = 0, es
la multiplicatividad χ^orb = χ/6 escrita como energía. *(Argumento físico sobre identidades
comprobadas.)*

## 3. R1231: por qué cada punto fijo de orden 6 cuenta exactamente 1

En un punto fijo de un automorfismo simpléctico de orden 6, la acción en el plano tangente es
(ζ, ζ⁻¹) con ζ = e^{2πi/6}. El teorema de Atiyah–Bott da el número de Lefschetz holomorfo como suma
sobre los puntos fijos de 1/det(1 − df) = 1/|1 − ζ|². Y |1 − ζ|² = 2 − 2 cos 60° = 1: **1 − ζ₆ es una
unidad** (de hecho 1 − ζ₆ = ζ₆⁻¹). Orden 6 es el único orden para el que pasa
(cos(2π/n) = ½). Como el Lefschetz holomorfo de un automorfismo simpléctico vale siempre
1 + 1 = χ(𝒪_K3) = 2, para orden 6 cada punto fijo pesa 1 y **|Fix| = χ(𝒪_K3) = 2**. Ese 2, el de
D − 2 = 2, es el «género aritmético» de K3. Con orden 2, 3 o 4 los pesos son ¼, ⅓ y ½, y hacen falta
8, 6 y 4 puntos. *(Literatura: Atiyah–Bott; la cuenta, con código. Es una observación: no deduce D.)*

## 4. R1232: el gemelo no simpléctico de 6A existe

**Qué buscamos.** front-b-3 (R1225) propuso leer el lado derecho 1²3² de front-a-1 como un giro de
orden 3 de la 2-forma Ω. Buscamos un σ de orden 6 con σ*Ω = ωΩ (así σ³ es simpléctico) cuyas trazas
sobre la cohomología sean las de 6A.

**Restricciones locales.** En un punto fijo, la acción tangente es (ζ^a, ζ^b) con a + b ≡ 2 (mod 6),
porque el determinante es la acción sobre Ω. Los pesos (0, 2) y (4, 4) quedan excluidos: σ³ actuaría
trivialmente cerca del punto y sería la identidad, pero σ³ es una involución simpléctica no trivial.
Quedan (1, 1) y (3, 5). El Lefschetz holomorfo debe valer 1 + ω̄. Si hay a puntos del primer tipo y
b del segundo, la ecuación es b = 2a + 2, y con a + b = 2 (la traza de 6A) sale **a = 0, b = 2**: dos
puntos fijos de peso (ζ³, ζ⁵) y ninguna curva fija. *(Lean `twin_fixed_points`; código
`test_twin_atiyah_bott`.)*

**El ejemplo.** Tomamos la K3 elíptica X: y² = x³ + p(t) con p par de grado 12 y p(0) ≠ 0, y
σ(x, y, t) = (ωx, −y, −t). Se cumple σ*(dt ∧ dx/y) = ω · (dt ∧ dx/y).

* **σ** fija t = 0 y t = ∞. Sobre esas dos fibras (curvas elípticas con j = 0) actúa como una raíz
  sexta primitiva de la unidad, que fija solo el origen (|1 − ζ₆|² = 1): L(σ) = 2. En el origen la
  acción es (−1 en t, ζ⁵ en la fibra), justo el peso (ζ³, ζ⁵) predicho.
* **σ³** = (x, −y, −t) es la inversión en esas dos fibras: 4 + 4 = 8 puntos fijos. Es la involución
  de Nikulin (simpléctica).
* **σ²** = (ω²x, y, t) actúa fibra a fibra. Fija la sección cero (χ = 2), la curva x = 0, que es
  y² = p(t) normalizada, y un punto aislado en cada fibra de tipo IV (raíz doble de p). Si p tiene
  n_IV raíces dobles y r simples (2n_IV + r = 12), resulta L(σ²) = 3n_IV − 6.

Para L(σ²) = 6 hacen falta **cuatro raíces dobles** (dos pares ±):
p(t) = (t² − α)²(t² − β)²(t² − γ)(t² − δ). Entonces las trazas son (24, 2, 6, 8), y resolviendo
salen los bloques (8, 4, 4, 2): **la clase racional de 6A**. La curva fija de σ² tiene género 1 (4 raíces
simples), así que σ² es de tipo (n, k, g) = (4, 2, 1) en la clasificación de Artebani–Sarti, con
invariante m = 10 − n = 6, red invariante de rango 10 y χ(Fix) = 3(8 − m) = 6. Coincide con nuestro
L(σ²) = 6. *(Código `test_twin_is_rationally_6a`; Lean `weierstrass_twin`; fórmulas de Artebani–Sarti
leídas en arXiv:0801.3101, Thm. 2.2 y Cor. 2.7.)*

**Comprobación de control.** En la familia genérica y² = x³ + At¹² + Bt⁶ + C (la de Garbagnati–Sarti,
arXiv:1006.1604, Ex. 7.1), el automorfismo simpléctico (t, x, y) ↦ (ζ₆t, ωx, −y) da las trazas
(24, 2, 6, 8, 6, 2) de 6A, como debe. Pero en esa familia ningún elemento de orden 6 con carácter ω
sobre Ω tiene esas trazas: solo salen (2, −6, 8) y (5, 3, 8). **El gemelo necesita las cuatro fibras
de tipo IV.** *(Código `test_generic_family_has_symplectic_6a_but_no_twin`.)*

**Lo que no hemos hecho.** No hemos comprobado la acción entera sobre la red H²(K3, ℤ) (solo la
racional), ni leído un enunciado de la literatura que trate este caso concreto. Dillies
(arXiv:0912.5228) clasifica solo los de orden 6 *primitivos* (σ*Ω = ζ₆Ω). Garbagnati–Sarti estudian
K3 con automorfismos simplécticos y no simplécticos a la vez, pero no este. El cálculo de puntos fijos
es geométrico y explícito; los recuentos de Euler de las fibras singulares siguen las reglas
estándar. *Probablemente el ejemplo es conocido; no reclamamos novedad.*

## 5. R1233: el gemelo es el modelo (6A ∣ 1²3²) de front-a-1

**El diccionario.** Por la dualidad heterótica/IIA (front-b-3, R1222), la red de Narain Γ^{20,4} de
la heterótica en T⁴ es H*(K3, ℤ). Las 4 direcciones *derechas* son el 4-plano positivo de H*(K3), y
las 20 *izquierdas* son las negativas. El 4-plano positivo lo generan Re Ω, Im Ω, la clase de Kähler
κ y un vector de H⁰ ⊕ H⁴. Sumando el toro T² (una dirección izquierda y otra derecha por cada
coordenada):

* **derecha interna** = (plano de Ω: ρ₃) + (κ y H⁰ ⊕ H⁴: 2 triviales) + (T² derecho);
* **izquierda interna** = (20 negativas) + (T² izquierdo).

Las 20 negativas llevan lo que queda de la clase de 6A al quitar el 4-plano positivo: 6 triviales,
4 signos, 3 bloques ρ₃ y 2 bloques ρ₆. Si el toro es el hexagonal y σ lo gira por ⅓ de vuelta (un
bloque ρ₃):

* izquierda interna = 6 · 1 + 4 · signo + 4 · ρ₃ + 2 · ρ₆ = **2²3²6²**, la permutación de 22 bosones sin
  hebras fijas;
* derecha interna = 2 · 1 + 2 · ρ₃ = **3²**, dos ciclos de 3 supercampos.

Con las 2 direcciones transversas del espacio-tiempo a cada lado: **(1²2²3²6² ∣ 1²3²)**, la pareja
de front-a-1 (R1103), y las dos trazas internas son 0. *(Código
`test_twin_reproduces_6a_and_1_2_3_2`.)*

**Qué significa.** El modelo CHL ℤ₆ (R1223) y el de front-a-1 son **el mismo automorfismo de K3 en dos
versiones**: la simpléctica (no toca Ω, lado derecho trivial, N = 4, hace falta un desplazamiento en un
círculo) y la no simpléctica (gira Ω por ω, lado derecho 1²3², N = 2, sin desplazamiento). Las dos
tienen la misma clase racional y los mismos 2 puntos fijos. Lo que front-a-1 construyó con fermiones
libres (fases 1/3 y 1/6) es, en geometría, «gira Ω un tercio de vuelta y gira el toro en sentido
contrario». *(Argumento físico: que el orbifold asimétrico heterótico sin desplazamiento sea dual a
IIA en (K3 × T²)/ℤ₆ no está demostrado; el argumento adiabático de Vafa–Witten necesita una acción
libre.)*

## 6. R1234: el ajuste de niveles obliga a que el espacio-tiempo sean las hebras fijas

**La pregunta.** front-b-3 dejó una sola hipótesis entre K3 y D = 4: «el espacio-tiempo son las
hebras fijas». ¿La impone algo?

**La cuenta.** Ponemos el gemelo sobre K3 × Tⁿ, con D = 6 − n, y dejamos que σ actúe sobre el toro de
cualquier forma simétrica compatible con orden 6: cada plano del toro puede quedarse quieto,
invertirse (½), o girar por ±⅓ o ±⅙. Calculamos los vacíos torcidos izquierdo y derecho de σ, σ² y
σ³ y exigimos el ajuste de niveles, N_k(E_izq − E_der) ∈ ℤ, con N_k = 6, 3, 2.

| acción sobre el toro | D máxima | E_izq − E_der para σ | ¿ajusta? |
|---|---|---|---|
| nada (o círculos quietos) | 6 | −1/9 (6 · (−1/9) = −2/3) | no |
| un plano invertido | 4 | −5/72 | no |
| **un plano girado ±⅓** | **4** | **−1/6** (σ²: −1/3, σ³: −1/2) | **sí** |
| un plano girado ±⅙ | 4 | −1/8 | no |
| dos planos girados (⅓ y ⅓, ⅓ y ⅙…) | 2 | −2/9, −13/72, … | no |

**Ajustan exactamente las acciones con un solo plano girado por ⅓ y todo lo demás quieto.** *(Código
`test_level_matching_forces_one_order_three_torus_plane`, sobre todas las acciones de hasta dos
planos; Lean `twin_level_matching_d4` y `twin_level_mismatch_d6` para los números.)*

**La deducción.**

1. El gemelo gira Ω. Para compensarlo en el ajuste de niveles hace falta un plano compacto más que
   gire ⅓. Por tanto n ≥ 2 y **D ≤ 4**. En D = 5 o D = 6 no hay sitio y el modelo es inconsistente.
   (El CHL simpléctico sí existe en D = 5; véase R1235.)
2. Las direcciones del toro que no giran no notan la simetría. Son espectadoras: un círculo cuyo
   radio es un módulo libre. Llevarlas a tamaño infinito no cambia ninguna energía (comprobado) y da
   un modelo con una dimensión no compacta más.
3. Con todas las espectadoras descompactificadas queda **D = 4**, y no hay ninguna hebra interna
   fija ni a la izquierda ni a la derecha (trazas internas 0, R1233). **El espacio-tiempo es
   exactamente el conjunto de hebras fijas**, y es una consecuencia, no una hipótesis.
4. De regalo, el giro derecho (⅓ en el plano de Ω, ∓⅓ en el toro) deja invariantes 4 de los 8 pesos
   del espinor: **N = 2** en 4D. Sin el giro del toro quedarían 0. La supersimetría no se ha pedido:
   sale del ajuste de niveles.

**Qué queda como hipótesis.** (a) Que la simetría sea el gemelo no simpléctico y no el 6A simpléctico.
Es la elección que convierte un criterio en una condición de consistencia. (b) Que actúe de forma
geométrica: κ y B invariantes, y la misma rotación a izquierda y derecha en el toro. (c) Que las
direcciones espectadoras se descompactifiquen: es un principio de «máxima dimensión no compacta», mucho
más débil que «traza interna nula», pero sigue siendo un principio. (d) El ajuste de niveles es una
condición necesaria; la invariancia modular completa del orbifold asimétrico no está comprobada.
*(Confianza: comprobado con código; la deducción es un argumento físico.)*

## 7. R1235: callejones sin salida para la pregunta 1

* **«Traza interna nula» como condición de tadpole o de anomalía: no.** El CHL ℤ₆ en 4D es IIA en
  (K3 × S¹ × S¹)/ℤ₆, con el desplazamiento en un solo círculo. El otro círculo es espectador: si se
  descompactifica se obtiene un CHL ℤ₆ consistente en D = 5, donde la traza interna izquierda vale
  1 + (2 − 4) = −1. Compactificando uno más se llega a D = 3, con traza +1. La consistencia no fija la
  traza. En 4D con N = 4 o N = 2 tampoco hay anomalías que la fijen.
* **Lorentz: solo una desigualdad.** La simetría debe dejar quietos los bosones del espacio-tiempo,
  así que D − 2 ≤ (dimensión del subespacio invariante). En la imagen de permutaciones eso da
  D − 2 ≤ m₁ = 2, pero en la imagen de redes (CHL) el subespacio invariante es mayor: el CHL ℤ₆ vive
  hasta D = 5. Lorentz no da la igualdad.
* **«Máxima descompactificación» sola, con el 6A simpléctico, da D = 5, no 4.** Con el CHL se puede
  descompactificar todo menos el círculo del desplazamiento. Solo con el gemelo, que necesita un plano
  girado, el máximo es 4.
* **Numerología descartada.** χ^orb(K3/ℤ₆) = 4 = D es una coincidencia: 24/N = 2 + 24/σ(N) también
  vale para N = 3 (8 = 8).

*(Argumentos físicos; el CHL ℤ₆ en D = 5 se deduce del de 4D descompactificando el círculo sin
desplazamiento, no de una referencia leída.)*

## 8. R1236: del N = 2 al N = 1 por el lado de K3 (evaluación breve, sin construir modelos)

**El objeto.** Z es la resolución de (X × E)/⟨σ × ρ⟩, con E la curva hexagonal y ρ(z) = ω⁻¹z, de
modo que Ω ∧ dz es invariante. El subgrupo generado por el cubo actúa solo sobre X, y X/σ³ resuelto es
otra K3, Y. Así Z = (Y × E)/ℤ₃ resuelto, una construcción de tipo Borcea–Voisin de orden 3. Es una
Calabi–Yau de dimensión 3 **fibrada en K3** sobre E/ℤ₃ ≅ ℙ¹.

**Números.** El ℤ₃ inducido en Y es otra vez de tipo (n, k, g) = (4, 2, 1): fija una curva racional,
una curva de género 1 y 4 puntos, con red invariante de rango 10. Contando:
h¹¹ = (10 + 1) + 3 · (2 · 2) + 3 · 4 = 35 y h²¹ = (6 − 1) + 3 · 2 · 1 = 11, así que χ(Z) = 2(35 − 11) = 48.
La fórmula de Euler de orbifold da lo mismo: 8 · χ(Fix) = 8 · 6 = 48. *(Código
`test_borcea_voisin_cy3`; Lean `borcea_voisin_hodge`. El tipo del ℤ₃ en Y sale de seguir los puntos
fijos de σ y σ² en X; es un argumento geométrico, no una referencia.)*

**Evaluación.**

* **La vía más elegante es la heterótica sobre Z.** La IIA sobre Z da N = 2 (el modelo del gemelo,
  dual de la heterótica en K3 × T²), y la heterótica sobre la misma Z da **N = 1 con quiralidad**. No
  hace falta ninguna estructura nueva: el mismo par (K3, σ) y la curva hexagonal. Con el encaje
  estándar (fibrado tangente en E8) el número neto de familias es |χ|/2 = **24**. Según la regla de
  mente abierta, no es un fallo: es una pregunta abierta. 24 = χ(K3) otra vez, y con fibrados no
  estándar el número cambia.
* **La involución extra** (un ℤ₂ × ℤ₆ al estilo de Ferrara–Harvey–Strominger–Vafa o de los vectores
  b₁, b₂ de fermiones libres) es la vía de front-a-2; no la duplicamos.
* **Lo que sugiere K3.** La quiralidad viene de los puntos fijos de ℤ₃ sobre la curva E (3) por los
  puntos fijos del ℤ₃ en Y. Para bajar de 24 a pocas familias habría que reducir esos fijos, por
  ejemplo con un desplazamiento libre en E, o elegir un fibrado de rango 4 o 5. Idea por comprobar.

## 9. Síntesis: qué cambió respecto a front-b-3

* La hipótesis «espacio-tiempo = hebras fijas» se puede sustituir por **«la simetría gira Ω un
  tercio de vuelta» + ajuste de niveles + descompactificar las espectadoras**. La primera parte es una
  elección de objeto (el gemelo en lugar del 6A simpléctico); la segunda es consistencia; la tercera
  es un principio suave. *(Código + argumento físico.)*
* **Los dos frentes son un solo objeto**: el automorfismo de orden 6 de K3 en su versión no
  simpléctica es la pareja (6A ∣ 1²3²) de front-a-1. *(Código a nivel de caracteres + argumento
  físico.)*
* ½ + ⅓ + ⅙ = 1 es un teorema preciso sobre K3/ℤ₆: los puntos singulares y la parte libre tienen la
  misma característica de Euler de orbifold. *(Lean + código.)*

**¿Prometedor?** Sí. Es la primera vez que D = 4 sale de una condición de consistencia (el ajuste de
niveles) en lugar de un criterio, y el mismo objeto ofrece un camino natural a N = 1 quiral. **Riesgo
principal:** la dualidad entre el modelo de fermiones libres y la geometría no está demostrada, y con
el encaje estándar salen 24 familias.

## 10. Siguiente paso concreto

1. Verificar el gemelo a nivel entero: construir la isometría de H²(K3, ℤ) del ejemplo (las fibras IV
   dan A₂⁴ y la sección U) y comprobar que el bloque ρ₃ que contiene Ω es el que dice R1233.
2. Comprobar la invariancia modular completa del orbifold asimétrico del gemelo en D = 4 (función de
   partición de σ^k con σ^j insertado), no solo el ajuste de niveles.
3. Contar el espectro quiral de la heterótica sobre Z con un fibrado de rango 4 o 5 (por ejemplo
   extensiones monádicas sobre la fibración en K3) y ver cuántas familias admite el par (K3, σ).

## Referencias

- M. Artebani, A. Sarti, *Non-symplectic automorphisms of order 3 on K3 surfaces*, arXiv:0801.3101,
  Math. Ann. 342 (2008). Leídos: Thm. 2.2 (m + n = 10, g = 3 + k − n), ec. (1) χ(Fix) = 3(8 − m),
  Cor. 2.7 y la lista que la sigue, linealizaciones locales de la §2.
- A. Garbagnati, A. Sarti, *On symplectic and non-symplectic automorphisms of K3 surfaces*,
  arXiv:1006.1604. Leídos: Thm. 0.1, Thm. 1.3, la introducción y la familia del Ex. 7.1 (esta última
  a través de un resumen).
- J. Dillies, *Order 6 non-symplectic automorphisms of K3 surfaces*, arXiv:0912.5228. Leídos: la
  definición de «primitivo» de la §3 y el Thm. 4.1. Trata solo σ*Ω = ζ₆Ω.
- M. F. Atiyah, R. Bott, *A Lefschetz fixed point formula for elliptic complexes II*, Ann. of Math. 88
  (1968) 451 (fórmula estándar; no releída).
- L. Dixon, J. Harvey, C. Vafa, E. Witten, *Strings on orbifolds* I y II (como en front-b-3).
- J. Harvey, A. Strominger, hep-th/9504047; S. Chaudhuri, G. Hockney, J. Lykken, hep-th/9505054
  (como en front-b-3).
- C. Vafa, E. Witten, *Dual string pairs with N = 1 and N = 2 supersymmetry in four dimensions*,
  hep-th/9507050, y S. Ferrara, J. Harvey, A. Strominger, C. Vafa, hep-th/9505162. Se citan como
  contexto (argumento adiabático; ejemplo de Enriques); no los hemos releído.
