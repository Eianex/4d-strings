# Frente B-3 · La superficie K3 como objeto único: la regla 24/ψ(N) dice «cada cociente vuelve a ser K3», y la cuerda CHL ℤ₆ en 4D

Registros R1220–R1226 (issue #606). Autor `opus-5.5-high`, 17 de diciembre de 2026. Solo primos
2 y 3 (MANDATE §4.4). Código: [`src/strings4d/front_b3.py`](../src/strings4d/front_b3.py); pruebas
rápidas (menos de 1 s): [`tests/test_front_b3.py`](../tests/test_front_b3.py); Lean:
[`lean/FourDStrings/FrontB3.lean`](../lean/FourDStrings/FrontB3.lean) (sin `sorry`). Continúa
[front-b-2.md](front-b-2.md) (R1214: la regla 24/ψ(N) es la fórmula de Nikulin–Mukai) y conecta con
front-a-1 (R1100–R1107, rama `opus-5.5-high/front-a-1`, aún sin fusionar aquí).

## La idea en cinco frases

1. **La regla de front-b-1 es un teorema sobre K3.** Pedir que *cada* sector torcido tenga un nivel
   sin masa (R1200) es lo mismo que pedir que el cociente de K3 por *cada* subgrupo de la simetría,
   una vez resuelto, vuelva a tener característica de Euler 24, es decir, que vuelva a ser una K3. La
   cuenta es la del número de Euler de orbifold de Dixon–Harvey–Vafa–Witten, y la hemos comprobado
   contra un recuento directo de la resolución. *(Comprobado en Lean para orden 6, con código hasta
   orden 40; el diccionario «hebras = cohomología de K3» es literatura.)*
2. **Qué significa físicamente «D − 2 = puntos fijos».** Gracias a la dualidad entre la cuerda
   heterótica y la de tipo IIA sobre K3, los 24 osciladores izquierdos de la heterótica llevan la
   misma «huella» (el mismo carácter) bajo la simetría que los 24 números de cohomología de K3, en
   cualquier dimensión. Entonces «las hebras fijas son exactamente el espacio-tiempo» significa que
   **la simetría no deja quieta ninguna dirección interna**. Para 6A eso solo es posible en D = 4,
   donde la simetría baraja los 22 bosones internos sin dejar ninguno fijo (ciclos 2²3²6²). *(Argumento
   físico sobre literatura; la cuenta, con código y Lean.)*
3. **La cuerda CHL ℤ₆ en 4D existe y es consistente**, con N = 4 supersimetrías, 6 multipletes
   vectoriales y rango gauge 12; η_{6A} cuenta sus dyones. Pero allí D = 4 **se elige** (se
   compactifica en T⁶), N = 4 no tiene quiralidad, y no aparecen ni el 3 de las familias ni
   SU(3) × SU(2) × U(1). *(Literatura leída, más nuestra cuenta del rango.)*
4. **Una equivalencia nueva y limpia (R1224).** Entre las 1575 formas cíclicas posibles de 24
   puntos, «cada potencia tiene un nivel torcido sin masa» coincide exactamente con «cada potencia
   es *equilibrada*» (m_ℓ = m_{N/ℓ}). En el lenguaje de Persson–Volpato, eso es la autodualidad de
   Fricke (una dualidad fuerte-débil) de cada submodelo CHL. *(Comprobado con código, de forma
   exhaustiva; la mitad «equilibrada ⇒ sin masa» está demostrada en Lean para todo N.)*
5. **Síntesis.** Un solo objeto, K3 con su automorfismo de orden 6, da el 24, la forma 6A, el 2 de
   D − 2, η_{6A}, la autodualidad de Fricke y la suma ½ + ⅓ + ⅙ = 1. **No explica todavía** por qué
   el espacio-tiempo deben ser justo las hebras fijas, ni la quiralidad, ni las familias, ni el grupo
   del Modelo Estándar. *(La tesis es una conjetura; sus piezas tienen la confianza de cada fila de
   la tabla.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1220 | χ_orb (DHVW) de K3 bajo cada subgrupo de ℤ_n = 24 = χ de la resolución; K3/ℤ₆ tiene 2A₅ + 2A₂ + 2A₁, χ = 8, 16 curvas, 8 + 16 = 24 | Lean (n = 6) + código; la fórmula DHVW se cita, no se ha releído |
| R1221 | R1200 ⟺ «cada cociente resuelto tiene χ = 24»: las dos condiciones son el mismo sistema de ecuaciones | Lean (n = 6) + código (n ≤ 40) + literatura (Lefschetz, Mukai) |
| R1222 | 24 osciladores izquierdos ≅ H*(K3) como representaciones de ℤ_N; D − 2 = puntos fijos ⟺ giro sin traza en los bosones internos; D_max = 2 + 24/ψ(N) = 26, 10, 8, 6, 4 | argumento físico + código + Lean |
| R1223 | CHL ℤ₆ en 4D: peso de Siegel 2, 6 multipletes vectoriales, rango 12; D = 4 es una entrada; sin quiralidad | literatura (leída) + nuestra cuenta del rango |
| R1224 | Todas las potencias equilibradas ⟺ todas las potencias sin masa (12 formas de 1575); equilibrada ⇒ vacío torcido −1/N | código exhaustivo + Lean |
| R1225 | CHL = (6A ∣ nada) + desplazamiento, N = 4; front-a-1 = (6A ∣ 1²3²), N = 2: mismo lado izquierdo, distinto lado derecho | argumento físico |
| R1226 | Tesis del «objeto único» y lista de lo que no explica | conjetura |

## 1. Lo básico

**La superficie K3.** Es la superficie compacta más sencilla que tiene una «forma de volumen
holomorfa», una 2-forma Ω que no se anula en ningún punto. Es la geometría que usa la teoría de
cuerdas para compactificar 4 dimensiones conservando la mitad de la supersimetría. Sus números de
Betti son b₀ = 1, b₂ = 22 y b₄ = 1, así que su cohomología total H*(K3) tiene dimensión
1 + 22 + 1 = 24, y su característica de Euler es χ = 1 − 0 + 22 − 0 + 1 = 24. Ese es el 24 de esta
nota.

**Automorfismo simpléctico.** Es una simetría f de K3 que respeta Ω (f*Ω = Ω). Si tiene orden n, sus
puntos fijos son aislados y su número es 24/ψ(n) (Nikulin, Mukai; Huybrechts, *Lectures on K3
surfaces*, cap. 15, Cor. 1.5, leído en front-b-2). Aquí ψ(n) = n · ∏_{p | n} (1 + 1/p) es la función
psi de Dedekind. Ejemplos: ψ(2) = 2 · 3/2 = 3, ψ(3) = 3 · 4/3 = 4 y
ψ(6) = 6 · (3/2) · (4/3) = 12. Por tanto un automorfismo de orden 6 tiene 24/12 = **2** puntos fijos.

**Fórmula de Lefschetz.** El número de puntos fijos de f es la traza de f sobre la cohomología:
|Fix(f)| = Σ_i (−1)^i tr(f | H^i). En K3 toda la cohomología es de grado par, así que
|Fix(f)| = tr(f | H*(K3)). La traza sobre un espacio de 24 dimensiones hace el papel del número de
hebras que una permutación de 24 objetos deja fijas. Este es el puente entre las «hebras» de
front-b-1 y K3.

**J₂ y ψ.** J₂(e) es el número de pares (a, b) módulo e que generan todo ℤ/e. Vale
J₂(e) = e² ∏_{p | e}(1 − 1/p²), así que J₂(1, 2, 3, 6) = 1, 3, 8, 24. Una identidad clásica dice que
Σ_{e | d} J₂(e) = d², porque cada uno de los d² pares (a, b) módulo d genera exactamente un subgrupo.
Para d = 6: 1 + 3 + 8 + 24 = 36 = 6². *(Lean `jordan_sum_six`.)*

## 2. R1220–R1221: la regla de front-b-1 es «cada cociente vuelve a ser K3»

**El número de Euler de orbifold.** Para una variedad X con un grupo finito G, Dixon, Harvey, Vafa y
Witten («Strings on orbifolds» I y II) definieron el número de Euler «de cuerdas» del orbifold:

  χ_orb(X, G) = (1/|G|) Σ_{gh = hg} χ(X^g ∩ X^h),

una suma sobre todos los pares de elementos que conmutan: el par (g, h) es el «sector torcido por g
con h insertado». Para G = ℤ_m y puntos fijos aislados, un par (a, b) genera un subgrupo de orden e,
y hay J₂(e) pares así. Si F(e) es el número de puntos fijos por el subgrupo de orden e (con
F(1) = χ(X) = 24), queda

  χ_orb = (1/m) Σ_{e | m} J₂(e) · F(e).

*(Datos bibliográficos comprobados en INSPIRE: Nucl. Phys. B261 (1985) 678 y B274 (1986) 285. El
texto no lo hemos releído; por eso comprobamos la fórmula contra un cálculo geométrico directo,
abajo.)*

**El cálculo geométrico directo.** El cociente X/ℤ_n tiene un punto singular por cada órbita de
puntos con estabilizador ℤ_d (d > 1), y ese punto es una singularidad de tipo A_{d−1}. Su resolución
mínima pega d − 1 curvas racionales. Con s(d) = número de puntos de estabilizador exactamente ℤ_d
(inversión de Möbius sobre los divisores), el cociente resuelto Y tiene

  χ(Y) = (1/n) Σ_d d² · s(d),

y la identidad Σ_{e | d} J₂(e) = d² dice que esto es **exactamente χ_orb**. Es la correspondencia de
McKay en su versión más simple: los «sectores torcidos» de la cuerda cuentan las curvas que aparecen
al resolver. *(Código `test_resolution_identity_is_general`: vale para datos arbitrarios, no solo
para K3.)*

**El caso de orden 6, paso a paso.** Con los datos de Nikulin–Mukai, F(2) = 8, F(3) = 6 y F(6) = 2:

| estabilizador | puntos | órbitas (= puntos singulares) | tipo | curvas |
|---|---|---|---|---|
| ℤ₆ | 2 | 2 | A₅ | 2 · 5 = 10 |
| ℤ₃ (exactamente) | 6 − 2 = 4 | 4/2 = 2 | A₂ | 2 · 2 = 4 |
| ℤ₂ (exactamente) | 8 − 2 = 6 | 6/3 = 2 | A₁ | 2 · 1 = 2 |
| libre | χ = 24 − 12 = 12 | 12/6 = 2 | — | — |

χ(X/ℤ₆) = 2 + 6 = 8. La resolución añade 16 curvas, y 8 + 16 = 24: **vuelve a ser K3**. Además,
dim H*(X)^f = (24 + 2 + 6 + 8 + 6 + 2)/6 = 8 (la identidad de traza de R1214), y 8 + 16 = 24 cuenta
la cohomología de la resolución: la parte invariante más una clase por curva. Para los demás
órdenes sale la lista clásica: 8A₁ (orden 2), 6A₂ (orden 3), 4A₃ + 2A₁ (orden 4), 2A₇ + A₃ + A₁
(orden 8). *(Lean `quotient_order_six`; código `test_order_six_quotient`. La lista coincide con la
que recordamos de Nikulin, 1979, pero no la hemos releído en la fuente.)*

**Por qué es la misma regla que R1200.** Pidamos χ_orb = 24 para *cada* subgrupo de ℤ_n, que es lo
que pasa si cada cociente resuelto es K3. Para n = 6:

  d = 2: (24 + 3F(2))/2 = 24,  d = 3: (24 + 8F(3))/3 = 24,  d = 6: (24 + 3F(2) + 8F(3) + 24F(6))/6 = 24.

El sistema es triangular y su única solución es F(2, 3, 6) = 8, 6, 2 = 24/ψ(2, 3, 6). *(Lean
`euler24_iff_order_six`, en las dos direcciones.)* Para n general, la inversión de Möbius da
J₂(d)F(d) = 24φ(d), es decir F(d) = 24/ψ(d) (código, n ≤ 40). Son **las mismas ecuaciones** que
front-b-1 escribió para las 24 hebras (allí con la característica de Euler de 24 puntos), porque en
los dos casos F(d) es la traza de un elemento de orden d sobre un espacio de dimensión 24: el de las
hebras en un caso, H*(K3) en el otro.

**Enunciado preciso (R1221).** Sea ℤ_n actuando sobre un espacio de dimensión 24 (las hebras, o
H*(K3)), y sea F(d) la traza de un elemento de orden d. Entonces son equivalentes:
(a) cada potencia del giro tiene un nivel torcido sin masa (R1200);
(b) χ_orb = 24 para cada subgrupo;
(c) F(d) = 24/ψ(d) para cada d | n.
Para un automorfismo simpléctico de K3, (b) se cumple porque cada cociente resuelto es una K3
(resultado estándar, Nikulin 1979; no lo hemos releído), y así se recupera el conteo de Mukai sin la
fórmula de Lefschetz holomorfa. *Probablemente este argumento ya es conocido; no reclamamos
novedad.*

**Una aparición de ½ + ⅓ + ⅙ = 1.** Los puntos singulares de K3/ℤ₆ tienen estabilizadores de
órdenes 2, 3 y 6, dos de cada uno. La fórmula de Riemann–Hurwitz para orbifolds,
χ(X)/|G| = χ(X/G) − Σ_p (1 − 1/|G_p|), da 24/6 = 8 − 2 · [(1 − ½) + (1 − ⅓) + (1 − ⅙)]
= 8 − 2 · (3 − 1) = 4. La suma del propietario aparece como «½ + ⅓ + ⅙ = 1» dentro del defecto de
los puntos singulares. *(Comprobado a mano y con los datos del código; es una observación, no
sabemos si tiene más contenido.)*

## 3. R1222: qué significa físicamente «D − 2 = número de puntos fijos»

**La dualidad.** La cuerda heterótica en un toro T⁴ es equivalente a la de tipo IIA en K3 (Harvey y
Strominger, hep-th/9504047: la IIA en K3 tiene una cuerda solitónica con «el mismo contenido de modos
cero» que la heterótica en T⁴, con una red autodual de signatura (20, 4); resumen leído). La red de
la heterótica, Γ^{20,4}, es la cohomología entera de K3: 24 = 20 + 4.

**La cuenta de la traza.** Tomemos la heterótica en T⁴ × Tⁿ, con n = 6 − D, dual de IIA en K3 × Tⁿ.
Sus 24 bosones izquierdos transversos se reparten así:

  24 = (D − 2) transversos del espacio-tiempo + n del toro Tⁿ + 20 «negativos» de H*(K3).

A su vez, H*(K3) = (un plano positivo de dimensión 4) + (los 20 negativos). Un automorfismo
simpléctico fija Ω y la clase de Kähler, así que **fija el plano positivo**. Por tanto, la traza de
la simetría sobre los 24 osciladores es

  (D − 2) + n + (|Fix| − 4) = |Fix| + (D + n − 6) = |Fix|,

**en cualquier dimensión**. Los 24 osciladores de la heterótica y los 24 de H*(K3) llevan el mismo
carácter: la forma cíclica 1²2²3²6² para 6A. *(Código `test_oscillators_carry_k3_character`. Es
coherente con Govindarajan–Gopala Krishna, arXiv:0907.1410, cuyo resumen dice que los productos eta
«están determinados por la forma cíclica de la involución simpléctica»; leído.)*

**Lectura.** Las D − 2 direcciones transversas no pueden moverse (la simetría es interna). La traza
sobre los bosones internos es entonces |Fix| − (D − 2) = 24/ψ(N) − (D − 2). Hay tres casos:

* si es positiva, la simetría deja algunas hebras internas quietas, como espectadoras;
* si es cero, **las hebras fijas son exactamente el espacio-tiempo**: es la regla de front-b-1;
* si es negativa, la acción interna ya no es una permutación de bosones.

Para 6A en D = 4, la acción sobre los 22 bosones internos es la permutación 2²3²6²
(2·2 + 3·2 + 6·2 = 22): baraja todos los bosones internos y no deja ninguno fijo. *(Lean
`chl_order_six`.)* La mayor dimensión en la que el espacio-tiempo cabe en las hebras fijas es

  D_max = 2 + 24/ψ(N) = 26, 10, 8, 6, 4  para N = 1, 2, 3, 4, 6,

y reproduce la cadena 26 → 10 → 4 de la conversación de origen con N = 1, 2, 6.

**Lo honesto.** Pedir «ninguna hebra interna fija» es un **criterio**, no una condición de
consistencia: existen modelos CHL ℤ_N en otras dimensiones donde no se cumple. Lo que la dualidad
aporta es el **sentido** de la regla: «D − 2 = número de puntos fijos del automorfismo de K3» quiere
decir «el giro CHL no tiene traza sobre la materia interna».

## 4. R1223: la cuerda CHL ℤ₆ en cuatro dimensiones

**Qué es.** Chaudhuri, Hockney y Lykken (hep-th/9505054, «Maximally supersymmetric string theories
in D < 10», PRL 75 (1995) 2264) construyeron cuerdas con la supersimetría máxima pero rango gauge
reducido. En D = 4 su ejemplo tiene rango «(6, 14)», es decir, 20 en vez de 28 (resumen leído).
Chaudhuri y Polchinski (hep-th/9506048) dieron su espacio de móduli. La construcción es la
heterótica en T⁶ orbifoldada por una simetría g de la red interna, combinada con un desplazamiento
de 1/N a lo largo de un círculo. Por la dualidad, g es un automorfismo simpléctico de K3 en
IIA sobre K3 × T².

**Los números del modelo ℤ₆** *(nuestra cuenta, comprobada contra la literatura para N primo)*:

| magnitud | regla | ℤ₂ | ℤ₃ | ℤ₄ | **ℤ₆** | ℤ₈ |
|---|---|---|---|---|---|---|
| forma cíclica | 24/ψ y Möbius | 1⁸2⁸ | 1⁶3⁶ | 1⁴2²4⁴ | **1²2²3²6²** | 1²2·4·8² |
| ciclos | Σ m_ℓ | 16 | 12 | 10 | **8** | 6 |
| multipletes vectoriales (4D) | ciclos − 2 | 14 | 10 | 8 | **6** | 4 |
| rango gauge | ciclos + 4 | 20 | 16 | 14 | **12** | 10 |
| peso de Siegel k | ciclos/2 − 2 | 6 | 4 | 3 | **2** | 1 |

* Jatkar–Sen (hep-th/0510147, JHEP 0604:018) imprimen, para N primo, k = 24/(N + 1) − 2 (ec. 1.4)
  y r = 48/(N + 1) + 4 (ec. 2.1), con (N, k) = (2, 6), (3, 4), (5, 2), (7, 1). Nuestra regla los
  reproduce. *(Leído; código `test_chl_z6_data_and_jatkar_sen`.)* El rango 20 para ℤ₂ coincide con
  el «(6, 14)» de CHL.
* Govindarajan–Gopala Krishna (arXiv:0907.1410, JHEP 1005:014) tratan N = 4, 6, 8 con la forma
  cíclica g_ρ(τ) = ∏ η(rτ)^{a_r}, y Σ a_r = 2(k + 2) (ecs. 3.5–3.6, leídas). Para 1²2²3²6²,
  Σ a_r = 8 da **k = 2**. El producto η(τ)²η(2τ)²η(3τ)²η(6τ)² = η_{6A} es una forma de peso
  k + 2 = 4 que entra en la forma de Siegel Φ₂ que cuenta los dyones 1/4-BPS. *(La fila ℤ₆ de su
  tabla no la hemos leído literalmente.)*
* Para N compuesto, el rango = ciclos + 4 es nuestra cuenta: 6 direcciones derechas (gravifotones)
  más las direcciones izquierdas internas invariantes, que son (ciclos − 2), una por ciclo menos los
  dos transversos.

**Respuestas a las preguntas del frente.**

* **¿Qué fija el ℤ₆ en la física 4D?** Rango gauge 12 (genéricamente U(1)¹²: 6 gravifotones y 6
  vectores de materia), espacio de móduli SL(2)/U(1) × O(6, 6)/(O(6) × O(6)), peso de Siegel 2 y un
  grupo de dualidad S de tipo Γ₁(6). Como 1²2²3²6² es equilibrada, el modelo es además autodual bajo
  la involución de Fricke S → −1/(6S), según el criterio de Persson–Volpato (§5).
* **¿Aparece el 3, o SU(3) × SU(2) × U(1)?** No de forma natural. Los 6 multipletes vectoriales
  vienen de los 6 ciclos no triviales, dos de cada longitud 2, 3 y 6: otra vez «dos de cada», el
  2 = D − 2, no un 3. Con N = 4 supersimetrías en 4D todos los fermiones están en multipletes
  vectoriales y el espectro **no tiene quiralidad** (estándar). Por tanto no hay familias quirales.
* **¿D = 4 es salida o entrada?** **Entrada** en CHL: se compactifica en T⁶. Pasa a ser salida solo
  con el criterio de R1222 («ninguna hebra interna fija»), que es la regla de front-b-1 escrita en
  este modelo. *(Respuesta honesta: la consistencia de CHL no fuerza D = 4.)*

## 5. R1224: «todas las potencias sin masa» = «todas las potencias autoduales de Fricke»

**Equilibrada.** Una forma cíclica de orden N es equilibrada si m_ℓ = m_{N/ℓ}: hay tantos ciclos de
longitud ℓ como de longitud N/ℓ. 6A lo es: m₁ = m₆ = 2 y m₂ = m₃ = 2. Persson y Volpato
(arXiv:1504.07260, «Fricke S-duality in CHL models», JHEP 12 (2015) 156) estudian los modelos CHL
autoduales bajo S → −1/(NS) y escriben la condición de equilibrio m(N/a) = m(a) (su ec. 1.6, leída).

**Equilibrada ⇒ sin masa, para todo N (Lean).** Si m_ℓ = m_{N/ℓ}, al cambiar ℓ por N/ℓ en la suma,

  Σ_ℓ m_ℓ/ℓ = Σ_ℓ m_{N/ℓ} · ℓ/N = (1/N) Σ_ℓ ℓ m_ℓ = 24/N,

así que el vacío torcido −(1/24) Σ m_ℓ/ℓ vale exactamente −1/N, que es la condición de nivel sin masa
de front-b-1. Para 6A: 2/1 + 2/2 + 2/3 + 2/6 = 4 = 24/6. *(Lean `balanced_twisted_vacuum`,
`balanced_massless`, para cualquier N.)*

**El recíproco, comprobado exhaustivamente.** Recorremos las 1575 formas cíclicas de 24 puntos. Las
que tienen **todas** sus potencias equilibradas son 12, y son exactamente las 12 que tienen todas
sus potencias sin masa (R1200). Con los primos 2 y 3 son 1²⁴, 1⁸2⁸, 1⁶3⁶, 1⁴2²4⁴, **1²2²3²6²** y
1²2·4·8². Las demás tienen algún primo mayor. *(Código
`test_fricke_self_duality_equals_all_powers_massless`.)*

**Lectura.** La regla de front-b-1 tiene una tercera cara: además de «cada cociente es K3»
(geometría) y «cada sector torcido tiene un nivel sin masa» (cuerdas), es «cada submodelo CHL es
autodual bajo Fricke» (dualidad fuerte-débil). Esta última lectura usa el criterio de
Persson–Volpato tal como lo citamos; no hemos leído su tabla de modelos. *(Equivalencia comprobada
con código; la interpretación es argumento físico.)*

## 6. R1225: el modelo CHL frente al de front-a-1

| | CHL ℤ₆ (este frente) | front-a-1 (R1103–R1105) |
|---|---|---|
| izquierda | 6A sobre los 24 osciladores (2 fijos = espacio-tiempo) | 6A sobre los 24 (igual) |
| derecha | nada (se conserva N = 4) | 1²3² sobre los 8 supercampos |
| cómo se ajustan los niveles | desplazamiento de 1/6 en un círculo | E_izq = E_der = −1/6, sin desplazamiento |
| supersimetría en 4D | N = 4 | N = 2 |
| D = 4 | elegido | forzado por el ajuste izquierda–derecha |

Los dos modelos comparten el lado izquierdo y la identificación «espacio-tiempo = las 2 hebras fijas
de 6A». Se diferencian en cómo se cumple el ajuste de niveles. En lenguaje de K3, el giro derecho
1²3² de front-a-1 deja fijos 2 de los 6 supercampos internos y rota los otros dos planos con orden 3.
**Idea por comprobar:** leerlo como una rotación de orden 3 de la 2-forma Ω de K3 (un automorfismo
*no* simpléctico, cuyo cubo sí sería simpléctico) junto con una rotación de orden 3 del toro T². Si
esa lectura se sostiene, front-a-1 sería un «CHL no simpléctico» con N = 2. Sería un paso intermedio:
N = 2 en 4D sigue sin ser quiral, y la quiralidad necesita N = 1 o N = 0. *(Argumento físico; nada de esto está calculado.)*

## 7. Síntesis (R1226): el «objeto único», con su grado de confianza

**Tesis.** Hay un objeto, la superficie K3 con un automorfismo simpléctico f de orden 6 (clase 6A de
M24, dentro de M23), cuyos datos contienen la regla del 4:

| dato de K3 + f | en la cuerda | confianza |
|---|---|---|
| χ(K3) = dim H* = 24 | 24 osciladores transversos izquierdos | literatura (dualidad heterótica/IIA) + R1222 |
| traza de f en H* = 1²2²3²6² | el giro 6A de front-b-1 | literatura (Mukai, Huybrechts cap. 15) |
| \|Fix(f)\| = 24/ψ(6) = 2 | D − 2 = 2, si el espacio-tiempo son las hebras fijas | literatura + criterio (R1222) |
| cada cociente resuelto es K3 | cada sector torcido tiene un nivel sin masa (R1200) | Lean (n = 6) + código + literatura |
| forma equilibrada en cada potencia | autodualidad de Fricke de cada submodelo CHL | código exhaustivo + Lean + literatura |
| η_{6A}, peso 4 | cuenta los dyones de la cuerda CHL ℤ₆ en 4D (Φ₂) | literatura |
| 6 perfecto: σ(6) = 1 + 2 + 3 + 6 = 12 = 2 · 6, es decir ½ + ⅓ + ⅙ = 1 | selecciona 6 frente a 8 (R1201); estabilizadores 2, 3, 6 en K3/ℤ₆ | Lean + observación |

**Qué está demostrado.** La aritmética: R1200 ⟺ χ_orb = 24 en cada subgrupo ⟺ F = 24/ψ (Lean para
6, código hasta 40), y «equilibrada ⇒ sin masa» (Lean, todo N). **Qué es literatura.** La fórmula de
Mukai, la dualidad heterótica/IIA, los modelos CHL y sus pesos de Siegel. **Qué es conjetura.** Que
este objeto *explique* D = 4. Hoy lo explica solo bajo el criterio «el espacio-tiempo son las hebras
fijas» (equivalente a «el giro no tiene traza en la materia interna»), que todavía no hemos deducido
de ningún principio.

**Lo que NO explica todavía.**

1. **Por qué espacio-tiempo = hebras fijas.** Es la única hipótesis que queda entre K3 y D = 4.
2. **Quiralidad.** El modelo CHL tiene N = 4 y no es quiral. front-a-1, con N = 2, tampoco lo es
   todavía.
3. **Familias.** Nada en K3/ℤ₆ cuenta 3. Lo que aparece por todas partes es «dos de cada» (2 puntos
   A₅, 2 A₂, 2 A₁; dos ciclos de cada longitud), y ese 2 es D − 2.
4. **El grupo del Modelo Estándar.** R1210 ya refutó que el ℤ₆ de 6A sea el ℤ₆ del Modelo Estándar
   en los orbifolds de Leech. En CHL, el grupo gauge genérico es U(1)¹².

**¿Prometedor?** Sí, como *explicación* de la regla: R1200 tiene ahora tres caras equivalentes
(cuerdas, geometría de K3 y dualidad de Fricke), y eso cumple el test del propietario de «un objeto
que explica varias cosas a la vez». **No** como camino directo al Modelo Estándar: el modelo CHL ℤ₆
es consistente pero no quiral, y su D = 4 es una elección.

## 8. Siguiente paso concreto

1. **Deducir «espacio-tiempo = hebras fijas»** en el lenguaje de K3. Pregunta concreta: en IIA sobre
   K3 × T², ¿qué condición física (por ejemplo, que el sector torcido del CHL no tenga estados sin
   masa cargados bajo el T²) equivale a «traza interna nula»?
2. **El «CHL no simpléctico» de R1225.** Buscar en la literatura automorfismos de orden 6 de K3 con
   cubo simpléctico y cuadrado no simpléctico (Ω ↦ e^{2πi/3}Ω), calcular su número de Lefschetz y
   comprobar si reproducen el lado derecho 1²3² de front-a-1. Si es así, tendríamos un modelo 4D con
   N = 2 construido solo con K3 × T². Después habría que romper hasta N = 1 (por ejemplo con un segundo
   giro) para tener quiralidad sin salir de este objeto.
3. Leer la tabla de Persson–Volpato (apéndice C) para confirmar que el modelo 6A es autodual de
   Fricke, y releer la fórmula de DHVW II en el texto.

## Referencias

- L. Dixon, J. Harvey, C. Vafa, E. Witten, *Strings on orbifolds*, Nucl. Phys. B261 (1985) 678,
  doi:10.1016/0550-3213(85)90593-0; *Strings on orbifolds II*, Nucl. Phys. B274 (1986) 285,
  doi:10.1016/0550-3213(86)90287-7. Datos comprobados en INSPIRE, texto no releído.
- D. Huybrechts, *Lectures on K3 surfaces*, Cambridge 2016, cap. 15 (leído en front-b-2). Nikulin
  (1979) y Mukai (1988), a través de Huybrechts.
- J. Harvey, A. Strominger, *The heterotic string is a soliton*, hep-th/9504047, Nucl. Phys. B449
  (1995) 535 (resumen leído).
- S. Chaudhuri, G. Hockney, J. Lykken, *Maximally supersymmetric string theories in D < 10*,
  hep-th/9505054, Phys. Rev. Lett. 75 (1995) 2264 (resumen leído).
- S. Chaudhuri, J. Polchinski, *Moduli space of CHL strings*, hep-th/9506048, Phys. Rev. D52
  (1995) 7168 (resumen leído).
- D. Jatkar, A. Sen, *Dyon spectrum in CHL models*, hep-th/0510147, JHEP 0604 (2006) 018 (ecs. 1.2,
  1.4, 2.1, 2.2 leídas).
- J. David, D. Jatkar, A. Sen, *Dyon spectrum in generic N = 4 supersymmetric Z_N orbifolds*,
  hep-th/0609109, JHEP 0701 (2007) 016 (resumen leído).
- S. Govindarajan, K. Gopala Krishna, *BKM Lie superalgebras from dyon spectra in Z_N CHL orbifolds
  for composite N*, arXiv:0907.1410, JHEP 1005 (2010) 014 (ecs. 3.5–3.7 leídas).
- D. Persson, R. Volpato, *Fricke S-duality in CHL models*, arXiv:1504.07260, JHEP 12 (2015) 156
  (ecs. 1.4 y 1.6 leídas; tabla no leída).
