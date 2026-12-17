# Frente B-2 · ¿Es el ℤ₆ de 6A el ℤ₆ del Modelo Estándar? Respuesta: no, y por qué

Registros R1210–R1217 (issue #606). Autor `opus-5.5-high`, 17 de diciembre de 2026. Solo primos
2 y 3 (MANDATE §4.4). Código: [`src/strings4d/front_b2.py`](../src/strings4d/front_b2.py); pruebas
rápidas (≈10 s): [`tests/test_front_b2.py`](../tests/test_front_b2.py); Lean:
[`lean/FourDStrings/FrontB2.lean`](../lean/FourDStrings/FrontB2.lean) (sin `sorry`). Continúa
[front-b-1.md](front-b-1.md) (R1200–R1206).

## La idea en tres frases

1. La conjetura R1204 decía que el ℤ₆ del giro 6A (el que da D = 4) y el ℤ₆ que el Modelo Estándar
   puede llevar en su grupo, (SU(3) × SU(2) × U(1))/ℤ₆, podrían ser **el mismo objeto**. **Es
   falso** en todos los orbifolds del retículo de Leech, por una razón estructural sencilla: el ℤ₆
   que «vuelve» de un orbifold de Leech solo deja intacta una parte **abeliana** (sin color ni
   isospín), mientras que el elemento del Modelo Estándar, exp(2πiY), deja intactos SU(3) × SU(2)
   × U(1). Son los dos extremos opuestos de la lista de elementos de orden 6. *(Comprobado en Lean
   la aritmética, comprobado con código el resto; el paso «el ℤ₆ dual fija lo mismo que el giro»
   es literatura.)*
2. Lo que sí queda es una lectura geométrica muy limpia del principio de front-b-1: la fórmula
   «hebras fijas = 24/ψ(N)» (R1200) es **exactamente** la fórmula de Nikulin y Mukai para los
   puntos fijos de un automorfismo simpléctico de una superficie K3. Las 24 hebras son la
   cohomología de K3 (24 dimensiones) y las 2 hebras fijas de 6A son los 2 puntos fijos de un
   automorfismo de orden 6 de K3. *(Literatura, leída en la fuente.)*
3. Pista nueva, pequeña: aplicar el ℤ₆ del Modelo Estándar a la red de Niemeier A₅⁴D₄ (la del
   moonshine umbral de «lambencia 6») da la red D₄⁶ (lambencia 6+3). Las dos únicas redes de
   Niemeier con número de Coxeter 6 quedan unidas por la hipercarga. *(Comprobado con código; lo que
   significa físicamente está por ver.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1210 | El ℤ₆ dual de cualquier orbifold cíclico de Leech fija un álgebra abeliana; exp(2πiY) fija su(3) ⊕ su(2) ⊕ u(1); R1204 (identificación) refutada en esa familia | código + argumento con literatura (Möller–Scheithauer §3.3) |
| R1211 | Orden 6 con álgebra fija abeliana en su(6) ⇒ elemento principal (regular). El patrón «⅓ ↔ color, ½ ↔ isospín» de R1205 es solo el reparto 6 = 3 + 3 = 2 + 2 + 2 del principal; el elemento del Modelo Estándar reparte 4 + 2 y 3 + 3 | Lean + código |
| R1212 | Orbifold de V_{A₅⁴D₄} por exp(2πiY) en las cuatro su(6): V_{D₄⁶}; en dos copias, otra vez A₅⁴D₄ | código |
| R1213 | Un elemento de Weyl (interior) de A₅⁴D₄ tiene la forma 1²2²3²6²: «hebras fijas» solo es un invariante cuando V₁ es abeliana, o sea, en Leech | código + literatura |
| R1214 | 24/ψ(n) = puntos fijos de Nikulin–Mukai; 24 + Σ|Fix(fⁱ)| = n · dim H*^f, que para n = 6 da 48 = 6 · 8 | literatura (leída) + Lean + código |
| R1215 | El «twining genus» 6A del moonshine de Mathieu, en sus dos formas impresas, comprobado numéricamente; Z_{6A}(τ, 0) = 2 = D − 2 | literatura (leída) + código |
| R1216 | Umbral: A₅⁴D₄ ↔ ℓ = 6, GL₂(3); D₄⁶ ↔ ℓ = 6+3, 3.Sym₆. El 3 aparece como el cuerpo 𝔽₃, como trialidad y en 3.Sym₆, pero ninguno cuenta familias | literatura (leída) + argumento |
| R1217 | Veredicto: callejón cerrado para «un ℤ₆ que da D = 4 y el grupo del Modelo Estándar a la vez» dentro de Leech; el puente más prometedor es K3 | argumento físico |

## 1. Lo básico

**Qué es un ℤ₆.** Un grupo con 6 elementos g⁰, g¹, …, g⁵ y g⁶ = 1. Por el teorema chino del resto,
ℤ₆ = ℤ₂ × ℤ₃: la parte de orden 2 es g³ y la de orden 3 es g² (porque (g³)² = 1 y (g²)³ = 1).

**El ℤ₆ del Modelo Estándar.** Todos los campos conocidos cumplen que t/3 + d/2 + Y es entero, con
t la «trialidad» de color (1 para un triplete, −1 para un antitriplete, 0 si no tiene color), d = 1
para un doblete de isospín y Y la hipercarga. Para el doblete de quarks Q = (3, 2)_{1/6}:
1/3 + 1/2 + 1/6 = 1. Esto significa que el elemento (e^{2πi/3}·1₃, −1₂, e^{2πiY}) no hace nada sobre
ninguna partícula, y por eso el grupo puede ser el cociente por él (Tong, arXiv:1705.01853).
Dentro de SU(5), ese elemento es la matriz diagonal

  exp(2πiY) = diag(e(−⅓), e(−⅓), e(−⅓), e(½), e(½)),  con e(x) = e^{2πix},

y lo que **conmuta** con él es justo SU(3) × SU(2) × U(1) (estándar). En SU(6) se añade una sexta
entrada e(0) = 1 y conmuta con SU(3) × SU(2) × U(1) × U(1).

**El ℤ₆ de 6A.** El giro 6A permuta las 24 hebras de la cuerda en ciclos 1²2²3²6² (2 hebras fijas,
2 ciclos de 2, 2 de 3 y 2 de 6). Al hacer el orbifold de la teoría de Leech (24 bosones en el
retículo de Leech) con un desplazamiento adecuado, sale una teoría nueva con un álgebra de 48
corrientes, A₅,₆ ⊕ C₂,₃ ⊕ A₁,₂ (leech-6a-orbifold.md §5). Esa teoría nueva tiene a su vez un ℤ₆, el
**dual**: actúa como e(a/6) sobre lo que vino del sector torcido a. Hacer el orbifold por el dual
devuelve Leech (Möller–Scheithauer, arXiv:1910.04947, §3.3: «orbifolding with ζ is inverse to
orbifolding with g»; *literatura, leída*).

R1204 proponía: «el ℤ₆ dual, actuando sobre el su(6) de A₅,₆, es exp(2πiY)». Si fuera así, una sola
estructura daría D = 4 y el grupo del Modelo Estándar.

## 2. R1210: por qué no puede ser

**El argumento, en dos pasos.**

1. Lo que el dual ζ deja fijo es el sector a = 0, es decir, la parte de Leech invariante bajo el
   giro: V^ζ = V_Λ^g (es la definición de ζ: actúa como e(0) = 1 solo sobre el sector 0). Las
   corrientes de Leech son 24 bosones libres que conmutan entre sí (Leech no tiene raíces), así
   que **las corrientes fijas por ζ forman un álgebra abeliana**. *(Argumento directo a partir de
   la definición de ζ en Möller–Scheithauer §3.3.)*
2. exp(2πiY) deja fijo su(3) ⊕ su(2) ⊕ u(1) ⊕ u(1) dentro de su(6), de dimensión
   3² + 2² + 1² − 1 = 13, que **no** es abeliano. Por tanto ζ no puede actuar como exp(2πiY) sobre
   ningún factor simple, ni en este orbifold ni en ningún otro orbifold cíclico de Leech, con
   cualquier giro y cualquier desplazamiento. *(Lean `hypercharge_not_abelian`, `fixed_dims`;
   código `test_standard_model_element_is_not_principal`.)*

Es un resultado negativo limpio, y lo damos pronto, como pidió el propietario: **R1204 queda
refutada** como identificación. La aritmética de Tong (⅓ + ½ + ⅙ = 1 para Q) sigue siendo cierta,
pero no es «el ℤ₆ de 6A».

## 3. R1211: qué hace entonces el ℤ₆ dual (y por qué R1205 engañaba)

**Coordenadas de Kac.** Un automorfismo interior de orden m de su(n) se describe por cómo se
reparten los autovalores e(θ₁), …, e(θₙ) en el círculo: se ordenan y se miden los arcos entre
autovalores consecutivos, en unidades de 1/m. Esos n enteros s₀, …, s_{n−1} suman m (Kac,
*Infinite dimensional Lie algebras*, cap. 8; citado como Thm. 8.6 en Möller–Scheithauer §2.1).
Un arco 0 significa dos autovalores iguales, es decir, un bloque que queda fijo. Por eso:

> álgebra fija abeliana ⟺ todos los autovalores distintos ⟺ todos los sᵢ ≥ 1.

Si todos los sᵢ ≥ 1, el orden m = Σ aᵢsᵢ es al menos Σ aᵢ = h, el número de Coxeter (aᵢ son las
«marcas», todas 1 para su(n)). La igualdad solo se da con todos los sᵢ = 1: el elemento
**principal** ρ/h, que reparte los autovalores uniformemente. *(Lean `coxeter_le_order`,
`principal_of_eq`, `kac_su6_principal`; código: barrido de todos los elementos de orden 6.)*
Möller–Scheithauer (§2.2) lo dicen así: σ_{ρ/h∨} «is regular, i.e. the fixed-point Lie subalgebra
is abelian», y es el regular de orden mínimo (Kac, ejercicio 8.11). *(Literatura, leída.)*

Para su(6), h = 6, así que **un ℤ₆ con álgebra fija abeliana es por fuerza el principal**,
diag(1, ζ, ζ², …, ζ⁵) con ζ = e^{2πi/6}. Es lo que front-b-1 vio en el cálculo, pero ahora sabemos
que no podía ser de otra manera.

| elemento de SU(6) | autovalores (en sextos) | coordenadas de Kac | álgebra fija | dim |
|---|---|---|---|---|
| principal ρ/6 | 0, 1, 2, 3, 4, 5 | (1, 1, 1, 1, 1, 1) | Cartan (abeliana) | 5 |
| Modelo Estándar exp(2πiY) | 4, 4, 4, 3, 3, 0 | (2, 0, 0, 1, 0, 3) | su(3) ⊕ su(2) ⊕ u(1)² | 13 |

**El patrón de R1205 era genérico.** El principal tiene parte de orden 2 (su cubo) con autovalores
±1 repartidos 3 + 3, que deja **su(3) ⊕ su(3)**, y parte de orden 3 (su cuadrado) repartida
2 + 2 + 2, que deja **su(2)³**. Eso es todo lo que decía «los sectores ⅓ hacen color y el ½ hace
isospín»: 6 = 2 · 3 = 3 · 2, y no tiene nada específico del Modelo Estándar. El elemento del
Modelo Estándar se reparte de otra manera: su cubo da 4 + 2 (su(4) ⊕ su(2), tipo Pati–Salam) y su
cuadrado da 3 + 3. *(Código `test_crt_splitting_and_adjoint_eigenvalues`.)*

**Una curiosidad que sí está ahí.** Los tres grupos de autovalores de exp(2πiY) en SU(6) (singlete
en 0, doblete en ½, triplete en ⅔) están separados en el círculo por arcos **½, ⅙ y ⅓**, que suman
una vuelta: ½ + ⅙ + ⅓ = 1. Son las coordenadas de Kac no nulas, 6·(⅓, ⅙, ½) = (2, 1, 3). Es la
misma aritmética de Tong vista de otra manera (½ y ⅓ son las fases de los centros de SU(2) y
SU(3), y ⅙ su diferencia), no un dato nuevo. *(Lean `hypercharge_arcs`; código.)*

## 4. R1212: la hipercarga como giro de la red A₅⁴D₄

Si el Modelo Estándar no sale como el dual de Leech, se puede invertir la pregunta: ¿qué ocurre si
usamos exp(2πiY) como **giro**? Necesitamos una teoría con su(6) en sus corrientes. La más natural
es la red de Niemeier **A₅⁴D₄**: cuatro copias de su(6) y una de so(8), con nivel 1. Es la red de
lambencia 6 del moonshine umbral, con grupo GL₂(3) (Cheng–Duncan–Harvey, arXiv:1307.5793,
Tablas 2 y 3; *literatura, leída*).

**Cómo se calcula.** Un giro interior e^{2πi h(0)} de una teoría de red V_L, de orden n y «tipo 0»
(n·h²/2 entero), da otra teoría de red V_{L′}, con

  L′ = { k·h + a : a ∈ L, (a, h) ≡ −k h²/2 (mod 1) }.

Este L′ es par y unimodular por construcción, y se comprueba con código. La red A₅⁴D₄ la
construimos con el código de pegado de Conway–Sloane [2(024)0], [33001], [30302], [30033]. Sale
par, unimodular y con exactamente las 144 raíces A₅⁴D₄, lo que la identifica (Niemeier).

**Resultado.** *(Código `test_hypercharge_orbifold_gives_d4_6`.)*

| h = hipercarga en… | tipo 0 | red resultante |
|---|---|---|
| una o tres copias de su(6) | no (h²/2 = 5/12, 5/4) | — |
| dos copias | sí | A₅⁴D₄ otra vez |
| las cuatro copias | sí (h² = 10/3) | **D₄⁶** |

D₄⁶ es la otra red de Niemeier con número de Coxeter 6, la de lambencia «6+3» con grupo 3.Sym₆
(op. cit., Tabla 3). Así que **la hipercarga, aplicada de forma simétrica a las cuatro su(6),
convierte la red de lambencia 6 en la de lambencia 6+3**.

*Lectura honesta.* Es un dato bonito y exacto, pero no explica nada más por ahora: la teoría
resultante tiene c = 24 y sus corrientes son so(8)⁶, no el Modelo Estándar (las raíces fijas por
el giro, (su(3) ⊕ su(2))⁴ ⊕ so(8), quedan dentro, pero no hemos mirado cómo se reparten). Lo
registramos como pista, no como avance.

## 5. R1213: el «número de hebras fijas» solo tiene sentido en Leech

En A₅⁴D₄ hay un elemento del grupo de Weyl con **forma de Frame 1²2²3²6²**, la forma de 6A, sobre
los 24 bosones de Cartan: un 6-ciclo en dos de las su(6), un 3²-ciclo en la tercera, un 2²1²-ciclo
en la cuarta y la identidad en so(8). Las formas son 6/1, 6/1, 3²/1 y 2²1²/1, y el producto da
1⁻²2²3²6² · 1⁴ = 1²2²3²6². *(Código `test_weyl_element_has_6a_frame_shape`.)* Pero los elementos
de Weyl son **interiores**: dentro de la teoría son conjugados de un giro de toro e^{2πi h(0)}, que
no mueve ningún bosón (forma 1²⁴). *(Estándar: las reflexiones se generan con exponenciales de las
corrientes de raíz.)*

Conclusión: cuando hay corrientes no abelianas, «cuántas hebras fija el giro» depende de qué 24
bosones llamamos «las hebras», y no es un invariante. Solo es canónico cuando las corrientes son
exactamente 24 bosones abelianos, y eso es la teoría de Leech (Dong–Mason, math/0203005, citado en
leech-6a-orbifold.md). Esto encaja con R1210 por el otro lado: **la regla D − 2 = hebras fijas
necesita un V₁ abeliano (Leech) y el ℤ₆ del Modelo Estándar necesita uno no abeliano**. Viven en
lados opuestos de la dualidad del orbifold. *(Argumento físico apoyado en código.)*

## 6. R1214: la regla 24/ψ(N) es la fórmula de K3 de Nikulin y Mukai

Lo hemos leído en la fuente (Huybrechts, *Lectures on K3 surfaces*, Cambridge 2016, cap. 15,
borrador en la web del autor):

* **Corolario 1.5:** si f ≠ id es un automorfismo simpléctico de orden n de una K3,
  |Fix(f)| = 24 / (n ∏_{p|n}(1 + 1/p)) = **24/ψ(n)**. La prueba usa la fórmula de Lefschetz
  holomorfa y la identidad Σ_{(k,n)=1} 1/((1 − λᵏ)(1 − λ⁻ᵏ)) = (n²/12) ∏(1 − 1/p²), que es la
  función totiente de Jordan J₂(n)/12 (Huybrechts, nota 1; la atribuye a Mukai [428, Lem. 1.3]).
* **Tabla tras el Cor. 1.8:** n = 2, 3, 4, 5, 6, 7, 8 → |Fix| = 8, 6, 4, 4, 2, 3, 2. **Orden 6:
  2 puntos fijos.**
* **Identidad de traza** (prueba del Cor. 1.8): 24 + Σ_{i=1}^{n−1} |Fix(fⁱ)| = n · dim H*(X, ℂ)^f.
* **Teorema 3.1 (Mukai):** un grupo finito actúa simplécticamente en una K3 ⟺ se inyecta en M23
  con al menos 5 órbitas sobre {1, …, 24}.
* Referencias que da: S. Mukai, Invent. Math. 94 (1988) 183–221; V. Nikulin, Trudy Moskov. Mat.
  Obshch. 38 (1979) 75–137. *(Los originales no los hemos leído; los datos de arriba salen del
  libro.)*

**Qué significa para nosotros.** En front-b-1 dedujimos «hebras fijas = 24/ψ(N)» pidiendo que
cada potencia del giro tenga su nivel sin masa (R1200), sin usar ninguna geometría. Sale
**la misma fórmula** que cuenta los puntos fijos de un automorfismo simpléctico de K3. El
diccionario:

| cuerda (front-b-1) | superficie K3 |
|---|---|
| 24 hebras transversales | H*(K3), de dimensión 24 (χ(K3) = 24) |
| giro de las 24 hebras | automorfismo simpléctico f |
| hebras fijas (= D − 2) | puntos fijos de f (traza de f sobre H*, Lefschetz) |
| 6A, 1²2²3²6² | orden 6, 2 puntos fijos |
| número de ciclos (8 para 6A) | dim H*^f |

Comprobación de la última fila con la identidad de traza, para orden 6: las potencias f y f⁵ tienen
2 puntos fijos, f² y f⁴ (orden 3) tienen 6, y f³ (orden 2) tiene 8. Entonces
24 + 2 + 6 + 8 + 6 + 2 = 48 = 6 · 8, y 8 es el número de ciclos de 1²2²3²6². *(Lean
`k3_order_six`; código `huybrechts_trace_sum`.)*

*Idea por comprobar:* la condición R1200 («cada sub-orbifold devuelve 24») sería la versión de
cuerdas de «el cociente de K3 por ⟨fᵃ⟩, resuelto, vuelve a ser una K3, con χ = 24». La aritmética
encaja: el número de Euler de orbifold de 24 puntos bajo ℤ_n es (1/n) Σ_{d|n} J₂(d)·F(d), y pedir
que valga 24 es la ecuación de Möbius de R1200. Falta leer en la fuente la fórmula del número de
Euler de orbifold de cuerdas para cerrar la equivalencia.

**Por qué es lo más prometedor de esta sesión.** Un solo objeto, la superficie K3, explica a la vez
el 24 (su característica de Euler), la forma cíclica 6A (su automorfismo de orden 6), el «2» de
D − 2 (sus puntos fijos) y el vínculo con M24 (Mukai). Además, K3 es justo la geometría de las
cuerdas en 4D con N = 4 de tipo CHL, donde η_{6A} aparece como función de partición (Cheng
§3.1, citando a Govindarajan–Gopala Krishna, arXiv:0907.1410; no releído aquí).

## 7. R1215: el «twining genus» 6A, leído y comprobado

Cheng (arXiv:1005.5415, ec. 2.12) y Eguchi–Hikami (arXiv:1008.4924, ec. 2.11) imprimen la misma
función:

  Z_{6A}(τ, z) = (1/6) φ_{0,1}(τ, z) + φ_{−2,1}(τ, z) · ( −(1/6) φ₂⁽²⁾(τ) − (1/2) φ₂⁽³⁾(τ) + (5/2) φ₂⁽⁶⁾(τ) ),

con φ₂⁽ᴺ⁾ = 24/(N − 1) · q d/dq log(η(Nτ)/η(τ)) (Eguchi–Hikami ec. 2.3). Aquí φ_{0,1} y φ_{−2,1}
son las formas de Jacobi débiles estándar, con φ_{0,1}(τ, 0) = 12 y φ_{−2,1}(τ, 0) = 0. Cheng
(ec. 2.13) da además una forma cerrada,

  Z_{6A} = χ · θ₁(τ, z + 1/6) θ₁(τ, −z + 1/6) / θ₁(τ, 1/6)²,  χ = χ(6A) = 2.

**Comprobado con código:** las dos expresiones coinciden numéricamente (diferencia relativa por
debajo de 10⁻¹⁰ en varios puntos (τ, z)). En z = 0, Z_{6A} = 12/6 = 2 = χ(6A) = número de puntos
fijos = D − 2. Gaberdiel–Hohenegger–Volpato (arXiv:1006.0221 ec. 41, carácter NS; arXiv:1008.3778
ecs. 35–36) usan otra normalización (φ_g = Z_g/2). *(Literatura, leída en el texto; la
equivalencia con su forma del peso 2 la comprobó el lector de la fuente, no nuestro código.)*

**Mason 1985.** G. Mason, «M24 and certain automorphic forms», Contemp. Math. 45 (1985) 223–244.
Los datos bibliográficos están comprobados en la lista de referencias de Cheng ([11]). Cheng lo
describe así: los productos η_g = ∏ η(ℓτ)^{m_ℓ} son series de McKay–Thompson de una representación
graduada virtual de M24 (ec. sobre η²⁴ = Σ τ(n)qⁿ). *El artículo original no lo hemos leído.*

## 8. R1216: el moonshine umbral de lambencia 6 y el número 3

Leído en Cheng–Duncan–Harvey (arXiv:1307.5793):

* **Tabla 3:** A₅⁴D₄ tiene lambencia ℓ = 6 y grupo G^X = GL₂(3) (Ḡ^X = PGL₂(3) ≅ Sym₄); D₄⁶ tiene
  ℓ = 6+3 y G^X = 3.Sym₆; E₆⁴ tiene ℓ = 12+4 y también GL₂(3).
* **Tabla 2:** la forma de Frame del elemento de Coxeter de A₅⁴D₄ es 2¹6⁵/(1⁵3¹) (clase 6E del
  Monstruo). Es la forma de Coxeter, no 6A.
* **§2.4:** el grupo de automorfismos de diagrama de D₄ es S₃ (trialidad); Ḡ^X permuta los
  componentes de X.

**¿Aparece el 3 de las familias, o SU(3) × SU(2) × U(1)?** El 3 está en tres sitios: el cuerpo 𝔽₃
de GL₂(3), la trialidad S₃ de so(8) (que permuta sus tres representaciones de dimensión 8) y el
factor 3 de 3.Sym₆ en D₄⁶. Ninguno lleva un índice que cuente familias de forma natural. La
trialidad es lo que más se parece (tres copias de un 8), pero no hemos encontrado un mecanismo que
la convierta en tres familias quirales. *(Argumento; la idea «familias por trialidad» queda como
idea por comprobar, sin referencia.)* El SU(3) × SU(2) × U(1) aparece dentro de cada su(6) solo
si se elige a mano el elemento exp(2πiY). El moonshine umbral no lo elige. Lo único que la
hipercarga hace de forma «natural» es R1212: llevar ℓ = 6 a ℓ = 6+3.

## 9. Veredicto y siguiente paso (R1217)

* **Callejón cerrado (pronto, como pidió el propietario).** «Un mismo ℤ₆ da D = 4 y el grupo del
  Modelo Estándar» es falso en todos los orbifolds cíclicos de Leech (R1210), y la señal
  «⅓ ↔ color, ½ ↔ isospín» de front-b-1 era aritmética genérica de 6 = 2 · 3 (R1211). La regla
  D − 2 = hebras fijas necesita un V₁ abeliano, y la hipercarga necesita uno no abeliano (R1213).
* **Prometedor.** La regla de front-b-1 tiene ahora una cara geométrica: es la fórmula de Mukai
  para los puntos fijos de un automorfismo de K3 (R1214), y 6A es el automorfismo de orden 6 con
  2 puntos fijos. K3 pasa el test del propietario («un objeto que explica varias cosas a la vez»):
  da el 24, la forma 6A, el 2 de D − 2 y M24.
* **Siguiente paso concreto.**
  1. Leer la fórmula del número de Euler de orbifold de cuerdas (Dixon–Harvey–Vafa–Witten) y
     convertir la «idea por comprobar» del §6 en teorema: R1200 ⟺ «K3/⟨fᵃ⟩ resuelto es K3».
  2. Mirar el modelo CHL ℤ₆ en 4D (heterótica en T⁶ o tipo II en K3 × T², con N = 4): ahí η_{6A}
     cuenta estados BPS (Govindarajan–Gopala Krishna, arXiv:0907.1410, Cheng §3). Es una teoría
     de cuerdas **en 4D**, ya consistente, en la que el ℤ₆ de 6A actúa. La pregunta es qué física
     de 4D (cargas, grupo gauge) fija ese ℤ₆.
  3. Para el Modelo Estándar, dejar de buscarlo en el ℤ₆ dual y buscarlo en un giro 6A
     **compuesto** con un desplazamiento interior sobre una red con su(5) o su(6) (A₅⁴D₄ es la
     candidata natural). Antes hay que resolver R1213: decidir qué invariante sustituye a «hebras
     fijas» cuando V₁ no es abeliano.

## Referencias (todas leídas en el texto salvo donde se indica)

- D. Huybrechts, *Lectures on K3 surfaces*, Cambridge Univ. Press 2016, cap. 15 (Cor. 1.5, tabla
  tras Cor. 1.8, Thm. 3.1); borrador en math.uni-bonn.de.
- S. Mukai, Invent. Math. 94 (1988) 183–221; V. Nikulin, Trudy Moskov. Mat. Obshch. 38 (1979)
  75–137 — datos tomados de Huybrechts, originales no leídos.
- M. Cheng, *K3 surfaces, N = 4 dyons and the Mathieu group M24*, arXiv:1005.5415 (ecs. 2.12, 2.13).
- T. Eguchi, K. Hikami, *Note on twisted elliptic genus of K3 surface*, arXiv:1008.4924 (ecs. 2.2,
  2.3, 2.11; tabla 1.14).
- M. Gaberdiel, S. Hohenegger, R. Volpato, arXiv:1006.0221 (ec. 41) y arXiv:1008.3778 (ecs. 35–36).
- G. Mason, *M24 and certain automorphic forms*, Contemp. Math. 45 (1985) 223–244 — datos de la
  bibliografía de Cheng, no leído.
- S. Möller, N. Scheithauer, arXiv:1910.04947 (§2.1, §2.2, §3.3).
- M. Cheng, J. Duncan, J. Harvey, *Umbral moonshine and the Niemeier lattices*, arXiv:1307.5793
  (Tablas 2, 3; §2.4).
- D. Tong, *Line operators in the Standard Model*, arXiv:1705.01853 (como en front-b-1).
- V. Kac, *Infinite dimensional Lie algebras*, cap. 8 (citado a través de Möller–Scheithauer).
- J. H. Conway, N. J. A. Sloane, *SPLAG*, cap. 16 (código de pegado de A₅⁴D₄; comprobado por el
  resultado, no leído aquí).
