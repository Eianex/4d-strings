# R250–R254, R302 · Censo completo de formas sin raíces: la forma abierta 1⁻¹2⁸3³ y qué dimensión sale especial

Registros R250–R254, R302. Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa
[core-h4.md](core-h4.md) (R215–R220), [la síntesis del núcleo](core-synthesis.md) (R205–R209),
[el lado IIA](core-iia.md) (R210–R214), [el padre sin raíces](rootless-6a.md) (R185–R189) y
[su espectro](rootless-spectrum.md) (R195–R198). Solo usamos los primos 2 y 3. Código:
[`src/strings4d/core_nine.py`](../src/strings4d/core_nine.py); pruebas:
[`tests/test_core_nine.py`](../tests/test_core_nine.py) (35 pruebas, unos 30 s). Todo es exacto
(enteros, fracciones y sympy). Solo hay coma flotante en las sumas de Gauss, que se redondean a
raíces octavas de la unidad con tolerancia 10⁻⁹, y en la cota de Blichfeldt, con margen 10⁻⁹.

## Respuesta corta

1. **La forma 1⁻¹2⁸3³ no tiene modelo sin raíces con el giro derecho del toro T⁴** (R250),
   en ninguna dimensión. La red de Eisenstein que hacía falta, de rango 6 y det 432, existe en
   una sola clase, A2 ⊕ A2(2)², y esa red tiene raíces. Es una demostración elemental, comprobada
   por código. Con el giro Z6-II, en cambio, esta forma sí se realiza (R302).
2. **Censo completo** (R251): 23 formas en D = 4 y 19 en D = 5 y D = 6. Los conjuntos están
   encajados: una forma cabe en D si y solo si tiene al menos D − 2 direcciones fijas. Además son
   los mismos para el giro del T⁴ y para Z6-II. El censo de R218 se había dejado una forma (1¹2⁻²3⁻³6⁶)
   porque limitaba m₆ a 4.
3. **Obstrucciones** (R252): empaquetamiento (Hermite y Blichfeldt), R250, degeneraciones
   enteras, ajuste de niveles en los momentos y la fórmula de Milgram. **En D = 6 solo sobreviven
   6A y 1⁵2⁵3¹6¹. Con P1, solo 6A.** En D = 4 sobreviven 19.
4. **Modelos explícitos** (R253): 11 formas construidas en D = 4, entre ellas las cinco formas
   con P1 que sobreviven, y 6A en D = 6. Quedan abiertas 8 formas en D = 4 y una en D = 6, ninguna
   con P1.
5. **Teorema** (R254): con P1, padre sin raíces, el giro del T⁴ y H3, la condición H4⁺ (traza
   interna m₁ − (D − 2) ≥ 0) implica D = 4 **para todas las formas generalizadas**, no solo
   para 6A. Con la igualdad A2 (m₁ = D − 2), sale 6A en D = 4 y nada más.
6. **¿Es especial D = 4 en la tabla? No.** La unicidad sale en **D = 6** (con P1 solo queda 6A),
   no en D = 4, donde hay cinco modelos con P1. Todo criterio extremal natural que probamos elige
   una forma (casi siempre 6A), no una dimensión. D = 4 solo sale con una elección, sea H4⁺ / A2 o
   el giro Z6-II, que necesita seis direcciones derechas giradas.

| Registro | Contenido | Confianza |
|---|---|---|
| R250 | 1⁻¹2⁸3³ no tiene modelo sin raíces con el giro del T⁴. El bloque Φ₃ rígido sería una red hermítica sobre ℤ[ω] de rango 3, det 432 y discriminante 𝔽₄² ⊕ 𝔽₃³. Esa clase contiene una sola red, A2 ⊕ A2(2)², y tiene raíces | demostración elemental + comprobado por código |
| R251 | Censo completo de formas generalizadas de orden 6 con ajuste de niveles del vacío: 23, 19 y 19 formas en D = 4, 5 y 6, encajadas e iguales para el giro del T⁴ y para Z6-II. Seis tienen P1 | comprobado por código (exacto) |
| R252 | Obstrucciones exactas: en D = 6 solo quedan 6A y 1⁵2⁵3¹6¹ (con P1, solo 6A); en D = 4 quedan 19 | comprobado por código + literatura (Hermite, Blichfeldt, Milgram) |
| R253 | Redes Γ^{22,6} explícitas para 11 formas en D = 4 (todas las que tienen P1 y sobreviven) y Γ^{20,4} para 6A en D = 6. Todas cumplen el ajuste de niveles, tienen degeneraciones enteras y partes rígidas sin raíces | comprobado por código |
| R254 | P1 + padre sin raíces + giro del T⁴ + H3 + H4⁺ ⇒ D = 4, para toda forma generalizada; la igualdad A2 da 6A. El recíproco falla (R220) | deducción exacta a partir de R252 y R253 |
| R302 | Giro Z6-II (solo cabe con D ≤ 4): 18 formas construidas, incluida 1⁻¹2⁸3³; 3 excluidas, 2 abiertas | comprobado por código |

## 1. Lo básico

**Forma generalizada.** Un giro g de orden 6 actúa sobre los 24 bosones izquierdos de la cuerda
heterótica en el cono de luz. Sus autovalores son raíces sextas de la unidad. Llamamos a₁, a₂,
a₃ y a₆ al número de autovalores con polinomio Φ₁ = x − 1 (autovalor 1), Φ₂ = x + 1
(autovalor −1), Φ₃ = x² + x + 1 (giro de 120°, cada par cuenta 1) y Φ₆ = x² − x + 1 (giro de
60°). Contando dimensiones: a₁ + a₂ + 2a₃ + 2a₆ = 24. La forma ∏ d^{m_d} se lee al revés:
m₆ = a₆, m₃ = a₃ − a₆, m₂ = a₂ − a₆ y m₁ = a₁ − a₂ − a₃ + a₆. Los exponentes pueden ser
negativos. Ejemplo, 6A = 1²2²3²6²: a₆ = 2, a₃ = 2 + 2 = 4, a₂ = 2 + 2 = 4 y a₁ = 2 + 2 + 2 + 2 = 8.
Comprobación: 8 + 4 + 2·4 + 2·2 = 24.

**Por qué el censo es completo.** Como a₁ + a₂ + 2a₃ + 2a₆ = 24 y todos son ≥ 0, hay un número
finito de casos: a₆ ≤ 12, a₃ ≤ 12, a₂ ≤ 24. R218 recorría m₂ y m₃ hasta ±30, pero cortaba m₆ en 4.
Ahora se recorren todos.

**Las condiciones.** Hay D − 2 direcciones transversas fijas, así que a₁ ≥ D − 2. El orden es 6. Y
en cada sector torcido por g^k, el vacío izquierdo
E_L = −(1/24)·Σ m_d·mcd(d, k)²/d debe ajustar niveles con todos los vacíos derechos de la GSO:
n_k·(E_L − E_R) ∈ ℤ, con n_k = 6/mcd(6, k). P1 es E_L = −1/6 en el sector k = 1.

**Los dos giros derechos.** El giro del T⁴, (1/6, −1/6, 0), gira 4 de los 10 − D bosones derechos
internos, así que cabe si D ≤ 6. Lleva C (R206). Z6-II, (1/6, 1/3, −1/2), gira 6, así que solo
cabe si D ≤ 4. Sus ángulos son exactamente los tres pesos del canal C, 1/6, 1/3 y 1/2, y su
condición de supersimetría es 1/6 + 1/3 − 1/2 = 0.

**Los cuatro bloques.** La red Γ^{26−D, 10−D} (par y autodual) se reparte en bloques según los
autovalores de g. B1 es la parte fija (Φ₁), B2 la del autovalor −1 (Φ₂), B3 la de Φ₃ y B6 la de
Φ₆. Con el giro del T⁴, B2 y B3 son solo izquierdos. No tienen módulos: son **rígidos**. En D = 6
también es rígido B1, porque a la derecha no queda ninguna dirección fija. «Sin raíces» significa
que los bloques rígidos no tienen vectores de norma 2. Así m₁ es la traza de g sobre las
corrientes izquierdas (R186).

**El pegado.** Los bloques solo se pegan por sus grupos discriminantes, y siempre por un grupo
elemental. B1 con B2 por 𝔽₂ (dimensión x), B1 con B3 por 𝔽₃ (dimensión y), B2 con B6 por 𝔽₃
(dimensión z) y B3 con B6 por 𝔽₄ (dimensión w). Elemental quiere decir que todos sus elementos
tienen orden p. Por qué: si (a₁, a₂, …) está en el grupo de pegado, también lo está
(g − 1)(a₁, a₂, …) = (0, −2a₂, …). Su componente en B1 es 0, así que el elemento entero es 0, y por
tanto 2a₂ = 0. De ahí salen los determinantes: det B1 = 2^x·3^y, det B2 = 2^x·3^z,
det B3 = 3^y·4^w y det B6 = 3^z·4^w.

## 2. R250: la forma 1⁻¹2⁸3³ no tiene modelo sin raíces (giro del T⁴)

Para esta forma, a = (10, 8, 3, 0) en total, con 8 direcciones fijas internas en D = 4. B3 tiene
rango 6, es rígido, y tiene la acción de ω = e^{2πi/3}: es una red sobre los enteros de Eisenstein
ℤ[ω], de rango 3. Hermite (γ₆⁶ = 64/3) solo deja det B3 = 432 = 4²·3³ con discriminante
𝔽₄² ⊕ 𝔽₃³ (R218). Además ω tiene que actuar trivialmente sobre la parte 𝔽₃, porque esa parte se
pega con B1, donde g = 1.

**La demostración, en tres pasos.**

1. La parte 𝔽₄² lleva una forma hermítica no degenerada sobre 𝔽₄. Toda forma así de dimensión 2
   tiene una recta isótropa. Por ejemplo, para x x̄ + y ȳ, el vector (1, 1) da 1 + 1 = 0 en 𝔽₂.
   Añadir esa recta da una red mayor L′ ⊃ L, par, estable bajo ω y de det real 432/16 = 27. Como ω
   es trivial en su parte 𝔽₃³, L′ es **unimodular hermítica** de rango 3.
2. Toda red unimodular hermítica de rango 3 sobre ℤ[ω] es I₃ = A2³. La razón es Hermite: en
   rango real 6 con det 27, γ₆⁶·27 = 576 < 4⁶ = 4096, así que hay un vector de norma 2 (h = 1), y
   ese vector se separa como sumando. En el rango 4 que queda, con det 9: 4·9 = 36 < 4⁴ = 256, y se
   repite.
3. Entonces L es el núcleo de una forma lineal no nula de I₃/2I₃ = 𝔽₄³ en 𝔽₄. Las unidades de
   ℤ[ω] cubren 𝔽₄^*, así que basta mirar cuántas coordenadas no nulas tiene la forma lineal:
   1, 2 o 3. El código calcula las tres (`r250_genus_classification`):

| peso | red | invariantes de Smith | 2-parte | norma mínima |
|---|---|---|---|---|
| 1 | A2(4) ⊕ A2² | 3, 12, 12 | (ℤ/4)² | 2 |
| 2 | A2 ⊕ A2(2)² | 2, 6, 6, 6 | 𝔽₄² ✔ | **2 (raíces)** |
| 3 | núcleo de (1, 1, 1) | 3, 12, 12 | (ℤ/4)² | 4 |

Solo la de peso 2 está en la clase pedida, y tiene raíces. **No existe** B3 sin raíces, así que
la forma 1⁻¹2⁸3³ no se realiza en ninguna D ≤ 6. Hay una comprobación independiente por fuerza
bruta (`r250_brute_force`): sí existen redes sin raíces de det 432, pero su 2-parte es siempre
(ℤ/4)², nunca 𝔽₄².

**Con Z6-II la forma sí existe** (R302). Allí B3 también tiene parte derecha, deja de ser rígido
y no tiene que estar libre de raíces. El modelo es B1 = A2⊗D4 (rígido, sin raíces), con
degeneraciones 8, 1, 8, 1, 8.

Confianza: **demostración elemental + comprobado por código**.

## 3. R251: el censo completo

| D | formas con ajuste de niveles | con P1 | fuera de D + 1 |
|---|---|---|---|
| 4 | 23 | 6 | 1⁻¹⁷2¹⁶3³, 1⁻⁷2²3⁵6², 1⁻⁸2⁷6³, 1¹2⁻²3⁻³6⁶ (a₁ = 2: ninguna dirección fija interna) |
| 5 | 19 | 6 | — |
| 6 | 19 | 6 | — |

* **Encajadas.** Una forma pasa en D si y solo si a₁ ≥ D − 2. El resto de las condiciones no
  depende de D, porque las D − 2 transversas son triviales para g. También al nivel de los
  modelos: un modelo en D + 1 da uno en D sumando un plano U con g = 1, y la forma de los 24
  bosones no cambia. **Así que en D = 4 está todo lo que existe en D = 6, y más.**
* **El giro derecho no cuenta.** Los vacíos derechos de (1/6, −1/6, 0) y de (1/6, 1/3, −1/2)
  imponen las mismas condiciones en todos los sectores.
* **La forma que faltaba en R218**: 1¹2⁻²3⁻³6⁶ (m₆ = 6), con m₁ = 1 y sin P1. Con m₁ ≤ 1 hay 12
  formas, no 11.
* **Las seis formas con P1**: 1⁻¹2⁸3³, 6A, 1¹2⁷3⁻³6³ (R220), 1⁵2⁻⁴3¹6⁴, 1⁴2¹3⁻⁴6⁵ y
  1⁷2⁻⁵3⁻⁵6⁷.

Confianza: **comprobado por código** (`test_r251_complete_census_is_nested_and_twist_blind`).

## 4. R252: las obstrucciones (giro del T⁴)

Para cada forma y cada D recorremos las dimensiones de pegado (x, y, z, w) y pedimos:

* **Degeneraciones enteras (NSV).** D_k² = det′(1 − g^k)/|det Γ^{g^k}|. Con c₂ = a₂, c₃ = a₃
  y c₆ = a₆ + 2 (el +2 es el Φ₆ derecho): D₁² = 2^{c₂−x}·3^{c₃−y}, D₂² = 3^{c₃+c₆−y−z} y
  D₃² = 2^{c₂+2c₆−x−2w}. Los exponentes deben ser pares y ≥ 0.
* **Empaquetamiento.** Un bloque rígido sin raíces de rango n y det d necesita γ_n^n·d ≥ 4ⁿ.
  Usamos los valores exactos de Hermite hasta n = 8 y la cota de Blichfeldt por encima.
* **Momentos del sector θ** (n₁ = 6): la 2-parte de B1 debe tener normas enteras (δ = 0). Así
  x es par y su índice de Gauss k₂ vale 0 o 4.
* **Milgram** (signatura ≡ índice de Gauss mod 8) en B2, B3 y B6. Una 𝔽₄-recta de discriminante
  siempre es el plano anisótropo, de índice 4, así que la 2-parte de B3 tiene índice 4w. La parte
  𝔽₃ de dimensión z tiene índice 2z o 2z + 4. Juntando las tres:
  2a₆ − 4 + a₂ − k₂ + 4w ≡ 0 (mod 8).
* **En D = 6 con B1 de rango 2**: se enumeran las formas binarias sin raíces del det que toca.
  Para det 12 solo hay A2(2), cuya 2-parte tiene índice de Gauss 4. Eso fija k₂.

**Resultado** (`test_r252_obstructions_leave_only_6a_with_p1_in_6d`):

* **D = 6**: de 19 formas quedan **dos**, 6A y 1⁵2⁵3¹6¹. Las demás caen por empaquetamiento (14),
  por R250 (1⁻¹2⁸3³) y por el argumento de A2(2) + Milgram (1⁴2¹3⁻⁴6⁵ y 1⁻⁵2¹⁰3⁻¹6²). Por
  ejemplo, en 1⁴2¹3⁻⁴6⁵, B1 tiene rango 2 y det ≤ 2²·3 = 12. Hermite pide det ≥ 12, así que
  det = 12 y B1 = A2(2). Entonces k₂ = 4, y Milgram da 2·5 − 4 + 6 − 4 + 4 = 12 ≢ 0 (mod 8).
  **Con P1, en D = 6 solo queda 6A.**
* **D = 4**: quedan 19. Caen 1⁻¹2⁸3³ (R250), 1⁻¹⁷2¹⁶3³ y 1⁻¹⁰2⁸3⁶ (empaquetamiento) y
  1¹⁴2⁻⁴3⁻²6⁴ (Milgram con w = 2, x = 0: 8 − 4 + 0 − 0 + 8 = 12 ≢ 0).

Confianza: **comprobado por código** sobre condiciones necesarias que son literatura (Hermite,
Blichfeldt, Milgram, NSV). La única pieza propia es la lectura de las 𝔽₄-rectas como planos
anisótropos.

## 5. R253: modelos explícitos

Un buscador recorre una biblioteca de redes pequeñas: U(n), A2(n), D4, E6, E8, E6(2), E6*(3),
D4(3), A2⊗D4, A2⊗D6, A2⊗E7, las versiones hermíticas sobre ℤ[ω] y el plano hiperbólico hermítico
U². Junta bloques cuyos invariantes de discriminante (dimensión, paridad e índice de Gauss) case,
busca isometrías inversas equivariantes por generadores del módulo y pega. Cada modelo pasa
`model_checks`, que comprueba: Γ par y autodual con la signatura correcta; g isometría de orden 6
con el polinomio característico exacto (forma izquierda × giro derecho); ajuste de niveles del
vacío y de los momentos en los cinco sectores; degeneraciones D_k enteras; λ·g³λ par; y
Γ ∩ ker Φ₂ y Γ ∩ ker Φ₃ (y en D = 6 la red invariante) sin raíces.

**Giro del T⁴, D = 4** (11 formas):

| forma | P1 | traza interna m₁ − 2 | degeneraciones D₁…D₅ | bloques (B1 · B2 · B3 · B6) |
|---|---|---|---|---|
| 6A = 1²2²3²6² | ✔ | 0 | 18, 9, 2, 9, 18 | U²D4 · D4(3) · E8(2) · A2(2)²A2(−2)² |
| 1¹2⁷3⁻³6³ (R220) | ✔ | −1 | 4, 1, 128, 1, 4 | U(2)²D4 · A2(2) A2⊗D4 · — · A2³A2(−1)² |
| 1⁵2⁻⁴3¹6⁴ | ✔ | 3 | 1, 27, 8, 27, 1 | U(3)²A2 · — · A2(2) A2⊗D4 · D4²D4(−1) |
| 1⁴2¹3⁻⁴6⁵ | ✔ | 2 | 8, 3, 512, 3, 8 | U²A2 · E6*(3) · A2(2) · A2 A2(−1)² A2(2) E6 |
| 1⁷2⁻⁵3⁻⁵6⁷ | ✔ | 5 | 1, 81, 128, 81, 1 | A2(−1)A2(2) · A2(2) · A2(2)² · A2 D4 D4(−1) E8 |
| 1⁵2⁵3¹6¹ | | 3 | 1, 3, 2, 3, 1 | A2(−1)A2(2)D4² · E6(2) · A2(2)² · A2(2)D4(−1) |
| 1¹¹2²3⁻¹6² | | 9 | 1, 3, 8, 3, 1 | A2(−2)D4E8 · A2(2)² · A2(2) · A2(−1)²D4 |
| 1¹⁷2⁻¹3⁻³6³ | | 15 | 1, 9, 32, 9, 1 | U²D4E8 · A2(2) · — · U² ⊕ U² ⊕ A2 (U² hermítico) |
| 1⁻²2⁴3⁻²6⁴ | | −4 | 8, 1, 128, 1, 8 | A2(−1)A2(2) · A2(2)E6*(3) · A2(2)² · A2²A2(−1)²A2(2)² |
| 1¹⁰2⁻²3⁻⁶6⁶ | | 8 | 2, 9, 512, 9, 2 | U²D4 · D4(3) · — · A2(−1)²E6² |
| 1¹³2⁻⁸3⁻⁷6⁸ | | 11 | 1, 243, 512, 243, 1 | U²A2 · — · A2(2) · D4(−1)E8² |

El modelo de 6A en 4D es una red nueva, distinta de R188 (degeneraciones 2, 1, 8, 1, 2). La de
R220 se reproduce exactamente. **Giro del T⁴, D = 6**: 6A con D4(3) · D4(3) · A2⊗D4 ·
A2(−1)²A2(2)², con degeneraciones 2, 1, 8, 1, 2, como R197.

**La tabla completa** (`test_r253_6a_in_6d_and_the_d4_table`):

| D | construidas | excluidas | abiertas |
|---|---|---|---|
| 4 | 11 | 4 | 8: 1⁻¹¹2¹³3¹6¹, 1⁻⁴2⁵3⁴6¹, 1⁻⁵2¹⁰3⁻¹6², 1⁻⁷2²3⁵6², 1⁸2⁻¹6³, 1⁻⁸2⁷6³, 1⁻¹2⁻¹3³6³, 1¹2⁻²3⁻³6⁶ |
| 6 | 1 (6A) | 17 | 1: 1⁵2⁵3¹6¹ |

Ninguna forma abierta tiene P1. Para 1⁵2⁵3¹6¹ en 6D haría falta un B1 rígido de rango 8, det 576,
sin raíces y con discriminante 𝔽₂⁶ ⊕ 𝔽₃² de índices (4, 4). Probamos los sobre-retículos de
D4(3) ⊕ A2(2)² y de A2(2)⁴, y todos tienen raíces. No está decidido.

**Qué quiere decir «consistente».** Aquí son las condiciones de Vafa y de Narain, Sarmadi y Vafa
(ajuste de niveles en todos los sectores con una red par autodual y una g de orden 6). Para
orbifolds abelianos de redes de Narain esas condiciones bastan para la invariancia modular
(literatura, no releída). Solo hemos calculado el espectro de R220. El de los otros diez modelos de 4D (si son
N = 2, n_V y n_H) **no está calculado**.

Confianza: **comprobado por código**.

## 6. R254: H4⁺ y A2 eligen D = 4 en todo el censo

Con P1, padre sin raíces, el giro del T⁴ (que lleva C) y H3 (D par):

* En D = 6 la única forma es 6A (R252, R253), con traza interna 2 − 4 = −2 < 0.
* En D = 4 hay cinco formas, con trazas internas −1, 0, 2, 3 y 5.

Por tanto:

> **P1 + sin raíces + C(T⁴) + H3 + H4⁺ ⇒ D = 4**, para toda forma generalizada de orden 6
> (no solo para 6A, como en R208). Con la igualdad A2 (m₁ = D − 2) sale 6A en D = 4 y nada más.

El recíproco falla, como ya se sabía: R220 está en D = 4 y viola H4⁺. Sin P1 la conclusión queda
pendiente de 1⁵2⁵3¹6¹ en 6D, que tiene m₁ = 5 ≥ 4. Si existe, cumple H4⁺ en D = 6.

Confianza: **deducción exacta** a partir de R252 (exclusiones exactas) y R253 (modelos
explícitos). Es un refuerzo de R208, no un mecanismo nuevo: H4⁺ sigue siendo una elección.

## 7. ¿Hay algo que distinga D = 4? Lo que probamos, con honestidad

| criterio | D = 6 | D = 4 |
|---|---|---|
| número de formas con P1 sin raíces | **1 (6A)** | 5 |
| forma única con P1 | **sí** | no |
| la forma es una permutación (exponentes ≥ 0) | 6A | 6A |
| forma equilibrada (Fricke, m_d = m_{6/d}) | 6A | 6A y 1⁷2⁻⁵3⁻⁵6⁷ |
| rango invariante máximo (a₁ = 8) | 6A | 6A y 1¹2⁷3⁻³6³ (empate) |
| rango invariante mínimo con P1 | 6A | 1⁷2⁻⁵3⁻⁵6⁷ (a₁ = 4, B1 de signatura (2, 2)) |
| H4⁺ (m₁ ≥ D − 2) | ninguna | 4 formas |
| A2 (m₁ = D − 2) | ninguna | 6A |
| giro Z6-II (sus ángulos son 1/6, 1/3, 1/2) | no cabe | cabe (18 formas construidas) |

* **La unicidad sale en D = 6, no en D = 4.** Si un principio pidiera «un solo modelo con P1»,
  elegiría D = 6.
* Los criterios extremales eligen **una forma** (casi siempre 6A), no una dimensión. 6A existe
  en 4D y en 6D.
* El criterio «rango invariante mínimo con P1» da un modelo que solo vive en 4D
  (1⁷2⁻⁵3⁻⁵6⁷, equilibrado). Pero en 6D el mismo criterio da 6A. Elige un modelo en cada D y no
  distingue la dimensión.
* **Lo único que da D = 4** son H4⁺ o A2 (una elección de clase, R215) y el giro Z6-II, que
  necesita girar seis direcciones derechas. Z6-II es una idea con contenido: sus tres ángulos son
  los tres pesos del canal C, y su condición de supersimetría es la misma aritmética de C,
  1/6 + 1/3 = 1/2. «Un plano complejo por cada miembro del canal» daría D = 10 − 2·3 = 4. Pero
  el giro del T⁴ también lleva C (R206), así que esto **sigue siendo una elección**: es una idea
  por comprobar, no un resultado. Z6-II es además el orbifold de los modelos de tipo MSSM del
  «mini-landscape» heterótico (literatura).

**Conclusión honesta: en esta tabla nada singulariza a D = 4.** Más bien al revés: D = 4 es la
dimensión menos restringida, porque contiene todo lo que existe en D = 6, y la rigidez (la
unicidad de 6A) aparece en D = 6.

## 8. R302: el giro Z6-II

Con Z6-II, B1 es el único bloque rígido: la red invariante es solo izquierda, sin módulos. B2, B3
y B6 tienen parte derecha. Resultado (`test_r255_z6ii_table`): **18 formas construidas**, entre
ellas las seis con P1 (también 1⁻¹2⁸3³). Tres caen por empaquetamiento de B1: 1¹⁷2⁻¹3⁻³6³,
1¹⁴2⁻⁴3⁻²6⁴ y 1¹³2⁻⁸3⁻⁷6⁸. Dos quedan abiertas: 1⁵2⁵3¹6¹ y 1¹¹2²3⁻¹6². Las comprobaciones son las
mismas, con el polinomio derecho (x + 1)²Φ₃Φ₆ y los vacíos derechos de Z6-II.

Matiz: aquí no hemos comprobado C en el sentido de R205–R206 (los primarios quirales del trío) ni
calculado espectros. Solo hemos comprobado la red y el ajuste de niveles. Confianza: **comprobado
por código**.

## 9. Qué es conocido y qué es nuestro

**Conocido (literatura):** la constante de Hermite exacta hasta dimensión 8 y la cota de
Blichfeldt (Conway y Sloane, *SPLAG*, cap. 1); la fórmula de Milgram y las formas
discriminantes (Nikulin, Math. USSR Izv. 14 (1980) 103, no releído); la clasificación de formas
hermíticas sobre cuerpos finitos (estándar); el ajuste de niveles y las degeneraciones de
orbifolds asimétricos (Vafa, Nucl. Phys. B273 (1986) 592; Narain, Sarmadi y Vafa, Nucl. Phys.
B288 (1987) 551, no releídos); el orbifold Z6-II y el mini-landscape (Lebedev, Nilles, Raby,
Ramos-Sánchez, Ratz, Vaudrevange y Wingerter, hep-th/0611095).

**Nuestro** (sin búsqueda en la literatura): R250 (el argumento de la recta isótropa y el núcleo
de peso 2), el censo completo (R251), la tabla de obstrucciones (R252), los 11 + 1 + 18 modelos
explícitos (R253, R302) y la extensión de R208 a todas las formas (R254).

## 10. Lo que no está hecho

* **Formas abiertas**: 8 en D = 4 y 1⁵2⁵3¹6¹ en D = 6 (giro del T⁴); 2 con Z6-II. Para
  cerrarlas hace falta una biblioteca más grande (sobre-retículos de sumas de bloques) o una
  clasificación por géneros.
* **Espectros** de los 10 modelos nuevos de 4D y de los 18 de Z6-II (N, n_V, n_H, grupos de nivel
  > 1 en puntos especiales).
* **D = 5** no se ha estudiado modelo a modelo (H3 la excluye).
* **C para Z6-II** en el sentido de R205–R206 está sin comprobar.

## Siguiente paso

1. Cerrar 1⁵2⁵3¹6¹ en 6D, que decide si «H4⁺ ⇒ D = 4» necesita P1.
2. Calcular el espectro de 1⁷2⁻⁵3⁻⁵6⁷: es equilibrado, solo vive en 4D y tiene el bloque
   invariante más pequeño. Comparar con 6A.
3. Precisar la idea de Z6-II: comprobar si la estructura de C de R205 (la simetría de
   etiquetas es la mitad de la GSO) distingue el giro de tres planos del de dos. Si no lo
   distingue, D = 4 queda definitivamente como una elección en esta línea.

## Referencias

* J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, Springer, cap. 1.
* V. V. Nikulin, Math. USSR Izv. 14 (1980) 103 (no releído).
* C. Vafa, Nucl. Phys. B273 (1986) 592; K. S. Narain, M. H. Sarmadi, C. Vafa, Nucl. Phys. B288
  (1987) 551 (no releídos).
* O. Lebedev et al., *A mini-landscape of exact MSSM spectra in heterotic orbifolds*,
  hep-th/0611095.
* Para CHL, Leech, R188, R197 y R220: las referencias de [core-h4.md](core-h4.md) y
  [rootless-6a.md](rootless-6a.md).
