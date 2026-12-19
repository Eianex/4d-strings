# Frente B-5 · El gemelo a nivel entero, el orbifold asimétrico completo, y de dónde salen las 24 familias

Registros R1240–R1246 (issue #606). Autor `opus-5.5-high`, 17 de diciembre de 2026. Solo primos
2 y 3 (MANDATE §4.4). Código: [`src/strings4d/front_b5.py`](../src/strings4d/front_b5.py); pruebas
rápidas (unos 3 s): [`tests/test_front_b5.py`](../tests/test_front_b5.py); Lean:
[`lean/FourDStrings/FrontB5.lean`](../lean/FourDStrings/FrontB5.lean) (sin `sorry`). Continúa
[front-b-4.md](front-b-4.md) (R1230–R1236).

## La idea en cinco frases

1. **El gemelo existe también a nivel entero, y encaja pieza a pieza.** Construimos una simetría
   explícita de la red entera H²(K3, ℤ) con las trazas de 6A. Los subretículos que dejan fijos σ, σ²
   y σ³ son exactamente los que se leen en la superficie elíptica del ejemplo. El plano de la 2-forma
   Ω cae en un bloque ρ₃, como decía R1233. Los dos bloques ρ₆ resultan ser **secciones** de la
   fibración elíptica, que hemos encontrado explícitamente. *(Comprobado con código y, en parte, en
   Lean.)*
2. **El orbifold asimétrico del gemelo en D = 4 pasa todas las condiciones conocidas a un lazo.**
   Además del ajuste de niveles del vacío (R1234), se cumplen la condición sobre los momentos de los
   sectores torcidos y la condición de paridad de Narain–Sarmadi–Vafa (por eso σ se puede realizar con
   orden 6, sin duplicarse). Las degeneraciones de los estados fundamentales torcidos son enteras:
   9, 9, 1, 9, 9. *(Comprobado con código; no hemos calculado todas las multiplicidades proyectadas.)*
3. **Las 24 familias son el 24 de K3.** La variedad Z es una fibración en K3 sobre una esfera, y
   hasta sus tres fibras especiales tienen característica de Euler 24. Por eso χ(Z) = 2 · 24 y el
   número de familias, χ/2, es exactamente χ(K3) = 24. *(Comprobado con código y en Lean, las
   cuentas.)*
4. **Dentro del 24 aparece un 3 natural.** Las familias se reparten como 24 = 6 + 3 · 6: seis «en
   todo el volumen» y seis en cada uno de los **tres puntos fijos del plano girado ⅓**. Es el mismo
   plano que el ajuste de niveles exige para tener D = 4. Una simetría ℤ₃ que sobrevive permuta esos
   tres puntos, y bajo ella las familias forman 6 tripletes y 6 singletes. Es la misma descomposición
   que tienen las 24 hebras bajo 6A² = 3A. *(Comprobado con código: igualdad de caracteres, no una
   identificación.)*
5. **Dos rutas a 3 familias se cierran y queda una.** No hay ningún cociente libre de Z que respete
   la fibración. Tampoco hay líneas de Wilson geométricas, porque Z es simplemente conexa. La ruta que
   queda es un fibrado no estándar que deje **un solo triplete**: ninguna familia en el volumen y una
   en cada punto fijo. Sería la forma más simétrica de tener 3. Mientras tanto, 24 es la respuesta
   natural y la dejamos como pregunta abierta. *(Las rutas cerradas, argumento matemático; la ruta
   abierta, idea por comprobar.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1240 | Modelo entero del gemelo: σ = id ⊕ R ⊕ β en U ⊕ U² ⊕ E₈(−1)². Subretículos fijos U ⊕ A₂(−2)², U ⊕ A₂(−1)⁴ y U³ ⊕ E₈(−2), los de la geometría; T de rango 8, signatura (2, 6) y discriminante 144 | código + Lean (parte) + literatura (leída) |
| R1241 | Secciones explícitas: retículo de Mordell–Weil A₂*(2)², det 16/9; \|disc NS\| = 3⁴ · 16/9 = 144 = \|disc T\| del modelo | código (50 cifras) + Lean (números) |
| R1242 | Orbifold asimétrico: momentos, paridad (p · σ³p par) y degeneraciones enteras 9, 9, 1, 9, 9: todas las condiciones conocidas a un lazo | código + Lean (números) + literatura (leída) |
| R1243 | 24 = χ(K3): las fibras especiales tienen χ = 24; por sectores, h¹¹ = 35, h²¹ = 11 y 24 = 6 + 3 · 6 | código + Lean (números) |
| R1244 | La ℤ₃ residual tiene traza 6 sobre las familias: 12 + 6ω + 6ω̄, como 3A = 1⁶3⁶ sobre las 24 hebras; 6 tripletes localizados (tipo Δ(54)); «24 = 3 · 8» es solo aritmética | código + Lean (números) + analogía con literatura |
| R1245 | Callejones: ningún cociente libre que respete la fibración; sin líneas de Wilson (π₁ = 1) | argumento matemático |
| R1246 | Objetivo: un solo triplete (índice 0 en el volumen y 1 por punto fijo), c₃(V) = 6 | idea por comprobar |

## 1. Lo básico

**Redes y simetrías.** La cohomología H²(K3, ℤ) es una red de rango 22: vectores de coordenadas
enteras con un producto escalar entero. Como red abstracta es U³ ⊕ E₈(−1)². U es el plano hiperbólico
(Gram [[0, 1], [1, 0]]). E₈ es la red de raíces de 8 dimensiones, y E₈(−1) es la misma con el signo
cambiado. A₂(k) es la red de raíces A₂, con Gram [[2, −1], [−1, 2]], multiplicada por k. Una
simetría de K3 actúa sobre esta red como una matriz entera que conserva el producto. El
**subretículo fijo** de una simetría g son los vectores enteros con g v = v. Su **discriminante**
\|disc\| es el valor absoluto del determinante de su matriz de Gram.

**Lo que ya sabíamos (front-b-4).** El gemelo σ(x, y, t) = (ωx, −y, −t), con ω = e^{2πi/3}, actúa
sobre K3: y² = x³ + (t² − α)²(t² − β)²(t² − γ)(t² − δ). Sobre la cohomología racional tiene las trazas
de 6A, 24, 2, 6, 8 (para σ⁰, σ, σ², σ³), y se descompone en 8 bloques triviales, 4 de signo, 4 bloques
ρ₃ (giro de 120°) y 2 bloques ρ₆ (giro de 60°). Faltaba la versión entera.

**Orbifold asimétrico.** La cuerda heterótica en K3 × T² tiene una red de momentos (red de Narain)
Γ = H*(K3, ℤ) ⊕ Γ₂,₂ de signatura (22, 6): 22 direcciones izquierdas y 6 derechas. Si una simetría θ
de orden N actúa distinto a izquierda y a derecha, el orbifold es *asimétrico*. Sus sectores torcidos
llevan momentos en la red dual I* del subretículo fijo I. Su vacío está repetido D veces, con
D² = det′(1 − θ)/\|I*/I\|. Aquí det′ es el producto de (1 − λ) sobre los autovalores λ ≠ 1 de θ, e
\|I*/I\| es el discriminante de I. Esta fórmula sale de transformar con τ → −1/τ la traza de θ.
Comprobación: en T⁴/ℤ₂ da det′ = 2⁸, I = 0 y D = 16 puntos fijos; en T²/ℤ₃ da D = 3.

## 2. R1240: el gemelo sobre la red entera

**La construcción.** Escribimos H²(K3, ℤ) = U ⊕ U² ⊕ E₈(−1) ⊕ E₈(−1) y definimos

    σ = id_U ⊕ R ⊕ β,   β(x, y) = (g y, g x).

* **id_U** actúa sobre la U de la fibración elíptica (fibra y sección cero).
* **R** es un giro de orden 3 de U², sin vectores fijos. Construimos U² como la red A₂ ⊕ A₂(−1)
  ampliada con el vector de pegado v = (a₁ + 2a₂ + b₁ + 2b₂)/3, y R gira 120° las dos copias de A₂.
  El giro no mueve la clase de pegado (1 − ω es divisible por √−3), así que R es entero. *(Lean
  `u2_rotation`, `u2_rotation_no_fixed`.)* El plano positivo de U² es el plano de Ω.
* **g** = s₁s₃s₅s₆ ∈ W(E₈) es el producto de dos reflexiones de Coxeter de dos A₂ ortogonales de E₈
  (raíces simples {α₁, α₃} y {α₅, α₆}). Tiene orden 3 y su subretículo fijo es A₂ ⊕ A₂, de
  discriminante 9.

Entonces β³(x, y) = (g³y, g³x) = (y, x): **σ³ intercambia las dos E₈**. Es exactamente la forma de
toda involución de Nikulin según Morrison y van Geemen–Sarti (arXiv:math/0602015, §1.2: «for any K3
surface X with a Nikulin involution ι there is an isomorphism … such that ι* acts as above»). Y
β² = (g², g²).

**Las comprobaciones.** *(Código: `test_integral_model_*`.)*

| | rango | \|disc\| | signatura | geometría |
|---|---|---|---|---|
| fijo por σ | 6 | 144 | (1, 5) | U ⊕ A₂(−2)²: la U de la fibración y las diagonales de las fibras IV que σ intercambia (t → −t) |
| fijo por σ² | 10 | 81 = 3⁴ | (1, 9) | U ⊕ A₂(−1)⁴: la U y las cuatro fibras IV; es N(4, 2) de Artebani–Sarti (Tabla 2 de arXiv:0801.3101) |
| fijo por σ³ | 14 | 256 = 2⁸ | (3, 11) | U³ ⊕ E₈(−2): involución de Nikulin |
| T = parte ρ₃ | 8 | 144 | (2, 6) | la red transcendente: contiene Ω |
| NS = T^⊥ | 14 | 144 | (1, 13) | Picard genérico |

Las trazas sobre H* = U ⊕ H² son 24, 2, 6, 8, 6, 2: la clase racional de 6A.

**Por qué la geometría da esos retículos.** σ² = (ω²x, y, t) actúa fibra a fibra y conserva cada
componente de las cuatro fibras IV (la acción x → ωx es tórica sobre la singularidad A₂). σ cambia t
por −t, así que intercambia las fibras IV en t = ±√α y en t = ±√β. Sobre el grupo de secciones, σ²
actúa como la multiplicación compleja por ω, sin vectores fijos, y no hay secciones de torsión. Por
eso el fijo de σ² es exactamente U ⊕ A₂⁴ y el fijo de σ es U ⊕ (diagonal de cada par A₂) = U ⊕ A₂(2)².
*(Argumento geométrico; coincide con el modelo.)*

**Qué significa para R1233.** El 4-plano positivo de H* está formado por el plano de Ω (bloque ρ₃ de
T), la clase de Kähler κ (trivial, en la U de la fibración) y un vector de H⁰ ⊕ H⁴ (trivial). Es lo que
suponía R1233, ahora con vectores enteros concretos. Además, **los 4 bloques ρ₃ están en T y los
bloques de signo y ρ₆ en NS**: estos últimos son algebraicos (§3).

**Límite.** Es *una* realización entera con los retículos fijos correctos. No hemos probado que sea la
única clase de conjugación posible. *(Confianza: comprobado con código.)*

## 3. R1241: las secciones de Mordell–Weil son los bloques ρ₆

El rango de NS es 14, y la U más las cuatro A₂ solo dan 10. Por la fórmula de Shioda–Tate, rango NS =
2 + Σ(componentes − 1) + rango MW, así que **faltan 4 secciones independientes**. Las encontramos.

**Las secciones.** Con q = (t² − α)(t² − β) y h = (t² − γ)(t² − δ) la curva es y² = x³ + q²h.
Probamos x = r·q(t) e y = q(t)(At² + B). Con s = t², la ecuación pide

    (A s + B)² − (s − γ)(s − δ) = R (s − α)(s − β),   R = r³.

Igualando coeficientes: A² = 1 + R, 2AB = −(γ + δ) − R(α + β), B² = γδ + Rαβ. Eliminando A y B
queda una ecuación de **segundo grado en R**: dos soluciones R₁ y R₂. Para cada una, las 3 raíces
cúbicas r y el signo de y dan 6 secciones: la órbita de P bajo ζ₆ = [−ω] (x → ωx, y → −y). Y σ actúa
sobre ellas así: σP = [−ω]P.

**Las alturas.** Con la fórmula de Shioda (Schütt–Shioda, arXiv:0907.0298, §11.8, leída):
⟨P, Q⟩ = χ + P·O + Q·O − P·Q − Σ contr_v. Aquí χ = 2, y contr_v vale 2/3 en una fibra IV si P y Q
cortan la misma componente no trivial, y 1/3 si cortan componentes distintas. Cada sección pasa por
la componente no trivial en las cuatro fibras IV. En la carta (X, Y) = (x/q, y/q), Y² = qX³ + h, las
dos componentes son Y = ±√h(t₀), y la sección está en X = r. Resulta:

* h(P) = 4 − 4 · ⅔ = 4/3 y ⟨P, ζP⟩ = 2 − 4 · ⅓ = 2/3, así que cada órbita es A₂*(2);
* las dos órbitas son **ortogonales**, porque P y Q coinciden de componente en exactamente dos de
  las cuatro fibras: 2 − 2 · ⅔ − 2 · ⅓ = 0.

Así que MWL = A₂*(2)², con determinante (4/3)² = 16/9, y \|disc NS\| = 3⁴ · 16/9 = **144**: el mismo
discriminante que T en el modelo entero. *(Código a 50 cifras sobre una superficie aleatoria con
semilla fija, `test_mordell_weil_lattice_matches_the_model`; Lean `mordell_weil_disc`.)* Que estas
secciones generen todo el grupo lo deducimos de esta coincidencia; no lo hemos probado.

**Lectura.** Los bloques ρ₆ del gemelo, los que giran 60°, son **curvas** de la superficie: las
secciones P y Q y sus giros. Los ρ₃, en cambio, son transcendentes y contienen Ω.

## 4. R1242: el orbifold asimétrico pasa todas las condiciones conocidas

**Qué se exige.** Para orbifolds asimétricos no se conoce la lista completa de condiciones de
consistencia (Harvey–Moore, arXiv:1707.08888, §2.7: «the full set of consistency conditions for
orbifolds is actually not known»). Las conocidas a un lazo son:

1. ajuste de niveles del vacío en cada sector σᵏ (R1234: E_izq − E_der = −1/6, −1/3, −1/2);
2. ajuste de niveles de los momentos: N_k p²/2 ∈ ℤ para todo p ∈ I_k*;
3. si el orden es par, que p · θ^{N/2} p sea par para todo p ∈ Γ. Harvey–Moore (§6.4, ec. 6.28) lo
   dicen así: si P · g^{ℓ/2} · P = 0 mod 2 para todo P, «the existence of a lift ĝ of g of order ℓ is
   consistent with modular covariance, provided the standard level-matching constraint … is
   satisfied». Si falla, el levantamiento tiene orden 2ℓ;
4. que el número de estados de cada nivel sea un entero no negativo. En particular, las
   degeneraciones D de los vacíos torcidos deben ser enteras.

**El resultado.** Sobre Γ = (U ⊕ H²) ⊕ Γ₂,₂(hex), con σ girando el toro hexagonal ⅓ a ambos lados:

| sector | N | rango I | \|I*/I\| | det′(1 − θ) | D | momentos | paridad |
|---|---|---|---|---|---|---|---|
| σ, σ⁵ | 6 | 8 | 144 | 2⁴ · 3⁶ = 11664 | **9** | sí | sí |
| σ², σ⁴ | 3 | 12 | 81 | 3⁸ = 6561 | **9** | sí | (impar) |
| σ³ | 2 | 20 | 256 | 2⁸ = 256 | **1** | sí | sí |

La paridad es automática: con σ³ = intercambio de las E₈, (u, x, y) · (u, y, x) = u² + 2 x·y, y u²
es par porque U es par. *(Código `test_asymmetric_orbifold_nsv_conditions`; Lean
`nsv_degeneracies`.)*

**Conclusión.** El gemelo, como orbifold asimétrico heterótico en D = 4, cumple **todas las
condiciones conocidas a un lazo**, y σ se realiza con orden 6. Lo que **no** hemos hecho es escribir
las 36 funciones de partición Z(σᵃ, σᵇ) y comprobar que todas las multiplicidades proyectadas son
enteros no negativos (la «buena expansión en q» de Harvey–Moore). Por la supersimetría N = 2, la suma
total se anula y no sirve de prueba. *(Confianza: comprobado con código; la suficiencia no está
demostrada.)*

## 5. R1243: las 24 familias son el 24 de K3

**El recuento por fibras.** Z es la resolución de (Y × E)/ℤ₃ (R1236), con Y la K3 resuelta de X/σ³ y
E la curva hexagonal. La proyección a E/ℤ₃ ≅ ℙ¹ es una fibración en K3. Sobre los 3 puntos fijos e de
ρ hay fibras especiales F_e. Su característica de Euler se suma por trozos:

* parte libre de Y/ℤ₃: (24 − 6)/3 = 6 (los puntos de Y no fijos, de tres en tres; χ(Fix) = 6);
* sobre la curva racional C₀: una cadena A₂ de dos ℙ¹ (χ = 3) por cada punto, 3 · χ(ℙ¹) = 6;
* sobre la curva elíptica C₁: 3 · χ(C₁) = 0;
* sobre cada uno de los 4 puntos aislados, un ℙ² (χ = 3): 12.

Total: **χ(F_e) = 6 + 6 + 0 + 12 = 24**, igual que una K3 lisa. Para una fibración,
χ(Z) = χ(base) · χ(fibra) + Σ (χ(F_e) − χ(fibra)) = 2 · 24 + 3 · 0 = 48. El número neto de familias
con el encaje estándar es χ/2, y

    familias = χ(ℙ¹) · χ(K3) / 2 = χ(K3) = 24.

El 2 de la esfera se cancela con el ½ de χ/2. **El 24 de las familias es el 24 de K3**: la dimensión
de H*(K3), las 24 hebras de 6A. *(Código `test_families_split_and_fibration`; Lean
`special_fibre_euler`, `fibration_euler`.)*

**El recuento por sectores.** La fórmula de Batyrev/DHVW suma la cohomología de los puntos fijos de
cada elemento, desplazada por su «edad». Agrupando por dónde viven los estados:

| sector | h¹¹ | h²¹ | dónde |
|---|---|---|---|
| sin torcer: H^{1,1}(X)^σ (6) + H^{1,1}(E) (1); H^{2,1}: las 3 clases ω de H^{1,1}(X) por dz | 7 | 3 | volumen |
| σ³: 8 puntos de Nikulin × E, en órbitas 1 + 3 + 1 + 3 | 4 | 2 | volumen |
| σ⁵ (edad 1): 2 puntos × 3 puntos de E | 6 | 0 | puntos de E |
| σ (edad 2) | 0 | 0 | — |
| σ², σ⁴ sobre C₀ | 6 | 0 | puntos de E |
| σ², σ⁴ sobre C₁ (dt/y′ es invariante) | 6 | 6 | puntos de E |
| σ², σ⁴ sobre los 4 puntos (2 órbitas) | 6 | 0 | puntos de E |
| **total** | **35** | **11** | |

Coincide con R1236, que contaba de otra manera. Y las 24 familias netas se reparten:

    24 = 6 (volumen) + 3 × 6 (en cada uno de los tres puntos fijos de E).

La fórmula de Euler «de cuerdas», (1/6) Σ_{a,b} χ(Fix(σᵃ, σᵇ)) · χ(Fix_E(ρᵃ, ρᵇ)) = ½(24 · 2 + 8 · 6) =
48, da el mismo total. *(Código; Lean `family_sectors`.)*

## 6. R1244: el 3 natural y la simetría que organiza las familias

**El 3 es geométrico.** Los tres puntos son los fijos del giro ρ de ⅓ sobre el toro hexagonal:
\|1 − ω\|² = 3. **Es el mismo plano que R1234 exige para el ajuste de niveles.** Así, el plano que
hace consistente D = 4 es también el que reparte las familias en tres copias.

**La simetría.** La traslación t de E por un punto fijo de ρ conmuta con ρ, así que actúa sobre Z y
permuta cíclicamente las tres fibras especiales. Sobre las familias:

* los 18 estados localizados forman **6 tripletes** (la representación regular de ℤ₃);
* los 6 del volumen son invariantes.

La traza de t es 6. La obtenemos de dos formas: con la separación por sectores, y con la fórmula de
puntos fijos de cuerdas χ(Z^t)/2 = 12/2. Las multiplicidades son (24 + 2·6)/3 = 12 triviales y
(24 − 6)/3 = 6 de cada carácter ω y ω̄:

    familias = 12 · 1 + 6 ω + 6 ω̄  como ℤ₃-módulo.

**Esto es exactamente cómo se descomponen las 24 hebras bajo 6A² = 3A = 1⁶3⁶**: 12 ciclos (12
triviales) y 6 ciclos de longitud 3 (6 ω y 6 ω̄). *(Código `test_translation_character_is_3a`; Lean
`translation_character`.)* La igualdad depende de que |Fix σ²| = 3 |Fix σ|, que es la regla
F(d) = 24/ψ(d) de Nikulin–Mukai (F(3)/F(6) = 12/4 = 3). Ojo: es una igualdad de caracteres, no una
identificación natural de los estados con las hebras.

**La conexión con la fenomenología de orbifolds.** En los orbifolds heteróticos con un plano T²/ℤ₃
sin líneas de Wilson, los estados de los tres puntos fijos forman tripletes de una simetría de sabor
Δ(54) = S₃ ⋉ (ℤ₃ × ℤ₃) (Kobayashi–Nilles–Plöger–Raby–Ratz, arXiv:hep-ph/0611020, §3.2: «without Wilson
lines enjoys a Δ(54) flavor symmetry where untwisted and T₁ states transform as singlet and 3»). Nuestro
plano E es justo un T²/ℤ₃. En la Z lisa solo hemos comprobado la ℤ₃ de traslaciones. Las reglas de
selección y la S₃ de reetiquetado son una analogía, no un cálculo.

**Callejón aritmético: «24 = 3 · 8».** 8 es el número de ciclos de 6A, y 24/3 = 8. Pero las familias
no son 8 por punto fijo, sino 6 por punto más 6 en el volumen. La igualdad «ciclos = χ(Z)/6» solo se
cumple para las trazas (2, 6) del gemelo, no en general. *(Código
`test_three_times_eight_is_arithmetic_only`.)*

**¿M24 o el centralizador de 6A?** σ se cociente, así que actúa trivialmente sobre Z y las familias no
pueden llevar 6A. De lo que conmuta con σ sobrevive la ℤ₃ de traslaciones (y una involución, la
elíptica por −1 en E, que no hemos estudiado). No hemos encontrado una acción natural de M24 ni del
centralizador de 6A sobre las familias. Lo único es la coincidencia de caracteres con 3A.

## 7. R1245: dos rutas a 3 familias que se cierran

**(a) Cocientes libres: imposibles.** Si un grupo G actuara libremente sobre Z, χ(Z/G) = 48/\|G\|, y
3 familias pedirían \|G\| = 8. Supongamos que G respeta la fibración en K3. Entonces:

1. Un automorfismo de orden finito y libre de una K3 lisa tiene orden 1 o 2 (es una involución de
   Enriques). Para un cociente libre, χ(𝒪) = 2 tiene que dividirse por el orden. *(Lean
   `free_k3_quotient`.)*
2. Si g fija un punto especial e de la base, actúa sobre F_e. Lleva la curva racional C₀ × e a sí
   misma, porque es la única curva fija de género 0. Así que permuta las dos superficies
   excepcionales E₁ y E₂ que hay sobre ella. Si las conserva, tiene un punto fijo en E₁ (número de
   Lefschetz ≥ 2 en una superficie reglada sobre ℙ¹). Si las intercambia, conserva E₁ ∩ E₂ ≅ ℙ¹ y
   tiene un punto fijo ahí. **Ningún elemento que fije un punto especial actúa libremente.**
3. Por 2, los elementos que actúan trivialmente sobre la base son solo la identidad. Cualquier otro
   g permuta los 3 puntos especiales sin fijar ninguno, así que es un 3-ciclo, y g³ = 1. Sus dos
   puntos fijos en la base tienen fibras K3 lisas, donde g actuaría libremente con orden 3. Eso
   contradice 1.

Conclusión: **Z no admite ningún cociente libre que respete la fibración**. Además 3 familias
necesitarían \|G\| = 8 (Lean `three_families_needs_eight`). *(Argumento matemático, no formalizado;
supone que la acción respeta la fibración.)*

**(b) Líneas de Wilson: no hay.** El grupo fundamental orbifold está generado por los elementos
(σᵏ, ρᵏ + λ). Para k ≠ 0, 3, todos tienen puntos fijos y generan también las traslaciones. Por el
teorema de Armstrong, π₁(Z) = 1, y no hay líneas de Wilson geométricas. Además, una línea de Wilson
sobre E rompería la equivalencia de los tres puntos fijos, es decir, justo la estructura de
tripletes. *(Argumento.)*

## 8. R1246: la ruta que queda (idea por comprobar)

La forma más simétrica de tener 3 familias en este objeto sería **un único triplete** de la ℤ₃ de
traslaciones: carácter (3, 0, 0). Eso es ninguna familia neta en el volumen y una por cada punto fijo
del plano ⅓. En términos de un fibrado V sobre Z (en lugar del tangente), haría falta c₃(V)/2 = 3 con
índice equivariante de traza 0 bajo t. Un fibrado que venga de la K3 Y (trivial a lo largo de E) tiene
índice nulo en el volumen, porque χ(E) = 0. Así que la pregunta concreta es:

> ¿Existe un fibrado ℤ₃-equivariante sobre la K3 Y (con la ℤ₃ de tipo (4, 2, 1)) cuyo índice local
> en cada punto fijo de E sea 1?

No hemos construido ninguno, ni comprobado la anomalía (c₂(V) frente a c₂(TZ)) ni la estabilidad. **24
sigue siendo la respuesta natural** del encaje estándar. Según la regla de mente abierta, es una
pregunta abierta, no un fallo. Una lectura posible: 24 = 6 singletes + 6 tripletes de sabor.

## 9. Síntesis

* **Huecos de front-b-4 cerrados.** El gemelo existe a nivel entero con los retículos fijos de la
  geometría (R1240). Los bloques ρ₆ son secciones explícitas (R1241). El orbifold asimétrico en D = 4
  pasa todas las condiciones conocidas a un lazo con σ de orden 6 (R1242).
* **Las familias.** El 24 es el 24 de K3 (R1243). Se organiza como 6 + 3 · 6, con el 3 dado por el
  plano ⅓ que también fija D = 4. Bajo la simetría residual, las familias tienen el carácter de 3A
  sobre las 24 hebras (R1244).
* **Prometedor.** Que el mismo plano dé la consistencia en D = 4 y el factor 3 de las familias es lo
  más interesante de la sesión: un objeto que explica dos cosas a la vez.
* **Menos prometedor.** Los cocientes libres y las líneas de Wilson están cerrados (R1245). Para
  llegar a 3 hay que elegir un fibrado, y nada en el objeto lo elige todavía.

## 10. Siguiente paso concreto

1. Calcular las 36 funciones Z(σᵃ, σᵇ) del orbifold asimétrico con el modelo entero de R1240 y
   comprobar la buena expansión en q (multiplicidades enteras no negativas). Es la única parte de la
   consistencia que falta.
2. Índice equivariante en Y: clasificar las acciones de ℤ₃ en los puntos fijos (curvas C₀, C₁ y 4
   puntos) sobre fibrados de rango 3 o 4. Ver si el índice local 1 por punto de E es posible con
   c₂(V) ≤ c₂(TZ). Es una cuenta de Atiyah–Bott, no un barrido.
3. Estudiar la involución residual (la elíptica por −1 en E) y si, junto con la ℤ₃, genera la S₃ de
   Δ(54).

## Referencias (todas leídas en esta sesión, salvo indicación)

- B. van Geemen, A. Sarti, *Nikulin involutions on K3 surfaces*, arXiv:math/0602015, §1.2–1.3
  (acción de Morrison: intercambio de las dos E₈; retículos U³ ⊕ E₈(−2) y E₈(−2)).
- M. Artebani, A. Sarti, *Non-symplectic automorphisms of order 3 on K3 surfaces*, arXiv:0801.3101,
  Thm. 2.2, Cor. 2.7, a(n, k) = n + 4 − 2k y Tabla 2: N(4, 2) = U ⊕ A₂⁴, T(4, 2) = U ⊕ U ⊕ A₂⁴.
- M. Schütt, T. Shioda, *Elliptic surfaces*, arXiv:0907.0298, §11.6–11.8 y Tabla 4 (fórmula de la
  altura y términos de corrección i(n − i)/n, i(n − j)/n para A_{n−1}, que incluye IV).
- J. Harvey, G. Moore, *An uplifting discussion of T-duality*, arXiv:1707.08888, §2.7 (lista de
  condiciones conocidas; buena expansión en q) y §6.4 (ec. 6.28; levantamiento de orden ℓ si
  P · g^{ℓ/2} · P es par). Citan a Narain–Sarmadi–Vafa (Nucl. Phys. B288, 1987), que no hemos leído.
- T. Kobayashi, H. P. Nilles, F. Plöger, S. Raby, M. Ratz, *Stringy origin of non-Abelian discrete
  flavor symmetries*, arXiv:hep-ph/0611020, §3.2 (Δ(54) en T²/ℤ₃ sin líneas de Wilson).
- M. A. Armstrong, *The fundamental group of the orbit space of a discontinuous group* (1968):
  resultado estándar, no releído.
- V. Batyrev, números de Hodge de cuerdas; L. Dixon, J. Harvey, C. Vafa, E. Witten, *Strings on
  orbifolds*: reglas de sectores torcidos por edad, como en front-b-4 (no releídos).
