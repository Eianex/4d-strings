# R215–R220 · ¿Qué significa H4⁺? Un modelo sin raíces en 4D que la viola, y el punto de Gepner de R206

Registros R215–R220. Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa
[la síntesis del núcleo](core-synthesis.md) (R205–R209) y [el lado IIA](core-iia.md) (R210–R214),
y usa [el padre sin raíces](rootless-6a.md) (R185–R189) y [su espectro](rootless-spectrum.md)
(R195–R198). Solo usamos los primos 2 y 3. Código:
[`src/strings4d/core_h4.py`](../src/strings4d/core_h4.py); pruebas:
[`tests/test_core_h4.py`](../tests/test_core_h4.py) (7 pruebas, unos 35 s). Todo es exacto
(enteros, fracciones, sympy), salvo las trazas modulares de R220, que se suman en coma flotante con
tolerancia 10⁻⁸ y dan enteros.

## Respuesta corta

El teorema honesto de R208 era: «6A sin raíces + H3 + C ⇒ D ∈ {4, 6}, y D = 4 ⇔ H4⁺». H4⁺ dice que
la traza del giro g sobre las corrientes izquierdas internas, m₁ − (D − 2), no es negativa. Las
preguntas eran tres: qué significa H4⁺, si en D = 4 se cumple siempre, y si el modelo de 6D (R197)
está en el punto de Gepner E × E′.

1. **Ningún candidato natural implica H4⁺** (R215, R216). Las versiones que la implican son
   reescrituras («g es una permutación de los bosones internos», «el carácter con g insertado tiene
   coeficientes no negativos»). Las versiones naturales (permutaciones con signo, positividad de los
   sectores torcidos, nivel 1 del grupo gauge) no distinguen 4D de 6D.
2. **H4⁺ no es automática en D = 4** (R218, R220). Hay un modelo explícito sin raíces en D = 4, con
   C, P1 y F, cuya traza izquierda es 1 y cuya traza interna es −1. Además no se puede
   descompactificar: su dimensión máxima es 4. Así que «D = 4 ⇔ H4⁺» solo vale dentro de 6A.
3. **R197 no está en el punto de Gepner E × E′, ni en ningún punto de T⁴ simétrico** (R219). Ni
   tampoco R188. Pero hay un punto en el que los datos **derechos** son exactamente los de E × E′, y
   ahí la forma de C de R206 se traslada tal cual, a los dos modelos por igual.
4. **Por qué existe D = 6** (R217): en la red de Leech, los ciclos de 6A de longitud 2 y 3 «pegan»
   con la parte torcida en las **mismas** direcciones, porque 6 tiene dos primos. Por eso caben dos
   direcciones más de espacio-tiempo.

| Registro | Contenido | Confianza |
|---|---|---|
| R215 | (a) El giro interno de R197, 1⁻²2²3²6², es una **permutación con signo** (2 cambios de signo, 4 ciclos de 3 y 2 ciclos de 3 «negativos») y la parte izquierda contiene a la derecha en 4D y en 6D. (b) Las multiplicidades proyectadas son siempre ≥ 0, y los sectores torcidos son espacios de Fock positivos en todas las D. (d) El carácter con g insertado tiene coeficientes ≥ 0 **si y solo si** D ≤ 4: es H4⁺ reescrita, no una condición de consistencia | comprobado por código; la lectura, argumento físico |
| R216 | (c) El nivel del grupo gauge **no** sigue a H4⁺. En 6D, R197 viola H4⁺ con SO(8) de nivel 3 forzado, y CHL ℤ₆ la viola con grupo abeliano. En 4D, R195 cumple H4⁺ y tiene SO(8)₃ en una subfamilia de módulos. Los desplazamientos de E8 de nivel 1 tienen trazas 5 y −8 | comprobado por código; el SU(2)₂ de CHL, argumento físico |
| R217 | En Leech, la red fija de 6A tiene ℓ₂ = ℓ₃ = 4, pero 6 ciclos largos. Para las potencias de orden primo (1⁶3⁶ y 1⁸2⁸), ℓ_p = número de ciclos largos. Con la condición de Nikulin, rango ≥ ℓ, la clase de R188 permite D ≤ 6 si ℓ = 4 (R197 lo alcanza) y D ≤ 5 si ℓ = 6 | comprobado por código + literatura (Nikulin) |
| R218 | Censo en D = 4 de formas izquierdas generalizadas de orden 6, con el giro derecho de C y ajuste de niveles del vacío en todos los sectores: **11** formas con m₁ ≤ 1 (dos con P1). La cota de Hermite excluye 2 | comprobado por código |
| R219 | R188 y R197 nunca están en un punto de T⁴ simétrico: su parte Φ₆ tiene det 1296 ≠ 1, en cualquier punto de los módulos. Existe un punto con red derecha pura A2(−1)², como en E × E′. Allí la izquierda tiene det 9 y raíces D6³, no E8² ⊕ A2² | comprobado por código (exacto) |
| R220 | **Modelo nuevo**: Γ^{22,6} par y autodual pegado de D4 ⊕ U(2)², A2⊗D4 ⊕ A2(2) y A2⊗I_{3,2}. Izquierda 1¹2⁷3⁻³6³ (traza 1, interna −1 en 4D), derecha (1/6, −1/6, 0), P1, ajuste de niveles y degeneraciones enteras (4, 1, 128, 1, 4), parte rígida sin raíces. Espectro N = 2: **n_V = 7, n_H = 80**, bosones = fermiones. Dimensión máxima 4 | comprobado por código |

## 1. Lo básico

**El giro y su forma de ciclos.** La cuerda heterótica en el cono de luz tiene 24 bosones a la
izquierda. Un giro g de orden 6 actúa sobre ellos. Si g es una permutación, su forma de ciclos
∏ d^{m_d} dice que hay m_d ciclos de longitud d. Para 6A, 1²2²3²6²: dos bosones fijos, dos pares,
dos tríos y dos grupos de seis. Cuenta: 2·1 + 2·2 + 2·3 + 2·6 = 24. Si g no es una permutación sino
una rotación de una red, la forma se define por su polinomio característico ∏ (x^d − 1)^{m_d}. Los
exponentes pueden ser negativos: es una **forma generalizada**.

**La traza.** La traza de g (la suma de la diagonal de su matriz) en una permutación cuenta los
bosones que no se mueven: es m₁. En una forma generalizada sigue siendo m₁, aunque m₁ sea negativo.
Con un padre sin raíces, m₁ es la traza de g sobre las corrientes izquierdas de peso 1. Es una
propiedad de la teoría, no de cómo se escribe (R186).

**H4⁺.** Las D − 2 direcciones transversas del espacio-tiempo no se mueven con g. Por eso la traza
sobre los bosones internos es m₁ − (D − 2). H4⁺ pide que sea ≥ 0. Para 6A (m₁ = 2) da 4 − D ≥ 0, y
con la paridad de H3 queda D = 4. La forma interna es 1^{4−D}2²3²6². En D = 6 es 1⁻²2²3²6², que
no es una permutación.

**Los cuatro bloques de una red con g de orden 6.** Una red con g se reparte según los autovalores
de g. Hay cuatro tipos, uno por cada polinomio ciclotómico: Φ₁ = x − 1 (autovalor 1, la parte
fija), Φ₂ = x + 1 (autovalor −1), Φ₃ = x² + x + 1 (giro de 120°) y Φ₆ = x² − x + 1 (giro de 60°).
Dos bloques solo se pueden pegar si la resultante de sus polinomios no es 1. Res(Φ₁, Φ₂) = 2,
Res(Φ₁, Φ₃) = 3, Res(Φ₂, Φ₆) = 3, Res(Φ₃, Φ₆) = 4, y Res(Φ₁, Φ₆) = Res(Φ₂, Φ₃) = 1. Por ejemplo,
Res(Φ₁, Φ₃) = Φ₃(1) = 1 + 1 + 1 = 3. Las partes Φ₂ y Φ₃ son solo izquierdas y no tienen módulos:
son **rígidas**. «Sin raíces» quiere decir que esas partes rígidas no tienen vectores de norma 2.

**Ajuste de niveles.** En el sector torcido por g^k, la energía del vacuo izquierdo es
E_L = −(1/24) Σ m_d · mcd(d, k)²/d. Para 6A y k = 1: −(1/24)(2 + 2/2 + 2/3 + 2/6) = −(1/24)·4 =
−1/6. La invariancia modular pide que n_k · (E_L − E_R) sea entero, con n_k el orden de g^k, y que
los momentos de la red cumplan una condición parecida. P1 es la condición E_L = −1/N, aquí −1/6.

## 2. R215: tres candidatos para el significado de H4⁺

**(a) «Origen simétrico izquierda–derecha» o «realización como permutación de bosones libres».**

* Tal como está escrita, «el giro interno es una permutación de bosones libres» **es** H4 (R134).
  No añade nada.
* La versión natural para orbifolds asimétricos admite también **reflexiones** x → −x de bosones
  (como la dualidad T). Con reflexiones, el giro interno de R197 sí es una permutación con signo.
  Su polinomio característico, leído de la red de R197, es
  (x + 1)²·(x³ − 1)⁴·(x³ + 1)²: 2 cambios de signo, 4 ciclos de 3 y 2 ciclos de 3 con un número
  impar de signos (de orden 6). Dimensión: 2 + 12 + 6 = 20
  (`test_permutation_readings_of_the_internal_twist`). Así que esta versión **no** excluye D = 6.
* «La izquierda contiene una copia de la derecha» (lo que pediría un padre de tipo II o una
  inmersión estándar): el polinomio izquierdo interno es divisible por el derecho, (x − 1)^{6−D}Φ₆²,
  en D = 4 y en D = 6. Tampoco distingue.

**(b) «Ningún estado torcido sin masa con multiplicidad negativa».** Las multiplicidades proyectadas
son dimensiones de espacios invariantes: nunca son negativas. En R195 y R197 todas salieron enteras
y ≥ 0. El único número negativo es el exponente formal m₁ − (D − 2) de la forma interna, y ese no
cuenta estados. En el sector torcido por g, cada ciclo de longitud d es un bosón con modos en ℤ/d,
y el espacio de Fock vale ∏_d η(τ/d)^{−m_d}. El código comprueba que esa serie coincide con el Fock
construido directamente con los autovalores de g, y que todos sus coeficientes son ≥ 0 en D = 4, 5
y 6. El candidato (b) es **vacío**.

**(d) «Positividad de un carácter con g insertado».** En el sector sin torcer, Tr(g q^{L₀}) para la
forma interna es 1/∏ η(dτ)^{m_d}. El coeficiente de q¹ es la traza sobre las corrientes, 4 − D.
Los primeros coeficientes:

| D | 1/η_π interna (q⁰, q¹, q², …) |
|---|---|
| 4 | 1, 0, 2, 2, 5, 4, … (todos ≥ 0) |
| 5 | 1, −1, 1, 0, 1, −2, 8, −8, … |
| 6 | 1, −2, 1, 0, 0, −2, 8, −12, … |

Con exponentes ≥ 0, 1/η_π es un producto de series de partición, todas positivas. Con m₁ < 0 el
coeficiente de q¹ ya es negativo. Así que «carácter con g insertado positivo» ⇔ H4⁺ en esta
familia (`test_twining_positivity_is_h4_and_twisted_sectors_count_states`). Pero no es una condición
de consistencia: la traza de una simetría puede ser negativa (la reflexión de un bosón tiene traza
−1), y R197 es consistente (cancela la anomalía, 273) con un carácter negativo. Lo que sí debe ser
positivo, el sector torcido, lo es en todas las D.

**Conclusión de R215.** Los candidatos (a) y (d) implican H4⁺ solo en una forma que la repite. Sus
versiones naturales se cumplen también en D = 6. El (b) es vacío. Confianza: los hechos, **comprobado
por código**; «ninguno es natural», **argumento físico**.

## 3. R216: ¿falla H4⁺ justo cuando el nivel es mayor que 1?

**No.** La tabla junta los modelos que tenemos. «Traza interna» es Tr(g | corrientes izquierdas
internas de peso 1), y en los modelos con raíces se cuentan también las corrientes de raíz.

| modelo | D | padre sin raíces | traza interna | H4⁺ | gauge en un punto genérico | nivel > 1 forzado | nivel > 1 en algún punto |
|---|---|---|---|---|---|---|---|
| R172 (red de R170, con raíces de E8) | 6 | no | 26 − 4 = 22 | sí | E7 × SU(2) × SU(9), nivel 1 | no | no |
| CHL ℤ₆ de Leech (R185) | 4 | sí | 0 | sí | U(1)ⁿ | no | sí (SU(2) diagonal de nivel 2, R186) |
| CHL ℤ₆ de Leech (R187) | 6 | sí | −2 | **no** | U(1)ⁿ | **no** | sí |
| R188 / R195 | 4 | sí | 0 | sí | U(1)⁸ | no | **sí** (SO(8)₃, ver abajo) |
| R197 | 6 | sí | −2 | no | SO(8) de nivel 3 | sí | sí |
| R220 (§6) | 4 | sí | −1 | **no** | U(1)⁸ | no | sin estudiar |

* **SO(8)₃ también en 4D.** R196 mostró que la red de 4D es Γ^{20,4} ⊕ U ⊕ U, con g trivial sobre
  U ⊕ U. En el punto de los módulos donde se respeta esa suma, las 72 raíces rígidas de Γ^{20,4}
  siguen sin masa en 4D y dan SO(8)₃. Así que el nivel 3 aparece en 4D con H4⁺ intacta.
* **H4⁺ falla sin nivel > 1 forzado.** CHL ℤ₆ en 6D tiene traza interna 2 − 4 = −2 y, en un punto
  genérico, solo U(1). Las simetrías realzadas de sus puntos especiales (pares de SU(2)
  intercambiados por g, R186, que dan un SU(2) diagonal de nivel 2) existen igual en 4D.
* **Nivel 1 con traza negativa.** Con raíces, la traza puede ser negativa con grupos de nivel 1.
  El desplazamiento de orden 2 que rompe E8 a SO(16) deja 112 raíces invariantes y cambia el signo
  de 128. Su traza sobre las 248 corrientes es 8 + 112 − 128 = −8. El de orden 3 que da E6 × SU(3)
  deja 78 y multiplica las otras 162 por ω o ω², con ω + ω² = −1: 8 + 78 − 162/2 = 5. Son los
  desplazamientos de R190 (`test_level_does_not_track_h4`). En R190 el resto de las corrientes no se
  toca, así que la traza total es positiva y H4⁺ se cumple en 6D. Por eso H4⁺ solo selecciona D
  junto con L.

Confianza: **comprobado por código** (trazas de E8, tabla de trazas, descomposición de R196); el
SU(2)₂ de CHL, **argumento físico** (R186).

## 4. R217: por qué existe D = 6 (dos primos)

**Descompactificar es partir un U.** Subir de D a D + 1 dimensiones exige que la red invariante
I = Γ^g contenga un plano hiperbólico U como sumando, compatible con g. Una condición necesaria de
Nikulin (literatura) es que, después de quitar los U, quede una red de rango ≥ ℓ(I), la longitud
del grupo discriminante (el número mínimo de generadores). En la clase de R188 (giro derecho
(1/6, −1/6, 0)), en D dimensiones I tiene signatura (C − (D − 2), 6 − D), con C = Σ m_d el número
de ciclos. Su rango es C + 8 − 2D. La condición da

> 2D ≤ C + 8 − ℓ(I).

Para 6A, C = 8: si ℓ = 4, D ≤ 6; si ℓ = 6, D ≤ 5 (y H3 deja D = 4).

**Lo que mide ℓ.** En una permutación «ingenua», cada ciclo de longitud d aporta una diagonal de
norma d. Su grupo discriminante es ℤ_d. Así ℓ_p sería el número de ciclos de longitud divisible por
p. Para 6A eso da ℓ₂ = 4 (los ciclos 2, 2, 6, 6) y ℓ₃ = 4 (3, 3, 6, 6). El código lo comprueba en la
red de Leech: la red fija de 6A tiene ℓ₂ = ℓ₃ = 4 (`test_two_primes_let_d6_decompactify`). Pero hay
**6** ciclos largos. Los ciclos de longitud 2 son invisibles para el primo 3, los de longitud 3 son
invisibles para el 2, y sus «pegamentos» caben en las mismas direcciones (ℤ₂ ⊕ ℤ₃ = ℤ₆). En R197
esto se ve directamente: la red invariante D4(3) tiene rango 4, con ℓ₃ = 4 y ℓ₂ = 2 en las mismas
4 direcciones. La condición se cumple con igualdad.

**Con un solo primo no pasa.** Para g² = 1⁶3⁶ (orden 3) y g³ = 1⁸2⁸ (orden 2), ℓ_p es exactamente el
número de ciclos largos (6 y 8). Entonces cada ciclo largo gasta una dirección interna propia. Esto
explica por qué la heurística «D máxima» elige 6 para 6A: la holgura es min(m₂, m₃) = 2 direcciones,
exactamente las que separan D = 6 de D = 4. Si cada ciclo largo llevara su propio pegamento (ℓ = 6),
la clase de R188 daría D ≤ 5, y con H3, D = 4.

Confianza: ℓ_p y rangos, **comprobado por código**; la condición de Nikulin, **literatura**; la
lectura «dos primos», **argumento físico**. No es un principio nuevo: ℓ = 4 es un hecho de Leech, no
una elección.

## 5. R218: censo en D = 4

Buscamos formas generalizadas 1^{m₁}2^{m₂}3^{m₃}6^{m₆} sobre 24 bosones con:
Σ d·m_d = 24; multiplicidades de autovalores ≥ 0; al menos 2 direcciones fijas (las transversas);
orden 6 (F con orden derecho 6); ajuste de niveles del vacío contra el giro derecho (1/6, −1/6, 0)
en los cinco sectores, con todas sus clases GSO; y **m₁ ≤ 1**, es decir, H4⁺ falla en D = 4.

Salen **11** formas (`test_d4_census_of_left_shapes`). Dos cumplen P1: 1⁻¹2⁸3³ y 1¹2⁷3⁻³6³. Con
m₁ ≥ 2 salen 7 más, entre ellas 6A, que es la única permutación con P1, como en R122.

**Filtro de raíces.** Las partes rígidas (Φ₂ y Φ₃) deben tener norma mínima ≥ 4. Su determinante
está acotado por lo que se puede pegar: un primo y un rango por cada resultante de §1. La cota de
Hermite (γ_n^n · det ≥ 4ⁿ) excluye 2 de las 11 formas. Para 1⁻¹2⁸3³ obliga a que el bloque Φ₃ (rango
6) tenga det exactamente 432 = 2⁴·3³, con grupo discriminante elemental. La familia A2 ⊗ M no lo da:
M tendría que ser A3, cuyo discriminante es ℤ₄. Esa forma queda **sin decidir**. La otra forma con
P1 sí se construye (§6).

Confianza: **comprobado por código**. El censo solo usa el ajuste de niveles del vacío: es necesario
y no suficiente. La suficiencia se comprueba modelo a modelo.

## 6. R220: un modelo sin raíces en D = 4 con traza interna negativa

**La red.** Tres bloques:

| bloque | red | g | signatura | det |
|---|---|---|---|---|
| P1 | D4 ⊕ U(2) ⊕ U(2) | 1 | (6, 2) | 64 = 2⁶ |
| P2 | A2⊗D4 ⊕ A2(2) | −1 | (10, 0) | 15552 = 2⁶·3⁵ |
| P6 | A2 ⊗ I_{3,2} = A2³ ⊕ A2(−1)² | giro de 60° | (6, 4) | 243 = 3⁵ |

Se pegan P2 con P6 por sus partes de orden 3 (g = −1 en las dos) y P2 con P1 por sus partes de orden
2. El código encuentra los isomorfismos que invierten la forma cuadrática y conmutan con g.
Resultado (`test_rootless_d4_model_with_negative_internal_trace`):

* Γ es entera, **par, de det 1 y signatura (22, 6)**. g la conserva, tiene orden 6, y su polinomio
  característico es (x − 1)⁸(x + 1)¹⁰Φ₆⁵.
* A la derecha: (x − 1)²Φ₆², el giro (1/6, −1/6, 0) de R188, el mismo que lleva C (§7).
* A la izquierda, con las 2 transversas: (x − 1)⁸(x + 1)¹⁰Φ₆³, es decir la forma **1¹2⁷3⁻³6³**.
  Comprobación: 1 + 14 − 9 + 18 = 24. Traza: 8 − 10 + 3 = 1. **Traza interna en 4D: 1 − 2 = −1.**
* **P1:** E_L = −(1/24)(1 + 7/2 − 3/3 + 3/6) = −(1/24)·4 = −1/6. ✔
* Ajuste de niveles en los cinco sectores (vacíos −1/6, −2/3, 0, −2/3, −1/6 frente a E_R = 0) y en
  los momentos. λ·g³λ es par, así que el levantamiento tiene orden 6.
* Degeneraciones NSV: D_k² = 16, 1, 16384, 1, 16, es decir D = **4, 1, 128, 1, 4**, todas enteras.
* La parte rígida Γ ∩ (autovalor −1) es P2, de mínimo 4: **sin raíces**. No hay parte Φ₃. P1 y P6
  tienen módulos. Así que, en un punto genérico, la traza invariante (R186) es m₁ = 1.

**El espectro** (punto genérico, con la maquinaria S, T de R195, cambiando solo los bosones
izquierdos: 5 complejos con fase 1/2 y 3 con fase 1/6):

| sector | estados izquierdos sin masa | trazas | hipermultipletes |
|---|---|---|---|
| sin torcer | 3 osciladores Φ₆ con fase ζ y 3 con ζ̄, con los 2 + 2 ψ derechos | — | 3 |
| θ ⊕ θ⁵ | 3 osciladores α_{−1/6} × D₁ = 4 → 12 | Z(1,0) = 24 = todas las Z(1,l) | 12 |
| θ² ⊕ θ⁴ | 9 estados de osciladores + 78 momentos rígidos de norma 4/3 = 87 | N₀ = 174, Z(2,3) = 6 | 45 |
| θ³ | los 128 vacíos | N₀ = 256, Z(3,l impar o 2, 4) = −8 | 20 |

* θ²: los 9 estados son los 3 modos de nivel 2/3 más los 6 productos de dos modos de nivel 1/3. Los
  momentos están en P2 + (las clases de P2* pegadas a P6). Invariantes: (174 + 6)/2 = 90 estados
  bosónicos, 45 hipermultipletes.
* θ³: (1/6)(2·256 + 4·(−8)) = 480/6 = 80 invariantes, 20 hipermultipletes. Los autovalores salen
  80, 0, 88, 0, 88, 0 veces (80 + 88 + 88 = 256): todos enteros.
* Z(0, 1) = 6 = (traza izquierda 1) × (traza derecha 6). En cada traza la parte NS y la R se
  cancelan: N = 2.

**Total: N = 2, n_V = 7 (U(1)⁶ izquierdo + S) y n_H = 3 + 12 + 45 + 20 = 80.**

**Dimensión máxima 4.** La red invariante P1 = D4 ⊕ U(2)² no contiene ningún U. Un vector isótropo
e = (d, u) tiene d² = −u², y las normas de U(2) son múltiplos de 4, así que d² ≡ 0 (mod 4). En las 16
clases de D4/2D4, d² ≡ 0 (mod 4) obliga a d·D4 ⊂ 2ℤ. Así ningún vector isótropo tiene divisor 1, y
un sumando U lo necesitaría (`trace_one_no_u_summand`, comprobado por código). El modelo no se puede
descompactificar: **vive solo en D = 4**.

**Qué significa.**

* **H4⁺ no es automática en D = 4.** Este modelo cumple H1, H2, H3, padre sin raíces, C (en el mismo
  sentido que R188), P1, F y H8, está en D = 4, y su traza interna es −1. El teorema «D = 4 ⇔ H4⁺»
  vale **solo** con L = 6A. No se puede reformular como «D = 4 ⇔ (otra condición natural)».
* **La heurística «D máxima» y H4⁺ son independientes.** R188 cumple H4⁺ y no es máximo (sube a 6D).
  R197 es máximo y viola H4⁺. R220 es máximo, está en 4D y viola H4⁺.
* **La regla «D − 2 = m₁» (A2) falla aquí**: m₁ = 1 daría D = 3, que H3 prohíbe.
* El paso 2 de R134 (P1, C, F, H8 ⇒ 6A) exige que g sea una **permutación** de los 24 bosones. La
  forma de R220 tiene 3⁻³ y no lo es. Con la permutación (H4 sobre los 24) y P1, el censo de §5
  vuelve a dejar solo 6A. Lo que de verdad selecciona es «g permuta las corrientes izquierdas».

Confianza: **comprobado por código** (red, ajuste de niveles, degeneraciones, espectro). Faltan:
el estudio de puntos especiales de los módulos, y una comprobación independiente de las trazas con
otro método. No hemos buscado este modelo en la literatura de orbifolds asimétricos N = 2.

## 7. R219: ¿está R197 en el punto de Gepner E × E′?

**No, ni R197 ni R188, en ningún punto de sus módulos.** El argumento:

* En el punto de Gepner E × E′, la heterótica es un modelo sigma en T⁴ = E × E′ (dos toros
  hexagonales). Su red de Narain se parte como Γ^{4,4} ⊕ (red gauge de rango 16), y g es la rotación
  simétrica del T⁴ por un automorfismo de la parte gauge.
* La rotación simétrica tiene polinomio Φ₆² a la izquierda y Φ₆² a la derecha. Por eso Γ^{4,4}
  estaría dentro de la parte Φ₆ de Γ, con su mismo rango 8. Γ^{4,4} es unimodular, así que la parte
  Φ₆, Γ ∩ ker Φ₆(g), tendría det 1.
* El código da **det 1296** = 2⁴·3⁴, en 4D y en 6D (`test_r188_r197_are_not_at_a_symmetric_t4_point`).
  La parte Φ₆ no depende del punto de los módulos (g está fijo). Así que la partición no existe en
  ningún punto. Lo mismo para la parte rígida: det 1296 y raíces D4³ (72) en todos los puntos.
  E8 ⊕ E8 tendría 480.

**Pero los datos derechos sí pueden ser los de E × E′.** Dentro de la parte Φ₆ (= A2 ⊗ (U ⊕ U(2)))
hay una subred primitiva N ≅ A2(−1)² estable bajo g, con g girando 60° cada factor. Eligiendo el
4-plano derecho como N ⊗ ℝ:

* la red derecha pura es N = A2(−1)², y los momentos derechos llenan N* = A2*(−1)². Es lo mismo que
  en el producto de dos toros hexagonales en el punto SU(3);
* la izquierda complementaria tiene rango 20, det 9 y raíces **D6³** (180), no E8² ⊕ A2² (492).

En ese punto, todo lo que R205 y R206 usan del lado derecho (la cubierta (1)⁶ con la rotación
(k₁, k₂)) es literalmente igual. Y vale para R188 y R197 a la vez, porque comparten el bloque G6.
También vale para R220, cuyo bloque P6 = A2 ⊗ I_{3,2} contiene A2(−1)² como sumando directo.
**Conclusión:** la advertencia de R206 se resuelve en el sentido de la «igualdad de condiciones».
Ninguno de los modelos está en el punto de Gepner de la teoría entera. Los tres tienen un punto con
los datos derechos de E × E′, donde C♭ (la forma de C que sobrevive, R205) se cumple igual.

Confianza: **comprobado por código** (exacto). Que C♭ dependa solo de los datos derechos es un
**argumento físico** (R205: C solo vive en la cubierta derecha).

## 8. Qué es conocido y qué es nuestro

**Conocido (literatura):** la condición de Nikulin para partir planos U y la clasificación de formas
discriminantes (Nikulin, Math. USSR Izv. 14 (1980) 103, no releído); el ajuste de niveles de
orbifolds asimétricos (Narain, Sarmadi y Vafa, Nucl. Phys. B288 (1987) 551; Vafa, Nucl. Phys. B273
(1986) 592, no releídos); los automorfismos de álgebras de vértices de red (Dong y Nagatomo,
arXiv:math/9808088); los desplazamientos de E8 (estándar); la cota de Hermite y sus valores exactos
hasta dimensión 8 (Conway y Sloane, *Sphere Packings, Lattices and Groups*, cap. 1).

**Nuestro** (sin búsqueda sistemática en la literatura): las lecturas (a), (b) y (d) de H4⁺ y la
tabla de niveles (R215, R216); la explicación «dos primos» de D = 6 (R217); el censo (R218); el
argumento de det 1296 y el punto derecho A2(−1)² con izquierda D6³ (R219); el modelo R220.

## 9. Lo que no está hecho

* La forma con P1 **1⁻¹2⁸3³** (traza −1) queda sin decidir: hace falta una red de Eisenstein de rango
  real 6, mínimo 4, det 432 y discriminante 𝔽₄² ⊕ 𝔽₃³, o una prueba de que no existe.
* R220: no hemos estudiado los puntos especiales de sus módulos (si aparecen grupos de nivel > 1),
  ni comparado sus trazas con un segundo método (por ejemplo, la fórmula de Lefschetz para el
  sector θ³).
* Las 9 formas restantes del censo no se han intentado construir.
* La fila de CHL con SU(2)₂ en la tabla de R216 es un argumento físico de R186 (pares de raíces
  intercambiados), no un cálculo nuevo.

## Siguiente paso

1. Reformular el teorema con lo que ahora sabemos: «L = 6A (padre sin raíces) + H1–H3 + C ⇒
   D ∈ {4, 6}; D = 4 ⇔ H4⁺. H4⁺ no es automática en D = 4 (R220), ni equivalente a nivel 1 ni a
   D máxima». La hipótesis que de verdad elige es **«g actúa como una permutación de las corrientes
   izquierdas, con las transversas como puntos fijos»** (A3 de R134). Es una elección de clase, no
   una consecuencia.
2. Buscar la red de Eisenstein de la forma 1⁻¹2⁸3³ (o su inexistencia).
3. Si se quiere un principio físico para A3, el único sitio que queda en esta línea es la
   pregunta «¿por qué la parte izquierda sería un orbifold de permutación?», por ejemplo desde una
   construcción de producto tensorial de Gepner a la izquierda. Es una idea por comprobar.

## Referencias

* V. V. Nikulin, *Integral symmetric bilinear forms and some of their applications*, Math. USSR
  Izv. 14 (1980) 103 (no releído).
* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B288 (1987) 551 (no
  releído).
* C. Dong, K. Nagatomo, arXiv:math/9808088.
* J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, Springer (cap. 1,
  constantes de Hermite).
* Para CHL, Leech y el resto: las referencias de [core-synthesis.md](core-synthesis.md) y
  [rootless-6a.md](rootless-6a.md).
