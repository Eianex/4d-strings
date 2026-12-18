# Frente B-24 · Sin supersimetría el toro del plano ⅓ tampoco fija su tamaño: el potencial de un lazo lo empuja a crecer

Registros R1380–R1386 (issue #606). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_b24.py`](../src/strings4d/front_b24.py); pruebas:
[`tests/test_front_b24.py`](../tests/test_front_b24.py). Las pruebas rápidas tardan unos 40 s con una
CPU; la integración de V(T) es lenta, alrededor de 1 min por clase, y se activa con
`STRINGS4D_SLOW=1`. Sin Lean. Continúa [front-b-23.md](front-b-23.md) (R1370–R1376), que dejó abierta
una pregunta: ¿puede un potencial **no supersimétrico** de un lazo llevar el toro a Im T ≈ 2–3, el
valor que pide la jerarquía de masas? No toca N(A₅⁴D₄), ni «¿por qué Leech?», ni los modelos Z6-I.

## La idea en siete frases

1. **La «otra elección de signo» en los espinores no rompe la supersimetría.** El orbifold Z6-II
   deja una supercarga con cualquiera de sus levantamientos a espinores, como ya decía R365. El
   R1505 afirmaba que el otro levantamiento la quita, y eso es falso para Z6-II. *(Código.)*
2. **No hay Scherk–Schwarz posible a lo largo del toro.** Sobre ese toro la ecuación
   det(1 − θ) = 9 es impar, así que no existe ninguna traslación de orden 2 compatible con θ. Las 64
   traslaciones de orden 2 compatibles viven todas en la parte izquierda de Γ, la que no tiene módulo.
   *(Código.)*
3. **La única ruta no supersimétrica es Z6 × Z2.** Se añade h = (−1)^F·(traslación δ), con δ en
   ½Γ^θ. Eso da 63 clases. 21 cumplen todas las condiciones de consistencia y 11 no tienen taquiones;
   en ninguna aparece gravitino. D = 4 y el «3» siguen igual. *(Código; la quiralidad queda abierta.)*
4. **Solo una pieza pequeña del modelo depende de T.** Es el sub-orbifold ⟨θ³, h⟩, con 16 pares. 7 se
   anulan, y 6 se cancelan a pares sea cual sea el signo de torsión discreta. La dependencia en T sale
   solo de (1, h), (h, 1) y (h, h). *(Código, con cierre modular comprobado hasta 10⁻¹²).*
5. **El término lineal en Im T no se cancela.** En las 11 clases sin taquiones el coeficiente
   c_lin vale −19,52 (10 clases) o −44,66 (1 clase). Hay un exceso de bosones sin masa, de 2816 o
   4352 en el recuento 6D: el modelo no es «super no-scale». *(Código.)*
6. **V(T) baja sin parar al crecer Im T.** Toma los valores −40,05 (Im T = 1), −46,62 (2), −62,03 (3)
   y −98,86 (5). No tiene ningún mínimo en Im T ≈ 2–3: el toro se descompactifica. Además, a un lazo
   no hay términos e^{−2π Im T/3}. *(Código.)*
7. **Respuesta honesta.** Quitar la supersimetría de la forma más económica no fija el tamaño del
   toro, y la jerarquía sigue sin predecirse. *(Argumento físico apoyado en código.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1380 | Todo levantamiento de Z6-II es supersimétrico (corrige R1505); en Z6 × Z2 los θᵏh conservan 0, 2, 0, 4, 0, 2 supercargas | código |
| R1381 | Ninguna traslación de orden 2 compatible con θ toca el toro (det(1 − θ)\|_H = 9) | código |
| R1382 | Z6 × Z2: 63 clases δ, 21 consistentes, 11 sin taquiones, sin gravitino | código |
| R1383 | Sub-orbifold ⟨θ³, h⟩: cierre modular, 7 pares nulos, la órbita de torsión se cancela | código |
| R1384 | c_lin < 0 en las 11 clases (−19,52 o −44,66); n_B − n_F = 2816 o 4352 ≠ 0 | código |
| R1385 | V(T) monótona decreciente en Im T, sin mínimo; sin términos e^{−2π Im T/3} a un lazo | código + argumento |
| R1386 | Cuadro grande: la variante no supersimétrica mínima no fija T; la quiralidad queda abierta | argumento físico |

## 1. Lo básico (repaso)

**Qué es T.** En front-b-21 y front-b-23 vimos que las tres familias viven en un toro de dos
dimensiones. Es el «plano ⅓», donde θ gira 120°. Sus 3 puntos fijos dan D = 4, la quiralidad y el
número 3. La forma del toro está fijada: es el toro hexagonal, U = ρ = e^{2πi/3}. Su tamaño está
libre y se describe con un número complejo T. Im T es el área en unidades de la cuerda, y Re T es un
campo B. Las masas de las familias 2 y 3 frente a la 1 van como e^{−2π Im T/3}. Para obtener las
masas reales (cocientes de 0,06 y 0,007) hace falta Im T ≈ 2–3,5, es decir |j(T)| ≈ 10⁵–10⁹ (R1373).

**Qué falta.** Un potencial V(T) cuyo mínimo esté ahí. Con supersimetría, V(T) es exactamente plano a
un lazo. Además, los mecanismos estándar lo dejan en Im T ≈ 1,2–1,3 (R1374–R1376).

**La idea de este frente.** Sin supersimetría en el espacio-tiempo, la energía del vacío de un lazo ya
no se anula y depende de T. En general crece como a·Im T + (correcciones e^{−2π Im T}). Si a se
anulara (modelos «super no-scale»: Abel–Dienes–Mavroudi, arXiv:1502.03087; Kounnas–Partouche,
arXiv:1511.02709), los términos exponenciales podrían competir y dar un mínimo. Recordatorio: el dueño
no exige supersimetría en el espacio-tiempo, pero la supersimetría de la hoja de mundo se queda.

**La fórmula.** Para un toro T² con módulos (T, U), la energía del vacío de un lazo es

  V(T) = −(1/24)·(4π²α′)^{−2}·∫_F d²τ/τ₂² · f(τ) · τ₂·Γ₂₂(T, ρ; τ),

con este significado de cada pieza:

* τ = τ₁ + iτ₂ es el parámetro modular del toro de la hoja de mundo, y F es el dominio fundamental
  (|τ| ≥ 1, |τ₁| ≤ ½).
* Γ₂₂ = Σ_{m,n} q^{p_L²/2} q̄^{p_R²/2} es la suma sobre los momentos y arrollamientos del toro, con
  p_R² = |m₂ − ρm₁ + Tn₁ + Tρn₂|²/(2 Im T Im ρ) y p_L² = p_R² + 2(m₁n₁ + m₂n₂). Es la única pieza
  que sabe de T.
* f(τ) = τ₂^{−2}|η|^{−8}Ψ(τ) es «todo lo demás»: espacio-tiempo, red Γ′ y fermiones. η es la
  función de Dedekind, η = q^{1/24}∏(1 − qⁿ) con q = e^{2πiτ}, y Ψ es la suma de las funciones de
  partición torcidas.
* El 24 del denominador viene de que hay 24 bosones transversos en la cuerda heterótica; es el mismo
  24 de siempre.

Cuando Im T es grande, solo sobrevive el término m = n = 0 de Γ₂₂, que vale τ₂·1 = τ₂ multiplicado
por el área. Por eso V ≈ c_lin·Im T, con

  c_lin = −(1/24)∫_F d²τ/τ₂⁴ |η|^{−8} Ψ.

Ese c_lin es, en el lenguaje de 6 dimensiones, la constante cosmológica de la cuerda en 6D (el toro
descompactificado).

## 2. R1380: la «otra elección de signo» no rompe la supersimetría (corrección)

Un giro del espacio interno actúa sobre los espinores, y para cada giro hay dos maneras de hacerlo:
g y g·(−1)^F, donde (−1)^F es el signo de los fermiones. El R1505 (front-a-7) afirmaba que, en Z6-II,
el levantamiento g·(−1)^F quita la supercarga invariante. **No es así.** El giro Z6-II tiene ángulos
(1/6, 1/3, −1/2) en sus tres planos. El plano −½ (un giro de 180°) absorbe el (−1)^F: cambiar
g → g·(−1)^F equivale a cambiar el signo de ese ángulo, y el resultado sigue siendo un giro Z6-II que
conserva una supercarga. Ya estaba en R365 (`nosusy_tachyon.all_lifts_supersymmetric`). La prueba
[`test_r1380…`](../tests/test_front_b24.py) lo vuelve a comprobar.

Lo que **sí** rompe la supersimetría es añadir un generador más, h = (−1)^F·(traslación). En el grupo
Z6 × Z2 = ⟨θ⟩ × ⟨h⟩, los elementos θᵏh (k = 0, …, 5) conservan 0, 2, 0, 4, 0, 2 supercargas. Ninguna
sobrevive a la vez a θ y a h, así que el espacio-tiempo resultante no tiene supersimetría.
*(Código.)* Hay que corregir la frase final de R1505: el plano ⅓ es necesario con o sin
supersimetría, pero el ejemplo de «quitar la supercarga cambiando el levantamiento» no funciona en
Z6-II.

## 3. R1381: no hay Scherk–Schwarz en el toro

La ruptura «suave» más estudiada (Scherk–Schwarz) combina (−1)^F con media vuelta alrededor de un
círculo de radio R. La masa de ruptura es entonces 1/R, y en los modelos super no-scale el potencial
depende de R. Aquí ese círculo tendría que estar en el toro del plano ⅓, para que la ruptura dependa
de T.

La traslación además tiene que ser compatible con θ: θ la tiene que llevar a sí misma, salvo un vector
de la red. Contamos las traslaciones de orden 2 con esa propiedad, s ∈ ½Γ con (θ − 1)s ∈ Γ:

* en toda Γ: 2⁶ clases (dimensión 6 sobre F₂);
* en el toro H = Γ^{2,2}: **ninguna**. La razón es que det(1 − θ)|_H = 9 es impar, así que 1 − θ es
  invertible módulo 2. Las únicas traslaciones de H compatibles con θ son las 9 de orden 3, que son
  justamente las que permutan las familias;
* en Γ′, la parte de la red que es izquierda y no tiene módulo: las mismas 2⁶.

*(Código, `theta_compatible_two_torsion`.)* Conclusión: en este modelo **no se puede** hacer la
ruptura de Scherk–Schwarz a lo largo del toro de las familias. Si se hiciera con las traslaciones de
orden 3, se identificarían las tres familias. Las traslaciones de orden 2 que existen son vectores de
Γ^θ, la parte invariante (de rango 6 y totalmente izquierda) que ya conocíamos.

## 4. R1382: las 63 clases de Z6 × Z2

Escribimos δ = ½·c·b₁, con c ∈ {0, 1}⁶ distinto de cero y b₁ una base de Γ^θ. Esto da 63 clases.
Condiciones:

* **Ajuste de niveles en el sector h**: δ² ∈ ℤ. Lo cumplen las 63.
* **Condición mixta con el desplazamiento quiral** h₀ de θ: 2h₀·δ ∈ ℤ. Lo cumplen 21; todas están
  además en (Γ^θ)*.
* **Sin gravitino**: δ ∉ Γ, así que h actúa como −1 sobre la supercarga que dejaba θ. Se cumple en
  todas.
* **Taquiones**: solo pueden aparecer en sectores con nivel derecho negativo. Esos son h (nivel −½) y
  θ²h, θ⁴h (−⅙); los demás sectores no tienen ninguno. En el sector h un taquión pediría x ∈ Γ′ + δ con
  x² = 1 y x_R² < 1. En θ²h pediría x ∈ (Γ^{θ²})* + 2h₀ + δ con x² = ⅓ y x_R² < ⅓. Ninguno de los dos
  depende de T: δ es ortogonal a H, y θ² gira el toro. **11 clases no tienen ningún candidato**, las
  11 con δ² par. Las 10 con δ² impar tienen candidatos que la proyección no elimina.

*(Código; los otros módulos se fijan en los valores del punto de Leech, y los taquiones solo se buscan
en la sub-bola sin líneas de Wilson.)*

**D = 4 y el «3».** h no toca el toro H, así que los 3 puntos fijos de θ en el plano ⅓ y el grupo F₃²
que mueve las familias quedan intactos. D = 4 no depende de h. *(Argumento.)*

**Quiralidad: abierta.** El sector h tiene fermiones sin masa con momentos en B₁ + δ, y algunos podrían
ser quirales. Para calcular el índice quiral completo de Z6 × Z2 hace falta la inserción de θ³ en los
sectores h, θ²h, θ⁴h, que no es diagonal. No se calculó aquí.

## 5. R1383: la pieza que ve a T

Para un par (g, h′) de elementos, la función de partición torcida solo depende de T si el toro H está
sin girar en el sector g y con g insertado. En H, θ actúa como ω^k, y eso solo es la identidad para
k = 0 o 3. Los únicos pares que ven a T son, por tanto, los del sub-grupo H2 = ⟨σ, h⟩ con σ = θ³: 16
pares (a, b).

Para calcularlos partimos Γ′ (unimodular, rango 24, signatura (20, 4)) en piezas pequeñas:

  Γ′ ⊇ A₂(2)³ ⊕ (A₂ ⊕ A₂(2)²) ⊕ E₈(2) ⊕ D₄(−1),

con un grupo de pegado de orden 248832. A₂(2)³ es Γ^θ y está fijo por σ; A₂ ⊕ A₂(2)² es el
complemento K, también fijo por σ. E₈(2) está partido en dos bloques de rango 4, y D₄(−1) es la parte
derecha; σ = −1 sobre ambos. Los determinantes salen 12, 12, 12; 3, 12, 12; 144, 144; 4.

Resultados *(código, prueba `test_r1383_h2_suborbifold_is_modular`)*:

* las constantes fijadas por S valen exactamente ±1 y no dependen de τ (hasta 10⁻¹³);
* 8 relaciones S y T independientes se cumplen hasta 7·10⁻¹³;
* los 7 pares dentro de ⟨σ⟩ o ⟨σh⟩ se anulan idénticamente, porque comparten una supercarga;
* los 6 pares que generan H2 (los que llevan el signo de torsión discreta ε) **se cancelan a
  pares**: Z(σ, h) = −Z(σh, h), etc. V(T) no depende de ε.

Queda la órbita {(1, h), (h, 1), (h, h)}: es simplemente «el orbifold por h» del modelo con σ, sobre
la parte de la red que σ deja fija.

## 6. R1384: el término lineal no se cancela

La integral sobre la tira τ₂ ≥ 1 se hace de forma exacta. Se desarrolla f en potencias de q y q̄,
y la integral sobre τ₁ deja solo los términos con E_L = E_R + entero, que son los niveles
ajustados. Cada nivel da después una función exponencial integral. La parte baja de F se integra
con Gauss–Legendre. La reconstrucción por FFT tiene un error de 1,7·10⁻¹², y el término de masa nula
d(0) sale entero hasta 10⁻⁹.

| Clases (c) | d(0) = n_B − n_F (6D, sin masa) | c_lin |
|---|---|---|
| (0,0,0,1,0,1) y otras 9 | 2816 | −19,5208 |
| (0,0,1,0,0,1) | 4352 | −44,6635 |

Las 10 clases de la primera fila dan los mismos números hasta 10⁻¹¹: son equivalentes por las
simetrías de la red. **Ninguna da c_lin = 0.** El exceso de bosones sin masa (2816 o 4352) no está ni
cerca de cancelarse. La condición super no-scale, n_B = n_F entre los estados sin masa, la cumplen los
modelos de Abel–Dienes–Mavroudi y Kounnas–Partouche gracias a una ruptura de Scherk–Schwarz ligada a
un radio, y esa ruptura no existe aquí (R1381). *(Código.)*

## 7. R1385: V(T) cae sin fondo

Para la clase (0,0,0,1,0,1), con v = V·(4π²α′)²:

| Im T (Re T = 0) | 1 | 1,2 | 1,5 | 2 | 2,5 | 3 | 4 | 5 | 6 | 8 |
|---|---|---|---|---|---|---|---|---|---|---|
| v | −40,05 | −40,30 | −41,67 | −46,62 | −53,77 | −62,03 | −80,04 | −98,86 | −118,00 | −156,66 |

Además v(ρ) = −41,02 y v(½ + 0,9i) = −41,01. La dualidad T se comprueba numéricamente:
v(T) = v(−1/T) = v(T + 1) = −40,7096 en un punto genérico. Para la clase (0,0,1,0,0,1):
v = −80,28 (1), −86,74 (1,5), −101,14 (2), −139,36 (3), −225,25 (5).

El cociente v/Im T tiende a c_lin, y la corrección v − c_lin·Im T también es negativa. **V(T) es
monótona decreciente**: el toro tiende a crecer sin límite, es decir, a descompactificarse hacia una
cuerda no supersimétrica en 6D con constante cosmológica negativa. No hay mínimo en Im T ≈ 2–3, ni en
ningún otro sitio dentro de la sub-bola. *(Código.)*

**¿Y los términos e^{−2π Im T/3}?** A un lazo, T solo entra a través de Γ₂₂, cuyos términos
exponenciales son e^{−2πn Im T} con n entero. Los sectores torcidos por θ y θ² giran el toro y no
dependen de T. Las potencias fraccionarias e^{−2π Im T/3} aparecen en los Yukawas, que son amplitudes
de tres puntos con instantones de hoja de mundo entre puntos fijos, pero no en la energía del vacío de
un lazo. *(Argumento físico, estándar en orbifolds.)*

## 8. R1386: el cuadro grande (respuesta honesta)

**¿Fija el toro su propio tamaño al quitar la supersimetría?** No, al menos en la forma más
económica, que es la única disponible aquí. Hay tres razones encadenadas:

1. El Z6-II no deja quitar la supersimetría cambiando el signo de los espinores (R1380).
2. El toro de las familias no admite una media vuelta compatible con θ (R1381). La ruptura vive
   entonces en Γ′, lejos de T, y su escala es la de la cuerda, no 1/R.
3. Por eso, al hacer el toro grande no se recupera la supersimetría: se recupera una cuerda 6D
   no supersimétrica con energía del vacío distinta de cero (c_lin ≠ 0), y V(T) cae linealmente.

El modelo Z6 × Z2 sigue siendo interesante: es consistente a un lazo, con invariancia modular, sin
taquiones en 11 clases, sin gravitino, y conserva D = 4 y el 3. Pero no resuelve la jerarquía.
Además, a un lazo el dilatón también recibe un término lineal (V ≠ 0), así que sería inestable por
otra vía. *(Argumento físico.)*

## 9. Callejones sin salida

* «Cambiar el levantamiento de θ a espinores»: sigue siendo N = 1 (R1380).
* «Scherk–Schwarz en el toro de las familias»: no existe la traslación de orden 2 (R1381).
* «Super no-scale con Z6 × Z2 y δ en Γ^θ»: n_B − n_F = 2816 o 4352, c_lin < 0 en las 11 clases
  (R1384).
* «e^{−2π Im T/3} en V a un lazo»: no aparecen (R1385).

## 10. Siguiente paso

El más prometedor es el **racetrack en T**: dos condensados, cada uno con su umbral
η(T)^{−2k_i}, con W = A₁e^{−a₁S}η^{−2k₁} − A₂e^{−a₂S}η^{−2k₂}. Lo motivan las cuentas de R1375, que
ya ajustan un condensado, y el hecho de que con supersimetría V a un lazo se anula de forma exacta, así
que ahí no hay ninguna fuerza lineal que pelee. Hay que comprobar si un par natural (k₁, k₂) da
|j(T)| ≈ 10⁵–10⁹ sin ajustar nada a mano. La alternativa no supersimétrica solo tiene sentido si se
encuentra un h que actúe también sobre el toro, y R1381 muestra que en este modelo no existe.

Abiertos de este frente: el índice quiral completo de Z6 × Z2 (falta la inserción de θ³ en los
sectores h, θ²h, θ⁴h), y la búsqueda de taquiones con líneas de Wilson encendidas.

## Referencias

* S. Abel, K. R. Dienes, E. Mavroudi, *Towards a Non-Supersymmetric String Phenomenology*,
  arXiv:1502.03087, Phys. Rev. D 91 (2015) 126014.
* C. Kounnas, H. Partouche, *Stringy N = 1 super no-scale models*, arXiv:1511.02709.
* L. J. Dixon, V. S. Kaplunovsky, J. Louis, *Moduli dependence of string loop corrections to gauge
  coupling constants*, Nucl. Phys. B 355 (1991) 649 (los dominios de integración y la órbita nula de
  Γ₂₂ en la integral de un lazo).
* Notas del repositorio: [nosusy-tachyon.md](nosusy-tachyon.md) (R365–R369),
  [front-a-7.md](front-a-7.md) (R1505), [front-b-21.md](front-b-21.md) (R1365),
  [front-b-23.md](front-b-23.md) (R1373–R1376).
