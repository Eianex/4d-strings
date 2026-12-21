# R130–R133 · Un principio para A2, la rama D = 8 y el canal fuerte en todos los exponentes

Registros R130–R133. Continúa [las hipótesis de la cadena intrínseca](intrinsic-core-assumptions.md)
(R125–R129) y la línea de Astra (#130) mientras Astra está desconectada (dirección del
propietario, 15 de diciembre de 2026). Autor `opus-5.5-high`. Todo el cálculo es exacto
(fracciones y enteros). Reclamaciones #261–#264. Código y tests en [`tests/test_intrinsic_core3.py`](../tests/test_intrinsic_core3.py),
[`src/strings4d/intrinsic_core3.py`](../src/strings4d/intrinsic_core3.py) y
[`src/strings4d/channel_glue.py`](../src/strings4d/channel_glue.py). Solo usamos los primos 2 y 3.
El enunciado completo de la cadena, con todas sus hipótesis, está en
[la nota de estado](intrinsic-core-status.md) (R134).

## Resumen

| Pregunta | Respuesta | Estado |
|---|---|---|
| ¿Qué principio fija A2 («espacio-tiempo = ciclos de longitud 1»)? (R130, R131) | **A3 aplicada a la teoría interna** W: el giro sobre W es una permutación genuina de los bosones de W. Da la desigualdad D − 2 ≤ m₁ sin elegir base. Con P1, C y F solo queda 6A, así que D ≤ 4, y la derecha da D = 4. **A2 sale como resultado.** | comprobado por código (exacto) + argumento físico |
| ¿Sirven el «moding», Fricke o la covariancia del cono de luz? | **No seleccionan nada.** La diagonal de un ciclo es invariante: tiene modos enteros en todos los sectores. | comprobado por código (exacto) |
| ¿Cae la rama D = 8 para toda teoría N = 2 con c = 3? | **Sí, si el giro conserva el operador de flujo espectral.** Con c = 3, el producto a·b *es* ese operador y tendría etiqueta 3. | argumento físico + literatura; comprobado por código en Gepner |
| ¿Hay red de rango ≤ 3 con el canal fuerte? | **No, para ningún exponente.** Rango 2 por paridad; rango 3 por un argumento 2-ádico. | demostración elemental + código |
| ¿Y de rango 4? | Ninguna con det N ≤ 192 (2,3-liso), con cualquier exponente. El caso general sigue abierto. | comprobado por código (exacto, con ese alcance) |

## 1. Candidatos para A2 (R130)

**Recordatorio.** Una permutación g de los 24 bosones izquierdos transversos tiene forma de
ciclos ∏ d^{m_d}: m_d ciclos de longitud d, con Σ d·m_d = 24. Por ejemplo,
6A = 1²2²3²6² tiene 2 + 2·2 + 2·3 + 2·6 = 24. La hipótesis A2 dice que los bosones del
espacio-tiempo son exactamente los m₁ ciclos de longitud 1, de modo que D = 2 + m₁. La objeción
del árbitro B (R126) es que cada ciclo deja invariante la suma de sus bosones, la «diagonal»
X₁ + … + X_d. El subespacio invariante tiene dimensión Σ m_d (8 para 6A), y si todas esas
direcciones fuesen espacio-tiempo saldría D = 10.

Probamos cuatro candidatos.

**(a) Moding de Lorentz.** Idea: un bosón del espacio-tiempo tiene modos enteros en todos los
sectores con giro, mientras que la suma de un ciclo de longitud n no los tendría en los sectores
g^k con n ∤ k. **No funciona.** En el sector g^k, un ciclo de longitud d se rompe en mcd(d, k)
cuerdas largas de longitud d/mcd(d, k), con modos múltiplos de mcd(d, k)/d. La diagonal es la
componente con autovalor 1 bajo el desplazamiento cíclico, así que ocupa solo los modos
**enteros**, como un ciclo de longitud 1. El test recorre todas las permutaciones 2,3-lisas y
ninguna separa una diagonal de un punto fijo. Estado: **comprobado por código (exacto)**.

**(b) Dualidad de Fricke.** Para una forma equilibrada (m_d = m_{N/d}, que en este censo es lo
mismo que P1, R125), Fricke intercambia los ciclos de longitud 1 con los de longitud N y da
m₁ = m_N. Es un enunciado sobre la función η_g, no una aplicación del subespacio invariante.
No dice cuáles de las direcciones invariantes son espacio-tiempo y no añade nada a P1.
Estado: **comprobado por código** (m₁ = m_N en todas las formas con P1).

**(c) Covariancia del cono de luz.** Un giro asimétrico (solo a la izquierda) no puede actuar
sobre un bosón no compacto. Para un bosón no compacto, p_izq = p_der, y g fija p_der. Así que
las direcciones no compactas son invariantes. Pero las diagonales también lo son. Por sí sola,
la condición deja D − 2 ≤ Σ m_d, que es la lectura (iii) de R126 y no selecciona D.

**(d) Factorización con permutación interna: A3 sobre W.** En el cono de luz, el lado
izquierdo es siempre

    (D − 2 bosones libres no compactos) ⊗ W,     c_W = 26 − D,

con g actuando solo sobre W (g es una simetría interna). La hipótesis A3 de la cadena decía «g es
una permutación genuina de los 24 bosones». Aquí la imponemos donde tiene sentido físico, **sobre
W**: g restringido a W permuta los 26 − D bosones libres de W.

*Lema (sin elegir base).* Sea g de forma ∏ d^{m_d} sobre los 24 bosones y tomemos cualquier
subespacio de dimensión D − 2 dentro del invariante como espacio-tiempo. El polinomio
característico del giro interno es ∏ (x^d − 1)^{m_d} dividido por (x − 1)^{D−2}. Su forma de marco
generalizada es la de g con m₁ cambiado por m₁ − (D − 2), y los demás m_d no cambian. Para una
aplicación ortogonal de orden finito, las multiplicidades de los autovalores fijan la clase de
conjugación, y los m_d se recuperan del polinomio por inversión de Möbius. Por tanto, el giro
interno es (conjugado a) una permutación genuina **si y solo si m₁ − (D − 2) ≥ 0**:

    D − 2 ≤ m₁.

El resultado no depende de qué direcciones invariantes se elijan. La lectura del árbitro (las 8
direcciones de 6A) exige el giro interno 1⁻⁶2²3²6², que no es una permutación. Es un automorfismo
generalizado del tipo de R098. Estado: **comprobado por código (exacto)** sobre todo el censo.

*Forma de red: «sin pareja con giro».* En la red Z^d de los d bosones de un ciclo, la diagonal
Z(1, …, 1) y su complemento ortogonal (la red de raíces A_{d−1}) no suman Z^d. Están pegadas con
índice d. Solo un ciclo de longitud 1 se separa como sumando ortogonal. Declarar no compacta la
diagonal y compactas sus parejas rompe ese pegado, y entonces los d bosones dejan de ser bosones
de W permutados. Esta es la versión precisa del candidato «el bosón del espacio-tiempo no tiene
pareja con giro». Estado: **comprobado por código** (índices 1, 2, 3, 4, 6, 8, 12, 24).

**Censo con A3 sobre W (exacto, permutaciones 2,3-lisas de los 24 bosones).** Pedimos D − 2 ≤ m₁,
D ∈ {2, 4, 6, 8} por la derecha (R120) y D ≥ 3 (al menos una dirección transversa).

| Condiciones | Formas | D permitidas |
|---|---|---|
| P1 + C + F (6 \| N) | solo 6A (m₁ = 2) | **{4}** |
| ajuste de niveles + 6 \| N (sin P1) | 1⁵2⁵3·6 · 6A · 1⁷3·4²6 · 1·2³3³4² | {4, 6} · {4} · {4, 6, 8} · ninguna |
| P1 sin F (N divide a 6) | 1²⁴ · 1⁸2⁸ · 1⁶3⁶ · 6A | {4, 6, 8} · {4, 6, 8} · {4, 6, 8} · {4} |

**Lectura (R131).** Con 6A, A3 sobre W da D − 2 ≤ 2. Como D es par (GSO por flujo espectral) y D ≥ 3,
queda **D = 4**. Entonces m₁ = D − 2: no hay ningún bosón interno fijo (la traza de g sobre W es
0). **A2 deja de ser una hipótesis y pasa a ser un resultado.** El precio es que P1 vuelve a ser
una entrada: R125 deducía P1 *a partir de* A2, y aquí se deduce A2 *a partir de* P1. Sin P1 (solo
ajuste de niveles) o sin F, D = 6 y D = 8 reaparecen.

**¿Es obligatorio físicamente?** No del todo. La parte «g trivial en el espacio-tiempo y
factorización en el cono de luz» sí lo es: es Poincaré. La parte «g sobre W es una permutación de
bosones libres» es una **hipótesis de alcance** (la clase de los orbifolds de permutación). Un
automorfismo de red que no es una permutación es perfectamente coherente: la rotación Z₆-II de la
derecha no es una permutación, y los automorfismos generalizados de R098 tampoco. Con
automorfismos generales y un giro interno sin direcciones fijas, R126 encontró que el orden 6 con
P1 **nunca** da D = 4. El resultado depende, por tanto, de A3 sobre W. Lo que cambia respecto a
R126 es que la objeción 1 del árbitro queda respondida *dentro* de la clase de permutaciones: las
diagonales no pueden ser espacio-tiempo sin salir de la clase.

**Coherencia con R090.** Las compleciones de R090 (giros 1⁶3⁶ y 1⁸2⁸, con el plano del
espacio-tiempo dentro de la red fija) cumplen D − 2 = 2 ≤ m₁ = 6 u 8, con 4 o 6 bosones internos
fijos. No contradicen nada: las excluye F (su orden izquierdo es 3 o 2, que 6 no divide), no la
desigualdad.

## 2. La rama D = 8 para cualquier teoría con c = 3 (R132)

**El problema.** Sin F, la cadena admite D = 8: la derecha necesita entonces una teoría N = 2
interna con c = 3 que lleve el canal a (peso 1/6, etiqueta 1), b (peso 1/3, etiqueta 2), con
a·b ≠ 0 de peso 1/2. R123 lo excluía solo para los Gepner de tipo A.

**Argumento general.** En una teoría N = 2 unitaria, un primario quiral tiene h = q/2 y
q ≤ c/3 (Lerche, Vafa y Warner, Nucl. Phys. B324 (1989) 427, *no releído aquí*). Con c = 3, el
producto a·b tiene h = 1/2 = c/6: es el **elemento superior** del anillo quiral. Ese elemento es
único. El flujo espectral de una unidad lo lleva al vacío (h = 0, q = 0), y el vacío es único.
Por tanto a·b es, salvo normalización, **el operador de flujo espectral U**, el mismo que
implementa la GSO de la hipótesis (b) de R120 y da el gravitino. Su etiqueta sería 1 + 2 = 3, así
que la simetría de etiquetas actúa sobre U como e^{2πi·3/6} = −1.

**Consecuencia.** Si la simetría g que da las etiquetas conserva U (condición S: la GSO por flujo
espectral y la supersimetría del espacio-tiempo sobreviven al orbifold), entonces **D = 8 es
imposible en cualquier teoría N = 2 con c = 3**: Gepner de cualquier tipo, Kazama–Suzuki, toros y
orbifolds. Para D = 6 y D = 4 no hay conflicto, porque a·b tiene peso 1/2 < c/6.

**Comprobación (exacta, Gepner de tipo A).**

| c | D | con canal y etiquetas Z₆ | además con etiqueta(U) = 0 |
|---|---|---|---|
| 3 | 8 | 0 | 0 |
| 6 | 6 | 6 | **6** |
| 9 | 4 | 95 | **94** (solo cae (2, 6, 7, 70)) |

En los tres productos con c = 3, el único monomio quiral de peso 1/2 es el elemento superior
∏ x_j^{k_j}, como dice el argumento. La condición S no elimina la rama D = 6.

**Alcance.** El argumento supone que el trío vive en la parte derecha (parte izquierda neutra),
como en R039, R089 y R123. Si a·b llevase una parte izquierda cargada, la etiqueta 3 podría
recaer en ella. Sin S, la rama D = 8 sería un orbifold sin supersimetría del espacio-tiempo: queda
abierta como pregunta, no como fallo. Para un lado derecho libre (c = 3, red de rango 2), la
sección 3 la cierra sin S y para el canal fuerte.

## 3. El canal fuerte como problema de pegado (R133)

**El problema (R128).** Red par positiva L, su dual M = L*, una graduación k: M → ℤ₆ que se anula
en L, y el *canal fuerte*: los vectores más ligeros de las clases {1, 5}, {2, 4} y {3} tienen norma
1/3, 2/3 y 1 (pesos 1/6, 1/3 y 1/2). Además, p (clase 1) y q (clase 2) son ortogonales. R128
buscaba por exponentes del grupo L*/L y solo cubría los que dividen a 6, 12 o 18.

**Teorema de estructura (demostración elemental).** Sea P = ℤp + ℤq, que está saturado en M
(R128). Sea M' la proyección de M sobre P^⊥ y sea N = L ∩ P^⊥. Entonces:

1. N = (M')* y N es par, porque está dentro de L.
2. Hay ζ₁, ζ₂ ∈ M' (definidos módulo N) tales que

       M = { (a + (ζ₁, m)) p + (b + (ζ₂, m)) q + m : a, b ∈ ℤ, m ∈ M' },
       L = { 3i p + (3j/2) q − i ζ₁ − j ζ₂ + n : i, j ∈ ℤ, n ∈ N }.

3. L es par si y solo si |ζ₁|² es impar, |ζ₂|² ≡ 1/2 (mód 2) y (ζ₁, ζ₂) ∈ ℤ.
   Ejemplo: para i = 1, j = 0, n = 0 el vector 3p − ζ₁ tiene norma 9·(1/3) + |ζ₁|² = 3 + |ζ₁|²,
   que es par solo si |ζ₁|² es impar.
4. La graduación es k = a + 2b + λ(m), con λ: M' → ℤ₆. Se anula en L si y solo si
   λ(n) ≡ (ζ₁, n) + 2(ζ₂, n) en N, λ(ζ₁) ≡ 3 + |ζ₁|² + 2(ζ₁, ζ₂) y
   λ(ζ₂) ≡ 3 + (ζ₁, ζ₂) + 2|ζ₂|² (mód 6).
5. |L*/L| = (9/2)·det N.

Así, la red queda descrita por una red par N de rango r − 2 y dos clases de su grupo
discriminante. La búsqueda puede ordenarse por det N en vez de por el exponente.

**Control positivo.** La red de rango 6 de R046 se descompone como P pegado a
N = A₃ ⊕ A₁ (det N = 8). El comprobador del pegado recupera el canal.

**Rango 2: imposible para todo exponente.** M' = 0, así que ζ₁ = 0, y |ζ₁|² = 0 no es impar.
Esto cierra, sin la condición S de la sección 2, el canal fuerte en un lado derecho libre con
c = 3 (D = 8).

**Rango 3: imposible para todo exponente.** M' = ℤy con |y|² = 1/n y N = ℤ(ny), de norma n, par.
Escribimos ζ_i = s_i y. La condición 3 pide s₁²/n impar y 2s₂²/n ≡ 1 (mód 4). Sea v₂(x) el
número de veces que 2 divide a x. La primera condición da v₂(n) = 2·v₂(s₁), que es par. La
segunda da v₂(n) = 1 + 2·v₂(s₂), que es impar. Las dos no pueden cumplirse a la vez.
Comprobado también por código para todo n par ≤ 600.

**Rango 4: búsqueda por discriminante (exacta).** N recorre las formas binarias pares reducidas
[[2a, b], [b, 2c]] con det N 2,3-liso. Para cada una se prueban todas las clases ζ₁, ζ₂ y todas
las λ.

| det N ≤ | formas N | datos de pegado admisibles | con el canal fuerte |
|---|---|---|---|
| 48 | 21 | 38 | **0** |
| 96 | 34 | 260 | **0** |
| 192 | 60 | 452 | **0** |

Esto cubre todo L de rango 4 con |L*/L| ≤ 864 y 2,3-liso, **cualquiera que sea su exponente**. Es
complementario a R128, que cubre exponentes que dividen a 6, 12 o 18 con cualquier discriminante
compatible.

**Lo que no está demostrado.** No tenemos una cota para det N en rango 4. Una dirección corta
de M' con etiqueta 0 y ζ-productos enteros no está restringida por el canal, así que la familia
podría no ser finita. Un argumento general tendría que usar algo más que las normas mínimas de
cada clase. **El rango 4 en general sigue abierto.**

## Siguientes pasos

1. Cerrar la rama D = 6 sin F: los seis Gepner de c = 6 sobreviven incluso con la condición S.
   Haría falta el lado izquierdo (D_izq = D_der) o una razón para F.
2. Cota general para det N en rango 4, o una obstrucción local (2-ádica o 3-ádica) como la del
   rango 3.
3. Pasar a Lean el lema «D − 2 ≤ m₁» (es aritmética de formas de marco) y la obstrucción 2-ádica
   del rango 3.
4. Buscar fuera de las permutaciones una versión de A3 sobre W: ¿qué automorfismos de red de W
   con P1 y orden 6 dejan D = 4? R126 dice que ninguno sin direcciones fijas.
