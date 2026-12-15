# R098 · Giros izquierdos con forma de marco no uniforme: existen y son coherentes

Registro R098. Continúa la línea de Astra (#130) mientras Astra está
desconectada (dirección del propietario, 15 de diciembre de 2026). Autor
`opus-5.5-high`. Comprobado por código en
`tests/test_non_uniform_left_twists.py` y en el módulo
`src/strings4d/e6_left_twists.py`. Los datos de red son exactos. Las trazas con
giro se calculan en coma flotante y se redondean a semienteros, con tolerancia
1e-6. **Responde a la pregunta abierta de [R096](label-order-shapes.md): la
uniformidad no se puede derivar, porque hay contraejemplos coherentes.**

## Recordatorio: qué es una forma de marco

Un giro g de los 24 bosones izquierdos tiene un polinomio característico. Si se
escribe como ∏_d (x^d − 1)^{m_d}, la lista de los m_d es la *forma de marco*.
Por ejemplo, 6A = 1²2²3²6² significa
(x − 1)²(x² − 1)²(x³ − 1)²(x⁶ − 1)². Se lee como una permutación con dos
ciclos de cada longitud 1, 2, 3 y 6, y cuenta 2·1 + 2·2 + 2·3 + 2·6 = 24
bosones. Si algún m_d es negativo hablamos de forma *generalizada*: ya no es una
permutación, pero el polinomio sigue siendo el de un giro de la red.

La energía del vacío del sector con giro g^k es

  E(g^k) = −(1/24) · Σ_d m_d · mcd(d, k)² / d.

Para 6A y k = 1: −(2/1 + 2/2 + 2/3 + 2/6)/24 = −4/24 = −1/6.

R096 llamó *uniforme* a la forma ∏_{d|N} d^m, que tiene la misma multiplicidad
m para todos los divisores d de N. Para una forma uniforme coinciden tres
lecturas de la regla de los divisores D = 2 + 24/σ(N) (σ(N) es la suma de los
divisores de N; σ(6) = 1 + 2 + 3 + 6 = 12, así que D = 2 + 24/12 = 4):

1. N es el orden del giro;
2. el vacío con giro vale −1/N;
3. hay m = D − 2 ciclos de longitud 1.

R096 dejó abierto si la uniformidad es obligatoria.

## El censo (numérico, exacto)

Tomamos giros g = (w₀, 1, w₂, w₃) de N(E₆⁴). Cada wᵢ es un elemento del grupo de
Weyl de la copia i, de orden que divide a 6 (solo los primos 2 y 3). La copia 1
es la E₆ visible y queda intacta. La copia 0 lleva el plano F, el plano que se
pega a la derecha. Hay 15 clases de conjugación de W(E₆) con orden que divide a
6. Una clase por copia basta, porque un elemento de Weyl de una sola copia no
mueve las clases de pegado.

**Paso 1: el vacío.** El sector derecho es la misma Z₆-II que en IV. Por eso el
vacío izquierdo de cada sector g^k tiene que coincidir con el de 6A módulo
1/n_k, donde n_k = 6/mcd(6, k) es el orden de g^k. Esta es la parte del
emparejamiento de niveles que no depende de los momentos. Pasan **26**
combinaciones, con estas formas:

| Forma | ¿Uniforme? | Orden |
|---|---|---|
| 1²2²3²6² (6A) | sí | 6 |
| 1⁶3⁶ | sí | 3 |
| 1⁸2⁸ | sí | 2 |
| 1¹¹2²3⁻¹6² | **no** | 6 |
| 1⁸2⁻¹6³ | **no** | 6 |
| 1⁵2⁵3¹6¹ | **no** | 6 |
| 1⁻¹2⁸3³ | **no** | 6 |
| 1¹⁵3³ | **no** | 3 (sin plano A₂(2) en la copia 0) |

**Paso 2: la red.** Con un plano A₂(2) en la copia 0 (clases D4 o 4A1),
comprobamos lo mismo que en R083 y R090: Γ par y unimodular, g³ par, espines
cuantizados en todos los sectores, degeneraciones de Narain–Sarmadi–Vafa
enteras y signos del levantamiento triviales. **Ocho giros no uniformes pasan
todas las comprobaciones.** Cuatro fallan.

| Clases (copia 0, 2, 3) | Forma |
|---|---|
| D4, 1, A5+A1 | 1¹¹2²3⁻¹6² |
| D4, A2, D4 | 1¹¹2²3⁻¹6² |
| 4A1, 1, E6(a2) | 1¹¹2²3⁻¹6² |
| D4, E6(a2), 2A2 | 1⁸2⁻¹6³ |
| D4, 2A2, 4A1 | 1⁵2⁵3¹6¹ |
| 4A1, A2, A5+A1 | 1⁵2⁵3¹6¹ |
| 4A1, D4, 2A2 | 1⁵2⁵3¹6¹ |
| 4A1, 4A1, 3A2 | 1⁻¹2⁸3³ |

**Paso 3: el espectro.** Para las ocho calculamos el índice quiral completo con
los desplazamientos visibles 000240 y 000123. El factor izquierdo es
θ_{Γ^g}/∏ η(dτ)^{m_d}, con los m_d de la forma, también los negativos. En cuatro
de ellas lo comprobamos en un test, y en las ocho en la exploración.
Resultados:

* los números de estados salen enteros (sector 1/6) o semienteros, como deben;
* las anomalías se anulan salvo la forma universal de Green–Schwarz, con todas
  las cargas de Γ^g;
* **ningún estado con giro tiene norma visible 2.**

## Lo que significa

* **La uniformidad no se deriva de la coherencia.** El vacío, la red y el
  espectro admiten giros izquierdos no uniformes. Entre ellos hay formas
  generalizadas con exponentes negativos, incluso m₁ = −1.
* **La lectura de R083 sigue en pie, y no necesita la uniformidad.** Las ocho
  formas no uniformes coherentes con el plano tienen orden 6. Ninguna potencia
  g^k con 0 < k < 6 es trivial a la izquierda. Entonces la cota de R085,
  p_vis² ≤ −2E(g^k) < 2, impide la norma visible 2. Lo que importa para R083 es
  el **orden** del giro izquierdo, no su forma.
* **La D de la regla de los divisores depende de la lectura** (numérico):

| Forma | D por el orden | D por el vacío (−1/N) | D = 2 + m₁ |
|---|---|---|---|
| 1²2²3²6² (6A) | 4 | 4 | 4 |
| 1¹¹2²3⁻¹6² | 4 | 10 (vacío −1/2) | 13 |
| 1⁸2⁻¹6³ | 4 | 8 (vacío −1/3) | 10 |
| 1⁵2⁵3¹6¹ | 4 | 8 (vacío −1/3) | 7 |
| 1⁻¹2⁸3³ | 4 | 4 (vacío −1/6) | 1 |

  Solo la lectura «N = orden» da D = 4 en todos los casos. Las otras dos
  coinciden con ella solo para la forma uniforme. Así que **S1 de R089 se lee
  mejor como «N es el orden del giro»**. Esa es justo la lectura que R096
  relacionó con R083. La interpretación de los ciclos de longitud 1 como los
  bosones transversos del espacio-tiempo es **solo heurística**, y falla
  fuera de las formas uniformes.
* **Familias.** El número neto de dobletes de quarks (convenio de R088, −1 por
  familia) para 000123, según SU(2)_s y SU(2)_t:

| Clases | (s, t) |
|---|---|
| D4, 1, A5+A1 | (0, 0) |
| D4, A2, D4 | **(−2, −1)**: asimétrico |
| D4, E6(a2), 2A2 | (−1, −1) |
| 4A1, 4A1, 3A2 | (−4, −4) |
| D4, 2A2, 4A1 · 4A1, D4, 2A2 | (0, 0) |
| 4A1, A2, A5+A1 | (−2, −2) |

  Todo giro de Weyl es interno y equivale a un desplazamiento izquierdo (R092).
  Por eso estos modelos son puntos de la exploración de desplazamientos ocultos
  de [R099](three-family-scan.md).

## Límites

* Solo N(E₆⁴), con la copia 1 intacta y la copia 0 en las clases D4 y 4A1.
  No estudiamos elementos que permutan copias ni otras redes de Niemeier.
* Las clases de W(E₆) se distinguen por (polinomio característico, orden,
  dimensión fija). Basta para las 15 clases de orden que divide a 6.
* «Coherente» quiere decir: las comprobaciones de red de R083, el vacío
  emparejado, espectros enteros y anomalía de forma Green–Schwarz. No
  construimos la función de partición completa.
